// Volatility math for the Deribit BTC options surface.
// Mirrors the validated pipeline: OTM mark selection, raw SVI fit per expiry,
// 25-delta risk reversal, forwards from the matching futures, and a
// total-variance interpolated surface grid.

export interface SnapshotData {
    fetchedAt: number; // ms epoch
    index: number; // BTC index price at fetch time
    options: [string, number][]; // [instrument_name, mark_iv]
    futures: [string, number][]; // [instrument_name, mark_price]
}

export interface SviParams { a: number; b: number; rho: number; m: number; sig: number }

export interface ExpiryRow {
    tag: string; // e.g. 26MAR27
    expiryMs: number; // 08:00 UTC on expiry day
    dteDays: number;
    T: number; // years
    fwd: number; // futures mark for this expiry
    atm: number; // ATM vol, percent
    rr25: number; // 25-delta risk reversal, vol points
    nInstr: number;
    nOtm: number; // OTM marks used in the fit
    svi: SviParams;
}

export interface VolModel {
    asOfMs: number; // the clock time T/DTE are measured from
    index: number;
    rows: ExpiryRow[];
    totalOptions: number;
    usedOtm: number;
}

const MONTHS: Record<string, number> = {
    JAN: 0, FEB: 1, MAR: 2, APR: 3, MAY: 4, JUN: 5,
    JUL: 6, AUG: 7, SEP: 8, OCT: 9, NOV: 10, DEC: 11,
};

export function parseExpiry(tag: string): number {
    const day = parseInt(tag.slice(0, tag.length - 5), 10);
    const mon = MONTHS[tag.slice(tag.length - 5, tag.length - 2)];
    const yr = 2000 + parseInt(tag.slice(tag.length - 2), 10);
    return Date.UTC(yr, mon, day, 8, 0, 0);
}

export function fmtExpiry(tag: string): string {
    const day = parseInt(tag.slice(0, tag.length - 5), 10);
    const mon = tag.slice(tag.length - 5, tag.length - 2);
    const yr = tag.slice(tag.length - 2);
    return `${day} ${mon} ${yr}`;
}

// Raw SVI total variance: w(k) = a + b * (rho * (k - m) + sqrt((k-m)^2 + sig^2))
function sviW(p: SviParams, k: number): number {
    const d = k - p.m;
    return p.a + p.b * (p.rho * d + Math.sqrt(d * d + p.sig * p.sig));
}

export function sviVol(p: SviParams, k: number, T: number): number {
    const w = sviW(p, k);
    return Math.sqrt(Math.max(w, 1e-10) / T);
}

// Nelder-Mead over transformed params x = [a, log b, atanh rho, m, log sig]
function unpack(x: number[]): SviParams {
    return {
        a: x[0],
        b: Math.exp(x[1]),
        rho: Math.tanh(x[2]),
        m: x[3],
        sig: Math.exp(x[4]),
    };
}

// A fitted smile is only usable if the curve it describes is a real one. The
// optimiser can run away into a degenerate corner - b enormous, sigma at zero,
// the minimum variance far below zero - where the curve happens to thread a
// narrow quote set but has a zero-variance point and explodes a few strikes
// away. ATM vol and the risk reversal are read straight off the curve, so those
// numbers are then fiction. The checks below are the standard raw-SVI sanity
// conditions: positive parameters and a non-negative minimum of the total
// variance, min_k w(k) = a + b * sig * sqrt(1 - rho^2).
export function sviIsSane(p: SviParams): boolean {
    if (![p.a, p.b, p.rho, p.m, p.sig].every((v) => Number.isFinite(v))) return false;
    if (!(p.b > 0) || !(p.sig > 0)) return false;
    if (!(Math.abs(p.rho) < 1)) return false;
    const minVar = p.a + p.b * p.sig * Math.sqrt(1 - p.rho * p.rho);
    return minVar >= 0;
}

function nelderMead(f: (x: number[]) => number, x0: number[], maxIter: number): { x: number[]; fx: number } {
    const n = x0.length;
    const simplex: number[][] = [x0.slice()];
    for (let i = 0; i < n; i++) {
        const xi = x0.slice();
        xi[i] = xi[i] === 0 ? 0.05 : xi[i] * 1.1 + 0.01;
        simplex.push(xi);
    }
    let fx = simplex.map(f);
    const alpha = 1, gamma = 2, rhoC = 0.5, sigmaC = 0.5;
    for (let iter = 0; iter < maxIter; iter++) {
        const order = fx.map((v, i) => i).sort((a, b) => fx[a] - fx[b]);
        const s = order.map((i) => simplex[i]);
        const fs = order.map((i) => fx[i]);
        // convergence: spread of values
        const spread = Math.abs(fs[n] - fs[0]);
        if (spread < 1e-12) return { x: s[0], fx: fs[0] };
        const centroid = new Array(n).fill(0);
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) centroid[j] += s[i][j] / n;
        const worst = s[n];
        const xr = centroid.map((c, j) => c + alpha * (c - worst[j]));
        const fr = f(xr);
        if (fr < fs[0]) {
            const xe = centroid.map((c, j) => c + gamma * (xr[j] - c));
            const fe = f(xe);
            if (fe < fr) { s[n] = xe; fs[n] = fe; } else { s[n] = xr; fs[n] = fr; }
        } else if (fr < fs[n - 1]) {
            s[n] = xr; fs[n] = fr;
        } else {
            const xc = centroid.map((c, j) => c + rhoC * ((fr < fs[n] ? xr[j] : worst[j]) - c));
            const fc = f(xc);
            if (fc < Math.min(fr, fs[n])) { s[n] = xc; fs[n] = fc; }
            else {
                for (let i = 1; i <= n; i++) {
                    s[i] = s[i].map((v, j) => s[0][j] + sigmaC * (v - s[0][j]));
                    fs[i] = f(s[i]);
                }
            }
        }
        simplex.splice(0, simplex.length, ...s);
        fx = fs;
    }
    const bi = fx.indexOf(Math.min(...fx));
    return { x: simplex[bi], fx: fx[bi] };
}

function fitSvi(ks: number[], ws: number[], wt: number[]): SviParams | null {
    if (ks.length < 5) return null;
    const wmin = Math.min(...ws), wmax = Math.max(...ws);
    const kspan = Math.max(0.05, ...ks.map(Math.abs));
    const obj = (x: number[]): number => {
        const p = unpack(x);
        let sse = 0;
        for (let i = 0; i < ks.length; i++) {
            const d = sviW(p, ks[i]) - ws[i];
            sse += wt[i] * d * d;
        }
        // penalize negative variance anywhere in a wide wing range
        for (let k = -1.5; k <= 1.51; k += 0.075) {
            const w = sviW(p, k);
            if (w < 0) sse += 1e4 * w * w;
        }
        return sse;
    };
    const fits: { x: number[]; fx: number; sane: boolean }[] = [];
    for (const rho0 of [-0.4, 0, 0.4]) {
        const x0 = [
            Math.max(wmin * 0.5, 1e-4),
            Math.log(Math.max((wmax - wmin) / (2 * kspan), 1e-4)),
            Math.atanh(rho0),
            0,
            Math.log(0.15),
        ];
        const r = nelderMead(obj, x0, 3000);
        fits.push({ ...r, sane: sviIsSane(unpack(r.x)) });
    }
    // prefer a fit that describes a real curve, then the closest one; a
    // degenerate winner is only kept when every restart degenerates, so an
    // expiry is never dropped over it
    const pool = fits.some((f) => f.sane) ? fits.filter((f) => f.sane) : fits;
    let best: { x: number[]; fx: number } | null = null;
    for (const f of pool) if (!best || f.fx < best.fx) best = f;
    return best ? unpack(best.x) : null;
}

const N_INV_25 = 0.6744897501960817; // N^-1(0.75)

// Quotes are weighted by how close they sit to the money, with this scale in
// log-moneyness. Vega peaks at the money and falls away roughly like this, and
// the deep wings carry stale marks that a raw SVI curve cannot fit anyway. Left
// unweighted, a handful of far-wing quotes (a 5x strike quoted at 175% vol on a
// weekly) drags the whole fit and can even flip the sign of the 25-delta risk
// reversal.
const WING = 0.4;

// 25-delta log-moneyness from the fitted smile: d1 = (-k + w/2) / sqrt(w)
function kForDelta(p: SviParams, d1: number): number {
    let k = 0;
    for (let i = 0; i < 40; i++) {
        const w = Math.max(sviW(p, k), 1e-10);
        k = w / 2 - d1 * Math.sqrt(w);
    }
    return k;
}

export function buildModel(data: SnapshotData, asOfMs: number): VolModel {
    const futByTag = new Map<string, number>();
    for (const [name, price] of data.futures) {
        const parts = name.split('-');
        if (parts.length === 2) futByTag.set(parts[1], price);
    }
    const byExpiry = new Map<string, { name: string; iv: number }[]>();
    for (const [name, iv] of data.options) {
        const tag = name.split('-')[1];
        if (!byExpiry.has(tag)) byExpiry.set(tag, []);
        byExpiry.get(tag)!.push({ name, iv });
    }
    const rows: ExpiryRow[] = [];
    let usedOtm = 0;
    const tags = [...byExpiry.keys()].sort((a, b) => parseExpiry(a) - parseExpiry(b));
    for (const tag of tags) {
        const expiryMs = parseExpiry(tag);
        const dteDays = (expiryMs - asOfMs) / 86400000;
        if (dteDays < 0.5) continue;
        const fwd = futByTag.get(tag);
        if (!fwd) continue;
        const T = dteDays / 365;
        const insts = byExpiry.get(tag)!;
        const ks: number[] = [];
        const ws: number[] = [];
        for (const o of insts) {
            const parts = o.name.split('-');
            const strike = parseFloat(parts[2]);
            const cp = parts[3];
            const iv = o.iv;
            if (!(iv > 0.5) || iv > 300) continue;
            const otm = (cp === 'P' && strike < fwd) || (cp === 'C' && strike >= fwd);
            if (!otm) continue;
            ks.push(Math.log(strike / fwd));
            ws.push((iv / 100) * (iv / 100) * T);
        }
        // Fit inside a band a few standard deviations wide. ATM vol and the
        // 25-delta points live there; quotes ten or twenty standard deviations
        // out are marks on strikes nobody trades, and a flat 177% plateau out
        // at 5x spot still bends the curve near the money even after the
        // distance weighting, which is enough to flip the risk reversal.
        const wAtm = ws[ks.reduce((b, k, i) => (Math.abs(k) < Math.abs(ks[b]) ? i : b), 0)];
        const sd = Math.sqrt(Math.max(wAtm, 1e-8));
        const band = Math.min(1.5, Math.max(0.25, 3.5 * sd));
        const inBand = ks.map((k) => Math.abs(k) <= band);
        const ksIn = ks.filter((_, i) => inBand[i]);
        const wsIn = ws.filter((_, i) => inBand[i]);
        const wt = ksIn.map((k) => Math.exp(-0.5 * (k / WING) * (k / WING)));
        const svi = fitSvi(ksIn, wsIn, wt);
        if (!svi) continue;
        const atm = sviVol(svi, 0, T) * 100;
        const kc = kForDelta(svi, -N_INV_25);
        const kp = kForDelta(svi, N_INV_25);
        const rr25 = (sviVol(svi, kc, T) - sviVol(svi, kp, T)) * 100;
        usedOtm += ks.length;
        rows.push({ tag, expiryMs, dteDays, T, fwd, atm, rr25, nInstr: insts.length, nOtm: ks.length, svi });
    }
    return { asOfMs, index: data.index, rows, totalOptions: data.options.length, usedOtm };
}

export interface SurfaceGrid {
    nx: number;
    ny: number;
    xFrac: number[]; // K/S fractions, e.g. 0.70 .. 1.30
    tDays: number[]; // tenor of each row, in days (log spaced)
    z: Float32Array; // ny * nx, IV percent
    zmin: number;
    zmax: number;
    atm: { tDays: number; xFrac: number; z: number }[]; // ATM point per fitted expiry
}

export function buildSurface(model: VolModel, nx = 40, ny = 30): SurfaceGrid | null {
    const rows = model.rows;
    if (rows.length < 2) return null;
    const S = model.index;
    const tMin = rows[0].T;
    const tMax = rows[rows.length - 1].T;
    const xFrac: number[] = [];
    for (let i = 0; i < nx; i++) xFrac.push(0.7 + (0.6 * i) / (nx - 1));
    const tDays: number[] = [];
    for (let j = 0; j < ny; j++) {
        const f = j / (ny - 1);
        const T = Math.exp(Math.log(tMin) + f * (Math.log(tMax) - Math.log(tMin)));
        tDays.push(T * 365);
    }
    // vol at (T, kFrac) via total-variance interpolation between bracketing expiries
    const volAt = (T: number, frac: number): number => {
        let j = 0;
        while (j < rows.length - 2 && rows[j + 1].T < T) j++;
        const r0 = rows[j];
        const r1 = rows[Math.min(j + 1, rows.length - 1)];
        const K = frac * S;
        const k0 = Math.log(K / r0.fwd);
        const k1 = Math.log(K / r1.fwd);
        const w0 = Math.max(sviW(r0.svi, k0), 1e-10);
        let w = w0;
        if (r1 !== r0 && T > r0.T) {
            const w1 = Math.max(sviW(r1.svi, k1), 1e-10);
            const f = Math.min(1, Math.max(0, (T - r0.T) / (r1.T - r0.T)));
            w = w0 + f * (w1 - w0);
        }
        return Math.sqrt(Math.max(w, 1e-10) / T) * 100;
    };
    const z = new Float32Array(ny * nx);
    let zmin = Infinity, zmax = -Infinity;
    for (let j = 0; j < ny; j++) {
        const T = tDays[j] / 365;
        for (let i = 0; i < nx; i++) {
            const v = volAt(T, xFrac[i]);
            z[j * nx + i] = v;
            if (v < zmin) zmin = v;
            if (v > zmax) zmax = v;
        }
    }
    const atm = rows.map((r) => ({ tDays: r.dteDays, xFrac: r.fwd / S, z: r.atm }));
    return { nx, ny, xFrac, tDays, z, zmin, zmax, atm };
}

// Viridis, 10 control stops, linear interpolation.
const VIRIDIS: [number, number, number][] = [
    [68, 1, 84], [72, 35, 116], [64, 67, 135], [52, 94, 141], [41, 120, 142],
    [32, 144, 140], [53, 183, 121], [109, 205, 89], [180, 222, 44], [253, 231, 37],
];

export function viridis(t: number): string {
    const x = Math.min(0.99999, Math.max(0, t)) * (VIRIDIS.length - 1);
    const i = Math.floor(x);
    const f = x - i;
    const c0 = VIRIDIS[i];
    const c1 = VIRIDIS[Math.min(i + 1, VIRIDIS.length - 1)];
    const r = Math.round(c0[0] + f * (c1[0] - c0[0]));
    const g = Math.round(c0[1] + f * (c1[1] - c0[1]));
    const b = Math.round(c0[2] + f * (c1[2] - c0[2]));
    return `rgb(${r},${g},${b})`;
}
