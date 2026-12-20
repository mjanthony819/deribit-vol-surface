// src/volmath.ts
var MONTHS = {
  JAN: 0,
  FEB: 1,
  MAR: 2,
  APR: 3,
  MAY: 4,
  JUN: 5,
  JUL: 6,
  AUG: 7,
  SEP: 8,
  OCT: 9,
  NOV: 10,
  DEC: 11
};
function parseExpiry(tag) {
  const day = parseInt(tag.slice(0, tag.length - 5), 10);
  const mon = MONTHS[tag.slice(tag.length - 5, tag.length - 2)];
  const yr = 2e3 + parseInt(tag.slice(tag.length - 2), 10);
  return Date.UTC(yr, mon, day, 8, 0, 0);
}
function fmtExpiry(tag) {
  const day = parseInt(tag.slice(0, tag.length - 5), 10);
  const mon = tag.slice(tag.length - 5, tag.length - 2);
  const yr = tag.slice(tag.length - 2);
  return `${day} ${mon} ${yr}`;
}
function sviW(p, k) {
  const d = k - p.m;
  return p.a + p.b * (p.rho * d + Math.sqrt(d * d + p.sig * p.sig));
}
function sviVol(p, k, T) {
  const w = sviW(p, k);
  return Math.sqrt(Math.max(w, 1e-10) / T);
}
function unpack(x) {
  return {
    a: x[0],
    b: Math.exp(x[1]),
    rho: Math.tanh(x[2]),
    m: x[3],
    sig: Math.exp(x[4])
  };
}
function sviIsSane(p) {
  if (![p.a, p.b, p.rho, p.m, p.sig].every((v) => Number.isFinite(v))) return false;
  if (!(p.b > 0) || !(p.sig > 0)) return false;
  if (!(Math.abs(p.rho) < 1)) return false;
  const minVar = p.a + p.b * p.sig * Math.sqrt(1 - p.rho * p.rho);
  return minVar >= 0;
}
function nelderMead(f, x0, maxIter) {
  const n = x0.length;
  const simplex = [x0.slice()];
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
      if (fe < fr) {
        s[n] = xe;
        fs[n] = fe;
      } else {
        s[n] = xr;
        fs[n] = fr;
      }
    } else if (fr < fs[n - 1]) {
      s[n] = xr;
      fs[n] = fr;
    } else {
      const xc = centroid.map((c, j) => c + rhoC * ((fr < fs[n] ? xr[j] : worst[j]) - c));
      const fc = f(xc);
      if (fc < Math.min(fr, fs[n])) {
        s[n] = xc;
        fs[n] = fc;
      } else {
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
function fitSvi(ks, ws, wt) {
  if (ks.length < 5) return null;
  const wmin = Math.min(...ws), wmax = Math.max(...ws);
  const kspan = Math.max(0.05, ...ks.map(Math.abs));
  const obj = (x) => {
    const p = unpack(x);
    let sse = 0;
    for (let i = 0; i < ks.length; i++) {
      const d = sviW(p, ks[i]) - ws[i];
      sse += wt[i] * d * d;
    }
    for (let k = -1.5; k <= 1.51; k += 0.075) {
      const w = sviW(p, k);
      if (w < 0) sse += 1e4 * w * w;
    }
    return sse;
  };
  const fits = [];
  for (const rho0 of [-0.4, 0, 0.4]) {
    const x0 = [
      Math.max(wmin * 0.5, 1e-4),
      Math.log(Math.max((wmax - wmin) / (2 * kspan), 1e-4)),
      Math.atanh(rho0),
      0,
      Math.log(0.15)
    ];
    const r = nelderMead(obj, x0, 3e3);
    fits.push({ ...r, sane: sviIsSane(unpack(r.x)) });
  }
  const pool = fits.some((f) => f.sane) ? fits.filter((f) => f.sane) : fits;
  let best = null;
  for (const f of pool) if (!best || f.fx < best.fx) best = f;
  return best ? unpack(best.x) : null;
}
var N_INV_25 = 0.6744897501960817;
var WING = 0.4;
function kForDelta(p, d1) {
  let k = 0;
  for (let i = 0; i < 40; i++) {
    const w = Math.max(sviW(p, k), 1e-10);
    k = w / 2 - d1 * Math.sqrt(w);
  }
  return k;
}
function buildModel(data2, asOfMs) {
  const futByTag = /* @__PURE__ */ new Map();
  for (const [name, price] of data2.futures) {
    const parts = name.split("-");
    if (parts.length === 2) futByTag.set(parts[1], price);
  }
  const byExpiry = /* @__PURE__ */ new Map();
  for (const [name, iv] of data2.options) {
    const tag = name.split("-")[1];
    if (!byExpiry.has(tag)) byExpiry.set(tag, []);
    byExpiry.get(tag).push({ name, iv });
  }
  const rows = [];
  let usedOtm = 0;
  const tags = [...byExpiry.keys()].sort((a, b) => parseExpiry(a) - parseExpiry(b));
  for (const tag of tags) {
    const expiryMs = parseExpiry(tag);
    const dteDays = (expiryMs - asOfMs) / 864e5;
    if (dteDays < 0.5) continue;
    const fwd = futByTag.get(tag);
    if (!fwd) continue;
    const T = dteDays / 365;
    const insts = byExpiry.get(tag);
    const ks = [];
    const ws = [];
    for (const o of insts) {
      const parts = o.name.split("-");
      const strike = parseFloat(parts[2]);
      const cp = parts[3];
      const iv = o.iv;
      if (!(iv > 0.5) || iv > 300) continue;
      const otm = cp === "P" && strike < fwd || cp === "C" && strike >= fwd;
      if (!otm) continue;
      ks.push(Math.log(strike / fwd));
      ws.push(iv / 100 * (iv / 100) * T);
    }
    const wAtm = ws[ks.reduce((b, k, i) => Math.abs(k) < Math.abs(ks[b]) ? i : b, 0)];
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
  return { asOfMs, index: data2.index, rows, totalOptions: data2.options.length, usedOtm };
}
function buildSurface(model2, nx = 40, ny = 30) {
  const rows = model2.rows;
  if (rows.length < 2) return null;
  const S = model2.index;
  const tMin = rows[0].T;
  const tMax = rows[rows.length - 1].T;
  const xFrac = [];
  for (let i = 0; i < nx; i++) xFrac.push(0.7 + 0.6 * i / (nx - 1));
  const tDays = [];
  for (let j = 0; j < ny; j++) {
    const f = j / (ny - 1);
    const T = Math.exp(Math.log(tMin) + f * (Math.log(tMax) - Math.log(tMin)));
    tDays.push(T * 365);
  }
  const volAt = (T, frac) => {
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
var VIRIDIS = [
  [68, 1, 84],
  [72, 35, 116],
  [64, 67, 135],
  [52, 94, 141],
  [41, 120, 142],
  [32, 144, 140],
  [53, 183, 121],
  [109, 205, 89],
  [180, 222, 44],
  [253, 231, 37]
];
function viridis(t) {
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

// src/surface.ts
var TENOR_TICKS = [
  { days: 7, label: "1W" },
  { days: 14, label: "2W" },
  { days: 30, label: "1M" },
  { days: 61, label: "2M" },
  { days: 91, label: "3M" },
  { days: 182, label: "6M" },
  { days: 305, label: "10M" }
];
var STRIKE_TICKS = [0.7, 0.85, 1, 1.15, 1.3];
function createSurface(canvas, grid, rows, getSelectedTag) {
  const view = { az: 0.62, el: 0.52 };
  let drag = null;
  let hover = null;
  let sx = new Float32Array(0);
  let sy = new Float32Array(0);
  let dead = false;
  const tMin = grid.tDays[0];
  const tMax = grid.tDays[grid.tDays.length - 1];
  const yOf = (days) => {
    const f = (Math.log(days / 365) - Math.log(tMin / 365)) / (Math.log(tMax / 365) - Math.log(tMin / 365));
    return -1 + 2 * Math.min(1, Math.max(0, f));
  };
  const xOf = (frac) => (frac - 1) / 0.3;
  const sorted = Array.from(grid.z).sort((a, b) => a - b);
  const p03 = sorted[Math.floor(sorted.length * 0.03)];
  const p97 = sorted[Math.min(sorted.length - 1, Math.floor(sorted.length * 0.97))];
  const zLo = Math.floor((p03 - 2) / 5) * 5;
  const zHi = Math.ceil((p97 + 2) / 5) * 5;
  const zClip = (iv) => Math.min(zHi, Math.max(zLo, iv));
  const zOf = (iv) => -1 + 2 * (zClip(iv) - zLo) / (zHi - zLo);
  const nearestRow = (days) => {
    let best = 0;
    for (let j = 1; j < grid.ny; j++) {
      if (Math.abs(grid.tDays[j] - days) < Math.abs(grid.tDays[best] - days)) best = j;
    }
    return best;
  };
  const render = () => {
    if (dead) return;
    const wrap = canvas.parentElement;
    if (!wrap) return;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const W = Math.round(wrap.getBoundingClientRect().width) || wrap.clientWidth;
    if (W < 40) return;
    const H = Math.max(380, Math.min(560, Math.round(W * 0.62)));
    if (canvas.width !== W * dpr || canvas.height !== H * dpr) {
      canvas.width = W * dpr;
      canvas.height = H * dpr;
      canvas.style.height = `${H}px`;
    }
    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    const { az, el } = view;
    const cosA = Math.cos(az), sinA = Math.sin(az);
    const cosE = Math.cos(el), sinE = Math.sin(el);
    const scale = Math.min(W, H) * 0.34;
    const cx = W * 0.47, cy = H * 0.56;
    const project = (X, Y, Z) => {
      const x1 = X * cosA + Y * sinA;
      const y1 = -X * sinA + Y * cosA;
      const y2 = y1 * cosE - Z * sinE;
      const z2 = y1 * sinE + Z * cosE;
      const persp = 1 / (1 - z2 * 0.22);
      return [cx + x1 * scale * persp, cy - y2 * scale * persp, z2];
    };
    const { nx, ny, z } = grid;
    const n = nx * ny;
    if (sx.length !== n) {
      sx = new Float32Array(n);
      sy = new Float32Array(n);
    }
    const depth = new Float32Array(n);
    for (let j = 0; j < ny; j++) {
      const Y = yOf(grid.tDays[j]);
      for (let i = 0; i < nx; i++) {
        const idx = j * nx + i;
        const [px, py, pz] = project(xOf(grid.xFrac[i]), Y, zOf(z[idx]));
        sx[idx] = px;
        sy[idx] = py;
        depth[idx] = pz;
      }
    }
    ctx.lineWidth = 1;
    ctx.strokeStyle = "rgba(230,233,234,0.22)";
    const corner = (X, Y, Z) => project(X, Y, Z);
    const line = (a, b) => {
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(b[0], b[1]);
      ctx.stroke();
    };
    const f1 = corner(-1, -1, -1), f2 = corner(1, -1, -1), f3 = corner(1, 1, -1), f4 = corner(-1, 1, -1);
    ctx.beginPath();
    ctx.moveTo(f1[0], f1[1]);
    ctx.lineTo(f2[0], f2[1]);
    ctx.lineTo(f3[0], f3[1]);
    ctx.lineTo(f4[0], f4[1]);
    ctx.closePath();
    ctx.stroke();
    for (const [X, Y] of [[-1, -1], [1, -1], [1, 1], [-1, 1]]) {
      line(corner(X, Y, -1), corner(X, Y, 1));
    }
    ctx.strokeStyle = "rgba(230,233,234,0.12)";
    const t1 = corner(-1, -1, 1), t2 = corner(1, -1, 1), t3 = corner(1, 1, 1), t4 = corner(-1, 1, 1);
    ctx.beginPath();
    ctx.moveTo(t1[0], t1[1]);
    ctx.lineTo(t2[0], t2[1]);
    ctx.lineTo(t3[0], t3[1]);
    ctx.lineTo(t4[0], t4[1]);
    ctx.closePath();
    ctx.stroke();
    ctx.strokeStyle = "rgba(230,233,234,0.08)";
    for (const f of STRIKE_TICKS) line(corner(xOf(f), -1, -1), corner(xOf(f), 1, -1));
    for (const t of TENOR_TICKS) {
      if (t.days < tMin || t.days > tMax) continue;
      line(corner(-1, yOf(t.days), -1), corner(1, yOf(t.days), -1));
    }
    const quads = [];
    for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
      const i00 = j * nx + i;
      quads.push({ d: depth[i00] + depth[i00 + 1] + depth[i00 + nx] + depth[i00 + nx + 1], j, i });
    }
    quads.sort((a, b) => a.d - b.d);
    const zSpan = Math.max(1e-6, zHi - zLo);
    for (const q of quads) {
      const i00 = q.j * nx + q.i;
      const v = (z[i00] + z[i00 + 1] + z[i00 + nx] + z[i00 + nx + 1]) / 4;
      ctx.fillStyle = viridis((zClip(v) - zLo) / zSpan);
      ctx.beginPath();
      ctx.moveTo(sx[i00], sy[i00]);
      ctx.lineTo(sx[i00 + 1], sy[i00 + 1]);
      ctx.lineTo(sx[i00 + nx + 1], sy[i00 + nx + 1]);
      ctx.lineTo(sx[i00 + nx], sy[i00 + nx]);
      ctx.closePath();
      ctx.fill();
      ctx.strokeStyle = "rgba(10,12,13,0.35)";
      ctx.lineWidth = 0.5;
      ctx.stroke();
    }
    const selectedTag2 = getSelectedTag();
    if (selectedTag2) {
      const row = rows.find((r) => r.tag === selectedTag2);
      if (row) {
        ctx.strokeStyle = "#c9f24b";
        ctx.lineWidth = 2.5;
        ctx.beginPath();
        for (let i = 0; i < nx; i++) {
          const idx = nearestRow(row.dteDays) * nx + i;
          if (i === 0) ctx.moveTo(sx[idx], sy[idx] - 1.5);
          else ctx.lineTo(sx[idx], sy[idx] - 1.5);
        }
        ctx.stroke();
      }
    }
    ctx.strokeStyle = "#c9f24b";
    ctx.lineWidth = 1.5;
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    grid.atm.forEach((p, idx) => {
      const [px, py] = project(xOf(p.xFrac), yOf(p.tDays), zOf(p.z));
      if (idx === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.stroke();
    ctx.setLineDash([]);
    for (const p of grid.atm) {
      const [px, py] = project(xOf(p.xFrac), yOf(p.tDays), zOf(p.z));
      ctx.fillStyle = "#c9f24b";
      ctx.beginPath();
      ctx.arc(px, py, 2.4, 0, Math.PI * 2);
      ctx.fill();
    }
    const oneM = grid.atm.reduce((best, p) => Math.abs(p.tDays - 30) < Math.abs(best.tDays - 30) ? p : best, grid.atm[0]);
    if (oneM) {
      const [px, py] = project(xOf(oneM.xFrac), yOf(oneM.tDays), zOf(oneM.z));
      ctx.font = "600 11px ui-monospace, SFMono-Regular, Menlo, monospace";
      const label = `ATM 1M \u03C3 ${oneM.z.toFixed(1)}%`;
      const tw = ctx.measureText(label).width;
      ctx.fillStyle = "rgba(14,17,19,0.88)";
      ctx.strokeStyle = "rgba(201,242,75,0.6)";
      ctx.lineWidth = 1;
      const bx = Math.min(Math.max(6, px - tw / 2 - 7), W - tw - 20);
      const by = Math.max(8, py - 34);
      ctx.beginPath();
      ctx.rect(bx, by, tw + 14, 20);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = "#c9f24b";
      ctx.fillText(label, bx + 7, by + 14);
    }
    ctx.font = "10px ui-monospace, SFMono-Regular, Menlo, monospace";
    ctx.fillStyle = "rgba(230,233,234,0.75)";
    for (const f of STRIKE_TICKS) {
      const [px, py] = corner(xOf(f), -1.06, -1);
      ctx.textAlign = "center";
      ctx.fillText(`${Math.round(f * 100)}%`, px, py + 14);
    }
    const [sxAxis, syAxis] = corner(0, -1.06, -1);
    ctx.textAlign = "center";
    ctx.fillStyle = "rgba(230,233,234,0.9)";
    ctx.fillText("STRIKE K/S", sxAxis, syAxis + 30);
    ctx.textAlign = "left";
    ctx.font = "10px ui-monospace, SFMono-Regular, Menlo, monospace";
    for (const t of TENOR_TICKS) {
      if (t.days < tMin || t.days > tMax) continue;
      const [px, py] = corner(1.04, yOf(t.days), -1);
      ctx.fillStyle = "rgba(230,233,234,0.75)";
      ctx.fillText(t.label, px + 6, py + 3);
    }
    const [txAxis, tyAxis] = corner(1.04, 0, -1);
    ctx.fillStyle = "rgba(230,233,234,0.9)";
    ctx.fillText("TENOR", txAxis + 6, tyAxis - 18);
    ctx.textAlign = "right";
    const ivStep = zHi - zLo > 60 ? 20 : 10;
    for (let v = Math.ceil(zLo / ivStep) * ivStep; v <= zHi; v += ivStep) {
      const [px, py] = corner(-1.02, 1.02, zOf(v));
      ctx.fillStyle = "rgba(230,233,234,0.75)";
      ctx.fillText(`${v}%`, px - 6, py + 3);
    }
    const [ivx, ivy] = corner(-1.02, 1.02, 1);
    ctx.fillStyle = "rgba(230,233,234,0.9)";
    ctx.fillText("IV \u03C3", ivx - 6, ivy - 10);
    ctx.textAlign = "left";
    const cbX = W - 26, cbY0 = 30, cbH = H - 110;
    const steps = 48;
    for (let s = 0; s < steps; s++) {
      const f = s / (steps - 1);
      ctx.fillStyle = viridis(1 - f);
      ctx.fillRect(cbX, cbY0 + cbH * s / steps, 10, cbH / steps + 1);
    }
    ctx.strokeStyle = "rgba(230,233,234,0.35)";
    ctx.lineWidth = 1;
    ctx.strokeRect(cbX, cbY0, 10, cbH);
    ctx.fillStyle = "rgba(230,233,234,0.75)";
    ctx.font = "10px ui-monospace, SFMono-Regular, Menlo, monospace";
    ctx.textAlign = "right";
    ctx.fillText(`${Math.round(zHi)}+`, cbX - 5, cbY0 + 8);
    ctx.fillText(`${Math.round(zLo)}`, cbX - 5, cbY0 + cbH);
    ctx.textAlign = "left";
    if (hover) {
      const idx = hover.j * nx + hover.i;
      const px = sx[idx], py = sy[idx];
      ctx.strokeStyle = "#e6e9ea";
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.arc(px, py, 5, 0, Math.PI * 2);
      ctx.stroke();
      const frac = grid.xFrac[hover.i];
      const days = grid.tDays[hover.j];
      const iv = z[idx];
      ctx.font = "600 11px ui-monospace, SFMono-Regular, Menlo, monospace";
      const l1 = `K/S ${(frac * 100).toFixed(1)}% \xB7 ${days < 20 ? days.toFixed(1) : Math.round(days)}D`;
      const l2 = `\u03C3 ${iv.toFixed(2)}%`;
      const tw = Math.max(ctx.measureText(l1).width, ctx.measureText(l2).width);
      let bx = px + 12, by = py - 44;
      if (bx + tw + 16 > W) bx = px - tw - 28;
      if (by < 6) by = py + 12;
      ctx.fillStyle = "rgba(14,17,19,0.92)";
      ctx.strokeStyle = "rgba(230,233,234,0.4)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.rect(bx, by, tw + 16, 36);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = "#e6e9ea";
      ctx.fillText(l1, bx + 8, by + 14);
      ctx.fillStyle = "#c9f24b";
      ctx.fillText(l2, bx + 8, by + 29);
    }
  };
  const onDown = (e) => {
    drag = { x: e.clientX, y: e.clientY };
    canvas.setPointerCapture(e.pointerId);
  };
  const onUp = (e) => {
    drag = null;
    try {
      canvas.releasePointerCapture(e.pointerId);
    } catch {
    }
  };
  const onMove = (e) => {
    if (drag) {
      view.az += (e.clientX - drag.x) * 6e-3;
      view.el = Math.min(1.25, Math.max(0.15, view.el + (e.clientY - drag.y) * 5e-3));
      drag = { x: e.clientX, y: e.clientY };
      render();
      return;
    }
    const rect = canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const my = e.clientY - rect.top;
    let best = -1, bestD = 18 * 18;
    for (let idx = 0; idx < sx.length; idx++) {
      const dx = sx[idx] - mx, dy = sy[idx] - my;
      const d = dx * dx + dy * dy;
      if (d < bestD) {
        bestD = d;
        best = idx;
      }
    }
    hover = best >= 0 ? { i: best % grid.nx, j: Math.floor(best / grid.nx) } : null;
    render();
  };
  const onLeave = () => {
    hover = null;
    drag = null;
    render();
  };
  canvas.addEventListener("pointerdown", onDown);
  canvas.addEventListener("pointerup", onUp);
  canvas.addEventListener("pointermove", onMove);
  canvas.addEventListener("pointerleave", onLeave);
  const ro = new ResizeObserver(render);
  if (canvas.parentElement) ro.observe(canvas.parentElement);
  return {
    render,
    destroy: () => {
      dead = true;
      ro.disconnect();
      canvas.removeEventListener("pointerdown", onDown);
      canvas.removeEventListener("pointerup", onUp);
      canvas.removeEventListener("pointermove", onMove);
      canvas.removeEventListener("pointerleave", onLeave);
    }
  };
}

// src/snapshot-data.ts
var SNAPSHOT = { "fetchedAt": 1795390987978, "index": 61175.09, "options": [["BTC-26MAR27-40000-C", 64.46], ["BTC-24SEP27-125000-P", 46.74], ["BTC-25JUN27-64000-C", 46.71], ["BTC-24SEP27-180000-P", 51.77], ["BTC-29JAN27-73000-C", 45.01], ["BTC-26MAR27-85000-P", 44.56], ["BTC-23NOV26-54000-C", 169.47], ["BTC-29JAN27-90000-C", 48.54], ["BTC-25JUN27-65000-P", 46.5], ["BTC-26MAR27-55000-C", 51.59], ["BTC-26MAR27-62000-C", 48.03], ["BTC-25JUN27-150000-P", 51.59], ["BTC-25JUN27-125000-P", 48.02], ["BTC-26MAR27-82000-C", 44.51], ["BTC-4DEC26-52000-C", 74.24], ["BTC-26NOV26-52000-C", 99.66], ["BTC-25JUN27-88000-C", 44.77], ["BTC-25DEC26-74000-P", 47.79], ["BTC-25JUN27-45000-C", 54.9], ["BTC-11DEC26-56000-P", 61.84], ["BTC-27NOV26-57000-P", 70.9], ["BTC-27NOV26-88000-C", 105.28], ["BTC-25JUN27-54000-C", 49.95], ["BTC-29JAN27-60000-P", 49.77], ["BTC-25DEC26-84000-C", 53.9], ["BTC-26NOV26-65000-P", 60.83], ["BTC-11DEC26-52000-P", 69.01], ["BTC-26NOV26-63000-P", 60.91], ["BTC-27NOV26-73000-P", 71.7], ["BTC-25DEC26-104000-C", 70.94], ["BTC-24SEP27-60000-C", 47.49], ["BTC-24NOV26-64000-C", 64.11], ["BTC-29JAN27-72000-C", 45], ["BTC-27NOV26-70000-C", 61.98], ["BTC-23NOV26-67000-P", 78.79], ["BTC-29JAN27-44000-C", 66.47], ["BTC-25NOV26-62500-C", 63.29], ["BTC-25JUN27-105000-P", 45.72], ["BTC-26MAR27-112000-P", 49.92], ["BTC-25DEC26-58000-C", 55.01], ["BTC-29JAN27-104000-C", 54.83], ["BTC-27NOV26-112000-C", 148.74], ["BTC-25JUN27-90000-C", 44.83], ["BTC-27NOV26-59000-P", 64.83], ["BTC-26MAR27-78000-C", 44.5], ["BTC-29JAN27-104000-P", 54.83], ["BTC-29JAN27-95000-C", 50.82], ["BTC-27NOV26-68000-P", 58.89], ["BTC-23NOV26-52000-P", 169.47], ["BTC-24NOV26-55000-C", 106.13], ["BTC-24NOV26-59500-P", 73.55], ["BTC-24NOV26-47000-C", 167.53], ["BTC-24NOV26-61500-C", 65.28], ["BTC-25DEC26-95000-P", 64.03], ["BTC-27NOV26-81000-P", 92.27], ["BTC-29JAN27-79000-P", 45.12], ["BTC-24NOV26-52000-C", 130.9], ["BTC-27NOV26-61000-P", 60.21], ["BTC-25JUN27-55000-P", 49.55], ["BTC-26MAR27-96000-C", 46.12], ["BTC-29JAN27-57000-C", 51.99], ["BTC-26NOV26-62500-C", 61.23], ["BTC-24SEP27-108000-C", 45.62], ["BTC-25DEC26-70000-P", 47.45], ["BTC-27NOV26-98000-C", 130.11], ["BTC-25DEC26-125000-C", 84.06], ["BTC-25JUN27-40000-P", 58.67], ["BTC-29JAN27-86000-C", 47.22], ["BTC-27NOV26-65000-C", 57.46], ["BTC-23NOV26-65000-P", 74.9], ["BTC-25DEC26-100000-C", 68.09], ["BTC-24NOV26-53000-C", 123.07], ["BTC-24SEP27-102000-P", 45.35], ["BTC-26MAR27-62000-P", 48.02], ["BTC-4DEC26-62000-P", 55.16], ["BTC-23NOV26-55000-C", 150.13], ["BTC-29JAN27-44000-P", 66.47], ["BTC-27NOV26-80000-C", 89.25], ["BTC-4DEC26-55000-P", 67.06], ["BTC-25NOV26-62000-P", 63.82], ["BTC-25JUN27-135000-P", 49.36], ["BTC-25JUN27-94000-P", 44.98], ["BTC-26NOV26-68000-C", 63.09], ["BTC-27NOV26-92000-C", 114.64], ["BTC-25DEC26-58000-P", 55.01], ["BTC-11DEC26-70000-C", 50.65], ["BTC-11DEC26-50000-P", 73.2], ["BTC-24SEP27-85000-P", 45.08], ["BTC-4DEC26-64000-C", 53.25], ["BTC-23NOV26-48000-P", 169.47], ["BTC-25DEC26-220000-C", 120.25], ["BTC-26MAR27-80000-C", 44.51], ["BTC-23NOV26-63000-P", 63.53], ["BTC-25DEC26-56000-P", 57.36], ["BTC-11DEC26-58000-P", 58.84], ["BTC-25DEC26-140000-C", 91.72], ["BTC-4DEC26-54000-P", 69.37], ["BTC-25DEC26-76000-P", 48.63], ["BTC-25DEC26-250000-C", 130.64], ["BTC-25JUN27-85000-C", 44.73], ["BTC-25JUN27-45000-P", 54.9], ["BTC-25JUN27-106000-C", 45.86], ["BTC-26MAR27-70000-C", 45.59], ["BTC-27NOV26-57000-C", 70.9], ["BTC-27NOV26-92000-P", 114.64], ["BTC-26NOV26-55000-P", 84.33], ["BTC-29JAN27-40000-P", 72.46], ["BTC-25JUN27-108000-C", 45.98], ["BTC-24NOV26-60500-P", 68.84], ["BTC-11DEC26-40000-C", 98.84], ["BTC-4DEC26-61000-C", 56.29], ["BTC-11DEC26-64000-P", 52.31], ["BTC-25JUN27-115000-P", 46.79], ["BTC-26MAR27-45000-P", 59.38], ["BTC-27NOV26-108000-C", 148.7], ["BTC-27NOV26-83000-C", 95.1], ["BTC-4DEC26-52000-P", 74.24], ["BTC-27NOV26-98000-P", 130.11], ["BTC-27NOV26-78000-P", 82.09], ["BTC-29JAN27-102000-C", 53.95], ["BTC-25DEC26-65000-P", 49.06], ["BTC-26NOV26-58000-C", 71.77], ["BTC-23NOV26-58500-C", 97.15], ["BTC-27NOV26-104000-C", 144.47], ["BTC-24NOV26-62000-P", 64.26], ["BTC-24SEP27-40000-P", 55.52], ["BTC-25NOV26-62000-C", 63.82], ["BTC-25JUN27-130000-C", 48.96], ["BTC-23NOV26-56000-P", 133.65], ["BTC-27NOV26-90000-P", 109.31], ["BTC-25DEC26-40000-C", 85.88], ["BTC-27NOV26-86000-C", 104.22], ["BTC-25DEC26-135000-P", 89.53], ["BTC-27NOV26-48000-C", 110.16], ["BTC-26MAR27-105000-C", 48.09], ["BTC-26MAR27-100000-P", 46.71], ["BTC-24SEP27-160000-P", 49.73], ["BTC-25JUN27-130000-P", 48.96], ["BTC-25DEC26-20000-P", 145.28], ["BTC-24SEP27-200000-P", 53.52], ["BTC-4DEC26-71000-C", 53.54], ["BTC-27NOV26-99000-P", 132.56], ["BTC-25JUN27-80000-C", 44.82], ["BTC-29JAN27-91000-C", 48.98], ["BTC-24SEP27-66000-C", 46.39], ["BTC-26MAR27-140000-C", 57.49], ["BTC-27NOV26-73000-C", 71.7], ["BTC-29JAN27-91000-P", 48.98], ["BTC-25DEC26-62000-C", 51.14], ["BTC-24SEP27-58000-P", 47.95], ["BTC-24SEP27-92000-C", 45.08], ["BTC-24NOV26-67000-P", 72.59], ["BTC-25JUN27-135000-C", 49.36], ["BTC-25JUN27-82000-C", 44.76], ["BTC-25JUN27-110000-C", 46.23], ["BTC-25JUN27-85000-P", 44.73], ["BTC-26MAR27-108000-C", 48.83], ["BTC-27NOV26-74000-C", 73.76], ["BTC-25JUN27-104000-C", 45.65], ["BTC-26NOV26-57000-C", 75.48], ["BTC-25DEC26-60000-C", 52.89], ["BTC-26NOV26-57000-P", 75.48], ["BTC-25NOV26-58000-C", 76.64], ["BTC-24SEP27-74000-P", 45.53], ["BTC-23NOV26-52000-C", 169.47], ["BTC-27NOV26-63000-C", 57.73], ["BTC-26MAR27-55000-P", 51.59], ["BTC-26NOV26-59500-P", 66.98], ["BTC-25JUN27-150000-C", 51.59], ["BTC-29JAN27-65000-C", 47.04], ["BTC-4DEC26-59000-P", 59.36], ["BTC-26NOV26-61500-P", 62.5], ["BTC-26NOV26-58500-C", 70.12], ["BTC-23NOV26-61000-P", 67.77], ["BTC-11DEC26-66000-C", 50.99], ["BTC-26MAR27-106000-P", 48.35], ["BTC-4DEC26-60000-P", 57.78], ["BTC-23NOV26-57500-P", 113.24], ["BTC-4DEC26-55000-C", 67.06], ["BTC-25DEC26-210000-P", 115.1], ["BTC-27NOV26-53000-C", 85.93], ["BTC-4DEC26-58000-P", 61.1], ["BTC-4DEC26-63000-P", 54.11], ["BTC-29JAN27-62000-C", 48.53], ["BTC-29JAN27-63000-P", 48.01], ["BTC-25DEC26-80000-C", 50.84], ["BTC-24SEP27-80000-P", 45.19], ["BTC-25DEC26-105000-P", 71.08], ["BTC-24SEP27-95000-P", 45.15], ["BTC-25DEC26-200000-P", 111.52], ["BTC-4DEC26-67000-C", 52.26], ["BTC-4DEC26-45000-C", 95.49], ["BTC-27NOV26-106000-C", 148.54], ["BTC-27NOV26-102000-P", 139.72], ["BTC-27NOV26-67000-P", 58.06], ["BTC-25DEC26-170000-P", 105.73], ["BTC-26MAR27-60000-C", 48.89], ["BTC-4DEC26-56000-P", 64.94], ["BTC-25NOV26-55000-P", 92.3], ["BTC-24SEP27-104000-P", 45.41], ["BTC-23NOV26-51000-C", 169.47], ["BTC-25NOV26-58500-C", 74.49], ["BTC-25DEC26-72000-C", 47.48], ["BTC-25DEC26-40000-P", 85.88], ["BTC-24SEP27-70000-P", 45.88], ["BTC-25DEC26-135000-C", 89.53], ["BTC-11DEC26-62000-P", 54.06], ["BTC-25NOV26-60000-C", 69.1], ["BTC-11DEC26-56000-C", 61.84], ["BTC-25NOV26-56500-P", 83.97], ["BTC-24SEP27-135000-C", 47.46], ["BTC-25DEC26-104000-P", 70.94], ["BTC-11DEC26-40000-P", 98.84], ["BTC-24SEP27-120000-C", 46.31], ["BTC-25JUN27-68000-P", 45.96], ["BTC-23NOV26-65000-C", 74.9], ["BTC-27NOV26-55000-C", 77.8], ["BTC-25DEC26-85000-P", 54.54], ["BTC-27NOV26-95000-C", 122.51], ["BTC-25DEC26-84000-P", 53.9], ["BTC-23NOV26-59500-C", 82.65], ["BTC-4DEC26-50000-C", 79.96], ["BTC-26NOV26-58000-P", 71.77], ["BTC-27NOV26-120000-C", 148.8], ["BTC-26MAR27-180000-P", 67.25], ["BTC-29JAN27-51000-C", 57.71], ["BTC-29JAN27-69000-P", 45.6], ["BTC-4DEC26-59000-C", 59.36], ["BTC-25JUN27-72000-C", 45.41], ["BTC-29JAN27-98000-C", 52.14], ["BTC-29JAN27-85000-P", 46.71], ["BTC-4DEC26-66000-C", 52.22], ["BTC-24SEP27-84000-C", 45.09], ["BTC-24SEP27-62000-P", 47.08], ["BTC-25JUN27-110000-P", 46.23], ["BTC-29JAN27-87000-C", 47.33], ["BTC-26NOV26-57500-P", 73.55], ["BTC-23NOV26-61500-C", 65.24], ["BTC-4DEC26-76000-P", 60.2], ["BTC-27NOV26-59000-C", 64.83], ["BTC-24SEP27-150000-C", 48.82], ["BTC-25NOV26-59500-P", 70.71], ["BTC-11DEC26-63000-C", 53.11], ["BTC-27NOV26-110000-C", 148.74], ["BTC-27NOV26-51000-P", 94.8], ["BTC-23NOV26-69000-C", 91.99], ["BTC-25DEC26-130000-C", 86.83], ["BTC-24SEP27-95000-C", 45.15], ["BTC-26MAR27-92000-C", 45.26], ["BTC-25JUN27-58000-P", 48.34], ["BTC-27NOV26-71000-C", 63.01], ["BTC-29JAN27-56000-C", 52.82], ["BTC-24NOV26-54000-P", 114.61], ["BTC-24SEP27-112000-C", 45.82], ["BTC-26MAR27-96000-P", 46.12], ["BTC-27NOV26-50000-C", 99.55], ["BTC-25JUN27-74000-C", 45.19], ["BTC-25NOV26-52000-P", 110.49], ["BTC-25JUN27-68000-C", 45.96], ["BTC-29JAN27-86000-P", 47.22], ["BTC-26MAR27-65000-P", 46.96], ["BTC-24NOV26-69000-C", 79.36], ["BTC-25DEC26-210000-C", 115.1], ["BTC-25DEC26-92000-C", 61.04], ["BTC-24SEP27-66000-P", 46.39], ["BTC-24SEP27-210000-P", 54.31], ["BTC-29JAN27-85000-C", 46.71], ["BTC-26MAR27-90000-C", 45.03], ["BTC-25JUN27-112000-P", 46.42], ["BTC-23NOV26-63500-C", 65.03], ["BTC-23NOV26-59000-P", 89.72], ["BTC-25DEC26-86000-C", 55.38], ["BTC-27NOV26-84000-C", 98.31], ["BTC-23NOV26-53000-C", 169.47], ["BTC-25NOV26-56000-C", 86.6], ["BTC-25JUN27-90000-P", 44.83], ["BTC-24SEP27-96000-C", 45.17], ["BTC-24SEP27-56000-C", 48.48], ["BTC-26MAR27-160000-P", 62.82], ["BTC-29JAN27-89000-C", 48.12], ["BTC-25NOV26-64000-P", 63.16], ["BTC-25DEC26-74000-C", 47.79], ["BTC-25NOV26-66000-C", 64.72], ["BTC-29JAN27-90000-P", 48.54], ["BTC-25DEC26-54000-C", 59.94], ["BTC-25DEC26-200000-C", 111.52], ["BTC-29JAN27-110000-C", 57.16], ["BTC-26NOV26-59000-P", 68.5], ["BTC-27NOV26-71000-P", 63.01], ["BTC-29JAN27-45000-P", 65.05], ["BTC-24SEP27-135000-P", 47.46], ["BTC-25NOV26-51000-P", 117.03], ["BTC-24SEP27-150000-P", 48.82], ["BTC-25JUN27-72000-P", 45.41], ["BTC-24NOV26-57000-P", 90.04], ["BTC-25NOV26-57000-C", 81.52], ["BTC-25DEC26-45000-C", 75.16], ["BTC-23NOV26-65500-P", 74.9], ["BTC-25JUN27-70000-C", 45.66], ["BTC-25DEC26-68000-P", 47.84], ["BTC-4DEC26-85000-C", 75.67], ["BTC-25DEC26-115000-P", 77.11], ["BTC-26MAR27-98000-P", 46.62], ["BTC-29JAN27-52000-C", 56.59], ["BTC-25JUN27-78000-P", 44.9], ["BTC-4DEC26-78000-C", 63.68], ["BTC-4DEC26-67000-P", 52.26], ["BTC-25DEC26-102000-P", 68.88], ["BTC-4DEC26-85000-P", 75.67], ["BTC-29JAN27-83000-C", 45.9], ["BTC-25JUN27-120000-C", 47.31], ["BTC-24NOV26-65000-C", 66.04], ["BTC-25NOV26-54000-P", 98.35], ["BTC-25DEC26-73000-P", 47.54], ["BTC-24NOV26-68000-C", 75.45], ["BTC-26NOV26-63000-C", 60.91], ["BTC-25JUN27-106000-P", 45.86], ["BTC-4DEC26-62000-C", 55.16], ["BTC-26MAR27-170000-P", 65.8], ["BTC-24SEP27-84000-P", 45.09], ["BTC-25NOV26-63000-C", 62.95], ["BTC-24SEP27-86000-P", 45.08], ["BTC-29JAN27-58000-C", 51.15], ["BTC-11DEC26-67000-P", 50.64], ["BTC-24SEP27-76000-P", 45.41], ["BTC-24SEP27-68000-C", 46.11], ["BTC-26MAR27-90000-P", 45.03], ["BTC-29JAN27-55000-P", 53.71], ["BTC-24SEP27-35000-C", 59.18], ["BTC-26MAR27-54000-P", 52.21], ["BTC-27NOV26-93000-C", 117.34], ["BTC-24NOV26-68000-P", 75.45], ["BTC-29JAN27-60000-C", 49.77], ["BTC-29JAN27-80000-C", 45.2], ["BTC-11DEC26-62000-C", 54.06], ["BTC-24SEP27-108000-P", 45.62], ["BTC-26MAR27-60000-P", 48.89], ["BTC-4DEC26-77000-P", 62.01], ["BTC-26NOV26-62500-P", 61.23], ["BTC-29JAN27-81000-C", 45.37], ["BTC-25DEC26-65000-C", 49.06], ["BTC-25NOV26-58500-P", 74.49], ["BTC-26NOV26-54000-C", 89.23], ["BTC-29JAN27-120000-C", 61.84], ["BTC-29JAN27-98000-P", 52.14], ["BTC-24SEP27-140000-P", 47.8], ["BTC-24SEP27-86000-C", 45.08], ["BTC-25DEC26-190000-C", 107.49], ["BTC-24NOV26-56500-P", 93.87], ["BTC-25DEC26-230000-P", 123.96], ["BTC-26MAR27-150000-C", 61], ["BTC-29JAN27-94000-C", 50.29], ["BTC-25DEC26-45000-P", 75.16], ["BTC-4DEC26-80000-P", 66.92], ["BTC-11DEC26-59000-P", 57.59], ["BTC-24NOV26-61500-P", 65.28], ["BTC-25JUN27-125000-C", 48.02], ["BTC-23NOV26-60500-P", 71.81], ["BTC-25JUN27-60000-C", 47.77], ["BTC-24NOV26-66000-P", 69.18], ["BTC-24NOV26-58500-P", 79.59], ["BTC-27NOV26-79000-P", 85.81], ["BTC-24SEP27-190000-C", 52.54], ["BTC-24NOV26-63000-P", 63.74], ["BTC-29JAN27-96000-C", 51.25], ["BTC-4DEC26-70000-P", 52.77], ["BTC-26NOV26-60500-P", 64.53], ["BTC-23NOV26-57500-C", 113.24], ["BTC-25JUN27-115000-C", 46.79], ["BTC-26MAR27-106000-C", 48.35], ["BTC-23NOV26-53000-P", 169.47], ["BTC-23NOV26-62000-P", 63.87], ["BTC-24SEP27-56000-P", 48.48], ["BTC-26MAR27-98000-C", 46.62], ["BTC-25JUN27-116000-P", 46.99], ["BTC-29JAN27-115000-P", 59.19], ["BTC-24NOV26-62000-C", 64.26], ["BTC-27NOV26-88000-P", 105.28], ["BTC-25DEC26-72000-P", 47.48], ["BTC-26MAR27-56000-C", 50.97], ["BTC-24SEP27-30000-P", 63.79], ["BTC-27NOV26-105000-P", 146.63], ["BTC-24SEP27-72000-C", 45.69], ["BTC-24NOV26-61000-C", 66.92], ["BTC-25JUN27-55000-C", 49.55], ["BTC-27NOV26-93000-P", 117.34], ["BTC-27NOV26-108000-P", 148.7], ["BTC-24SEP27-62000-C", 47.08], ["BTC-24NOV26-63500-P", 63.83], ["BTC-11DEC26-70000-P", 50.65], ["BTC-25DEC26-56000-C", 57.36], ["BTC-24SEP27-170000-P", 50.93], ["BTC-26NOV26-67000-P", 62.03], ["BTC-29JAN27-48000-C", 61.15], ["BTC-26MAR27-86000-P", 44.66], ["BTC-23NOV26-58500-P", 97.15], ["BTC-26MAR27-40000-P", 64.46], ["BTC-24SEP27-64000-P", 46.71], ["BTC-26MAR27-120000-C", 52.25], ["BTC-25NOV26-66000-P", 64.72], ["BTC-29JAN27-70000-C", 45.39], ["BTC-25JUN27-140000-C", 50.12], ["BTC-25NOV26-60500-C", 67.47], ["BTC-27NOV26-67000-C", 58.06], ["BTC-29JAN27-87000-P", 47.33], ["BTC-24SEP27-30000-C", 63.79], ["BTC-29JAN27-95000-P", 50.82], ["BTC-24NOV26-52000-P", 130.9], ["BTC-26MAR27-56000-P", 50.97], ["BTC-25JUN27-56000-C", 49.15], ["BTC-29JAN27-52000-P", 56.59], ["BTC-4DEC26-50000-P", 79.96], ["BTC-25JUN27-94000-C", 44.98], ["BTC-25JUN27-200000-P", 58.3], ["BTC-4DEC26-66000-P", 52.22], ["BTC-27NOV26-78000-C", 82.09], ["BTC-24SEP27-200000-C", 53.52], ["BTC-24SEP27-118000-P", 46.22], ["BTC-27NOV26-62000-P", 58.66], ["BTC-25DEC26-50000-C", 66.03], ["BTC-24SEP27-74000-C", 45.53], ["BTC-29JAN27-84000-P", 46.34], ["BTC-25JUN27-84000-C", 44.72], ["BTC-23NOV26-67000-C", 78.79], ["BTC-24NOV26-63000-C", 63.74], ["BTC-25NOV26-61000-P", 66.01], ["BTC-29JAN27-92000-P", 49.41], ["BTC-25NOV26-57500-C", 79.1], ["BTC-24SEP27-104000-C", 45.41], ["BTC-27NOV26-82000-P", 94.24], ["BTC-11DEC26-55000-P", 63.52], ["BTC-26NOV26-58500-P", 70.12], ["BTC-11DEC26-61000-C", 55.02], ["BTC-23NOV26-71000-P", 92.06], ["BTC-25JUN27-88000-P", 44.77], ["BTC-23NOV26-66000-C", 74.9], ["BTC-29JAN27-74000-P", 45], ["BTC-26MAR27-82000-P", 44.51], ["BTC-24NOV26-57500-C", 86.36], ["BTC-25DEC26-64000-C", 49.72], ["BTC-26MAR27-95000-P", 45.97], ["BTC-25DEC26-95000-C", 64.03], ["BTC-4DEC26-72000-C", 54.53], ["BTC-27NOV26-105000-C", 146.63], ["BTC-27NOV26-94000-C", 119.9], ["BTC-26MAR27-75000-C", 44.76], ["BTC-25DEC26-240000-P", 126.89], ["BTC-29JAN27-71000-P", 45.14], ["BTC-24SEP27-72000-P", 45.69], ["BTC-25JUN27-105000-C", 45.72], ["BTC-25DEC26-86000-P", 55.38], ["BTC-27NOV26-51000-C", 94.8], ["BTC-24SEP27-110000-C", 45.71], ["BTC-29JAN27-59000-C", 50.47], ["BTC-29JAN27-53000-C", 55.6], ["BTC-27NOV26-55000-P", 77.8], ["BTC-24SEP27-50000-P", 50.42], ["BTC-26MAR27-150000-P", 61], ["BTC-27NOV26-84000-P", 98.31], ["BTC-25DEC26-20000-C", 145.28], ["BTC-26MAR27-110000-C", 49.27], ["BTC-26MAR27-125000-C", 53.43], ["BTC-25DEC26-150000-P", 98.59], ["BTC-25JUN27-120000-P", 47.31], ["BTC-25JUN27-114000-P", 46.55], ["BTC-26NOV26-59000-C", 68.5], ["BTC-26NOV26-64000-C", 60.52], ["BTC-25JUN27-64000-P", 46.71], ["BTC-25NOV26-56500-C", 83.97], ["BTC-4DEC26-78000-P", 63.68], ["BTC-11DEC26-60000-C", 56.25], ["BTC-25JUN27-65000-C", 46.5], ["BTC-25JUN27-95000-C", 45.05], ["BTC-25DEC26-98000-C", 66.4], ["BTC-25NOV26-53000-P", 104.37], ["BTC-25DEC26-108000-P", 73.7], ["BTC-25NOV26-57000-P", 81.51], ["BTC-29JAN27-75000-P", 45.01], ["BTC-25JUN27-74000-P", 45.19], ["BTC-27NOV26-66000-C", 57.59], ["BTC-25DEC26-115000-C", 77.11], ["BTC-29JAN27-50000-P", 58.75], ["BTC-24SEP27-106000-C", 45.54], ["BTC-4DEC26-56000-C", 64.94], ["BTC-26MAR27-140000-P", 57.49], ["BTC-24NOV26-58000-P", 82.82], ["BTC-25DEC26-80000-P", 50.84], ["BTC-29JAN27-77000-P", 45.04], ["BTC-25JUN27-116000-C", 46.99], ["BTC-26MAR27-70000-P", 45.59], ["BTC-25JUN27-86000-C", 44.76], ["BTC-27NOV26-100000-C", 134.87], ["BTC-4DEC26-76000-C", 60.2], ["BTC-4DEC26-80000-C", 66.92], ["BTC-26MAR27-64000-C", 47.28], ["BTC-25DEC26-82000-P", 52.23], ["BTC-11DEC26-61000-P", 55.02], ["BTC-25DEC26-90000-P", 59.15], ["BTC-26MAR27-50000-C", 55.06], ["BTC-23NOV26-66000-P", 74.9], ["BTC-29JAN27-45000-C", 65.05], ["BTC-29JAN27-106000-P", 55.66], ["BTC-29JAN27-105000-C", 55.23], ["BTC-29JAN27-100000-C", 53.12], ["BTC-24SEP27-90000-C", 45.06], ["BTC-24SEP27-130000-C", 47.17], ["BTC-25JUN27-140000-P", 50.12], ["BTC-25DEC26-180000-P", 107.49], ["BTC-29JAN27-58000-P", 51.15], ["BTC-24SEP27-112000-P", 45.82], ["BTC-29JAN27-96000-P", 51.25], ["BTC-24SEP27-105000-P", 45.48], ["BTC-24NOV26-51000-P", 138.48], ["BTC-26NOV26-60000-C", 65.72], ["BTC-27NOV26-110000-P", 148.74], ["BTC-25JUN27-76000-C", 45.03], ["BTC-29JAN27-78000-P", 45.06], ["BTC-25DEC26-35000-P", 96.93], ["BTC-23NOV26-62000-C", 63.87], ["BTC-29JAN27-106000-C", 55.66], ["BTC-4DEC26-40000-P", 112.26], ["BTC-24NOV26-61000-P", 66.92], ["BTC-11DEC26-65000-C", 51.58], ["BTC-23NOV26-60000-C", 76.7], ["BTC-29JAN27-75000-C", 45.01], ["BTC-24SEP27-98000-P", 45.2], ["BTC-26MAR27-50000-P", 55.06], ["BTC-23NOV26-56500-C", 127.48], ["BTC-26MAR27-190000-C", 68.85], ["BTC-25DEC26-110000-C", 75], ["BTC-24SEP27-65000-P", 46.58], ["BTC-4DEC26-57000-C", 62.86], ["BTC-25JUN27-190000-P", 56.61], ["BTC-29JAN27-61000-P", 49.13], ["BTC-29JAN27-100000-P", 53.12], ["BTC-25NOV26-65000-P", 63.5], ["BTC-29JAN27-76000-C", 45.01], ["BTC-24NOV26-67000-C", 72.59], ["BTC-25JUN27-102000-P", 45.46], ["BTC-26NOV26-53000-C", 94.3], ["BTC-26NOV26-56000-C", 79.8], ["BTC-23NOV26-48000-C", 169.47], ["BTC-11DEC26-54000-C", 65.15], ["BTC-26MAR27-76000-P", 44.65], ["BTC-25DEC26-82000-C", 52.23], ["BTC-23NOV26-61000-C", 67.77], ["BTC-27NOV26-115000-P", 148.74], ["BTC-25NOV26-67000-C", 66.6], ["BTC-25JUN27-108000-P", 45.98], ["BTC-29JAN27-63000-C", 48.01], ["BTC-11DEC26-64000-C", 52.31], ["BTC-27NOV26-64000-C", 57.33], ["BTC-25DEC26-130000-P", 86.83], ["BTC-11DEC26-57000-C", 60.34], ["BTC-25DEC26-106000-C", 71.82], ["BTC-24NOV26-57500-P", 86.36], ["BTC-29JAN27-54000-P", 54.68], ["BTC-25DEC26-30000-C", 110.93], ["BTC-27NOV26-75000-P", 75.18], ["BTC-25DEC26-180000-C", 107.49], ["BTC-25NOV26-64000-C", 63.16], ["BTC-29JAN27-67000-P", 46.24], ["BTC-25DEC26-106000-P", 71.82], ["BTC-25NOV26-67000-P", 66.6], ["BTC-26MAR27-88000-P", 44.78], ["BTC-24SEP27-180000-C", 51.77], ["BTC-25DEC26-62000-P", 51.14], ["BTC-24SEP27-140000-C", 47.8], ["BTC-25JUN27-96000-C", 45.08], ["BTC-4DEC26-68000-C", 52.26], ["BTC-26MAR27-200000-C", 70.55], ["BTC-24NOV26-60000-P", 71.13], ["BTC-23NOV26-56500-P", 127.48], ["BTC-25DEC26-140000-P", 91.72], ["BTC-25NOV26-54000-C", 98.35], ["BTC-26MAR27-102000-P", 47.48], ["BTC-26NOV26-67000-C", 62.03], ["BTC-24SEP27-92000-P", 45.08], ["BTC-24SEP27-102000-C", 45.35], ["BTC-25JUN27-104000-P", 45.65], ["BTC-25JUN27-98000-P", 45.21], ["BTC-25JUN27-100000-P", 45.31], ["BTC-27NOV26-94000-P", 119.9], ["BTC-29JAN27-108000-P", 56.32], ["BTC-11DEC26-54000-P", 65.15], ["BTC-26MAR27-95000-C", 45.97], ["BTC-23NOV26-60000-P", 76.7], ["BTC-25DEC26-70000-C", 47.45], ["BTC-25DEC26-30000-P", 110.93], ["BTC-25JUN27-95000-P", 45.05], ["BTC-24SEP27-70000-C", 45.88], ["BTC-25JUN27-82000-P", 44.76], ["BTC-25JUN27-200000-C", 58.3], ["BTC-24SEP27-45000-C", 52.7], ["BTC-29JAN27-46000-P", 63.68], ["BTC-29JAN27-82000-P", 45.73], ["BTC-27NOV26-75000-C", 75.18], ["BTC-25DEC26-105000-C", 71.08], ["BTC-23NOV26-60500-C", 71.81], ["BTC-24SEP27-160000-C", 49.73], ["BTC-24SEP27-116000-P", 46.06], ["BTC-25DEC26-52000-C", 62.84], ["BTC-23NOV26-70000-C", 91.99], ["BTC-11DEC26-60000-P", 56.25], ["BTC-24SEP27-116000-C", 46.06], ["BTC-25DEC26-94000-P", 63.06], ["BTC-26NOV26-61000-C", 63.47], ["BTC-24SEP27-100000-P", 45.26], ["BTC-29JAN27-53000-P", 55.6], ["BTC-24NOV26-58000-C", 82.82], ["BTC-24NOV26-69000-P", 79.36], ["BTC-25JUN27-66000-C", 46.31], ["BTC-27NOV26-60000-C", 62.31], ["BTC-24SEP27-105000-C", 45.48], ["BTC-25JUN27-66000-P", 46.31], ["BTC-25DEC26-94000-C", 63.06], ["BTC-27NOV26-68000-C", 58.89], ["BTC-24SEP27-64000-C", 46.71], ["BTC-24SEP27-170000-C", 50.93], ["BTC-25NOV26-59000-C", 72.45], ["BTC-4DEC26-73000-P", 55.68], ["BTC-29JAN27-83000-P", 45.9], ["BTC-29JAN27-64000-C", 47.5], ["BTC-25JUN27-160000-P", 52.89], ["BTC-27NOV26-85000-P", 101.48], ["BTC-24SEP27-54000-C", 49.04], ["BTC-24SEP27-82000-P", 45.13], ["BTC-24SEP27-35000-P", 59.18], ["BTC-26MAR27-85000-C", 44.56], ["BTC-11DEC26-57000-P", 60.34], ["BTC-11DEC26-55000-C", 63.52], ["BTC-25JUN27-102000-C", 45.46], ["BTC-25DEC26-110000-P", 75], ["BTC-29JAN27-66000-P", 46.63], ["BTC-29JAN27-57000-P", 51.99], ["BTC-26MAR27-52000-P", 53.56], ["BTC-27NOV26-87000-P", 104.56], ["BTC-27NOV26-53000-P", 85.93], ["BTC-26NOV26-64000-P", 60.52], ["BTC-25JUN27-60000-P", 47.77], ["BTC-25DEC26-125000-P", 84.06], ["BTC-27NOV26-58000-C", 67.7], ["BTC-25JUN27-112000-C", 46.42], ["BTC-29JAN27-56000-P", 52.82], ["BTC-26MAR27-110000-P", 49.27], ["BTC-26MAR27-52000-C", 53.56], ["BTC-24SEP27-220000-P", 55.22], ["BTC-25JUN27-50000-P", 51.91], ["BTC-23NOV26-55000-P", 150.13], ["BTC-26MAR27-68000-C", 46.07], ["BTC-23NOV26-56000-C", 133.65], ["BTC-25DEC26-52000-P", 62.84], ["BTC-27NOV26-65000-P", 57.46], ["BTC-29JAN27-50000-C", 58.75], ["BTC-29JAN27-64000-P", 47.5], ["BTC-26NOV26-62000-P", 61.83], ["BTC-25DEC26-96000-C", 64.5], ["BTC-24SEP27-54000-P", 49.04], ["BTC-27NOV26-69000-P", 60.15], ["BTC-23NOV26-59500-P", 82.65], ["BTC-24SEP27-125000-C", 46.74], ["BTC-25JUN27-170000-C", 54.23], ["BTC-24SEP27-80000-C", 45.19], ["BTC-25DEC26-68000-C", 47.84], ["BTC-24SEP27-76000-C", 45.41], ["BTC-27NOV26-102000-C", 139.72], ["BTC-27NOV26-54000-C", 81.63], ["BTC-25JUN27-40000-C", 58.67], ["BTC-24SEP27-52000-C", 49.72], ["BTC-4DEC26-74000-P", 57.12], ["BTC-27NOV26-100000-P", 134.87], ["BTC-24SEP27-85000-C", 45.08], ["BTC-29JAN27-115000-C", 59.19], ["BTC-26MAR27-100000-C", 46.71], ["BTC-26MAR27-68000-P", 46.07], ["BTC-24SEP27-88000-C", 45.06], ["BTC-11DEC26-45000-P", 85.25], ["BTC-24SEP27-120000-P", 46.31], ["BTC-26NOV26-54000-P", 89.23], ["BTC-27NOV26-87000-C", 104.56], ["BTC-26NOV26-53000-P", 94.3], ["BTC-27NOV26-97000-P", 127.52], ["BTC-11DEC26-45000-C", 85.25], ["BTC-24SEP27-110000-P", 45.71], ["BTC-23NOV26-58000-C", 105.7], ["BTC-25JUN27-52000-P", 50.86], ["BTC-27NOV26-97000-C", 127.52], ["BTC-25NOV26-52000-C", 110.49], ["BTC-24SEP27-114000-P", 45.96], ["BTC-4DEC26-64000-P", 53.25], ["BTC-27NOV26-77000-P", 78.41], ["BTC-4DEC26-77000-C", 62.01], ["BTC-27NOV26-77000-C", 78.41], ["BTC-26MAR27-125000-P", 53.43], ["BTC-26MAR27-115000-C", 50.8], ["BTC-29JAN27-69000-C", 45.6], ["BTC-29JAN27-88000-P", 47.7], ["BTC-26MAR27-86000-C", 44.66], ["BTC-25NOV26-63000-P", 62.95], ["BTC-27NOV26-62000-C", 58.66], ["BTC-27NOV26-80000-P", 89.25], ["BTC-25JUN27-80000-P", 44.82], ["BTC-25DEC26-55000-P", 58.69], ["BTC-23NOV26-59000-C", 89.72], ["BTC-4DEC26-65000-C", 52.57], ["BTC-25JUN27-30000-P", 68.42], ["BTC-23NOV26-64500-P", 74.79], ["BTC-27NOV26-72000-C", 67.98], ["BTC-27NOV26-50000-P", 99.55], ["BTC-29JAN27-54000-C", 54.68], ["BTC-26NOV26-60000-P", 65.72], ["BTC-4DEC26-40000-C", 112.26], ["BTC-27NOV26-83000-P", 95.1], ["BTC-24SEP27-210000-C", 54.31], ["BTC-27NOV26-79000-C", 85.81], ["BTC-25DEC26-73000-C", 47.54], ["BTC-26MAR27-102000-C", 47.48], ["BTC-25DEC26-78000-P", 49.32], ["BTC-24SEP27-82000-C", 45.13], ["BTC-23NOV26-51000-P", 169.47], ["BTC-4DEC26-63000-C", 54.1], ["BTC-25JUN27-76000-P", 45.03], ["BTC-24NOV26-56000-P", 98], ["BTC-27NOV26-61000-C", 60.21], ["BTC-25JUN27-78000-C", 44.9], ["BTC-27NOV26-81000-C", 92.27], ["BTC-27NOV26-96000-P", 125.01], ["BTC-24SEP27-190000-P", 52.54], ["BTC-25JUN27-62000-C", 47.21], ["BTC-29JAN27-72000-P", 45], ["BTC-24SEP27-94000-C", 45.1], ["BTC-27NOV26-104000-P", 144.47], ["BTC-4DEC26-68000-P", 52.26], ["BTC-4DEC26-54000-C", 69.37], ["BTC-26MAR27-58000-C", 49.88], ["BTC-26MAR27-94000-C", 45.82], ["BTC-26MAR27-72000-C", 45.19], ["BTC-29JAN27-40000-C", 72.46], ["BTC-24SEP27-52000-P", 49.72], ["BTC-25JUN27-50000-C", 51.91], ["BTC-24NOV26-57000-C", 90.04], ["BTC-25DEC26-55000-C", 58.69], ["BTC-27NOV26-99000-C", 132.56], ["BTC-25NOV26-56000-P", 86.6], ["BTC-25NOV26-51000-C", 117.03], ["BTC-25DEC26-240000-C", 126.89], ["BTC-24SEP27-50000-C", 50.42], ["BTC-24NOV26-59500-C", 73.55], ["BTC-24NOV26-64000-P", 64.11], ["BTC-26MAR27-66000-P", 46.64], ["BTC-25DEC26-75000-C", 47.99], ["BTC-29JAN27-66000-C", 46.63], ["BTC-24NOV26-56500-C", 93.87], ["BTC-25JUN27-114000-C", 46.55], ["BTC-24NOV26-58500-C", 79.59], ["BTC-26MAR27-35000-P", 70.68], ["BTC-26NOV26-61000-P", 63.47], ["BTC-25JUN27-30000-C", 68.42], ["BTC-4DEC26-45000-P", 95.49], ["BTC-26MAR27-64000-P", 47.28], ["BTC-24SEP27-115000-C", 46.02], ["BTC-26MAR27-115000-P", 50.8], ["BTC-26MAR27-35000-C", 70.68], ["BTC-25JUN27-54000-P", 49.95], ["BTC-26NOV26-65000-C", 60.83], ["BTC-24NOV26-47000-P", 167.53], ["BTC-27NOV26-63000-P", 57.73], ["BTC-25NOV26-59500-C", 70.71], ["BTC-27NOV26-106000-P", 148.54], ["BTC-25NOV26-57500-P", 79.1], ["BTC-24SEP27-90000-P", 45.06], ["BTC-27NOV26-91000-P", 111.82], ["BTC-23NOV26-63000-C", 63.53], ["BTC-26MAR27-108000-P", 48.83], ["BTC-26MAR27-180000-C", 67.25], ["BTC-25NOV26-62500-P", 63.29], ["BTC-26MAR27-84000-P", 44.53], ["BTC-24SEP27-100000-C", 45.26], ["BTC-26NOV26-56000-P", 79.8], ["BTC-24SEP27-96000-P", 45.17], ["BTC-29JAN27-68000-C", 45.91], ["BTC-23NOV26-69000-P", 91.99], ["BTC-25NOV26-60500-P", 67.46], ["BTC-11DEC26-59000-C", 57.59], ["BTC-24NOV26-59000-C", 76.28], ["BTC-11DEC26-63000-P", 53.11], ["BTC-26MAR27-88000-C", 44.78], ["BTC-23NOV26-62500-C", 63.22], ["BTC-26MAR27-74000-P", 44.88], ["BTC-26MAR27-170000-C", 65.8], ["BTC-27NOV26-85000-C", 101.48], ["BTC-26MAR27-74000-C", 44.88], ["BTC-25DEC26-64000-P", 49.72], ["BTC-23NOV26-64000-P", 71.48], ["BTC-26MAR27-54000-C", 52.21], ["BTC-25JUN27-96000-P", 45.08], ["BTC-4DEC26-58000-C", 61.1], ["BTC-29JAN27-80000-P", 45.2], ["BTC-27NOV26-91000-C", 111.82], ["BTC-24NOV26-55000-P", 106.13], ["BTC-25NOV26-61000-C", 66.01], ["BTC-4DEC26-69000-P", 52.33], ["BTC-26MAR27-120000-P", 52.25], ["BTC-25JUN27-84000-P", 44.72], ["BTC-23NOV26-71000-C", 92.06], ["BTC-23NOV26-57000-C", 121.2], ["BTC-27NOV26-56000-P", 74.27], ["BTC-29JAN27-105000-P", 55.23], ["BTC-23NOV26-65500-C", 74.9], ["BTC-26MAR27-104000-P", 47.83], ["BTC-23NOV26-61500-P", 65.24], ["BTC-24SEP27-94000-P", 45.1], ["BTC-4DEC26-69000-C", 52.33], ["BTC-29JAN27-77000-C", 45.04], ["BTC-24SEP27-78000-P", 45.28], ["BTC-29JAN27-93000-C", 49.86], ["BTC-26MAR27-94000-P", 45.82], ["BTC-25DEC26-100000-P", 68.09], ["BTC-25DEC26-75000-P", 47.99], ["BTC-27NOV26-76000-P", 75.29], ["BTC-29JAN27-102000-P", 53.95], ["BTC-27NOV26-120000-P", 148.8], ["BTC-27NOV26-56000-C", 74.27], ["BTC-29JAN27-48000-P", 61.15], ["BTC-26MAR27-76000-C", 44.65], ["BTC-29JAN27-110000-P", 57.16], ["BTC-25JUN27-92000-C", 44.88], ["BTC-23NOV26-57000-P", 121.2], ["BTC-29JAN27-65000-P", 47.04], ["BTC-25DEC26-120000-P", 80.53], ["BTC-23NOV26-63500-P", 65.03], ["BTC-29JAN27-74000-C", 45], ["BTC-23NOV26-70000-P", 91.99], ["BTC-29JAN27-62000-P", 48.53], ["BTC-25DEC26-220000-P", 120.25], ["BTC-25JUN27-70000-P", 45.66], ["BTC-29JAN27-93000-P", 49.86], ["BTC-26MAR27-65000-C", 46.96], ["BTC-26MAR27-130000-C", 54.65], ["BTC-25JUN27-180000-C", 55.51], ["BTC-27NOV26-52000-P", 90.22], ["BTC-25NOV26-59000-P", 72.45], ["BTC-11DEC26-50000-C", 73.2], ["BTC-24SEP27-58000-C", 47.95], ["BTC-27NOV26-60000-P", 62.31], ["BTC-24SEP27-114000-C", 45.96], ["BTC-26NOV26-62000-C", 61.83], ["BTC-24SEP27-78000-C", 45.28], ["BTC-29JAN27-88000-C", 47.7], ["BTC-26NOV26-57500-C", 73.55], ["BTC-23NOV26-62500-P", 63.22], ["BTC-26MAR27-84000-C", 44.53], ["BTC-4DEC26-61000-P", 56.29], ["BTC-25JUN27-160000-C", 52.89], ["BTC-25JUN27-170000-P", 54.23], ["BTC-11DEC26-68000-C", 50.62], ["BTC-23NOV26-64000-C", 71.48], ["BTC-27NOV26-52000-C", 90.22], ["BTC-26NOV26-59500-C", 66.98], ["BTC-23NOV26-54000-P", 169.47], ["BTC-27NOV26-74000-P", 73.76], ["BTC-25DEC26-230000-C", 123.96], ["BTC-24SEP27-98000-C", 45.2], ["BTC-27NOV26-95000-P", 122.51], ["BTC-25JUN27-98000-C", 45.21], ["BTC-25DEC26-50000-P", 66.03], ["BTC-11DEC26-75000-C", 52.74], ["BTC-11DEC26-66000-P", 50.99], ["BTC-24NOV26-56000-C", 98], ["BTC-29JAN27-94000-P", 50.29], ["BTC-23NOV26-68000-P", 87.06], ["BTC-24SEP27-60000-P", 47.49], ["BTC-24NOV26-66000-C", 69.18], ["BTC-29JAN27-78000-C", 45.06], ["BTC-11DEC26-75000-P", 52.74], ["BTC-25DEC26-54000-P", 59.94], ["BTC-24SEP27-40000-C", 55.52], ["BTC-25DEC26-92000-P", 61.04], ["BTC-26MAR27-78000-P", 44.5], ["BTC-23NOV26-68000-C", 87.06], ["BTC-27NOV26-90000-C", 109.31], ["BTC-25DEC26-108000-C", 73.7], ["BTC-24SEP27-55000-C", 48.75], ["BTC-25DEC26-60000-P", 52.89], ["BTC-24SEP27-106000-P", 45.54], ["BTC-25JUN27-58000-C", 48.34], ["BTC-24NOV26-53000-P", 123.07], ["BTC-25DEC26-250000-P", 130.64], ["BTC-26MAR27-190000-P", 68.85], ["BTC-25DEC26-160000-C", 100.3], ["BTC-11DEC26-67000-C", 50.64], ["BTC-27NOV26-82000-C", 94.24], ["BTC-25DEC26-88000-P", 57.26], ["BTC-29JAN27-68000-P", 45.91], ["BTC-4DEC26-60000-C", 57.78], ["BTC-25DEC26-96000-P", 64.5], ["BTC-25DEC26-90000-C", 59.15], ["BTC-26MAR27-66000-C", 46.64], ["BTC-25JUN27-62000-P", 47.21], ["BTC-25NOV26-55000-C", 92.3], ["BTC-11DEC26-58000-C", 58.84], ["BTC-4DEC26-71000-P", 53.54], ["BTC-25NOV26-58000-P", 76.64], ["BTC-24SEP27-118000-C", 46.22], ["BTC-29JAN27-92000-C", 49.41], ["BTC-29JAN27-51000-P", 57.71], ["BTC-27NOV26-89000-C", 107.03], ["BTC-26MAR27-200000-P", 70.55], ["BTC-26MAR27-45000-C", 59.38], ["BTC-24SEP27-55000-P", 48.75], ["BTC-29JAN27-73000-P", 45.01], ["BTC-24NOV26-60000-C", 71.13], ["BTC-26MAR27-160000-C", 62.82], ["BTC-29JAN27-71000-C", 45.14], ["BTC-25DEC26-66000-P", 48.56], ["BTC-29JAN27-79000-C", 45.12], ["BTC-24NOV26-54000-C", 114.61], ["BTC-29JAN27-120000-P", 61.84], ["BTC-29JAN27-61000-C", 49.13], ["BTC-26MAR27-92000-P", 45.26], ["BTC-4DEC26-73000-C", 55.68], ["BTC-25DEC26-190000-P", 107.49], ["BTC-27NOV26-64000-P", 57.33], ["BTC-26NOV26-68000-P", 63.09], ["BTC-25NOV26-61500-C", 64.64], ["BTC-25DEC26-35000-C", 96.93], ["BTC-25DEC26-160000-P", 100.3], ["BTC-27NOV26-89000-P", 107.03], ["BTC-25DEC26-120000-C", 80.53], ["BTC-11DEC26-65000-P", 51.58], ["BTC-26MAR27-72000-P", 45.19], ["BTC-27NOV26-48000-P", 110.16], ["BTC-11DEC26-52000-C", 69.01], ["BTC-26NOV26-66000-C", 61.22], ["BTC-24SEP27-65000-C", 46.58], ["BTC-24NOV26-62500-C", 63.5], ["BTC-25DEC26-150000-C", 98.59], ["BTC-24SEP27-88000-P", 45.06], ["BTC-26NOV26-55000-C", 84.33], ["BTC-25JUN27-190000-C", 56.61], ["BTC-26MAR27-58000-P", 49.88], ["BTC-24NOV26-50000-P", 146.02], ["BTC-11DEC26-68000-P", 50.62], ["BTC-27NOV26-96000-C", 125.01], ["BTC-25JUN27-100000-C", 45.31], ["BTC-26NOV26-66000-P", 61.22], ["BTC-27NOV26-72000-P", 67.98], ["BTC-24NOV26-63500-C", 63.83], ["BTC-25DEC26-66000-C", 48.56], ["BTC-25DEC26-102000-C", 68.88], ["BTC-26MAR27-104000-C", 47.83], ["BTC-27NOV26-66000-P", 57.59], ["BTC-23NOV26-58000-P", 105.7], ["BTC-25DEC26-170000-C", 105.73], ["BTC-27NOV26-112000-P", 148.74], ["BTC-26MAR27-130000-P", 54.65], ["BTC-27NOV26-58000-P", 67.7], ["BTC-26MAR27-80000-P", 44.51], ["BTC-29JAN27-76000-P", 45.01], ["BTC-27NOV26-86000-P", 104.22], ["BTC-24NOV26-62500-P", 63.5], ["BTC-4DEC26-70000-C", 52.77], ["BTC-24NOV26-50000-C", 146.02], ["BTC-29JAN27-55000-C", 53.71], ["BTC-4DEC26-74000-C", 57.12], ["BTC-4DEC26-75000-C", 58.57], ["BTC-25JUN27-180000-P", 55.51], ["BTC-26NOV26-52000-P", 99.66], ["BTC-26NOV26-60500-C", 64.53], ["BTC-4DEC26-65000-P", 52.57], ["BTC-29JAN27-81000-P", 45.37], ["BTC-25JUN27-52000-C", 50.86], ["BTC-29JAN27-82000-C", 45.73], ["BTC-25NOV26-60000-P", 69.1], ["BTC-26MAR27-112000-C", 49.92], ["BTC-23NOV26-64500-C", 74.79], ["BTC-25NOV26-65000-C", 63.5], ["BTC-24NOV26-59000-P", 76.28], ["BTC-29JAN27-108000-C", 56.32], ["BTC-4DEC26-72000-P", 54.52], ["BTC-29JAN27-89000-P", 48.12], ["BTC-26NOV26-61500-C", 62.5], ["BTC-24SEP27-45000-P", 52.7], ["BTC-25DEC26-76000-C", 48.63], ["BTC-4DEC26-75000-P", 58.57], ["BTC-25JUN27-86000-P", 44.76], ["BTC-25NOV26-61500-P", 64.64], ["BTC-27NOV26-54000-P", 81.63], ["BTC-25JUN27-92000-P", 44.88], ["BTC-25NOV26-53000-C", 104.37], ["BTC-27NOV26-70000-P", 61.98], ["BTC-29JAN27-67000-C", 46.24], ["BTC-27NOV26-76000-C", 75.29], ["BTC-24SEP27-115000-P", 46.02], ["BTC-24SEP27-220000-C", 55.22], ["BTC-25DEC26-88000-C", 57.26], ["BTC-29JAN27-84000-C", 46.34], ["BTC-29JAN27-46000-C", 63.68], ["BTC-25JUN27-56000-P", 49.15], ["BTC-24NOV26-60500-C", 68.84], ["BTC-26MAR27-105000-P", 48.09], ["BTC-4DEC26-57000-P", 62.86], ["BTC-24NOV26-65000-P", 66.04], ["BTC-29JAN27-70000-P", 45.39], ["BTC-24SEP27-130000-P", 47.17], ["BTC-27NOV26-69000-C", 60.15], ["BTC-25DEC26-85000-C", 54.54], ["BTC-25DEC26-98000-P", 66.4], ["BTC-24NOV26-51000-C", 138.48], ["BTC-25DEC26-78000-C", 49.32], ["BTC-24SEP27-68000-P", 46.11], ["BTC-27NOV26-115000-C", 148.74], ["BTC-26MAR27-75000-P", 44.76], ["BTC-29JAN27-59000-P", 50.47]], "futures": [["BTC-29JAN27", 61676.48], ["BTC-27NOV26", 61194.2], ["BTC-24SEP27", 63976.81], ["BTC-25JUN27", 63078.84], ["BTC-4DEC26", 61232.1], ["BTC-23NOV26", 61169.57], ["BTC-26MAR27", 62207.1], ["BTC-25NOV26", 61191.35], ["BTC-26NOV26", 61194.94], ["BTC-25DEC26", 61374.31], ["BTC-11DEC26", 61265.97], ["BTC-24NOV26", 61177.1]] };

// src/main.ts
var API = "https://www.deribit.com/api/v2/public";
async function fetchLive() {
  const [idxRes, optRes, futRes] = await Promise.all([
    fetch(`${API}/get_index_price?index_name=btc_usd`),
    fetch(`${API}/get_book_summary_by_currency?currency=BTC&kind=option`),
    fetch(`${API}/get_book_summary_by_currency?currency=BTC&kind=future`)
  ]);
  if (!idxRes.ok || !optRes.ok || !futRes.ok) throw new Error("Deribit request failed");
  const idx = await idxRes.json();
  const opts = await optRes.json();
  const futs = await futRes.json();
  const index = idx.result.index_price;
  const options = opts.result.filter((o) => typeof o.mark_iv === "number").map((o) => [o.instrument_name, Math.round(o.mark_iv * 100) / 100]);
  const futures = futs.result.filter((f) => typeof f.mark_price === "number" && f.instrument_name.indexOf("PERPETUAL") === -1).map((f) => [f.instrument_name, f.mark_price]);
  return { fetchedAt: Date.now(), index, options, futures };
}
function fmtClock(ms) {
  const d = new Date(ms);
  const months = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];
  const p = (n) => String(n).padStart(2, "0");
  return `${p(d.getUTCDate())} ${months[d.getUTCMonth()]} ${p(d.getUTCHours())}:${p(d.getUTCMinutes())} UTC`;
}
var fmtNum = (n) => n.toLocaleString("en-US", { maximumFractionDigits: 0 });
var data = SNAPSHOT;
var live = false;
var model = null;
var surface = null;
var selectedTag = null;
var defaultTag = null;
var $ = (id) => document.getElementById(id);
function rebuild() {
  const asOf = live ? Date.now() : data.fetchedAt;
  const m = buildModel(data, asOf);
  model = m.rows.length >= 2 ? m : null;
  if (!model) {
    $("note").textContent = "Not enough option quotes to build the surface right now.";
    return;
  }
  const grid = buildSurface(model);
  if (!grid) return;
  if (!defaultTag || !model.rows.some((r) => r.tag === defaultTag)) {
    defaultTag = model.rows.reduce((b, r) => Math.abs(r.dteDays - 30) < Math.abs(b.dteDays - 30) ? r : b, model.rows[0]).tag;
  }
  if (selectedTag && !model.rows.some((r) => r.tag === selectedTag)) selectedTag = null;
  const sel = selectedTag ?? defaultTag;
  const tbody = $("tbody");
  tbody.innerHTML = "";
  for (const r of model.rows) {
    const tr = document.createElement("tr");
    if (r.tag === sel) tr.className = "is-selected";
    const rrCls = r.rr25 < 0 ? "neg" : "pos";
    tr.innerHTML = `<td>${fmtExpiry(r.tag)}</td><td>${r.dteDays.toFixed(1)}</td><td>${r.atm.toFixed(1)}</td><td class="${rrCls}">${r.rr25.toFixed(1)}</td><td>${fmtNum(r.fwd)}</td>`;
    tr.addEventListener("click", () => {
      selectedTag = r.tag;
      rebuild();
    });
    tbody.appendChild(tr);
  }
  const oneM = model.rows.reduce((b, r) => Math.abs(r.dteDays - 30) < Math.abs(b.dteDays - 30) ? r : b, model.rows[0]);
  const long = model.rows[model.rows.length - 1];
  const term = long.atm - oneM.atm;
  const stats = [
    ["BTC index", model.index.toLocaleString("en-US", { minimumFractionDigits: 2, maximumFractionDigits: 2 })],
    ["fwd 1M", fmtNum(oneM.fwd)],
    ["ATM 1M \u03C3", `${oneM.atm.toFixed(2)}%`],
    ["25\u0394 RR 1M", oneM.rr25.toFixed(2)],
    ["term 10M-1M", term.toFixed(2)],
    ["options", `${fmtNum(model.totalOptions)} / ${fmtNum(model.usedOtm)} OTM`],
    [live ? "updated" : "snapshot", fmtClock(live ? Date.now() : data.fetchedAt)]
  ];
  $("stats").innerHTML = stats.map(([k, v]) => `<div><dt>${k}</dt><dd>${v}</dd></div>`).join("");
  const selRow = model.rows.find((r) => r.tag === sel);
  $("chart-title").textContent = `BTC \xB7 \u03C3(K,T) \xB7 ${grid.nx} \xD7 ${grid.ny} grid`;
  $("chart-sub").textContent = `25\u0394 skew ${oneM.rr25.toFixed(1)} \xB7 term ${term.toFixed(1)}${selRow ? ` \xB7 ${fmtExpiry(selRow.tag)} slice` : ""}`;
  const badge = $("badge");
  badge.textContent = live ? "LIVE" : "SNAPSHOT";
  badge.className = live ? "badge is-live" : "badge";
  if (surface) surface.destroy();
  surface = createSurface($("canvas"), grid, model.rows, () => selectedTag ?? defaultTag);
  surface.render();
  window.setTimeout(() => surface && surface.render(), 150);
  window.setTimeout(() => surface && surface.render(), 600);
}
function refresh() {
  const btn = $("refresh");
  btn.disabled = true;
  btn.textContent = "Refreshing\u2026";
  fetchLive().then((d) => {
    data = d;
    live = true;
    $("note").textContent = "";
  }).catch(() => {
    $("note").textContent = live ? `Deribit could not be reached, so this is the last live fetch from ${fmtClock(data.fetchedAt)}. Refresh retries.` : `Deribit could not be reached, so this is the embedded snapshot from ${fmtClock(data.fetchedAt)}. Refresh retries the live fetch.`;
  }).finally(() => {
    btn.disabled = false;
    btn.textContent = "Refresh";
    rebuild();
  });
}
$("refresh").addEventListener("click", refresh);
rebuild();
refresh();
