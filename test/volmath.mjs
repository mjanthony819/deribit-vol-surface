// Regression tests for the vol math: expiry parsing, OTM selection, the raw
// SVI fit, the 25-delta risk reversal and the total-variance surface grid.
// The dashboard only had a test for the offline note; everything numeric was
// unpinned.
// Run: node test/volmath.mjs   (builds src/volmath.ts with esbuild first)
import { execFileSync } from 'node:child_process';
import { existsSync, mkdtempSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import assert from 'node:assert/strict';

const esbuild = existsSync('node_modules/.bin/esbuild') ? 'node_modules/.bin/esbuild' : 'npx';
const out = join(mkdtempSync(join(tmpdir(), 'volmath-')), 'volmath.mjs');
const args = esbuild === 'npx'
    ? ['--yes', 'esbuild', 'src/volmath.ts', '--bundle', '--format=esm', '--outfile=' + out]
    : ['src/volmath.ts', '--bundle', '--format=esm', '--outfile=' + out];
execFileSync(esbuild, args, { stdio: 'inherit' });
const V = await import(out);

// ---------- 1. expiry tags ----------
const cases = [
    ['26MAR27', Date.UTC(2027, 2, 26, 8), '26 MAR 27'],
    ['1DEC24', Date.UTC(2024, 11, 1, 8), '1 DEC 24'],
    ['31DEC24', Date.UTC(2024, 11, 31, 8), '31 DEC 24'],
    ['5JAN24', Date.UTC(2024, 0, 5, 8), '5 JAN 24'],
];
for (const [tag, wantMs, wantFmt] of cases) {
    assert.equal(V.parseExpiry(tag), wantMs, `parseExpiry(${tag})`);
    assert.equal(V.fmtExpiry(tag), wantFmt, `fmtExpiry(${tag})`);
}

// ---------- 2. synthetic smile -> model ----------
// A snapshot generated from a known raw-SVI slice must come back out of the
// fit: ATM vol and the 25-delta risk reversal are read off the recovered
// curve, so a fit that silently collapses would show up here.
const INDEX = 100000;
const TRUTH = { a: 0.01, b: 0.08, rho: -0.4, m: 0, sig: 0.12 };
const ASOF = Date.UTC(2025, 11, 20, 0, 0, 0);
const TAGS = ['10JAN26', '17JAN26', '31JAN26', '27FEB26', '27MAR26', '26JUN26'];
const STRIKES = [70000, 80000, 90000, 95000, 100000, 105000, 110000, 120000, 130000];

function snapshot(tags, { skipFutures = [], iv = (T, k) => V.sviVol(TRUTH, k, T) * 100 } = {}) {
    const options = [];
    const futures = [];
    for (const tag of tags) {
        const T = (V.parseExpiry(tag) - ASOF) / 86400000 / 365;
        if (!skipFutures.includes(tag)) futures.push(['BTC-' + tag, INDEX]);
        for (const K of STRIKES) {
            const k = Math.log(K / INDEX);
            options.push(['BTC-' + tag + '-' + K + '-C', iv(T, k)]);
            options.push(['BTC-' + tag + '-' + K + '-P', iv(T, k)]);
        }
    }
    return { fetchedAt: ASOF, index: INDEX, options, futures };
}

const model = V.buildModel(snapshot(TAGS), ASOF);
assert.equal(model.rows.length, TAGS.length, 'every expiry with a future and quotes is modelled');
assert.equal(model.totalOptions, TAGS.length * STRIKES.length * 2);

for (const row of model.rows) {
    const wantAtm = V.sviVol(TRUTH, 0, row.T) * 100;
    assert.ok(Math.abs(row.atm - wantAtm) < 0.05, `${row.tag} ATM ${row.atm.toFixed(3)} vs ${wantAtm.toFixed(3)}`);
    // rho < 0 is a put-skewed smile: the 25-delta call is bid over the put
    assert.ok(row.rr25 < 0, `${row.tag} risk reversal should be negative for rho<0, got ${row.rr25}`);
    // only OTM quotes feed the fit
    assert.ok(row.nOtm > 0 && row.nOtm < row.nInstr, `${row.tag} used ${row.nOtm} of ${row.nInstr} quotes`);
}

// risk reversal magnitude shrinks as the smile flattens with tenor
const first = model.rows[0], last = model.rows[model.rows.length - 1];
assert.ok(Math.abs(last.rr25) < Math.abs(first.rr25), 'short-dated skew should be the steepest');

// ---------- 2b. far-wing quotes must not flip the skew ----------
// A real 25 DEC 2026 quote set from Deribit: a normal near-the-money smile
// with puts bid, plus deep-wing calls out to 5.6x the forward quoted at
// 100-175% vol. Fitted unweighted, those wings dominate the sum of squares and
// the reported 25-delta risk reversal came out positive (+12.5) on a market
// whose skew is plainly negative. Quotes are weighted by distance from the
// money, so the near-the-money quotes set the smile.
const WING_QUOTES =
    '20000P215.95,30000P135.19,35000P104.8,38000P91.27,40000P83.45,41000P79.7,42000P76.26,43000P73.05,'
    + '44000P70.14,45000C67.4,46000C65.27,47000C63.76,48000C62.95,49000C63.08,50000C63.79,51000C65.42,'
    + '52000C67.76,53000C70.75,54000C74.36,55000C77.27,56000C80.58,58000C87.84,59000C91.5,60000C95.46,'
    + '61000C97.98,62000C102.28,64000C108.22,65000C112.19,66000C114.94,67000C118.71,68000C120.54,'
    + '70000C126.24,72000C133.05,73000C136.36,74000C139.05,75000C139.33,76000C141.31,78000C142.18,'
    + '80000C146.27,82000C151.7,84000C156.97,85000C159.55,86000C159.55,88000C163.75,90000C168.52,'
    + '92000C170.64,94000C170.65,95000C170.65,96000C170.65,98000C170.66,100000C172.47,102000C173.17,'
    + '104000C173.17,105000C173.18,106000C173.24,108000C173.24,110000C173.3,115000C173.3,120000C173.35,'
    + '125000C173.36,130000C173.36,135000C173.36,140000C173.36,150000C174.69,160000C182.54,170000C189.83,'
    + '180000C197.14,190000C204.1,200000C210.48,210000C216.63,220000C220.52,230000C222.78,240000C228.01,'
    + '250000C228.56';
const wingQuotes = WING_QUOTES.split(',').map((s) => {
    const m = /^(\d+)([CP])([\d.]+)$/.exec(s);
    return [Number(m[1]), m[2], Number(m[3])];
});
const wingAsOf = Date.UTC(2026, 11, 17, 4, 0, 0);
const wingModel = V.buildModel({
    fetchedAt: wingAsOf,
    index: 44683.52,
    options: wingQuotes.map(([K, cp, iv]) => ['BTC-25DEC26-' + K + '-' + cp, iv]),
    futures: [['BTC-25DEC26', 44668.47]],
}, wingAsOf);
assert.equal(wingModel.rows.length, 1, 'the real quote set fits one expiry');
const wingRow = wingModel.rows[0];
assert.ok(wingRow.rr25 < 0, `25-delta risk reversal must stay on the put side, got ${wingRow.rr25.toFixed(2)}`);
assert.ok(wingRow.rr25 < -5, `this quote set has a put skew near -11 points, got ${wingRow.rr25.toFixed(2)}`);
assert.ok(wingRow.atm > 55 && wingRow.atm < 75, `ATM vol ${wingRow.atm.toFixed(2)} should stay near the quoted 63-68%`);

// ---------- 2c. a stale far-wing plateau must not flatten the near-money smile ----------
// A real 25 DEC 2026 quote set: 74 OTM strikes on a 5-day expiry, of which the
// calls from 5x spot outwards are a flat 177% plateau - marks on strikes nobody
// trades. Weighting alone still let that plateau bend the fitted curve near the
// money: the reported 25-delta risk reversal came out +0.24 while the quotes
// around the 25-delta points put it near -7. The fit is now confined to a band
// a few standard deviations wide, where ATM and the 25-delta points actually
// live.
const FAR_WING_QUOTES =
    '20000P251.49,30000P148.96,35000P118.92,38000P100.72,40000P90.08,41000P85.81,42000P80.87,43000P77.06,'
    + '44000P73.79,45000P70.78,46000P68.63,47000C67.25,48000C66.56,49000C66.76,50000C67.74,51000C69.52,'
    + '52000C71.84,53000C74.72,54000C77.82,55000C81.51,56000C84.75,58000C91.59,59000C95.14,60000C98.63,'
    + '61000C101.8,62000C104.61,64000C110.46,65000C113.2,66000C115.95,67000C118.94,68000C118.95,'
    + '70000C126.25,72000C128.95,73000C132.36,74000C134.8,75000C134.87,76000C134.93,78000C137.15,'
    + '80000C142.99,82000C148.73,84000C154.39,85000C157.27,86000C159.93,88000C164.89,90000C167.98,'
    + '92000C170.16,94000C174.91,95000C176.98,96000C176.98,98000C177.05,100000C177.12,102000C177.15,'
    + '104000C177.16,105000C177.16,106000C177.17,108000C177.17,110000C177.17,115000C177.17,120000C177.18,'
    + '125000C177.18,130000C177.18,135000C177.18,140000C177.18,150000C177.25,160000C182.0,170000C189.47,'
    + '180000C196.61,190000C203.69,200000C210.12,210000C216.15,220000C220.1,230000C222.45,240000C227.65,'
    + '250000C228.29';
const farQuotes = FAR_WING_QUOTES.split(',').map((s) => {
    const m = /^(\d+)([CP])([\d.]+)$/.exec(s);
    return [Number(m[1]), m[2], Number(m[3])];
});
const farAsOf = Date.UTC(2026, 11, 20, 4, 0, 0);
const farModel = V.buildModel({
    fetchedAt: farAsOf,
    index: 46389.54,
    options: farQuotes.map(([K, cp, iv]) => ['BTC-25DEC26-' + K + '-' + cp, iv]),
    futures: [['BTC-25DEC26', 46398.0]],
}, farAsOf);
assert.equal(farModel.rows.length, 1, 'the real quote set fits one expiry');
const farRow = farModel.rows[0];
assert.ok(farRow.rr25 < -4, `this quote set is put-skewed (about -7), got ${farRow.rr25.toFixed(2)}`);
assert.ok(farRow.rr25 > -9, `and the skew is not exaggerated either, got ${farRow.rr25.toFixed(2)}`);
assert.ok(farRow.atm > 60 && farRow.atm < 75, `ATM vol ${farRow.atm.toFixed(2)} should stay near the quoted 67%`);

// ---------- 2d. a degenerate fit is never preferred over a sane one ----------
// Recorded from the live chain: the optimiser can land in a corner where b is
// around 5e8 and sigma collapses to zero. The curve then threads the quotes it
// was given but its minimum total variance is negative, so it has a
// zero-variance point and explodes a few strikes away - and ATM vol and the
// risk reversal are read straight off it.
const DEGENERATE = { a: -0.0682, b: 547486082.4011, rho: 1, m: 0.4934, sig: 0 };
assert.equal(V.sviIsSane(DEGENERATE), false, 'a negative minimum variance is not a usable smile');
assert.equal(V.sviIsSane({ ...DEGENERATE, a: 0.01, sig: 0.2, rho: -0.3, b: 0.1 }), true, 'the same shape with a positive floor and real wings is usable');
assert.equal(V.sviIsSane({ a: 0.01, b: 0.08, rho: -0.4, m: 0, sig: 0.12 }), true);
assert.equal(V.sviIsSane({ ...DEGENERATE, sig: -1 }), false);
assert.equal(V.sviIsSane({ ...DEGENERATE, rho: 1.2 }), false);
assert.equal(V.sviIsSane({ ...DEGENERATE, b: Number.NaN }), false);

// every expiry the pipeline returns has to describe a real curve
for (const row of model.rows) {
    assert.ok(V.sviIsSane(row.svi), `${row.tag} fitted to a degenerate smile: ${JSON.stringify(row.svi)}`);
}
assert.ok(V.sviIsSane(farRow.svi), 'the real 25 DEC quote set must fit a usable curve');

// ---------- 3. what gets skipped ----------
const skipped = V.buildModel(snapshot(TAGS, { skipFutures: ['27FEB26'] }), ASOF);
assert.equal(skipped.rows.length, TAGS.length - 1);
assert.ok(!skipped.rows.some((r) => r.tag === '27FEB26'), 'an expiry with no matching future is dropped');

const noQuotes = V.buildModel(snapshot(TAGS, { iv: () => 0 }), ASOF);
assert.equal(noQuotes.rows.length, 0, 'an expiry whose quotes are all outside the IV window is dropped');

// ASOF is 20 DEC 2025 00:00 UTC; the 20 DEC expiry is only 8 hours out
const tooSoon = V.buildModel(snapshot(['20DEC25', '26JUN26']), ASOF);
assert.ok(!tooSoon.rows.some((r) => r.tag === '20DEC25'), 'an expiry under 12 hours out is dropped');
assert.ok(tooSoon.rows.some((r) => r.tag === '26JUN26'), 'the longer expiry is still modelled');

// ---------- 4. surface grid ----------
const grid = V.buildSurface(model);
assert.ok(grid, 'surface needs at least two fitted expiries');
assert.equal(grid.nx, 40);
assert.equal(grid.ny, 30);
assert.equal(grid.z.length, 40 * 30);
assert.equal(grid.xFrac.length, 40);
assert.equal(grid.tDays.length, 30);
assert.ok(Math.abs(grid.xFrac[0] - 0.7) < 1e-12 && Math.abs(grid.xFrac[39] - 1.3) < 1e-12, 'strike axis spans 70%-130%');
for (let j = 1; j < grid.tDays.length; j++) assert.ok(grid.tDays[j] > grid.tDays[j - 1], 'tenor rows ascend');
assert.ok(Math.abs(grid.tDays[0] - model.rows[0].dteDays) < 1e-9, 'first tenor row is the first expiry');
assert.ok(Math.abs(grid.tDays[29] - last.dteDays) < 1e-9, 'last tenor row is the last expiry');
for (const v of grid.z) assert.ok(Number.isFinite(v) && v > 0, 'every surface cell is a positive vol');
assert.ok(grid.zmin > 0 && grid.zmax > grid.zmin);
assert.equal(grid.atm.length, model.rows.length);
assert.equal(grid.atm[0].z, model.rows[0].atm, 'ATM markers report the fitted ATM vol');

// interpolated tenor between two expiries stays inside the bracketing vols at
// the money point, because total variance is interpolated linearly in T
const T0 = model.rows[2].T, T1 = model.rows[3].T, Tm = (T0 + T1) / 2;
const lo = V.sviVol(model.rows[2].svi, 0, T0), hi = V.sviVol(model.rows[3].svi, 0, T1);
const mid = V.buildSurface({ ...model, rows: model.rows.slice(0, 4) }, 3, 3);
const midAtm = mid.z[1 * mid.nx + 1]; // middle tenor row, centre strike (frac 1.0)
assert.ok(midAtm / 100 >= Math.min(lo, hi) - 0.05 && midAtm / 100 <= Math.max(lo, hi) + 0.05,
    `interpolated ATM ${midAtm.toFixed(2)} should sit between ${(lo * 100).toFixed(2)} and ${(hi * 100).toFixed(2)}`);
assert.ok(Number.isFinite(Tm));

// ---------- 5. colour ramp ----------
assert.equal(V.viridis(0), 'rgb(68,1,84)');
assert.equal(V.viridis(1), 'rgb(253,231,37)');
assert.match(V.viridis(0.5), /^rgb\(\d+,\d+,\d+\)$/);
assert.equal(V.viridis(-5), V.viridis(0), 'ramp clamps below zero');
assert.equal(V.viridis(5), V.viridis(1), 'ramp clamps above one');

console.log('volmath OK: expiry parsing, SVI recovery, wing weighting, fit band, fit validity, skip rules, surface grid, colour ramp');
