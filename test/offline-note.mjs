// Regression test: the offline note must describe the data actually on screen.
// After a successful live fetch, a later failed refresh used to claim the page
// was showing "the embedded snapshot" (and stamped the live fetch's time as
// the snapshot time) while the badge still said LIVE.
// Run: node test/offline-note.mjs   (builds the real bundle with esbuild first)
import { execFileSync } from 'node:child_process';

import { existsSync } from 'node:fs';
const esbuild = existsSync('node_modules/.bin/esbuild') ? 'node_modules/.bin/esbuild' : 'npx';
const esbuildArgs = esbuild === 'npx'
  ? ['--yes', 'esbuild', 'src/main.ts', '--bundle', '--format=esm', '--outfile=test/.bundle-main.mjs']
  : ['src/main.ts', '--bundle', '--format=esm', '--outfile=test/.bundle-main.mjs'];
execFileSync(esbuild, esbuildArgs, { stdio: 'inherit' });

// --- minimal DOM stub: enough for the dashboard glue, not for pixels ---
const elements = new Map();
const stubCtx = new Proxy({}, {
  get: (t, p) => (p === 'measureText' ? () => ({ width: 10 }) : () => {}),
  set: () => true,
});
function el(id) {
  if (!elements.has(id)) {
    const listeners = {};
    elements.set(id, {
      id,
      textContent: '',
      innerHTML: '',
      className: '',
      disabled: false,
      listeners,
      addEventListener: (ev, fn) => { listeners[ev] = fn; },
      removeEventListener: () => {},
      appendChild: () => {},
      getContext: () => stubCtx,
      setPointerCapture: () => {},
      releasePointerCapture: () => {},
      getBoundingClientRect: () => ({ width: 0, left: 0, top: 0 }),
      parentElement: null,
      style: {},
    });
  }
  return elements.get(id);
}
globalThis.document = { getElementById: el, createElement: () => el('tr-' + Math.random()) };
globalThis.window = { setTimeout: () => {}, devicePixelRatio: 1 };
globalThis.ResizeObserver = class { observe() {} disconnect() {} };

let fetchImpl = () => Promise.reject(new Error('down'));
globalThis.fetch = (...a) => fetchImpl(...a);

await import('./.bundle-main.mjs');
const refresh = el('refresh').listeners.click;

let failed = 0;
const check = (name, ok) => { console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); if (!ok) failed++; };
const flush = () => new Promise((r) => setImmediate(r));

// 1) first refresh fails while on the embedded snapshot
await refresh(); await flush(); await flush();
check('failed first refresh names the embedded snapshot', el('note').textContent.includes('embedded snapshot'));
check('badge stays SNAPSHOT', el('badge').textContent === 'SNAPSHOT');

// 2) a refresh succeeds: badge flips to LIVE
const livePayload = (result) => ({ ok: true, json: async () => ({ result }) });
const MONTHS = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', 'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC'];
const tag = (daysOut) => {
  const d = new Date(Date.now() + daysOut * 86400000);
  return `${d.getUTCDate()}${MONTHS[d.getUTCMonth()]}${String(d.getUTCFullYear()).slice(2)}`;
};
const TAG1 = tag(30), TAG2 = tag(120);
fetchImpl = (url) => {
  if (url.includes('get_index_price')) return Promise.resolve(livePayload({ index_price: 70000 }));
  if (url.includes('kind=future')) return Promise.resolve(livePayload([{ instrument_name: `BTC-${TAG1}`, mark_price: 70100 }, { instrument_name: `BTC-${TAG2}`, mark_price: 71000 }]));
  // enough OTM marks for the SVI fit (>= 5 per expiry) on two expiries,
  // so the model builds and the badge can flip to LIVE. Tags are generated
  // 30 and 120 days out so the fixture does not expire with the calendar.
  const opts = [];
  for (const [tagName, fwd] of [[TAG1, 70100], [TAG2, 71000]]) {
    for (const k of [0.6, 0.7, 0.8, 0.9, 0.95]) opts.push({ instrument_name: `BTC-${tagName}-${Math.round(fwd * k)}-P`, mark_iv: 55 - k * 5 });
    for (const k of [1.05, 1.1, 1.2, 1.3, 1.4]) opts.push({ instrument_name: `BTC-${tagName}-${Math.round(fwd * k)}-C`, mark_iv: 55 - (k - 1) * 10 });
  }
  return Promise.resolve(livePayload(opts));
};
await refresh(); await flush(); await flush();
check('successful refresh sets the LIVE badge', el('badge').textContent === 'LIVE');

// 3) a later refresh fails: the note must describe the last live fetch,
//    not claim the page fell back to the embedded snapshot
fetchImpl = () => Promise.reject(new Error('down again'));
await refresh(); await flush(); await flush();
const note = el('note').textContent;
check('failed later refresh names the last live fetch', note.includes('last live fetch'));
check('it does not claim the embedded snapshot', !note.includes('embedded snapshot'));

console.log(failed ? `${failed} FAILURES` : 'ALL PASS');
process.exit(failed ? 1 : 0);
