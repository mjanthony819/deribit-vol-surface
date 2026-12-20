# BTC options volatility surface

A single-page tool that turns every listed Bitcoin option on Deribit into one
implied-volatility surface over strike and expiry, using only Deribit's free
public API. No key, no account, no cost.

**What it shows**

- Per-expiry table: days to expiry, ATM implied vol, 25-delta risk reversal,
  and the forward from the matching future.
- A 3D surface of implied vol over strike (% of spot) and tenor, on a
  40 × 30 grid. Drag to rotate, hover any point for strike, tenor and vol.
- Click an expiry row to trace that expiry's smile across the surface.
- Stats block: BTC index, 1M forward, 1M ATM vol, 1M 25-delta risk reversal,
  10M-minus-1M term slope, and quote counts.

**How it works**

1. Fetches `get_book_summary_by_currency` (options and futures) and
   `get_index_price` from Deribit's public API in the browser. If the API is
   unreachable it falls back to a snapshot embedded at build time, labelled
   with its timestamp.
2. Per expiry, keeps only out-of-the-money marks (puts below the forward,
   calls above), the liquid quotes that set the smile.
3. Fits a raw SVI curve on total variance per expiry (Nelder-Mead, three
   restarts, wing penalty to keep variance positive), then reads ATM vol and
   the 25-delta risk reversal off the fit. Each quote is weighted by how close
   its strike sits to the money, and the fit is confined to a band a few
   standard deviations wide. Vega peaks at the money, and the deep wings hold
   stale marks a raw SVI curve cannot follow: quotes out at 5x spot can carry a
   flat 177% plateau, and left in they bend the curve near the money enough to
   flip the sign of the risk reversal. Each expiry is fitted from three
   restarts and a fit that describes a real curve (positive parameters, a
   non-negative minimum of the total variance) is preferred over one that does
   not, so the optimiser cannot hand back a degenerate smile that has a
   zero-variance point a few strikes away.
4. Between expiries it interpolates total variance linearly, then converts
   back to annualized vol. The colour scale clips to the 3rd-97th percentile
   band so very short-dated wings do not flatten the rest of the surface;
   hover still reports true values.

**Files**

- `src/volmath.ts` - all the quant: parsing, SVI fit, risk reversal, surface
  grid. Pure math, no DOM, reusable anywhere.
- `src/surface.ts` - framework-free canvas 3D renderer (painter's algorithm,
  perspective, drag-rotate, hover). `createSurface(canvas, grid, rows, getSelectedTag)`
  is the whole API, so any page can embed a surface.
- `src/main.ts` - dashboard glue: fetch, table, stats, badge.
- `index.html`, `styles.css` - the page. `dist/main.js` is the esbuild bundle
  the page loads (`node_modules/.bin/esbuild src/main.ts --bundle --format=esm --outfile=dist/main.js`).

**Tests**: `node test/offline-note.mjs` builds the real bundle with esbuild and
drives the refresh flow against a stub DOM and a stubbed fetch: first failed
refresh names the embedded snapshot, a successful refresh flips the badge to
LIVE, and a later failed refresh names the last live fetch instead of claiming
the snapshot.

`node test/volmath.mjs` covers the maths. It feeds the pipeline a snapshot
generated from a known raw-SVI slice and checks that the fit recovers the ATM
vol to within 0.05 vol points and keeps the risk reversal on the right side;
it also pins expiry-tag parsing, the skip rules (no matching future, quotes
outside the IV window, under 12 hours to expiry), the wing weighting against a
real quote sets that used to flip the skew (one dominated by a far-wing
plateau, one by distance weighting alone), the fit's sanity conditions, the
surface grid's shape, tenor ordering and interpolation, and the colour ramp.

Built with AI assistance (Instinct), directed and reviewed by the owner.

Not investment advice. Market data belongs to Deribit.
