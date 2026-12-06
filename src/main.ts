// Dashboard glue: fetch live Deribit data (or fall back to the embedded
// snapshot), build the vol model, render the table, stats and 3D surface.
import { buildModel, buildSurface, fmtExpiry, SnapshotData, VolModel } from './volmath';
import { createSurface, SurfaceHandle } from './surface';
import { SNAPSHOT } from './snapshot-data';

const API = 'https://www.deribit.com/api/v2/public';

async function fetchLive(): Promise<SnapshotData> {
    const [idxRes, optRes, futRes] = await Promise.all([
        fetch(`${API}/get_index_price?index_name=btc_usd`),
        fetch(`${API}/get_book_summary_by_currency?currency=BTC&kind=option`),
        fetch(`${API}/get_book_summary_by_currency?currency=BTC&kind=future`),
    ]);
    if (!idxRes.ok || !optRes.ok || !futRes.ok) throw new Error('Deribit request failed');
    const idx = await idxRes.json();
    const opts = await optRes.json();
    const futs = await futRes.json();
    const index = idx.result.index_price as number;
    const options: [string, number][] = (opts.result as { instrument_name: string; mark_iv: number | null }[])
        .filter((o) => typeof o.mark_iv === 'number')
        .map((o) => [o.instrument_name, Math.round(o.mark_iv * 100) / 100]);
    const futures: [string, number][] = (futs.result as { instrument_name: string; mark_price: number | null }[])
        .filter((f) => typeof f.mark_price === 'number' && f.instrument_name.indexOf('PERPETUAL') === -1)
        .map((f) => [f.instrument_name, f.mark_price]);
    return { fetchedAt: Date.now(), index, options, futures };
}

function fmtClock(ms: number): string {
    const d = new Date(ms);
    const months = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', 'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC'];
    const p = (n: number) => String(n).padStart(2, '0');
    return `${p(d.getUTCDate())} ${months[d.getUTCMonth()]} ${p(d.getUTCHours())}:${p(d.getUTCMinutes())} UTC`;
}

const fmtNum = (n: number) => n.toLocaleString('en-US', { maximumFractionDigits: 0 });

let data: SnapshotData = SNAPSHOT;
let live = false;
let model: VolModel | null = null;
let surface: SurfaceHandle | null = null;
let selectedTag: string | null = null;
let defaultTag: string | null = null;

const $ = (id: string) => document.getElementById(id)!;

function rebuild() {
    const asOf = live ? Date.now() : data.fetchedAt;
    const m = buildModel(data, asOf);
    model = m.rows.length >= 2 ? m : null;
    if (!model) {
        $('note').textContent = 'Not enough option quotes to build the surface right now.';
        return;
    }
    const grid = buildSurface(model);
    if (!grid) return;
    // the listed expiries change over time: repair a selection (or the
    // remembered default) whose expiry is no longer in the data
    if (!defaultTag || !model.rows.some((r) => r.tag === defaultTag)) {
        defaultTag = model.rows.reduce((b, r) => Math.abs(r.dteDays - 30) < Math.abs(b.dteDays - 30) ? r : b, model.rows[0]).tag;
    }
    if (selectedTag && !model.rows.some((r) => r.tag === selectedTag)) selectedTag = null;
    const sel = selectedTag ?? defaultTag;

    // table
    const tbody = $('tbody');
    tbody.innerHTML = '';
    for (const r of model.rows) {
        const tr = document.createElement('tr');
        if (r.tag === sel) tr.className = 'is-selected';
        const rrCls = r.rr25 < 0 ? 'neg' : 'pos';
        tr.innerHTML = `<td>${fmtExpiry(r.tag)}</td><td>${r.dteDays.toFixed(1)}</td><td>${r.atm.toFixed(1)}</td><td class="${rrCls}">${r.rr25.toFixed(1)}</td><td>${fmtNum(r.fwd)}</td>`;
        tr.addEventListener('click', () => { selectedTag = r.tag; rebuild(); });
        tbody.appendChild(tr);
    }

    // stats
    const oneM = model.rows.reduce((b, r) => Math.abs(r.dteDays - 30) < Math.abs(b.dteDays - 30) ? r : b, model.rows[0]);
    const long = model.rows[model.rows.length - 1];
    const term = long.atm - oneM.atm;
    const stats: [string, string][] = [
        ['BTC index', model.index.toLocaleString('en-US', { minimumFractionDigits: 2, maximumFractionDigits: 2 })],
        ['fwd 1M', fmtNum(oneM.fwd)],
        ['ATM 1M σ', `${oneM.atm.toFixed(2)}%`],
        ['25Δ RR 1M', oneM.rr25.toFixed(2)],
        ['term 10M-1M', term.toFixed(2)],
        ['options', `${fmtNum(model.totalOptions)} / ${fmtNum(model.usedOtm)} OTM`],
        [live ? 'updated' : 'snapshot', fmtClock(live ? Date.now() : data.fetchedAt)],
    ];
    $('stats').innerHTML = stats.map(([k, v]) => `<div><dt>${k}</dt><dd>${v}</dd></div>`).join('');

    // chart head + badge
    const selRow = model.rows.find((r) => r.tag === sel);
    $('chart-title').textContent = `BTC · σ(K,T) · ${grid.nx} × ${grid.ny} grid`;
    $('chart-sub').textContent = `25Δ skew ${oneM.rr25.toFixed(1)} · term ${term.toFixed(1)}${selRow ? ` · ${fmtExpiry(selRow.tag)} slice` : ''}`;
    const badge = $('badge');
    badge.textContent = live ? 'LIVE' : 'SNAPSHOT';
    badge.className = live ? 'badge is-live' : 'badge';

    // surface
    if (surface) surface.destroy();
    surface = createSurface($('canvas') as HTMLCanvasElement, grid, model.rows, () => selectedTag ?? defaultTag);
    surface.render();
    window.setTimeout(() => surface && surface.render(), 150);
    window.setTimeout(() => surface && surface.render(), 600);
}

function refresh() {
    const btn = $('refresh') as HTMLButtonElement;
    btn.disabled = true;
    btn.textContent = 'Refreshing…';
    fetchLive()
        .then((d) => {
            data = d;
            live = true;
            $('note').textContent = '';
        })
        .catch(() => {
            // live can already be true here (an earlier refresh succeeded): the
            // data is then the last live fetch, not the embedded snapshot, and
            // the note must say so.
            $('note').textContent = live
                ? `Deribit could not be reached, so this is the last live fetch from ${fmtClock(data.fetchedAt)}. Refresh retries.`
                : `Deribit could not be reached, so this is the embedded snapshot from ${fmtClock(data.fetchedAt)}. Refresh retries the live fetch.`;
        })
        .finally(() => {
            btn.disabled = false;
            btn.textContent = 'Refresh';
            rebuild();
        });
}

$('refresh').addEventListener('click', refresh);
rebuild();
refresh();
