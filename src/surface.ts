// Canvas 3D renderer for the vol surface. Framework-free: usable on any page.
// import { createSurface } from './surface'; then call render() after data changes.
import { SurfaceGrid, ExpiryRow, viridis } from './volmath';

export interface SurfaceHandle {
    render: () => void;
    destroy: () => void;
}

const TENOR_TICKS: { days: number; label: string }[] = [
    { days: 7, label: '1W' }, { days: 14, label: '2W' }, { days: 30, label: '1M' },
    { days: 61, label: '2M' }, { days: 91, label: '3M' }, { days: 182, label: '6M' },
    { days: 305, label: '10M' },
];
const STRIKE_TICKS = [0.7, 0.85, 1.0, 1.15, 1.3];

export function createSurface(
    canvas: HTMLCanvasElement,
    grid: SurfaceGrid,
    rows: ExpiryRow[],
    getSelectedTag: () => string | null,
): SurfaceHandle {
    const view = { az: 0.62, el: 0.52 };
    let drag: { x: number; y: number } | null = null;
    let hover: { i: number; j: number } | null = null;
    let sx = new Float32Array(0);
    let sy = new Float32Array(0);
    let dead = false;

    const tMin = grid.tDays[0];
    const tMax = grid.tDays[grid.tDays.length - 1];
    const yOf = (days: number): number => {
        const f = (Math.log(days / 365) - Math.log(tMin / 365)) / (Math.log(tMax / 365) - Math.log(tMin / 365));
        return -1 + 2 * Math.min(1, Math.max(0, f));
    };
    const xOf = (frac: number): number => (frac - 1.0) / 0.3;
    const sorted = Array.from(grid.z).sort((a, b) => a - b);
    const p03 = sorted[Math.floor(sorted.length * 0.03)];
    const p97 = sorted[Math.min(sorted.length - 1, Math.floor(sorted.length * 0.97))];
    const zLo = Math.floor((p03 - 2) / 5) * 5;
    const zHi = Math.ceil((p97 + 2) / 5) * 5;
    const zClip = (iv: number): number => Math.min(zHi, Math.max(zLo, iv));
    const zOf = (iv: number): number => -1 + (2 * (zClip(iv) - zLo)) / (zHi - zLo);

    const nearestRow = (days: number): number => {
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
        const ctx = canvas.getContext('2d');
        if (!ctx) return;
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        ctx.clearRect(0, 0, W, H);

        const { az, el } = view;
        const cosA = Math.cos(az), sinA = Math.sin(az);
        const cosE = Math.cos(el), sinE = Math.sin(el);
        const scale = Math.min(W, H) * 0.34;
        const cx = W * 0.47, cy = H * 0.56;
        const project = (X: number, Y: number, Z: number): [number, number, number] => {
            const x1 = X * cosA + Y * sinA;
            const y1 = -X * sinA + Y * cosA;
            const y2 = y1 * cosE - Z * sinE;
            const z2 = y1 * sinE + Z * cosE;
            const persp = 1 / (1 - z2 * 0.22);
            return [cx + x1 * scale * persp, cy - y2 * scale * persp, z2];
        };

        const { nx, ny, z } = grid;
        const n = nx * ny;
        if (sx.length !== n) { sx = new Float32Array(n); sy = new Float32Array(n); }
        const depth = new Float32Array(n);
        for (let j = 0; j < ny; j++) {
            const Y = yOf(grid.tDays[j]);
            for (let i = 0; i < nx; i++) {
                const idx = j * nx + i;
                const [px, py, pz] = project(xOf(grid.xFrac[i]), Y, zOf(z[idx]));
                sx[idx] = px; sy[idx] = py; depth[idx] = pz;
            }
        }

        ctx.lineWidth = 1;
        ctx.strokeStyle = 'rgba(230,233,234,0.22)';
        const corner = (X: number, Y: number, Z: number) => project(X, Y, Z);
        const line = (a: [number, number, number], b: [number, number, number]) => {
            ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke();
        };
        const f1 = corner(-1, -1, -1), f2 = corner(1, -1, -1), f3 = corner(1, 1, -1), f4 = corner(-1, 1, -1);
        ctx.beginPath(); ctx.moveTo(f1[0], f1[1]); ctx.lineTo(f2[0], f2[1]); ctx.lineTo(f3[0], f3[1]); ctx.lineTo(f4[0], f4[1]); ctx.closePath(); ctx.stroke();
        for (const [X, Y] of [[-1, -1], [1, -1], [1, 1], [-1, 1]] as [number, number][]) {
            line(corner(X, Y, -1), corner(X, Y, 1));
        }
        ctx.strokeStyle = 'rgba(230,233,234,0.12)';
        const t1 = corner(-1, -1, 1), t2 = corner(1, -1, 1), t3 = corner(1, 1, 1), t4 = corner(-1, 1, 1);
        ctx.beginPath(); ctx.moveTo(t1[0], t1[1]); ctx.lineTo(t2[0], t2[1]); ctx.lineTo(t3[0], t3[1]); ctx.lineTo(t4[0], t4[1]); ctx.closePath(); ctx.stroke();
        ctx.strokeStyle = 'rgba(230,233,234,0.08)';
        for (const f of STRIKE_TICKS) line(corner(xOf(f), -1, -1), corner(xOf(f), 1, -1));
        for (const t of TENOR_TICKS) {
            if (t.days < tMin || t.days > tMax) continue;
            line(corner(-1, yOf(t.days), -1), corner(1, yOf(t.days), -1));
        }

        const quads: { d: number; j: number; i: number }[] = [];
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
            ctx.strokeStyle = 'rgba(10,12,13,0.35)';
            ctx.lineWidth = 0.5;
            ctx.stroke();
        }

        const selectedTag = getSelectedTag();
        if (selectedTag) {
            const row = rows.find((r) => r.tag === selectedTag);
            if (row) {
                ctx.strokeStyle = '#c9f24b';
                ctx.lineWidth = 2.5;
                ctx.beginPath();
                for (let i = 0; i < nx; i++) {
                    const idx = nearestRow(row.dteDays) * nx + i;
                    if (i === 0) ctx.moveTo(sx[idx], sy[idx] - 1.5); else ctx.lineTo(sx[idx], sy[idx] - 1.5);
                }
                ctx.stroke();
            }
        }

        ctx.strokeStyle = '#c9f24b';
        ctx.lineWidth = 1.5;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        grid.atm.forEach((p, idx) => {
            const [px, py] = project(xOf(p.xFrac), yOf(p.tDays), zOf(p.z));
            if (idx === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
        });
        ctx.stroke();
        ctx.setLineDash([]);
        for (const p of grid.atm) {
            const [px, py] = project(xOf(p.xFrac), yOf(p.tDays), zOf(p.z));
            ctx.fillStyle = '#c9f24b';
            ctx.beginPath(); ctx.arc(px, py, 2.4, 0, Math.PI * 2); ctx.fill();
        }
        const oneM = grid.atm.reduce((best, p) => Math.abs(p.tDays - 30) < Math.abs(best.tDays - 30) ? p : best, grid.atm[0]);
        if (oneM) {
            const [px, py] = project(xOf(oneM.xFrac), yOf(oneM.tDays), zOf(oneM.z));
            ctx.font = '600 11px ui-monospace, SFMono-Regular, Menlo, monospace';
            const label = `ATM 1M σ ${oneM.z.toFixed(1)}%`;
            const tw = ctx.measureText(label).width;
            ctx.fillStyle = 'rgba(14,17,19,0.88)';
            ctx.strokeStyle = 'rgba(201,242,75,0.6)';
            ctx.lineWidth = 1;
            const bx = Math.min(Math.max(6, px - tw / 2 - 7), W - tw - 20);
            const by = Math.max(8, py - 34);
            ctx.beginPath(); ctx.rect(bx, by, tw + 14, 20); ctx.fill(); ctx.stroke();
            ctx.fillStyle = '#c9f24b';
            ctx.fillText(label, bx + 7, by + 14);
        }

        ctx.font = '10px ui-monospace, SFMono-Regular, Menlo, monospace';
        ctx.fillStyle = 'rgba(230,233,234,0.75)';
        for (const f of STRIKE_TICKS) {
            const [px, py] = corner(xOf(f), -1.06, -1);
            ctx.textAlign = 'center';
            ctx.fillText(`${Math.round(f * 100)}%`, px, py + 14);
        }
        const [sxAxis, syAxis] = corner(0, -1.06, -1);
        ctx.textAlign = 'center';
        ctx.fillStyle = 'rgba(230,233,234,0.9)';
        ctx.fillText('STRIKE K/S', sxAxis, syAxis + 30);
        ctx.textAlign = 'left';
        ctx.font = '10px ui-monospace, SFMono-Regular, Menlo, monospace';
        for (const t of TENOR_TICKS) {
            if (t.days < tMin || t.days > tMax) continue;
            const [px, py] = corner(1.04, yOf(t.days), -1);
            ctx.fillStyle = 'rgba(230,233,234,0.75)';
            ctx.fillText(t.label, px + 6, py + 3);
        }
        const [txAxis, tyAxis] = corner(1.04, 0, -1);
        ctx.fillStyle = 'rgba(230,233,234,0.9)';
        ctx.fillText('TENOR', txAxis + 6, tyAxis - 18);
        ctx.textAlign = 'right';
        const ivStep = zHi - zLo > 60 ? 20 : 10;
        for (let v = Math.ceil(zLo / ivStep) * ivStep; v <= zHi; v += ivStep) {
            const [px, py] = corner(-1.02, 1.02, zOf(v));
            ctx.fillStyle = 'rgba(230,233,234,0.75)';
            ctx.fillText(`${v}%`, px - 6, py + 3);
        }
        const [ivx, ivy] = corner(-1.02, 1.02, 1);
        ctx.fillStyle = 'rgba(230,233,234,0.9)';
        ctx.fillText('IV σ', ivx - 6, ivy - 10);
        ctx.textAlign = 'left';

        const cbX = W - 26, cbY0 = 30, cbH = H - 110;
        const steps = 48;
        for (let s = 0; s < steps; s++) {
            const f = s / (steps - 1);
            ctx.fillStyle = viridis(1 - f);
            ctx.fillRect(cbX, cbY0 + (cbH * s) / steps, 10, cbH / steps + 1);
        }
        ctx.strokeStyle = 'rgba(230,233,234,0.35)';
        ctx.lineWidth = 1;
        ctx.strokeRect(cbX, cbY0, 10, cbH);
        ctx.fillStyle = 'rgba(230,233,234,0.75)';
        ctx.font = '10px ui-monospace, SFMono-Regular, Menlo, monospace';
        ctx.textAlign = 'right';
        ctx.fillText(`${Math.round(zHi)}+`, cbX - 5, cbY0 + 8);
        ctx.fillText(`${Math.round(zLo)}`, cbX - 5, cbY0 + cbH);
        ctx.textAlign = 'left';

        if (hover) {
            const idx = hover.j * nx + hover.i;
            const px = sx[idx], py = sy[idx];
            ctx.strokeStyle = '#e6e9ea';
            ctx.lineWidth = 1.5;
            ctx.beginPath(); ctx.arc(px, py, 5, 0, Math.PI * 2); ctx.stroke();
            const frac = grid.xFrac[hover.i];
            const days = grid.tDays[hover.j];
            const iv = z[idx];
            ctx.font = '600 11px ui-monospace, SFMono-Regular, Menlo, monospace';
            const l1 = `K/S ${(frac * 100).toFixed(1)}% · ${days < 20 ? days.toFixed(1) : Math.round(days)}D`;
            const l2 = `σ ${iv.toFixed(2)}%`;
            const tw = Math.max(ctx.measureText(l1).width, ctx.measureText(l2).width);
            let bx = px + 12, by = py - 44;
            if (bx + tw + 16 > W) bx = px - tw - 28;
            if (by < 6) by = py + 12;
            ctx.fillStyle = 'rgba(14,17,19,0.92)';
            ctx.strokeStyle = 'rgba(230,233,234,0.4)';
            ctx.lineWidth = 1;
            ctx.beginPath(); ctx.rect(bx, by, tw + 16, 36); ctx.fill(); ctx.stroke();
            ctx.fillStyle = '#e6e9ea';
            ctx.fillText(l1, bx + 8, by + 14);
            ctx.fillStyle = '#c9f24b';
            ctx.fillText(l2, bx + 8, by + 29);
        }
    };

    const onDown = (e: PointerEvent) => {
        drag = { x: e.clientX, y: e.clientY };
        canvas.setPointerCapture(e.pointerId);
    };
    const onUp = (e: PointerEvent) => {
        drag = null;
        try { canvas.releasePointerCapture(e.pointerId); } catch { /* released */ }
    };
    const onMove = (e: PointerEvent) => {
        if (drag) {
            view.az += (e.clientX - drag.x) * 0.006;
            view.el = Math.min(1.25, Math.max(0.15, view.el + (e.clientY - drag.y) * 0.005));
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
            if (d < bestD) { bestD = d; best = idx; }
        }
        hover = best >= 0 ? { i: best % grid.nx, j: Math.floor(best / grid.nx) } : null;
        render();
    };
    const onLeave = () => { hover = null; drag = null; render(); };

    canvas.addEventListener('pointerdown', onDown);
    canvas.addEventListener('pointerup', onUp);
    canvas.addEventListener('pointermove', onMove);
    canvas.addEventListener('pointerleave', onLeave);
    const ro = new ResizeObserver(render);
    if (canvas.parentElement) ro.observe(canvas.parentElement);

    return {
        render,
        destroy: () => {
            dead = true;
            ro.disconnect();
            canvas.removeEventListener('pointerdown', onDown);
            canvas.removeEventListener('pointerup', onUp);
            canvas.removeEventListener('pointermove', onMove);
            canvas.removeEventListener('pointerleave', onLeave);
        },
    };
}
