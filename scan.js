// JalRekha "Scan here": scores a ~600 m square around any point, live on the phone.
// Terrain: AWS Terrarium elevation tiles (SRTM-based in India). Fractures: ISRO Bhuvan via a small CORS proxy.
window.JRScan = (() => {
  const PROXY = 'https://oxpviqztszugevtdvgki.supabase.co/functions/v1/jalrekha-bhuvan';
  const STEP = 0.0003, HALF = 10;               // 21 x 21 cells, ~33 m apart (~660 m square)
  const FR_PAD = 0.012;                          // look for fractures 1.3 km around
  const MLAT = 110574;
  const mlng = la => 111320 * Math.cos(la * Math.PI / 180);
  // Bhuvan groundwater prospects legend (line colour = expected yield; hatch direction = well depth)
  const CLS = [['>800 L/min',[179,0,255],1],['400–800 L/min',[77,84,255],.9],['200–400 L/min',[0,255,255],.8],['100–200 L/min',[0,255,0],.65],
    ['50–100 L/min',[255,255,77],.5],['30–50 L/min',[255,166,0],.35],['20–30 L/min',[165,42,42],.25],['10–20 L/min',[255,192,203],.15],
    ['Valley portions only (hills/plateaus)',[255,13,51],.1],['No yield',[255,0,0],0]];
  const DEP = ['<30 m','30–80 m','>80 m'];
  const inMH = (la, ln) => la > 15.6 && la < 22.1 && ln > 72.6 && ln < 80.9;

  async function img(url) {
    const r = await fetch(url); if (!r.ok) throw new Error('HTTP ' + r.status);
    const bm = await createImageBitmap(await r.blob());
    const c = document.createElement('canvas'); c.width = bm.width; c.height = bm.height;
    const g = c.getContext('2d', { willReadFrequently: true }); g.drawImage(bm, 0, 0);
    return { w: bm.width, h: bm.height, d: g.getImageData(0, 0, bm.width, bm.height).data, blob: url };
  }
  // --- elevation from Terrarium tiles at zoom 15 (~4.6 m pixels)
  const Z = 15;
  const tx = ln => (ln + 180) / 360 * 2 ** Z;
  const ty = la => { const r = la * Math.PI / 180; return (1 - Math.log(Math.tan(r) + 1 / Math.cos(r)) / Math.PI) / 2 * 2 ** Z; };
  async function elevGrid(lats, lngs) {
    const xs = lngs.map(tx), ys = lats.map(ty), tiles = {};
    for (const x of xs) for (const y of ys) tiles[`${Math.floor(x)}/${Math.floor(y)}`] = 1;
    const T = {};
    await Promise.all(Object.keys(tiles).map(async k => {
      T[k] = await img(`https://s3.amazonaws.com/elevation-tiles-prod/terrarium/${Z}/${k}.png`);
    }));
    const px = (x, y) => {           // elevation at fractional tile coords, mean of 3x3 pixels
      let s = 0, n = 0;
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
        const X = x * 256 + dx, Y = y * 256 + dy, t = T[`${Math.floor(X / 256)}/${Math.floor(Y / 256)}`];
        if (!t) continue;
        const i = ((Math.floor(Y) % 256) * 256 + (Math.floor(X) % 256)) * 4;
        s += t.d[i] * 256 + t.d[i + 1] + t.d[i + 2] / 256 - 32768; n++;
      }
      return n ? s / n : NaN;
    };
    return ys.map(y => xs.map(x => px(x, y)));
  }
  // --- helpers
  const blur = A => {                 // gaussian-ish smoothing (sigma ~1 cell)
    const k = [0.27, 0.46, 0.27], H = A.length, W = A[0].length;
    const p = (a, i, j) => a[Math.min(H - 1, Math.max(0, i))][Math.min(W - 1, Math.max(0, j))];
    const B = A.map((r, i) => r.map((_, j) => k[0] * p(A, i, j - 1) + k[1] * p(A, i, j) + k[2] * p(A, i, j + 1)));
    return B.map((r, i) => r.map((_, j) => k[0] * p(B, i - 1, j) + k[1] * p(B, i, j) + k[2] * p(B, i + 1, j)));
  };
  const norm = A => { const f = A.flat(), lo = Math.min(...f), hi = Math.max(...f); return A.map(r => r.map(v => (v - lo) / (hi - lo + 1e-9))); };

  async function run(la0, ln0, onStep) {
    const lats = [], lngs = [];
    for (let i = -HALF; i <= HALF; i++) { lats.push(la0 + i * STEP); lngs.push(ln0 + i * STEP); }
    const H = lats.length, W = lngs.length, dy = STEP * MLAT, dx = STEP * mlng(la0);
    onStep('Getting ground height…');
    const Zr = await elevGrid(lats, lngs);
    if (Zr.flat().some(v => !isFinite(v))) throw new Error('No height data here');
    const Zs = blur(Zr);
    // relative height (7x7 window)
    const tpi = Zs.map((r, i) => r.map((v, j) => {
      let s = 0, n = 0;
      for (let a = -3; a <= 3; a++) for (let b = -3; b <= 3; b++) { const ii = i + a, jj = j + b; if (ii >= 0 && jj >= 0 && ii < H && jj < W) { s += Zs[ii][jj]; n++; } }
      return v - s / n;
    }));
    // slope + D8 flow accumulation
    const slope = Zs.map((r, i) => r.map((v, j) => {
      const gx = (Zs[i][Math.min(W - 1, j + 1)] - Zs[i][Math.max(0, j - 1)]) / (2 * dx), gy = (Zs[Math.min(H - 1, i + 1)][j] - Zs[Math.max(0, i - 1)][j]) / (2 * dy);
      return Math.hypot(gx, gy);
    }));
    const acc = Zs.map(r => r.map(() => 1));
    const order = []; for (let i = 0; i < H; i++) for (let j = 0; j < W; j++) order.push([Zs[i][j], i, j]);
    order.sort((a, b) => b[0] - a[0]);
    for (const [, i, j] of order) {
      let best = null, bd = 0;
      for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) {
        if (!a && !b) continue; const ii = i + a, jj = j + b; if (ii < 0 || jj < 0 || ii >= H || jj >= W) continue;
        const d = (Zs[i][j] - Zs[ii][jj]) / Math.hypot(a * dy, b * dx); if (d > bd) { bd = d; best = [ii, jj]; }
      }
      if (best) acc[best[0]][best[1]] += acc[i][j];
    }
    const twi = acc.map((r, i) => r.map((v, j) => Math.log(v * dx / Math.max(slope[i][j], 0.005))));
    // fractures from Bhuvan
    let frPts = [], LD = null, frImg = null, frNote = '', dykes = [], ZN = null, DPc = null, DD = null;
    const fb = [ln0 - FR_PAD, la0 - FR_PAD, ln0 + FR_PAD, la0 + FR_PAD];
    if (inMH(la0, ln0)) {
      onStep('Getting ISRO Bhuvan fracture map…');
      try {
        const S = 512, im = await img(`${PROXY}?state=MH&kind=STRU1&size=${S}&bbox=${fb.join(',')}`);
        const pts = [], dk = [];
        const toLL = (x, y) => [fb[3] - (y + 0.5) / S * (fb[3] - fb[1]), fb[0] + (x + 0.5) / S * (fb[2] - fb[0])];
        for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) {
          const k = (y * S + x) * 4, r = im.d[k], g = im.d[k + 1], b = im.d[k + 2];
          if (im.d[k + 3] < 100) continue;
          if (r < 180 && r > g + 30 && r > b + 30) pts.push(toLL(x, y));
          else if (r > 200 && g < 90 && b < 90) dk.push(toLL(x, y));
        }
        dykes = dk;
        { const seen = new Set(), keep = []; const bb = [lats[0] - 0.003, lngs[0] - 0.003, lats[lats.length - 1] + 0.003, lngs[lngs.length - 1] + 0.003];
          for (const q of pts) { if (q[0] < bb[0] || q[0] > bb[2] || q[1] < bb[1] || q[1] > bb[3]) continue; const k = Math.round(q[0] * 1e4) + ',' + Math.round(q[1] * 1e4); if (seen.has(k)) continue; seen.add(k); keep.push([+q[0].toFixed(5), +q[1].toFixed(5)]); }
          frPts = keep; }
        const cv = document.createElement('canvas'); cv.width = S; cv.height = S; const cg = cv.getContext('2d'), od = cg.createImageData(S, S);
        for (let k = 0; k < S * S * 4; k += 4) { const r = im.d[k], g = im.d[k + 1], b = im.d[k + 2];
          if (im.d[k + 3] > 100 && r < 180 && r > g + 30 && r > b + 30) { od.data[k] = 255; od.data[k + 1] = 140; od.data[k + 2] = 0; od.data[k + 3] = 255; }
          else if (im.d[k + 3] > 100 && r > 200 && g < 90 && b < 90) { od.data[k] = 200; od.data[k + 1] = 0; od.data[k + 2] = 200; od.data[k + 3] = 255; } }
        cg.putImageData(od, 0, 0);
        frImg = { url: cv.toDataURL('image/png'), bounds: [[fb[1], fb[0]], [fb[3], fb[2]]] };
        LD = lats.map(la => lngs.map(ln => {
          let m = 1e9; for (const p of pts) { const d = Math.hypot((p[0] - la) * MLAT, (p[1] - ln) * mlng(la)); if (d < m) m = d; }
          return m;
        }));
        frNote = pts.length ? '' : 'No mapped fractures within 1.3 km.';
      } catch (e) { frNote = 'Bhuvan fracture map did not load (' + e.message + ').'; }
      onStep('Getting ISRO Bhuvan yield zones…');
      try {
        const S = 512, zb = [ln0 - 0.004, la0 - 0.004, ln0 + 0.004, la0 + 0.004];
        const zi = await img(`${PROXY}?state=MH&kind=LGEOM&size=${S}&bbox=${zb.join(',')}`);
        const near = new Int8Array(S * S).fill(-1);
        for (let p = 0; p < S * S; p++) { const k = p * 4, r = zi.d[k], g = zi.d[k + 1], b = zi.d[k + 2];
          if (zi.d[k + 3] < 100 || Math.max(r, g, b) - Math.min(r, g, b) < 25) continue;
          // match against each legend colour blended with white (thin hatch lines are anti-aliased)
          let bi = -1, bd = 22 * 22;
          CLS.forEach((c, i) => {
            const u = [255 - c[1][0], 255 - c[1][1], 255 - c[1][2]], w = [255 - r, 255 - g, 255 - b];
            const uu = u[0] * u[0] + u[1] * u[1] + u[2] * u[2]; if (!uu) return;
            const a = (w[0] * u[0] + w[1] * u[1] + w[2] * u[2]) / uu; if (a < 0.2 || a > 1.15) return;
            const d = (w[0] - a * u[0]) ** 2 + (w[1] - a * u[1]) ** 2 + (w[2] - a * u[2]) ** 2;
            if (d < bd) { bd = d; bi = i; }
          });
          near[p] = bi; }
        ZN = lats.map(() => lngs.map(() => -1)); DPc = lats.map(() => lngs.map(() => 1));
        lats.forEach((la, i) => lngs.forEach((ln, j) => {
          const cx = Math.floor((ln - zb[0]) / (zb[2] - zb[0]) * S), cy = Math.floor((zb[3] - la) / (zb[3] - zb[1]) * S), R = 9, cnt = new Array(CLS.length).fill(0);
          for (let y = cy - R; y <= cy + R; y++) for (let x = cx - R; x <= cx + R; x++) if (x >= 0 && y >= 0 && x < S && y < S && near[y * S + x] >= 0) cnt[near[y * S + x]]++;
          const best = cnt.indexOf(Math.max(...cnt)); if (cnt[best] === 0) return; ZN[i][j] = best;
          let h = 0, v = 0; const on = (x, y) => x >= 0 && y >= 0 && x < S && y < S && near[y * S + x] === best;
          for (let y = cy - R; y <= cy + R; y++) for (let x = cx - R; x <= cx + R; x++) if (on(x, y)) { if (on(x + 1, y)) h++; if (on(x, y + 1)) v++; }
          DPc[i][j] = h > 1.5 * v + 5 ? 0 : v > 1.5 * h + 5 ? 2 : 1;
        }));
      } catch (e) { frNote += ' Yield zones did not load.'; }
      if (dykes.length) DD = lats.map(la => lngs.map(ln => { let m = 1e9, mp = null; for (const p of dykes) { const d = Math.hypot((p[0] - la) * MLAT, (p[1] - ln) * mlng(la)); if (d < m) { m = d; mp = p; } } return [m, mp]; }));
    } else frNote = 'Bhuvan fracture data is only wired up for Maharashtra.';
    // score: same weights as the farm analysis
    const fLow = norm(tpi).map(r => r.map(v => 1 - v)), fTwi = norm(twi);
    // dyke: within 200 m, uphill side +8, downhill side -8 (dykes often dam groundwater on their uphill side)
    const dykeAdj = (i, j) => {
      if (!DD || DD[i][j][0] > 200) return 0;
      const p = DD[i][j][1], fi = Math.round((p[0] - lats[0]) / STEP), fj = Math.round((p[1] - lngs[0]) / STEP);
      const zd = (fi >= 0 && fj >= 0 && fi < H && fj < W) ? Zs[fi][fj] : null;
      return zd == null ? 0 : Zs[i][j] > zd + 0.5 ? 8 : Zs[i][j] < zd - 0.5 ? -8 : 0;
    };
    const score = lats.map((_, i) => lngs.map((_, j) => {
      const fl = LD ? Math.exp(-LD[i][j] / 150) : null, fz = ZN && ZN[i][j] >= 0 ? CLS[ZN[i][j]][2] : null;
      let s;
      if (fl == null) s = 100 * (0.55 * fLow[i][j] + 0.45 * fTwi[i][j]);
      else if (fz == null) s = 100 * (0.45 * fl + 0.30 * fLow[i][j] + 0.25 * fTwi[i][j]);
      else s = 100 * (0.40 * fl + 0.25 * fLow[i][j] + 0.20 * fTwi[i][j] + 0.15 * fz);
      return Math.max(0, Math.min(100, Math.round(s + dykeAdj(i, j))));
    }));
    // top 3 spots, at least 70 m apart, not on the outer ring of cells
    const cand = []; for (let i = 1; i < H - 1; i++) for (let j = 1; j < W - 1; j++) cand.push([score[i][j], i, j]);
    cand.sort((a, b) => b[0] - a[0]);
    const picks = [];
    for (const [s, i, j] of cand) {
      if (picks.every(p => Math.hypot((p.lat - lats[i]) * MLAT, (p.lng - lngs[j]) * mlng(la0)) > 70))
        picks.push({ lat: lats[i], lng: lngs[j], score: s, fracture_m: LD ? Math.round(LD[i][j]) : null, zone: ZN && ZN[i][j] >= 0 ? CLS[ZN[i][j]][0] : null, depth: DPc ? DEP[DPc[i][j]] : null });
      if (picks.length === 3) break;
    }
    return {
      id: Date.now(), center: [la0, ln0], when: new Date().toLocaleString(), frNote, frImg, frPts, hasFr: !!LD,
      grid: { lat0: lats[0], lng0: lngs[0], step: STEP, rows: H, cols: W, score,
        elev: Zs.map(r => r.map(v => +v.toFixed(1))), rel: tpi.map(r => r.map(v => +v.toFixed(1))), catch: acc, fr: LD && LD.map(r => r.map(Math.round)), zone: ZN, dep: DPc, dyke: DD && DD.map(r => r.map(v => Math.round(v[0]))) },
      zoneCls: CLS.map(c => c[0]), depCls: DEP, nDyke: dykes.length,
      picks
    };
  }
  return { run };
})();
