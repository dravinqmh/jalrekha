// JalRekha visual lab: five experimental views of the same farm data.
{
const J = window.JR, G = J.grid, ST = G.step;
const MLAT = 110574, MLNG = 111320 * Math.cos(19.01 * Math.PI / 180);
const latC = G.lat0 + ST * (G.rows - 1) / 2, lngC = G.lng0 + ST * (G.cols - 1) / 2;
const col = s => s >= 75 ? '#1565c0' : s >= 60 ? '#1b9e5a' : s >= 45 ? '#e0a100' : '#d64545';
const RAMP = [[0,[214,69,69]],[45,[224,161,0]],[60,[27,158,90]],[75,[21,101,192]],[100,[13,60,140]]];
const ramp = s => { s = Math.max(0, Math.min(100, s)); let k = 0; while (k < RAMP.length - 2 && s > RAMP[k + 1][0]) k++; const [a, ca] = RAMP[k], [b, cb] = RAMP[k + 1], t = (s - a) / (b - a); return ca.map((c, i) => Math.round(c + (cb[i] - c) * t)); };
const ZV = [1, .9, .8, .65, .5, .35, .25, .15, .1, 0];
const xy = (la, ln) => [(ln - lngC) * MLNG, (la - latC) * MLAT];           // metres east, north of centre
const ll = (x, y) => [latC + y / MLAT, lngC + x / MLNG];
function bil(A, la, ln) {
  const fi = (la - G.lat0) / ST, fj = (ln - G.lng0) / ST;
  if (fi < 0 || fj < 0 || fi > G.rows - 1 || fj > G.cols - 1) return null;
  const i = Math.min(Math.floor(fi), G.rows - 2), j = Math.min(Math.floor(fj), G.cols - 2), a = fi - i, b = fj - j;
  return A[i][j] * (1 - a) * (1 - b) + A[i + 1][j] * a * (1 - b) + A[i][j + 1] * (1 - a) * b + A[i + 1][j + 1] * a * b;
}
const SEG = []; J.lines.forEach(l => { for (let k = 0; k < l.length - 1; k++) SEG.push([xy(...l[k]), xy(...l[k + 1])]); });
function segD(p, a, b) { const dx = b[0] - a[0], dy = b[1] - a[1]; let t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy || 1); t = Math.max(0, Math.min(1, t)); return Math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy); }
const frD = (x, y, sx = 0, sy = 0) => { let m = 1e9; for (const [a, b] of SEG) m = Math.min(m, segD([x - sx, y - sy], a, b)); return m; };
const SPOTS = [
  { n: 'A', lat: J.picks[0].lat, lng: J.picks[0].lng, c: '#1565c0' },
  { n: 'B', lat: J.picks[1].lat, lng: J.picks[1].lng, c: '#00897b' },
  { n: 'C', lat: J.picks[2].lat, lng: J.picks[2].lng, c: '#e0a100' },
  { n: '3', lat: 19.0137, lng: 75.1381, c: '#8e24aa', lab: 'Scan pt 3' },
  { n: '81', lat: 19.0138, lng: 75.1374, c: '#d64545', lab: 'Score-81 pt' }];
// cell factors (fracture factor computed per run)
const R = G.rows, C = G.cols, CX = [], CY = [], fLow = [], fCat = [], fZone = [], inPlot = [];
const relF = G.rel.flat(), lcF = G.catch.flat().map(v => Math.log(v));
const nr = (v, a) => (v - Math.min(...a)) / (Math.max(...a) - Math.min(...a) + 1e-9);
const plotXY = J.plot.map(p => xy(...p));
const inside = (x, y) => { let c = false; for (let i = 0, j = plotXY.length - 1; i < plotXY.length; j = i++) { const [xi, yi] = plotXY[i], [xj, yj] = plotXY[j]; if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) c = !c; } return c; };
for (let i = 0; i < R; i++) for (let j = 0; j < C; j++) {
  const [x, y] = xy(G.lat0 + i * ST, G.lng0 + j * ST); CX.push(x); CY.push(y);
  fLow.push(1 - nr(G.rel[i][j], relF)); fCat.push(nr(Math.log(G.catch[i][j]), lcF));
  fZone.push(G.zone ? ZV[G.zone[i][j]] ?? .5 : .5); inPlot.push(inside(x, y));
}
const W0 = [.40, .25, .20, .15];
const cellOf = (la, ln) => Math.round((la - G.lat0) / ST) * C + Math.round((ln - G.lng0) / ST);
const randn = () => { let u = 0, v = 0; while (!u) u = Math.random(); while (!v) v = Math.random(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
function monteCarlo(sigma, runs = 600) {
  const hit = new Float32Array(R * C);
  for (let r = 0; r < runs; r++) {
    const sx = randn() * sigma * 0.7, sy = randn() * sigma * 0.7;
    let w = W0.map(v => v * Math.exp(randn() * 0.35)); const sw = w.reduce((a, b) => a + b); w = w.map(v => v / sw);
    const s = new Float32Array(R * C), inS = [];
    for (let k = 0; k < R * C; k++) { s[k] = w[0] * Math.exp(-frD(CX[k], CY[k], sx, sy) / 150) + w[1] * fLow[k] + w[2] * fCat[k] + w[3] * fZone[k]; if (inPlot[k]) inS.push(s[k]); }
    inS.sort((a, b) => b - a); const thr = inS[Math.max(0, Math.floor(inS.length * 0.1) - 1)];
    for (let k = 0; k < R * C; k++) if (s[k] >= thr) hit[k]++;
  }
  return Array.from(hit, v => v / runs);
}
let CERT = monteCarlo(60);

// ---------- tabs
const inited = {};
document.querySelectorAll('#tabs button').forEach(b => b.onclick = () => {
  document.querySelectorAll('#tabs button').forEach(x => x.classList.toggle('on', x === b));
  document.querySelectorAll('section').forEach(s => s.classList.toggle('on', s.id === b.dataset.t));
  init(b.dataset.t);
});
function init(t) { if (inited[t]) return; inited[t] = 1; ({ v3d: init3d, vsec: drawSec, vrad: drawRadar, vcer: drawCert, vsnd: initSound })[t](); }

// ---------- 1. 3D land
let three = null;
function init3d() {
  const el = document.getElementById('three'), Wd = el.clientWidth, Ht = el.clientHeight;
  const scene = new THREE.Scene();
  const cam = new THREE.PerspectiveCamera(42, Wd / Ht, 1, 5000); cam.position.set(380, 420, 520);
  const ren = new THREE.WebGLRenderer({ antialias: true, alpha: true }); ren.setPixelRatio(Math.min(devicePixelRatio, 2)); ren.setSize(Wd, Ht); el.appendChild(ren.domElement);
  scene.add(new THREE.HemisphereLight(0xffffff, 0x8899aa, 0.85)); const sun = new THREE.DirectionalLight(0xffffff, 0.7); sun.position.set(-300, 500, 200); scene.add(sun);
  const ctr = new THREE.OrbitControls(cam, ren.domElement); ctr.enableDamping = true; ctr.autoRotate = true; ctr.autoRotateSpeed = 0.8; ctr.maxPolarAngle = 1.45;
  const NX = 72, NY = 60, widthM = (C - 1) * ST * MLNG, depthM = (R - 1) * ST * MLAT, z0 = Math.min(...G.elev.flat());
  const geo = new THREE.PlaneGeometry(widthM, depthM, NX - 1, NY - 1); geo.rotateX(-Math.PI / 2);
  const cols = new Float32Array(NX * NY * 3), tmp = new THREE.Color();
  const group = new THREE.Group(); scene.add(group);
  const mesh = new THREE.Mesh(geo, new THREE.MeshLambertMaterial({ vertexColors: true, side: THREE.DoubleSide })); scene.add(mesh);
  const hAt = (la, ln, ex) => ((bil(G.elev, la, ln) ?? z0) - z0) * ex;
  function build(ex) {
    const pos = geo.attributes.position;
    for (let k = 0; k < pos.count; k++) {
      const x = pos.getX(k), z = pos.getZ(k), [la, ln] = ll(x, -z);
      pos.setY(k, hAt(la, ln, ex));
      const rgb = ramp(bil(G.score, la, ln) ?? 0); cols[k * 3] = rgb[0] / 255; cols[k * 3 + 1] = rgb[1] / 255; cols[k * 3 + 2] = rgb[2] / 255;
    }
    pos.needsUpdate = true; geo.setAttribute('color', new THREE.BufferAttribute(cols, 3)); geo.computeVertexNormals();
    group.clear();
    const along = (pts, step) => { const out = []; for (let k = 0; k < pts.length - 1; k++) { const [a, b] = [pts[k], pts[k + 1]], d = Math.hypot(b[0] - a[0], b[1] - a[1]), n = Math.max(1, Math.ceil(d / step)); for (let t = 0; t <= n; t++) out.push([a[0] + (b[0] - a[0]) * t / n, a[1] + (b[1] - a[1]) * t / n]); } return out; };
    const tube = (ptsXY, color, r) => {
      const v = along(ptsXY, 8).filter(([x, y]) => Math.abs(x) <= widthM / 2 && Math.abs(y) <= depthM / 2).map(([x, y]) => { const [la, ln] = ll(x, y); return new THREE.Vector3(x, hAt(la, ln, ex) + 2.5, -y); });
      if (v.length < 2) return; group.add(new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(v), v.length * 2, r, 6, false), new THREE.MeshLambertMaterial({ color })));
    };
    J.lines.forEach(l => tube(l.map(p => xy(...p)), 0xff8c00, 3));
    tube(plotXY.concat([plotXY[0]]), 0xffffff, 1.6);
    SPOTS.forEach(s => {
      const [x, y] = xy(s.lat, s.lng), h = hAt(s.lat, s.lng, ex);
      const beam = new THREE.Mesh(new THREE.CylinderGeometry(3, 3, 60, 12), new THREE.MeshLambertMaterial({ color: s.c })); beam.position.set(x, h + 30, -y); group.add(beam);
      const cv = document.createElement('canvas'); cv.width = 256; cv.height = 96; const g = cv.getContext('2d');
      g.fillStyle = s.c; g.beginPath(); g.roundRect ? g.roundRect(4, 8, 248, 80, 18) : g.rect(4, 8, 248, 80); g.fill();
      g.fillStyle = '#fff'; g.font = 'bold 44px sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(s.lab || 'Spot ' + s.n, 128, 50);
      const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: new THREE.CanvasTexture(cv), depthTest: false })); sp.scale.set(64, 24, 1); sp.position.set(x, h + 78, -y); group.add(sp);
    });
  }
  build(12);
  const ex = document.getElementById('exag'); ex.oninput = () => { document.getElementById('exagV').textContent = ex.value + '×'; build(+ex.value); };
  const sp = document.getElementById('spin'); sp.onclick = () => { ctr.autoRotate = !ctr.autoRotate; sp.textContent = 'Auto-turn: ' + (ctr.autoRotate ? 'on' : 'off'); };
  ren.domElement.addEventListener('pointerdown', () => { ctr.autoRotate = false; sp.textContent = 'Auto-turn: off'; });
  const ro = new ResizeObserver(() => { const w = el.clientWidth, h = el.clientHeight; if (!w || !h) return; cam.aspect = w / h; cam.updateProjectionMatrix(); ren.setSize(w, h); }); ro.observe(el);
  const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches; if (reduce) ctr.autoRotate = false;
  (function loop() { requestAnimationFrame(loop); ctr.update(); ren.render(scene, cam); })();
  three = { ren };
}

// ---------- 2. Underground slice
const SVGNS = 'http://www.w3.org/2000/svg';
const el = (tag, at, txt) => { const e = document.createElementNS(SVGNS, tag); for (const k in at) e.setAttribute(k, at[k]); if (txt != null) e.textContent = txt; return e; };
function drawSec() {
  const svg = document.getElementById('sec'); svg.innerHTML = '';
  const mode = document.getElementById('secLine').value;
  const A = xy(SPOTS[0].lat, SPOTS[0].lng), B = xy(SPOTS[1].lat, SPOTS[1].lng);
  let near = SEG[0], nd = 1e9; for (const s of SEG) { const d = segD(A, s[0], s[1]); if (d < nd) { nd = d; near = s; } }
  let u = [near[1][0] - near[0][0], near[1][1] - near[0][1]]; const un = Math.hypot(...u); u = [u[0] / un, u[1] / un];
  let p0, p1;
  if (mode === 'x') { const v = [-u[1], u[0]]; const s = v[1] < 0 ? -1 : 1; p0 = [A[0] - 260 * v[0] * s, A[1] - 260 * v[1] * s]; p1 = [A[0] + 260 * v[0] * s, A[1] + 260 * v[1] * s]; }
  else { const d = [A[0] - B[0], A[1] - B[1]], L = Math.hypot(...d), e = [d[0] / L, d[1] / L]; p0 = [B[0] - 90 * e[0], B[1] - 90 * e[1]]; p1 = [A[0] + 90 * e[0], A[1] + 90 * e[1]]; }
  const Ltot = Math.hypot(p1[0] - p0[0], p1[1] - p0[1]), N = 140, prof = [];
  for (let k = 0; k <= N; k++) { const t = k / N, x = p0[0] + (p1[0] - p0[0]) * t, y = p0[1] + (p1[1] - p0[1]) * t, [la, ln] = ll(x, y), z = bil(G.elev, la, ln); prof.push({ d: t * Ltot, x, y, z, fr: frD(x, y) }); }
  const ok = prof.filter(p => p.z != null), zmin = Math.min(...ok.map(p => p.z)) - 1, zmax = Math.max(...ok.map(p => p.z)) + 1;
  const X = d => 70 + d / Ltot * 600, Ys = z => 150 - (z - zmin) / (zmax - zmin) * 120, Yd = ft => 190 + ft / 520 * 340;
  // layers (schematic)
  const L = [[0, 16, '#c9a27e', 'Soil + weathered rock'], [16, 130, '#a7a7a7', 'Massive basalt (dry)'], [130, 175, '#58b4d6', 'Flow top: likely water'], [175, 245, '#a7a7a7', ''],
    [245, 290, '#7fc6e0', 'Flow top: likely water'], [290, 400, '#a7a7a7', 'Massive basalt'], [400, 430, '#b9dcea', 'Deeper flow top (possible)'], [430, 520, '#a7a7a7', '']];
  L.forEach(([a, b, c, t]) => { svg.appendChild(el('rect', { x: 70, y: Yd(a), width: 600, height: Yd(b) - Yd(a), fill: c })); if (t) svg.appendChild(el('text', { x: 78, y: (Yd(a) + Yd(b)) / 2 + 4, 'font-size': 12, fill: '#10202a' }, t)); });
  // fracture zone
  if (mode === 'x') {
    const pk = prof.reduce((m, p) => p.fr < m.fr ? p : m, prof[0]);
    svg.appendChild(el('rect', { x: X(Math.max(0, pk.d - 100)), y: 190, width: X(Math.min(Ltot, pk.d + 100)) - X(Math.max(0, pk.d - 100)), height: 340, fill: '#0b3d4f', 'fill-opacity': .08 }));
    const pat = el('pattern', { id: 'fx', width: 8, height: 8, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(70)' }); pat.appendChild(el('rect', { width: 3, height: 8, fill: '#0b3d4f' }));
    const defs = el('defs'); defs.appendChild(pat); svg.appendChild(defs);
    svg.appendChild(el('rect', { x: X(pk.d) - 9, y: 190, width: 18, height: 340, fill: 'url(#fx)', 'fill-opacity': .75 }));
    svg.appendChild(el('text', { x: X(pk.d) + 14, y: 520, 'font-size': 12, 'font-weight': 700, fill: '#0b3d4f' }, 'Mapped fracture (shaded band = ±100 m)'));
  } else svg.appendChild(el('text', { x: 370, y: 520, 'font-size': 12, 'font-weight': 700, fill: '#0b3d4f', 'text-anchor': 'middle' }, 'This whole slice runs along the fracture'));
  // surface
  let dPath = ''; ok.forEach((p, k) => dPath += (k ? 'L' : 'M') + X(p.d).toFixed(1) + ',' + Ys(p.z).toFixed(1));
  svg.appendChild(el('path', { d: dPath + `L${X(ok[ok.length - 1].d)},170L${X(ok[0].d)},170Z`, fill: '#d9c6a5' }));
  svg.appendChild(el('path', { d: dPath, fill: 'none', stroke: '#6d4c2f', 'stroke-width': 2.5 }));
  svg.appendChild(el('text', { x: 70, y: 16, 'font-size': 13, 'font-weight': 700 }, `Ground surface (height stretched) · ${Math.round(zmax - zmin)} m rise over ${Math.round(Ltot)} m`));
  [zmin + 1, zmax - 1].forEach(z => svg.appendChild(el('text', { x: 64, y: Ys(z) + 4, 'font-size': 11, 'text-anchor': 'end', fill: '#5b6b75' }, Math.round(z * 3.28084) + ' ft')));
  // depth axis
  [0, 100, 200, 300, 400, 500].forEach(ft => { svg.appendChild(el('line', { x1: 66, x2: 70, y1: Yd(ft), y2: Yd(ft), stroke: '#10202a' })); svg.appendChild(el('text', { x: 62, y: Yd(ft) + 4, 'font-size': 11, 'text-anchor': 'end' }, ft + ' ft')); });
  svg.appendChild(el('text', { x: 70, y: 184, 'font-size': 13, 'font-weight': 700 }, 'Underground (schematic, to scale in feet)'));
  // spots on the line + bore at A
  SPOTS.slice(0, 3).forEach(s => {
    const P = xy(s.lat, s.lng); let best = null, bd = 1e9; prof.forEach(p => { const d = Math.hypot(p.x - P[0], p.y - P[1]); if (d < bd) { bd = d; best = p; } });
    if (bd > 45 || best.z == null) return;
    const x = X(best.d);
    if (s.n === 'A' || (mode === 'a' && s.n === 'B')) {
      svg.appendChild(el('rect', { x: x - 4, y: 190, width: 8, height: Yd(450) - 190, fill: '#fff', stroke: '#10202a', 'stroke-width': 1.5 }));
      svg.appendChild(el('rect', { x: x - 4, y: Yd(300), width: 8, height: Yd(450) - Yd(300), fill: '#19b3c6' }));
    }
    svg.appendChild(el('circle', { cx: x, cy: Ys(best.z), r: 11, fill: '#fff', stroke: s.c, 'stroke-width': 3 }));
    svg.appendChild(el('text', { x, y: Ys(best.z) + 4.5, 'font-size': 12, 'font-weight': 800, 'text-anchor': 'middle' }, s.n));
  });
  // depth brackets
  const br = (a, b, x, t, c) => { svg.appendChild(el('path', { d: `M${x},${Yd(a)}h6V${Yd(b)}h-6`, fill: 'none', stroke: c, 'stroke-width': 2.5 })); svg.appendChild(el('text', { x: x + 6, y: Yd(a) - 5, 'font-size': 11, 'text-anchor': 'end', fill: c, 'font-weight': 700, stroke: '#fff', 'stroke-width': 3, 'paint-order': 'stroke' }, t)); };
  br(100, 260, 660, 'Bhuvan wells 100–260 ft', '#0b3d4f'); br(130, 330, 630, 'CGWB first water 130–330 ft', '#1565c0'); br(300, 450, 600, 'Drill to 300–450 ft', '#00897b');
  svg.appendChild(el('text', { x: 70, y: 550, 'font-size': 11, fill: '#5b6b75' }, mode === 'x' ? 'SSW ←' : 'B side (WNW) ←'));
  svg.appendChild(el('text', { x: 670, y: 550, 'font-size': 11, fill: '#5b6b75', 'text-anchor': 'end' }, mode === 'x' ? '→ NNE' : '→ A side (ESE)'));
}
document.getElementById('secLine').onchange = drawSec;

// ---------- 3. Radar
function factorsAt(s) {
  const k = cellOf(s.lat, s.lng), [x, y] = xy(s.lat, s.lng);
  return { fr: Math.exp(-frD(x, y) / 150), low: fLow[k], cat: fCat[k], zone: fZone[k], cert: CERT[k], score: Math.round(bil(G.score, s.lat, s.lng)), dist: Math.round(frD(x, y)) };
}
function drawRadar() {
  const svg = document.getElementById('rad'); svg.innerHTML = '';
  const ax = [['fr', 'Fracture closeness'], ['low', 'Low ground'], ['cat', 'Rain catchment'], ['zone', 'Bhuvan yield'], ['cert', 'Certainty']];
  const cx = 350, cy = 260, Rr = 175, ang = k => -Math.PI / 2 + k * 2 * Math.PI / ax.length, P = (k, v) => [cx + Math.cos(ang(k)) * Rr * v, cy + Math.sin(ang(k)) * Rr * v];
  [.25, .5, .75, 1].forEach(v => svg.appendChild(el('polygon', { points: ax.map((_, k) => P(k, v).join(',')).join(' '), fill: 'none', stroke: '#cfd8dc' })));
  ax.forEach(([, t], k) => { const [x, y] = P(k, 1); svg.appendChild(el('line', { x1: cx, y1: cy, x2: x, y2: y, stroke: '#cfd8dc' })); const [tx, ty] = P(k, 1.16); svg.appendChild(el('text', { x: tx, y: ty + 4, 'font-size': 14, 'font-weight': 700, 'text-anchor': Math.abs(tx - cx) < 20 ? 'middle' : tx > cx ? 'start' : 'end' }, t)); });
  const rows = [];
  SPOTS.forEach(s => {
    const f = factorsAt(s);
    svg.appendChild(el('polygon', { points: ax.map(([key], k) => P(k, Math.max(.03, f[key])).join(',')).join(' '), fill: s.c, 'fill-opacity': s.n.length > 1 || s.n === '3' ? .06 : .16, stroke: s.c, 'stroke-width': s.n.length > 1 || s.n === '3' ? 2 : 3, 'stroke-dasharray': s.n.length > 1 || s.n === '3' ? '6 4' : '' }));
    rows.push(`<tr><td><b style="color:${s.c}">${s.lab || 'Spot ' + s.n}</b></td><td>${f.score}</td><td>${f.dist} m</td><td>${Math.round(f.cert * 100)}%</td><td>${inside(...xy(s.lat, s.lng)) ? 'Yes' : 'No'}</td></tr>`);
  });
  document.getElementById('radT').innerHTML = '<tr><th>Point</th><th>Score</th><th>To fracture</th><th>Certainty</th><th>Your land</th></tr>' + rows.join('');
}

// ---------- shared 2D map renderer
function mapCanvas(cv, valueColor, extra) {
  const g = cv.getContext('2d'), Wc = cv.width, Hc = cv.height, wm = C * ST * MLNG, hm = R * ST * MLAT, sc = Math.min(Wc / wm, Hc / hm);
  const ox = (Wc - wm * sc) / 2, oy = (Hc - hm * sc) / 2;
  const P = (la, ln) => [ox + ((ln - G.lng0) / ST + .5) * ST * MLNG * sc, oy + hm * sc - ((la - G.lat0) / ST + .5) * ST * MLAT * sc];
  g.clearRect(0, 0, Wc, Hc);
  const cw = ST * MLNG * sc + 1, ch = ST * MLAT * sc + 1;
  for (let i = 0; i < R; i++) for (let j = 0; j < C; j++) { const [x, y] = P(G.lat0 + i * ST, G.lng0 + j * ST); g.fillStyle = valueColor(i * C + j, i, j); g.fillRect(x - cw / 2, y - ch / 2, cw, ch); }
  g.lineWidth = 3; g.strokeStyle = '#ff8c00'; g.setLineDash([10, 6]);
  J.lines.forEach(l => { g.beginPath(); l.forEach((p, k) => { const [x, y] = P(...p); k ? g.lineTo(x, y) : g.moveTo(x, y); }); g.stroke(); });
  g.setLineDash([5, 5]); g.strokeStyle = '#fff'; g.lineWidth = 2.5; g.beginPath(); J.plot.forEach((p, k) => { const [x, y] = P(...p); k ? g.lineTo(x, y) : g.moveTo(x, y); }); g.closePath(); g.stroke(); g.setLineDash([]);
  SPOTS.forEach(s => { const [x, y] = P(s.lat, s.lng); g.fillStyle = '#fff'; g.strokeStyle = s.c; g.lineWidth = 3; g.beginPath(); g.arc(x, y, 14, 0, 7); g.fill(); g.stroke(); g.fillStyle = '#10202a'; g.font = 'bold 13px sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(s.n, x, y + 1); });
  if (extra) extra(g, P);
  return { toLL: (px, py) => [G.lat0 + ((oy + hm * sc - py) / (ST * MLAT * sc) - .5) * ST, G.lng0 + ((px - ox) / (ST * MLNG * sc) - .5) * ST] };
}

// ---------- 4. Certainty
const magma = v => { const st = [[246, 208, 160], [235, 120, 110], [194, 64, 122], [110, 30, 110], [43, 10, 61]]; const t = Math.max(0, Math.min(.999, v)) * (st.length - 1), i = Math.floor(t), f = t - i, a = st[i], b = st[i + 1]; return `rgb(${a.map((c, k) => Math.round(c + (b[k] - c) * f)).join(',')})`; };
function drawCert() {
  mapCanvas(document.getElementById('cer'), k => CERT[k] < 0.02 ? '#eef2f3' : magma(CERT[k]));
  document.getElementById('cerT').innerHTML = '<tr><th>Point</th><th>Stays in top 10%</th><th>Score</th></tr>' +
    SPOTS.map(s => { const f = factorsAt(s); return `<tr><td><b style="color:${s.c}">${s.lab || 'Spot ' + s.n}</b></td><td>${Math.round(f.cert * 100)}% of runs</td><td>${f.score}</td></tr>`; }).join('');
}
const sig = document.getElementById('sig'); sig.oninput = () => document.getElementById('sigV').textContent = '±' + sig.value + ' m';
document.getElementById('rerun').onclick = () => { const b = document.getElementById('rerun'); b.textContent = 'Running…'; setTimeout(() => { CERT = monteCarlo(+sig.value); drawCert(); inited.vrad && drawRadar(); b.textContent = 'Run 600 times'; }, 30); };

// ---------- 5. Sound
let actx = null, cur = null, timer = null, mapS = null;
function tick() {
  if (cur == null || !actx) { timer = setTimeout(tick, 200); return; }
  const o = actx.createOscillator(), gn = actx.createGain(), t = actx.currentTime;
  o.frequency.value = 260 + cur * 9; o.type = 'square'; gn.gain.setValueAtTime(0.0001, t); gn.gain.exponentialRampToValueAtTime(0.25, t + 0.005); gn.gain.exponentialRampToValueAtTime(0.0001, t + 0.05);
  o.connect(gn).connect(actx.destination); o.start(t); o.stop(t + 0.06);
  if (navigator.vibrate && cur >= 60) navigator.vibrate(cur >= 75 ? 25 : 12);
  timer = setTimeout(tick, Math.max(70, 1200 - cur * 13));
}
function initSound() {
  const cv = document.getElementById('snd');
  const past = s => `rgb(${ramp(s).map(c => Math.round(c * .6 + 255 * .4)).join(',')})`;
  mapS = mapCanvas(cv, (k, i, j) => past(G.score[i][j]));
  const at = e => { const r = cv.getBoundingClientRect(), px = (e.clientX - r.left) * cv.width / r.width, py = (e.clientY - r.top) * cv.height / r.height, [la, ln] = mapS.toLL(px, py), s = bil(G.score, la, ln);
    cur = s; document.getElementById('sndV').textContent = s == null ? 'Outside the data' : `Score ${Math.round(s)} – ${s >= 75 ? 'fast, high clicks' : s >= 60 ? 'steady clicks' : 'slow, low clicks'}`;
    mapCanvas(cv, (k, i, j) => past(G.score[i][j]), g => { g.strokeStyle = '#10202a'; g.lineWidth = 2; g.beginPath(); g.arc(px, py, 18, 0, 7); g.stroke(); }); };
  cv.addEventListener('pointerdown', e => { cv.setPointerCapture(e.pointerId); at(e); });
  cv.addEventListener('pointermove', e => { if (e.buttons || e.pointerType === 'touch') at(e); });
  const btn = document.getElementById('sndOn');
  btn.onclick = () => {
    if (timer) { clearTimeout(timer); timer = null; btn.textContent = 'Start sound'; return; }
    try { actx = actx || new (window.AudioContext || window.webkitAudioContext)(); actx.resume(); } catch (e) { document.getElementById('sndV').textContent = 'Sound is not available here.'; return; }
    btn.textContent = 'Stop sound'; tick();
  };
}
init('v3d');
}
