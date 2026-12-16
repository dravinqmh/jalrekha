// JalRekha visual lab: five experimental views of the same farm data.
{
const J = window.JR, G = J.grid, ST = G.step;
const MLAT = 110574, MLNG = 111320 * Math.cos((G.lat0 + G.step * G.rows / 2) * Math.PI / 180);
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
const FRP = (J.frPts || []).map(p => xy(...p)); FRP.forEach(p => SEG.push([p, p]));
const NOFR = SEG.length === 0;
// direction of the nearest fracture at point P (unit vector, metres east/north)
function frDir(P) {
  if (J.lines.length) { let near = null, nd = 1e9; for (const g of SEG) { if (g[0] === g[1]) continue; const d = segD(P, g[0], g[1]); if (d < nd) { nd = d; near = g; } }
    if (near) { const u = [near[1][0] - near[0][0], near[1][1] - near[0][1]], n = Math.hypot(...u); return [u[0] / n, u[1] / n]; } }
  let pts = FRP.filter(q => Math.hypot(q[0] - P[0], q[1] - P[1]) < 150);
  if (pts.length < 3 && FRP.length) { const c = FRP.slice().sort((a, b) => Math.hypot(a[0] - P[0], a[1] - P[1]) - Math.hypot(b[0] - P[0], b[1] - P[1])); pts = c.slice(0, 25); }
  if (pts.length < 3) return [0, 1];
  const mx = pts.reduce((a, q) => a + q[0], 0) / pts.length, my = pts.reduce((a, q) => a + q[1], 0) / pts.length;
  let sxx = 0, syy = 0, sxy = 0; pts.forEach(q => { const dx = q[0] - mx, dy = q[1] - my; sxx += dx * dx; syy += dy * dy; sxy += dx * dy; });
  const th = 0.5 * Math.atan2(2 * sxy, sxx - syy); return [Math.cos(th), Math.sin(th)];
}
const frDraw = (g, P) => { if (!J.frPts) return; g.fillStyle = '#ff8c00'; J.frPts.forEach(p => { const [x, y] = P(...p); g.fillRect(x - 2, y - 2, 4, 4); }); };
function segD(p, a, b) { const dx = b[0] - a[0], dy = b[1] - a[1]; let t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy || 1); t = Math.max(0, Math.min(1, t)); return Math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy); }
const frD = (x, y, sx = 0, sy = 0) => { if (NOFR) return 2000; let m = 1e9; for (const [a, b] of SEG) m = Math.min(m, segD([x - sx, y - sy], a, b)); return m; };
const SPOTS = J.isScan
  ? J.picks.slice(0, 3).map((p, k) => ({ n: String(k + 1), lat: p.lat, lng: p.lng, c: ['#1565c0', '#00897b', '#e0a100'][k], lab: 'Spot ' + (k + 1) }))
  : [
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
if (J.isScan) {
  const h = document.querySelector('#vsec h2'); if (h) h.textContent = 'What lies under spot 1';
  const o = document.querySelectorAll('#secLine option'); if (o[0]) o[0].textContent = NOFR ? 'North–south through spot 1 (no mapped fracture)' : 'Across the fracture through spot 1'; if (o[1]) o[1].textContent = 'From spot 2 to spot 1';
  document.querySelectorAll('.lead').forEach(e => { e.innerHTML = e.innerHTML.replace('If A stays near the top', 'If spot 1 stays near the top'); });
}

// ---------- tabs
const inited = {};
document.querySelectorAll('#tabs button').forEach(b => b.onclick = () => {
  document.querySelectorAll('#tabs button').forEach(x => x.classList.toggle('on', x === b));
  document.querySelectorAll('section').forEach(s => s.classList.toggle('on', s.id === b.dataset.t));
  init(b.dataset.t);
});
function init(t) { if (inited[t]) return; inited[t] = 1; ({ v3d: init3d, vsec: drawSec, vrad: drawRadar, vcer: drawCert, vsnd: initSound, vwt: initWt, vrain: initRain, vgw: initGW, vgreen: initGreen, vdrill: initDrill, vrep: initReport, var: initAR })[t](); }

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
    if (FRP.length) { const pg = new THREE.BufferGeometry(), arr = [];
      FRP.forEach(([x, y]) => { if (Math.abs(x) > widthM / 2 || Math.abs(y) > depthM / 2) return; const [la, ln] = ll(x, y); arr.push(x, hAt(la, ln, ex) + 3, -y); });
      pg.setAttribute('position', new THREE.Float32BufferAttribute(arr, 3)); group.add(new THREE.Points(pg, new THREE.PointsMaterial({ color: 0xff8c00, size: 7 }))); }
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
  const relief = Math.max(...G.elev.flat()) - Math.min(...G.elev.flat()), ex0 = Math.max(2, Math.min(30, Math.round(100 / Math.max(relief, 1))));
  const lead = document.querySelector('#v3d .lead'); if (lead) lead.textContent = `Drag to turn, pinch to zoom. Height is stretched so the ${Math.round(relief)} m rise is visible. Blue is strongest; orange ${J.isScan ? 'dots are' : 'line is'} the mapped fracture.`;
  document.getElementById('exag').value = ex0; document.getElementById('exagV').textContent = ex0 + '×';
  build(ex0);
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
  let u = frDir(A);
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
  J.lines.forEach(l => { g.beginPath(); l.forEach((p, k) => { const [x, y] = P(...p); k ? g.lineTo(x, y) : g.moveTo(x, y); }); g.stroke(); }); frDraw(g, P);
  g.setLineDash([5, 5]); g.strokeStyle = '#fff'; g.lineWidth = 2.5; g.beginPath(); J.plot.forEach((p, k) => { const [x, y] = P(...p); k ? g.lineTo(x, y) : g.moveTo(x, y); }); g.closePath(); g.stroke(); g.setLineDash([]);
  SPOTS.forEach(s => { const [x, y] = P(s.lat, s.lng); g.fillStyle = '#fff'; g.strokeStyle = s.c; g.lineWidth = 3; g.beginPath(); g.arc(x, y, 14, 0, 7); g.fill(); g.stroke(); g.fillStyle = '#10202a'; g.font = 'bold 13px sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(s.n, x, y + 1); });
  if (extra) extra(g, P);
  return { P, toLL: (px, py) => [G.lat0 + ((oy + hm * sc - py) / (ST * MLAT * sc) - .5) * ST, G.lng0 + ((px - ox) / (ST * MLNG * sc) - .5) * ST] };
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

// ---------- helpers shared by the new views
const rgbS = a => `rgb(${a.join(',')})`;
const frCell = CX.map((x, k) => Math.exp(-frD(x, CY[k]) / 150));
const bearingTo = (la1, ln1, la2, ln2) => (Math.atan2((ln2 - ln1) * MLNG, (la2 - la1) * MLAT) * 180 / Math.PI + 360) % 360;
const distM = (la1, ln1, la2, ln2) => Math.hypot((ln2 - ln1) * MLNG, (la2 - la1) * MLAT);
const dirName = b => ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'][Math.round(b / 45) % 8];
const spotName = s => s.lab || 'Spot ' + s.n;
function fillSpotSelect(id) { const sel = document.getElementById(id); sel.innerHTML = SPOTS.map((s, i) => `<option value="${i}">${spotName(s)}</option>`).join(''); return sel; }

// ---------- 6. Weight playground
let WT = [40, 25, 20, 15];
const FAC = ['Fracture', 'Low ground', 'Rain catchment', 'Bhuvan yield'];
function scoreW(w) { const t = w.reduce((a, b) => a + b, 0) || 1; return CX.map((_, k) => 100 * (w[0] * frCell[k] + w[1] * fLow[k] + w[2] * fCat[k] + w[3] * fZone[k]) / t); }
function drawWt() {
  const sc = scoreW(WT); mapCanvas(document.getElementById('wtc'), k => rgbS(ramp(sc[k])));
  const plotSc = sc.filter((_, k) => inPlot[k]);
  const rows = SPOTS.map(s => { const v = sc[cellOf(s.lat, s.lng)], pct = Math.round(100 * plotSc.filter(x => x < v).length / plotSc.length); return { s, v, pct }; }).sort((a, b) => b.v - a.v);
  document.getElementById('wtT').innerHTML = '<tr><th>Rank</th><th>Point</th><th>Score</th><th>Better than</th></tr>' +
    rows.map((r, i) => `<tr><td>${i + 1}</td><td><b style="color:${r.s.c}">${spotName(r.s)}</b>${inside(...xy(r.s.lat, r.s.lng)) ? '' : ' <span class="note">(not your land)</span>'}</td><td>${Math.round(r.v)}</td><td>${r.pct}% of your plot</td></tr>`).join('');
}
function initWt() {
  const box = document.getElementById('wtS');
  box.innerHTML = FAC.map((f, i) => `<div class="wt"><label for="w${i}">${f}</label><input id="w${i}" type="range" min="0" max="100" value="${WT[i]}"><b id="wv${i}"></b></div>`).join('');
  const upd = () => { const t = WT.reduce((a, b) => a + b, 0) || 1; WT.forEach((w, i) => document.getElementById('wv' + i).textContent = Math.round(100 * w / t) + '%'); drawWt(); };
  FAC.forEach((_, i) => document.getElementById('w' + i).oninput = e => { WT[i] = +e.target.value; upd(); });
  document.getElementById('wtReset').onclick = () => { WT = [40, 25, 20, 15]; FAC.forEach((_, i) => document.getElementById('w' + i).value = WT[i]); upd(); };
  upd();
}

// ---------- 7. Rain flow
function initRain() {
  const cv = document.getElementById('rainc'), g = cv.getContext('2d');
  const base = document.createElement('canvas'); base.width = cv.width; base.height = cv.height;
  const past = s => `rgb(${ramp(s).map(c => Math.round(c * .45 + 255 * .55)).join(',')})`;
  const M = mapCanvas(base, (k, i, j) => past(G.score[i][j]));
  const E = G.elev, gx = [], gy = [];
  for (let i = 0; i < R; i++) { gx.push([]); gy.push([]); for (let j = 0; j < C; j++) {
    gx[i].push((E[i][Math.min(C - 1, j + 1)] - E[i][Math.max(0, j - 1)]) / ((Math.min(C - 1, j + 1) - Math.max(0, j - 1)) * ST * MLNG));
    gy[i].push((E[Math.min(R - 1, i + 1)][j] - E[Math.max(0, i - 1)][j]) / ((Math.min(R - 1, i + 1) - Math.max(0, i - 1)) * ST * MLAT)); } }
  const pool = new Float32Array(R * C); let parts = [], running = false, frames = 0, anim = null;
  const spawn = () => ({ i: Math.random() * (R - 1), j: Math.random() * (C - 1), life: 0, tr: [] });
  function step() {
    g.drawImage(base, 0, 0);
    // pools
    for (let i = 0; i < R; i++) for (let j = 0; j < C; j++) { const v = pool[i * C + j]; if (v < 2) continue; const [x, y] = M.P(G.lat0 + i * ST, G.lng0 + j * ST);
      g.fillStyle = `rgba(0,110,220,${Math.min(.75, .15 + v / 400)})`; g.beginPath(); g.arc(x, y, Math.min(26, 3 + Math.sqrt(v) * 1.2), 0, 7); g.fill(); }
    g.lineWidth = 1.4; g.strokeStyle = 'rgba(10,90,200,.55)';
    for (const p of parts) {
      const la = G.lat0 + p.i * ST, ln = G.lng0 + p.j * ST, ax = bil(gx, la, ln), ay = bil(gy, la, ln);
      const m = Math.hypot(ax ?? 0, ay ?? 0);
      if (ax == null || m < 0.0015 || p.life > 400) { const ci = Math.round(p.i), cj = Math.round(p.j); if (ci >= 0 && cj >= 0 && ci < R && cj < C) pool[ci * C + cj]++; Object.assign(p, spawn()); continue; }
      p.j -= ax / m * 0.06 + (Math.random() - .5) * 0.01; p.i -= ay / m * 0.06 + (Math.random() - .5) * 0.01; p.life++;
      if (p.i < 0 || p.j < 0 || p.i > R - 1 || p.j > C - 1) { Object.assign(p, spawn()); continue; }
      const [x, y] = M.P(G.lat0 + p.i * ST, G.lng0 + p.j * ST); p.tr.push([x, y]); if (p.tr.length > 7) p.tr.shift();
      if (p.tr.length > 1) { g.beginPath(); g.moveTo(...p.tr[0]); p.tr.forEach(q => g.lineTo(...q)); g.stroke(); }
    }
    // spots on top
    SPOTS.forEach(s => { const [x, y] = M.P(s.lat, s.lng); g.fillStyle = '#fff'; g.strokeStyle = s.c; g.lineWidth = 3; g.beginPath(); g.arc(x, y, 14, 0, 7); g.fill(); g.stroke(); g.fillStyle = '#10202a'; g.font = 'bold 13px sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(s.n, x, y + 1); });
    frames++; document.getElementById('rainV').textContent = running ? `${Math.round(frames / 6)} s of rain` : '';
    if (running && frames < 1500) anim = requestAnimationFrame(step); else stop();
  }
  const btn = document.getElementById('rainGo');
  function stop() { running = false; cancelAnimationFrame(anim); btn.textContent = 'Make it rain'; }
  btn.onclick = () => { if (running) { stop(); return; } running = true; btn.textContent = 'Stop rain'; frames = 0; parts = Array.from({ length: 900 }, spawn); step(); };
  document.getElementById('rainClr').onclick = () => { pool.fill(0); if (!running) { g.drawImage(base, 0, 0); } };
  g.drawImage(base, 0, 0);
  if (matchMedia('(prefers-reduced-motion: reduce)').matches) { parts = Array.from({ length: 900 }, spawn); running = true; for (let k = 0; k < 400; k++) { for (const p of parts) { const la = G.lat0 + p.i * ST, ln = G.lng0 + p.j * ST, ax = bil(gx, la, ln), ay = bil(gy, la, ln), m = Math.hypot(ax ?? 0, ay ?? 0); if (ax == null || m < .0015) { const ci = Math.round(p.i), cj = Math.round(p.j); if (ci >= 0 && cj >= 0 && ci < R && cj < C) pool[ci * C + cj]++; Object.assign(p, spawn()); continue; } p.j -= ax / m * .06; p.i -= ay / m * .06; if (p.i < 0 || p.j < 0 || p.i > R - 1 || p.j > C - 1) Object.assign(p, spawn()); } } running = false; parts = []; step(); }
}

// ---------- 8. Drill simulator
const LAY = [[0, 16, '#c9a27e', 'Soil + weathered rock', 'w'], [16, 130, '#a7a7a7', 'Massive basalt', ''], [130, 175, '#58b4d6', 'Flow top 1 (porous)', 'f1'], [175, 245, '#a7a7a7', 'Massive basalt', ''],
  [245, 290, '#7fc6e0', 'Flow top 2 (porous)', 'f2'], [290, 400, '#a7a7a7', 'Massive basalt', ''], [400, 430, '#b9dcea', 'Flow top 3 (deeper)', 'f3'], [430, 550, '#a7a7a7', 'Massive basalt', '']];
function drillModel(s) {
  const f = factorsAt(s), sc = f.score / 100;
  let q = Math.min(.6, Math.max(.08, .08 + .4 * sc)); if (f.dist < 50) q = Math.min(.65, q * 1.15);
  const p = { w: .08, f1: q, f2: q * .9, f3: q * .6 };
  const curve = d => 1 - LAY.reduce((acc, [a, b, , , k]) => { if (!k) return acc; const frac = Math.max(0, Math.min(1, (d - a) / (b - a))); return acc * (1 - p[k] * frac); }, 1);
  return { curve, f };
}
function logsCurve(s) {
  let L = []; try { L = JSON.parse(localStorage.getItem('jalrekha.logs.v1') || '[]'); } catch (e) { }
  L = L.filter(o => distM(s.lat, s.lng, +o.lat, +o.lng) < 1500 && (o.water || o.depth));
  if (L.length < 3) return null;
  return { n: L.length, curve: d => L.filter(o => o.water && +o.water <= d).length / L.length };
}

// ---------- Underground flow
function gwField(pull) {
  // smooth the ground heavily (~120 m), flatten it (water table is a subdued copy of the land)
  const E = G.elev, sig = 4, rad = 10, K = []; for (let d = -rad; d <= rad; d++) K.push(Math.exp(-d * d / (2 * sig * sig)));
  const blur = (A, alongJ) => A.map((r, i) => r.map((_, j) => { let s = 0, w = 0; for (let d = -rad; d <= rad; d++) { const ii = alongJ ? i : i + d, jj = alongJ ? j + d : j; if (ii < 0 || jj < 0 || ii >= R || jj >= C) continue; s += A[ii][jj] * K[d + rad]; w += K[d + rad]; } return s / w; }));
  const Zs = blur(blur(E, true), false), zm = Zs.flat().reduce((a, b) => a + b) / (R * C);
  const Hd = Zs.map(r => r.map(v => zm + 0.6 * (v - zm)));
  const dx = ST * MLNG, dy = ST * MLAT, V = [];
  for (let i = 0; i < R; i++) { V.push([]); for (let j = 0; j < C; j++) {
    const i0 = Math.max(0, i - 1), i1 = Math.min(R - 1, i + 1), j0 = Math.max(0, j - 1), j1 = Math.min(C - 1, j + 1);
    let vx = -(Hd[i][j1] - Hd[i][j0]) / ((j1 - j0) * dx), vy = -(Hd[i1][j] - Hd[i0][j]) / ((i1 - i0) * dy);
    const x = CX[i * C + j], y = CY[i * C + j];
    if (!NOFR && pull > 0) { const d = frD(x, y); if (d < 250) { const u = frDir([x, y]), a = vx * u[0] + vy * u[1], k = pull * Math.exp(-d / 80); vx += k * a * u[0]; vy += k * a * u[1]; } }
    V[i].push([vx, vy]);
  } }
  return { V, Hd };
}
function wellsFit() {
  let L = []; try { L = JSON.parse(localStorage.getItem('jalrekha.logs.v1') || '[]'); } catch (e) { }
  const W = L.filter(o => o.swl !== '' && o.swl != null && !isNaN(+o.swl)).map(o => ({ o, z: bil(G.elev, +o.lat, +o.lng) })).filter(w => w.z != null);
  if (W.length < 3) return { n: W.length };
  const P = W.map(w => { const [x, y] = xy(+w.o.lat, +w.o.lng); return [x, y, w.z - (+w.o.swl) * 0.3048]; });
  // least-squares plane h = a + b x + c y
  let S = [[0,0,0],[0,0,0],[0,0,0]], T = [0,0,0];
  P.forEach(([x, y, h]) => { const r = [1, x, y]; for (let a = 0; a < 3; a++) { T[a] += r[a] * h; for (let b = 0; b < 3; b++) S[a][b] += r[a] * r[b]; } });
  const det = m => m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
  const D = det(S); if (Math.abs(D) < 1e-6) return { n: W.length, bad: true };
  const sol = [0, 1, 2].map(k => det(S.map((r, i) => r.map((v, j) => j === k ? T[i] : v))) / D);
  const gx = -sol[1], gy = -sol[2], g = Math.hypot(gx, gy);
  return { n: W.length, gx, gy, grad: g, pts: W };
}
const brgOf = (vx, vy) => (Math.atan2(vx, vy) * 180 / Math.PI + 360) % 360;
function initGW() {
  const cv = document.getElementById('gwc'), sl = document.getElementById('gwF');
  const draw = () => {
    const pull = +sl.value; document.getElementById('gwFv').textContent = pull + '×';
    const { V } = gwField(pull), fit = wellsFit();
    const mags = V.flat().map(v => Math.hypot(...v)), mmax = Math.max(...mags) || 1;
    mapCanvas(cv, (k, i, j) => rgbS(ramp(G.score[i][j]).map(c => Math.round(c * .45 + 255 * .55))), (g, P) => {
      // arrows every 2nd cell
      for (let i = 1; i < R; i += 2) for (let j = 1; j < C; j += 2) {
        const [vx, vy] = V[i][j], m = Math.hypot(vx, vy); if (m < 1e-9) continue;
        const [x, y] = P(G.lat0 + i * ST, G.lng0 + j * ST), Lp = 10 + 16 * Math.min(1, m / mmax), ux = vx / m, uy = -vy / m;
        const t = Math.min(1, m / mmax); g.strokeStyle = g.fillStyle = `rgb(${Math.round(40 - 30 * t)},${Math.round(110 - 40 * t)},${Math.round(200 + 40 * t)})`; g.lineWidth = 2.5;
        g.beginPath(); g.moveTo(x - ux * Lp / 2, y - uy * Lp / 2); g.lineTo(x + ux * Lp / 2, y + uy * Lp / 2); g.stroke();
        const hx = x + ux * Lp / 2, hy = y + uy * Lp / 2; g.beginPath(); g.moveTo(hx, hy); g.lineTo(hx - ux * 8 - uy * 5, hy - uy * 8 + ux * 5); g.lineTo(hx - ux * 8 + uy * 5, hy - uy * 8 - ux * 5); g.closePath(); g.fill();
      }
      // upstream trace from each spot
      SPOTS.forEach(s => {
        let la = s.lat, ln = s.lng; g.strokeStyle = s.c; g.lineWidth = 3; g.setLineDash([7, 5]); g.beginPath(); let [px, py] = P(la, ln); g.moveTo(px, py);
        for (let k = 0; k < 120; k++) {
          const fi = (la - G.lat0) / ST, fj = (ln - G.lng0) / ST; if (fi < 0 || fj < 0 || fi > R - 1 || fj > C - 1) break;
          const v = V[Math.round(fi)][Math.round(fj)], m = Math.hypot(...v); if (m < 1e-9) break;
          la -= v[1] / m * 8 / MLAT; ln -= v[0] / m * 8 / MLNG; [px, py] = P(la, ln); g.lineTo(px, py);
        }
        g.stroke(); g.setLineDash([]);
      });
      // logged wells and measured direction
      if (fit.pts) fit.pts.forEach(w => { const [x, y] = P(+w.o.lat, +w.o.lng); g.fillStyle = '#10202a'; g.beginPath(); g.arc(x, y, 7, 0, 7); g.fill(); });
      if (fit.grad) { const m = Math.hypot(fit.gx, fit.gy), ux = fit.gx / m, uy = -fit.gy / m, x = cv.width - 80, y = 80;
        g.fillStyle = '#fff'; g.beginPath(); g.arc(x, y, 52, 0, 7); g.fill(); g.strokeStyle = g.fillStyle = '#10202a'; g.lineWidth = 6;
        g.beginPath(); g.moveTo(x - ux * 36, y - uy * 36); g.lineTo(x + ux * 30, y + uy * 30); g.stroke();
        g.beginPath(); g.moveTo(x + ux * 42, y + uy * 42); g.lineTo(x + ux * 22 - uy * 12, y + uy * 22 + ux * 12); g.lineTo(x + ux * 22 + uy * 12, y + uy * 22 - ux * 12); g.closePath(); g.fill();
        g.font = 'bold 13px sans-serif'; g.textAlign = 'center'; g.fillText('Measured', x, y + 70); }
      g.fillStyle = '#10202a'; g.font = 'bold 15px sans-serif'; g.textAlign = 'left'; g.fillText('N ↑', 14, 22);
    });
    // summary
    const avg = V.flat().reduce((a, v) => [a[0] + v[0], a[1] + v[1]], [0, 0]), b = brgOf(...avg);
    const spotTxt = SPOTS.slice(0, 3).map(s => { const fi = Math.round((s.lat - G.lat0) / ST), fj = Math.round((s.lng - G.lng0) / ST); const v = V[Math.min(R - 1, Math.max(0, fi))][Math.min(C - 1, Math.max(0, fj))]; return `${spotName(s)}: towards ${dirName(Math.round(brgOf(...v)))}`; }).join(' · ');
    let t = `<b>Estimated general flow: towards the ${dirName(Math.round(b))} (${Math.round(b)}°).</b> ${spotTxt}.<br>`;
    if (fit.grad) { const mb = brgOf(fit.gx, fit.gy), diff = Math.abs(((mb - b + 540) % 360) - 180);
      t += `<b>Measured from ${fit.n} logged wells: towards the ${dirName(Math.round(mb))} (${Math.round(mb)}°), water table falls about ${(fit.grad * 1000).toFixed(1)} m per km.</b> ${diff < 45 ? 'This agrees with the estimate.' : 'This differs from the estimate by ' + Math.round(diff) + '°; trust the measured direction.'}`; }
    else t += `For a measured direction, log at least 3 wells within this map with <i>water level now (not pumping)</i>, measured on the same morning. ${fit.n ? fit.n + ' so far.' : ''}`;
    t += '<br>The estimate assumes groundwater follows the land slope, which is usually true in Deccan basalt but not always. Pumping nearby can reverse flow locally in summer.';
    document.getElementById('gwOut').innerHTML = t;
  };
  sl.oninput = draw; draw();
}


// ---------- Summer green check (Sentinel-2 NDVI, Earth Search / AWS open data)
function loadGT() { return window.GeoTIFF ? Promise.resolve() : new Promise((ok, no) => { const sc = document.createElement('script'); sc.src = 'vendor/geotiff.js'; sc.onload = ok; sc.onerror = no; document.head.appendChild(sc); }); }
function utm43(lat, lon) { const a = 6378137, f = 1 / 298.257223563, k0 = 0.9996, e2 = f * (2 - f), ep2 = e2 / (1 - e2), l0 = 75 * Math.PI / 180, ph = lat * Math.PI / 180, la = lon * Math.PI / 180,
  N = a / Math.sqrt(1 - e2 * Math.sin(ph) ** 2), T = Math.tan(ph) ** 2, C2 = ep2 * Math.cos(ph) ** 2, A = Math.cos(ph) * (la - l0),
  M = a * ((1 - e2 / 4 - 3 * e2 * e2 / 64 - 5 * e2 ** 3 / 256) * ph - (3 * e2 / 8 + 3 * e2 * e2 / 32 + 45 * e2 ** 3 / 1024) * Math.sin(2 * ph) + (15 * e2 * e2 / 256 + 45 * e2 ** 3 / 1024) * Math.sin(4 * ph) - (35 * e2 ** 3 / 3072) * Math.sin(6 * ph));
  return [k0 * N * (A + (1 - T + C2) * A ** 3 / 6 + (5 - 18 * T + T * T + 72 * C2 - 58 * ep2) * A ** 5 / 120) + 500000,
    k0 * (M + N * Math.tan(ph) * (A * A / 2 + (5 - T + 9 * C2 + 4 * C2 * C2) * A ** 4 / 24 + (61 - 58 * T + T * T + 600 * C2 - 330 * ep2) * A ** 6 / 720))]; }
function greenBox() { const pad = J.isScan ? 0.003 : 0.008, s = G.lat0 - pad, w = G.lng0 - pad, n = G.lat0 + (R - 1) * ST + pad, e = G.lng0 + (C - 1) * ST + pad; return { s, w, n, e }; }
const gKey = () => 'jalrekha.green.' + (J.isScan ? new URLSearchParams(location.search).get('scan') : 'farm') + '.' + document.getElementById('gnSeason').value;
async function runGreen() {
  const st = document.getElementById('gnStat'), btn = document.getElementById('gnRun'), months = document.getElementById('gnSeason').value.split(',').map(Number);
  btn.disabled = true; const say = t => st.textContent = t;
  try {
    await loadGT(); const B = greenBox();
    say('Finding clear satellite images…');
    let url = `https://earth-search.aws.element84.com/v1/search?collections=sentinel-2-l2a&bbox=${B.w},${B.s},${B.e},${B.n}&limit=200`, F = [];
    for (let k = 0; k < 10 && url; k++) { const j = await fetch(url).then(r => r.json()); F.push(...j.features); url = (j.links || []).find(l => l.rel === 'next')?.href; }
    const seen = new Set(), SC = [];
    F.filter(f => f.properties['eo:cloud_cover'] < 10 && months.includes(+f.properties.datetime.slice(5, 7)) && f.assets.red && f.assets.nir && f.assets.scl)
      .sort((a, b) => a.properties.datetime < b.properties.datetime ? -1 : 1)
      .forEach(f => { const d = f.properties.datetime.slice(0, 10); if (seen.has(d)) return; seen.add(d); SC.push(f); });
    if (!SC.length) throw new Error('no clear images found');
    const [x0, y0] = utm43(B.s, B.w), [x1, y1] = utm43(B.n, B.e), bb = [Math.min(x0, x1), Math.min(y0, y1), Math.max(x0, x1), Math.max(y0, y1)];
    const W = Math.round((bb[2] - bb[0]) / 20), H = Math.round((bb[3] - bb[1]) / 20), NP = W * H;
    const sumA = new Float32Array(NP), cnt = new Uint16Array(NP), top = new Uint16Array(NP), sumN = new Float32Array(NP), byYear = {};
    let done = 0, used = 0, mb = 0;
    const one = async f => {
      const p = f.properties, base = parseFloat(p['s2:processing_baseline'] || '0'), off = (base >= 4 && p['earthsearch:boa_offset_applied'] !== true) ? 1000 : 0;
      const rd = async (href, rs) => { const t = await GeoTIFF.fromUrl(href, { allowFullFile: false }); return (await t.readRasters({ bbox: bb, width: W, height: H, resampleMethod: rs, interleave: false }))[0]; };
      const [r, n, sc] = await Promise.all([rd(f.assets.red.href, 'bilinear'), rd(f.assets.nir.href, 'bilinear'), rd(f.assets.scl.href, 'nearest')]);
      const nd = new Float32Array(NP).fill(NaN), vals = [];
      for (let k = 0; k < NP; k++) { const c = sc[k]; if (!(c === 4 || c === 5 || c === 6 || c === 7)) continue; const R0 = r[k] - off, N0 = n[k] - off; if (R0 <= 0 || N0 <= 0) continue; const v = (N0 - R0) / (N0 + R0); nd[k] = v; vals.push(v); }
      if (vals.length < NP * 0.6) return; // too cloudy over the farm
      vals.sort((a, b) => a - b); const med = vals[vals.length >> 1], p85 = vals[Math.floor(vals.length * 0.85)], y = p.datetime.slice(0, 4);
      for (let k = 0; k < NP; k++) { const v = nd[k]; if (isNaN(v)) continue; sumA[k] += v - med; sumN[k] += v; cnt[k]++; if (v >= p85) top[k]++; }
      (byYear[y] = byYear[y] || []).push({ nd, med }); used++;
    };
    const q = SC.slice(); const worker = async () => { while (q.length) { const f = q.shift(); try { await one(f); } catch (e) { } done++; say(`Reading satellite images: ${done} of ${SC.length} (${used} clear over the farm)…`); } };
    await Promise.all([worker(), worker(), worker()]);
    if (used < 3) throw new Error('too few clear images');
    // per-pixel results on the 20 m grid
    const px = new Array(NP);
    for (let i = 0; i < H; i++) for (let j = 0; j < W; j++) { const k = i * W + j;
      const ux = bb[0] + (j + .5) * 20, uy = bb[3] - (i + .5) * 20, la = B.s + (B.n - B.s) * (uy - bb[1]) / (bb[3] - bb[1]), ln = B.w + (B.e - B.w) * (ux - bb[0]) / (bb[2] - bb[0]);
      px[k] = { la, ln, xy: xy(la, ln), anom: cnt[k] ? sumA[k] / cnt[k] : NaN, ndvi: cnt[k] ? sumN[k] / cnt[k] : NaN, pers: cnt[k] ? top[k] / cnt[k] : NaN }; }
    // yearly near-vs-far
    const years = Object.keys(byYear).sort().map(y => { let nS = 0, nC = 0, fS = 0, fC = 0;
      byYear[y].forEach(({ nd, med }) => { for (let k = 0; k < NP; k++) { const v = nd[k]; if (isNaN(v)) continue; const d = frD(...px[k].xy); if (d < 100) { nS += v - med; nC++; } else if (d > 300 && d < 1500) { fS += v - med; fC++; } } });
      return { y, near: nC ? nS / nC : null, far: fC ? fS / fC : null, n: byYear[y].length }; });
    const res = { when: new Date().toISOString().slice(0, 10), months, nScenes: used, nFound: SC.length, W, H, B, years,
      anom: px.map(p => isNaN(p.anom) ? null : +p.anom.toFixed(4)), pers: px.map(p => isNaN(p.pers) ? null : +p.pers.toFixed(3)), ndvi: px.map(p => isNaN(p.ndvi) ? null : +p.ndvi.toFixed(3)) };
    try { localStorage.setItem(gKey(), JSON.stringify(res)); } catch (e) { }
    window.JR_GREEN = res; showGreen(res);
    say(`Done: ${used} clear images (${res.years[0]?.y}–${res.years[res.years.length - 1]?.y}). Saved on this device.`);
  } catch (e) { say('Could not finish: ' + (e.message || e) + '. Check the internet connection and try again.'); }
  btn.disabled = false;
}
function greenStats(res) {
  const { W, H, B } = res, pts = [];
  for (let i = 0; i < H; i++) for (let j = 0; j < W; j++) { const k = i * W + j; if (res.anom[k] == null) continue;
    const la = B.n - (i + .5) / H * (B.n - B.s), ln = B.w + (j + .5) / W * (B.e - B.w), [x, y] = xy(la, ln); pts.push({ k, la, ln, x, y, a: res.anom[k], p: res.pers[k] }); }
  const bins = [[0, 50], [50, 100], [100, 200], [200, 400], [400, 800], [800, 1600]];
  const at = (sx, sy) => { const b = bins.map(() => ({ s: 0, ps: 0, n: 0 })); let nS = 0, nC = 0, fS = 0, fC = 0;
    pts.forEach(p => { const d = frD(p.x, p.y, sx, sy); const bi = bins.findIndex(([a, c]) => d >= a && d < c); if (bi >= 0) { b[bi].s += p.a; b[bi].ps += p.p; b[bi].n++; } if (d < 100) { nS += p.a; nC++; } else if (d > 300 && d < 1500) { fS += p.a; fC++; } });
    return { b, diff: nC && fC ? nS / nC - fS / fC : null, nN: nC, nF: fC }; };
  const real = at(0, 0);
  // control: same test with the fracture lines moved 300–900 m in random directions
  let rnd = 1; const rand = () => (rnd = (rnd * 16807) % 2147483647) / 2147483647, ctrl = [];
  if (!NOFR) for (let t = 0; t < 40; t++) { const a = rand() * 6.283, d = 300 + rand() * 600, c = at(Math.cos(a) * d, Math.sin(a) * d); if (c.diff != null && c.nN > 30) ctrl.push(c.diff); }
  const better = ctrl.filter(v => v >= real.diff).length;
  return { pts, bins, real, ctrl, rank: ctrl.length ? (better + 1) / (ctrl.length + 1) : null };
}
function showGreen(res) {
  const S = greenStats(res), { W, H, B } = res;
  // map
  const cv = document.getElementById('gnMap'), g = cv.getContext('2d'), wm = (B.e - B.w) * MLNG, hm = (B.n - B.s) * MLAT, sc = Math.min(cv.width / wm, cv.height / hm);
  const ox = (cv.width - wm * sc) / 2, oy = (cv.height - hm * sc) / 2, P = (la, ln) => [ox + (ln - B.w) * MLNG * sc, oy + (B.n - la) * MLAT * sc];
  g.clearRect(0, 0, cv.width, cv.height); const cw = wm * sc / W + 1, chh = hm * sc / H + 1;
  const col = v => { if (v == null) return '#ddd'; const t = Math.max(0, Math.min(1, v / 0.6)), a = [[245, 235, 210], [200, 220, 140], [90, 170, 80], [20, 100, 40]], f = t * 3, i = Math.min(2, Math.floor(f)), u = f - i; return rgbS(a[i].map((c, z) => Math.round(c + (a[i + 1][z] - c) * u))); };
  for (let i = 0; i < H; i++) for (let j = 0; j < W; j++) { g.fillStyle = col(res.pers[i * W + j]); g.fillRect(ox + j * cw - .5, oy + i * chh - .5, cw, chh); }
  g.lineWidth = 3; g.strokeStyle = '#ff6a00'; g.setLineDash([10, 6]);
  J.lines.forEach(l => { g.beginPath(); l.forEach((p, k) => { const [x, y] = P(...p); k ? g.lineTo(x, y) : g.moveTo(x, y); }); g.stroke(); });
  if (J.frPts) { g.fillStyle = '#ff6a00'; J.frPts.forEach(p => { const [x, y] = P(...p); g.fillRect(x - 2, y - 2, 4, 4); }); }
  g.setLineDash([5, 5]); g.strokeStyle = '#1565c0'; g.lineWidth = 2.5; g.beginPath(); J.plot.forEach((p, k) => { const [x, y] = P(...p); k ? g.lineTo(x, y) : g.moveTo(x, y); }); g.closePath(); g.stroke(); g.setLineDash([]);
  SPOTS.forEach(s => { const [x, y] = P(s.lat, s.lng); g.fillStyle = '#fff'; g.strokeStyle = s.c; g.lineWidth = 3; g.beginPath(); g.arc(x, y, 12, 0, 7); g.fill(); g.stroke(); g.fillStyle = '#10202a'; g.font = 'bold 12px sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(s.n, x, y); });
  g.fillStyle = '#10202acc'; g.fillRect(8, cv.height - 34, 330, 26); g.fillStyle = '#fff'; g.font = '13px sans-serif'; g.textAlign = 'left'; g.textBaseline = 'middle';
  g.fillText('Darker green = among the greenest in more summers', 16, cv.height - 21); g.font = 'bold 15px sans-serif'; g.fillStyle = '#10202a'; g.fillText('N ↑', 14, 20);
  // chart: summer greenness vs distance to fracture
  const c2 = document.getElementById('gnChart'), h = c2.getContext('2d'); h.clearRect(0, 0, c2.width, c2.height);
  const bars = S.real.b.map((b, k) => ({ lab: S.bins[k][1] >= 1600 ? '800+ m' : `${S.bins[k][0]}–${S.bins[k][1]} m`, v: b.n ? b.ps / b.n * 100 : null, n: b.n })).filter(b => b.v != null && b.n >= 5);
  const vmax = Math.max(...bars.map(b => b.v), 20), bw = (c2.width - 80) / bars.length;
  h.font = 'bold 15px sans-serif'; h.fillStyle = '#10202a'; h.textAlign = 'left'; h.fillText('Share of summers among the greenest 15%, by distance from fracture', 12, 22);
  bars.forEach((b, k) => { const x = 60 + k * bw, bh = (c2.height - 110) * b.v / vmax, y = c2.height - 60 - bh; h.fillStyle = k < 2 ? '#2e8b57' : '#9bbf8a'; h.fillRect(x + 8, y, bw - 16, bh);
    h.fillStyle = '#10202a'; h.font = 'bold 14px sans-serif'; h.textAlign = 'center'; h.fillText(b.v.toFixed(0) + '%', x + bw / 2, y - 8); h.font = '12px sans-serif'; h.fillText(b.lab, x + bw / 2, c2.height - 40); h.fillStyle = '#5b6b75'; h.fillText(`${b.n} px`, x + bw / 2, c2.height - 22); });
  h.strokeStyle = '#999'; h.setLineDash([6, 5]); const yb = c2.height - 60 - (c2.height - 110) * 15 / vmax; h.beginPath(); h.moveTo(56, yb); h.lineTo(c2.width - 16, yb); h.stroke(); h.setLineDash([]); h.fillStyle = '#5b6b75'; h.font = '11px sans-serif'; h.textAlign = 'left'; h.fillText('15% = no link', 60, yb - 5);
  // years
  const c3 = document.getElementById('gnYears'), y3 = c3.getContext('2d'); y3.clearRect(0, 0, c3.width, c3.height);
  const Y = res.years.filter(v => v.near != null && v.far != null), all = Y.flatMap(v => [v.near, v.far]), lo = Math.min(...all, 0) - .01, hi = Math.max(...all, 0) + .01;
  const X = k => 60 + k * (c3.width - 90) / Math.max(1, Y.length - 1), Yp = v => 40 + (c3.height - 90) * (hi - v) / (hi - lo);
  y3.font = 'bold 15px sans-serif'; y3.fillStyle = '#10202a'; y3.fillText('Summer greenness each year (above or below the area average)', 12, 22);
  y3.strokeStyle = '#ccc'; y3.beginPath(); y3.moveTo(56, Yp(0)); y3.lineTo(c3.width - 20, Yp(0)); y3.stroke();
  [['near', '#2e8b57', 'Within 100 m of fracture'], ['far', '#c9a227', '300 m+ away']].forEach(([key, cl, lb], z) => {
    y3.strokeStyle = y3.fillStyle = cl; y3.lineWidth = 3; y3.beginPath(); Y.forEach((v, k) => { k ? y3.lineTo(X(k), Yp(v[key])) : y3.moveTo(X(k), Yp(v[key])); }); y3.stroke();
    Y.forEach((v, k) => { y3.beginPath(); y3.arc(X(k), Yp(v[key]), 4, 0, 7); y3.fill(); }); y3.font = '13px sans-serif'; y3.fillText('● ' + lb, 60 + z * 220, c3.height - 12); });
  y3.fillStyle = '#10202a'; y3.font = '12px sans-serif'; y3.textAlign = 'center'; Y.forEach((v, k) => y3.fillText(v.y, X(k), c3.height - 34)); y3.textAlign = 'left';
  // text
  const spotP = SPOTS.slice(0, 5).map(s => { const i = Math.floor((B.n - s.lat) / (B.n - B.s) * H), j = Math.floor((s.lng - B.w) / (B.e - B.w) * W), v = res.pers[i * W + j]; return `${spotName(s)}: ${v == null ? '–' : Math.round(v * 100) + '%'}`; }).join(' · ');
  const nearW = Y.filter(v => v.near > v.far).length, d = S.real.diff;
  let verdict;
  if (NOFR) verdict = 'No fracture is mapped here, so only the green map is shown.';
  else if (d > 0.02 && S.rank != null && S.rank <= 0.1) verdict = `<b>Supports the fracture map.</b> Land within 100 m of the fracture stays greener in summer than land 300 m+ away (by ${d.toFixed(3)} NDVI), in ${nearW} of ${Y.length} years. Moving the fracture lines to random nearby places gave a difference this large only ${Math.round(S.rank * 100)}% of the time.`;
  else if (d > 0.005) verdict = `<b>Weak support.</b> Land near the fracture is slightly greener in summer (by ${d.toFixed(3)} NDVI, ${nearW} of ${Y.length} years), but random nearby lines give similar results ${S.rank != null ? Math.round(S.rank * 100) + '% of the time' : ''}. Treat the fracture as unconfirmed by vegetation.`;
  else verdict = `<b>No support from vegetation.</b> Land near the fracture is not greener in summer than land further away (difference ${d == null ? '–' : d.toFixed(3)} NDVI). The fracture may be dry, deeper, or mapped slightly off. Check the green map for a nearby green band instead.`;
  document.getElementById('gnOut').innerHTML = `${verdict}<br>Share of summers among the greenest 15%: ${spotP}.<br>${res.nScenes} clear images from ${res.years[0]?.y} to ${res.years[res.years.length - 1]?.y}, checked ${res.when}. NDVI from Sentinel-2 (ESA Copernicus, via AWS Earth Search), 20 m pixels.<br><i>Irrigated crops, orchards and trees by wells and nalas also stay green, so a green patch is a clue, not proof. A green band running straight for hundreds of metres matters more than a single green field.</i>`;
}
function initGreen() {
  const sel = document.getElementById('gnSeason');
  const load = () => { let r = null; try { r = JSON.parse(localStorage.getItem(gKey()) || 'null'); } catch (e) { } if (r) { showGreen(r); document.getElementById('gnStat').textContent = `Showing saved result from ${r.when}. Run again to refresh.`; } else { ['gnMap', 'gnChart', 'gnYears'].forEach(id => { const c = document.getElementById(id); c.getContext('2d').clearRect(0, 0, c.width, c.height); }); document.getElementById('gnOut').textContent = ''; document.getElementById('gnStat').textContent = 'Downloads about 100–200 MB of satellite images, so use Wi-Fi. Takes 2–5 minutes. Results are saved on this device.'; } };
  sel.onchange = load; document.getElementById('gnRun').onclick = runGreen; load();
}

function initDrill() { const sel = fillSpotSelect('drSpot'); sel.onchange = drawDrill; const r = document.getElementById('drD'); r.oninput = drawDrill; r.value = 300; drawDrill(); }
function drawDrill() {
  const svg = document.getElementById('drill'); svg.innerHTML = '';
  const s = SPOTS[+document.getElementById('drSpot').value], d = +document.getElementById('drD').value; document.getElementById('drDv').textContent = d + ' ft';
  const { curve, f } = drillModel(s), lc = logsCurve(s);
  const Y = ft => 40 + ft / 550 * 530, X0 = 60, X1 = 200, CX0 = 270, CX1 = 670, Xc = p => CX0 + p * (CX1 - CX0);
  svg.appendChild(el('text', { x: X0, y: 24, 'font-size': 14, 'font-weight': 800 }, `${spotName(s)} · score ${f.score}`));
  LAY.forEach(([a, b, c, t]) => { const passed = d >= b ? 1 : d > a ? .5 : 0; svg.appendChild(el('rect', { x: X0, y: Y(a), width: X1 - X0, height: Y(b) - Y(a), fill: c, opacity: passed ? 1 : .45 })); if (Y(b) - Y(a) > 16) svg.appendChild(el('text', { x: X0 + 6, y: (Y(a) + Y(b)) / 2 + 4, 'font-size': 11 }, t)); });
  [0, 100, 200, 300, 400, 500].forEach(ft => svg.appendChild(el('text', { x: X0 - 6, y: Y(ft) + 4, 'font-size': 11, 'text-anchor': 'end' }, ft + ' ft')));
  svg.appendChild(el('rect', { x: X1 - 22, y: Y(0), width: 14, height: Math.max(0, Y(d) - Y(0)), fill: '#fff', stroke: '#10202a', 'stroke-width': 1.5 }));
  svg.appendChild(el('polygon', { points: `${X1 - 24},${Y(d)} ${X1 - 6},${Y(d)} ${X1 - 15},${Y(d) + 16}`, fill: '#10202a' }));
  // chance curve
  [0, .25, .5, .75, 1].forEach(p => { svg.appendChild(el('line', { x1: Xc(p), x2: Xc(p), y1: Y(0), y2: Y(550), stroke: '#e3ecf0' })); svg.appendChild(el('text', { x: Xc(p), y: Y(550) + 18, 'font-size': 11, 'text-anchor': 'middle', fill: '#5b6b75' }, Math.round(p * 100) + '%')); });
  svg.appendChild(el('text', { x: (CX0 + CX1) / 2, y: 24, 'font-size': 13, 'font-weight': 700, 'text-anchor': 'middle' }, 'Chance of having hit water by this depth'));
  const path = c => { let p = ''; for (let ft = 0; ft <= 550; ft += 5) p += (ft ? 'L' : 'M') + Xc(c(ft)).toFixed(1) + ',' + Y(ft).toFixed(1); return p; };
  svg.appendChild(el('path', { d: path(curve), fill: 'none', stroke: '#1565c0', 'stroke-width': 3 }));
  if (lc) svg.appendChild(el('path', { d: path(lc.curve), fill: 'none', stroke: '#e65100', 'stroke-width': 3, 'stroke-dasharray': '7 5' }));
  svg.appendChild(el('rect', { x: CX1 - 6, y: Y(100), width: 6, height: Y(260) - Y(100), fill: '#0b3d4f' })); svg.appendChild(el('text', { x: CX1 - 10, y: Y(100) - 4, 'font-size': 10, 'text-anchor': 'end', fill: '#0b3d4f' }, 'Bhuvan wells'));
  svg.appendChild(el('line', { x1: X0, x2: CX1, y1: Y(d), y2: Y(d), stroke: '#10202a', 'stroke-dasharray': '4 4' }));
  const pm = curve(d), pl = lc ? lc.curve(d) : null;
  svg.appendChild(el('circle', { cx: Xc(pm), cy: Y(d), r: 7, fill: '#1565c0', stroke: '#fff', 'stroke-width': 2 }));
  const lab = `${Math.round(pm * 100)}% (model)` + (pl != null ? ` · ${Math.round(pl * 100)}% (your logged wells)` : '');
  svg.appendChild(el('text', { x: Math.min(Xc(pm) + 10, CX1 - 4), y: Y(d) - 10, 'font-size': 13, 'font-weight': 800, 'text-anchor': Xc(pm) > 520 ? 'end' : 'start', stroke: '#fff', 'stroke-width': 4, 'paint-order': 'stroke' }, lab));
  const passed = LAY.filter(([a, , , , k]) => k && d > a).map(l => l[3]);
  document.getElementById('drNote').textContent = (passed.length ? `By ${d} ft the bit has entered: ${passed.join(', ')}. ` : 'Start drilling: drag the depth slider. ') +
    'Blue line: an illustrative model built from CGWB Ashti depths and this spot\'s score; it is not a measured probability. ' + (lc ? `Orange dashed: your ${lc.n} logged wells within 1.5 km.` : 'Log 3 or more nearby wells and an orange line from real wells appears.');
}

// ---------- 9. Surveyor report
function surveyLines() {
  return [SPOTS[0], SPOTS[1]].map(s => {
    const P = xy(s.lat, s.lng); let u = frDir(P); let v = [-u[1], u[0]]; if (v[1] < 0) v = [-v[0], -v[1]];
    return { s, a: ll(P[0] - 100 * v[0], P[1] - 100 * v[1]), b: ll(P[0] + 100 * v[0], P[1] + 100 * v[1]), brg: Math.round(bearingTo(...ll(P[0] - 100 * v[0], P[1] - 100 * v[1]), ...ll(P[0] + 100 * v[0], P[1] + 100 * v[1]))) };
  });
}
const toFt = t => t ? t.replace(/(\d+)\s*[–-]\s*(\d+)\s*m/, (_, a, b) => `${Math.round(a * 3.281 / 10) * 10}–${Math.round(b * 3.281 / 10) * 10} ft`).replace(/([<>])\s*(\d+)\s*m/, (_, o, a) => `${o}${Math.round(a * 3.281 / 10) * 10} ft`) : t;
function bhuvanLine() {
  if (!J.isScan) return '<li>Bhuvan: wells 100–260 ft yield 50–100 L/min in this zone.</li>';
  const p = J.picks[0]; return p && p.zone ? `<li>Bhuvan at spot 1: ${p.zone}${p.depth ? ', typical wells ' + toFt(p.depth) : ''}.</li>` : '<li>Bhuvan yield zone not available for this scan.</li>';
}
const gm = (la, ln) => `https://maps.google.com/?q=${la.toFixed(6)},${ln.toFixed(6)}`;
function initReport() {
  const SL = surveyLines(), cv = document.createElement('canvas'); cv.width = 900; cv.height = 800;
  mapCanvas(cv, (k, i, j) => rgbS(ramp(G.score[i][j]).map(c => Math.round(c * .55 + 255 * .45))), (g, P) => {
    SL.forEach((l, i) => { const [x1, y1] = P(...l.a), [x2, y2] = P(...l.b); g.strokeStyle = '#10202a'; g.lineWidth = 4; g.beginPath(); g.moveTo(x1, y1); g.lineTo(x2, y2); g.stroke();
      g.fillStyle = '#10202a'; g.font = 'bold 16px sans-serif'; g.textAlign = 'left'; g.fillText(`Survey line ${i + 1}`, x2 + 8, y2); });
    g.fillStyle = '#10202a'; g.font = 'bold 15px sans-serif'; g.textAlign = 'left'; g.fillText('N ↑', 14, 22);
  });
  const img = cv.toDataURL('image/png'); window._repImg = img;
  const spotRows = SPOTS.map(s => { const f = factorsAt(s); const zi = G.zone ? G.zone[Math.round((s.lat - G.lat0) / ST)][Math.round((s.lng - G.lng0) / ST)] : null;
    return `<tr><td><b>${spotName(s)}</b></td><td><a href="${gm(s.lat, s.lng)}">${s.lat.toFixed(6)}, ${s.lng.toFixed(6)}</a></td><td>${f.score}</td><td>${f.dist} m</td><td>${zi != null && J.zoneCls ? J.zoneCls[zi] : '–'}</td><td>${inside(...xy(s.lat, s.lng)) ? 'Yes' : 'No'}</td></tr>`; }).join('');
  const lineRows = SL.map((l, i) => `<tr><td><b>Line ${i + 1}</b> (through ${spotName(l.s)})</td><td><a href="${gm(...l.a)}">${l.a[0].toFixed(6)}, ${l.a[1].toFixed(6)}</a></td><td><a href="${gm(...l.b)}">${l.b[0].toFixed(6)}, ${l.b[1].toFixed(6)}</a></td><td>${l.brg}° (${dirName(l.brg)})</td></tr>`).join('');
  const today = new Date().toLocaleDateString('en-IN', { day: 'numeric', month: 'short', year: 'numeric' });
  document.getElementById('report').innerHTML = `
  <h2 style="margin:0">Borewell survey brief</h2>
  <p class="note" style="margin:2px 0 8px">${J.title} · ${today} · prepared with JalRekha</p>
  <p><b>Ask:</b> run 2D resistivity (or VES every 10 m) along the two lines below, across the mapped fracture, to about 150 m depth (500 ft). VLF-EM along the same lines is welcome. Mark the strongest fractured or weathered zone on each line.</p>
  <img src="${img}" alt="Map of the plot with score colours, fracture and survey lines" style="width:100%;border-radius:10px">
  <h3 style="margin:10px 0 4px">Survey lines (200 m each, 100 m either side of the spot)</h3>
  <table><tr><th>Line</th><th>Start</th><th>End</th><th>Direction</th></tr>${lineRows}</table>
  <h3 style="margin:10px 0 4px">Candidate points</h3>
  <table><tr><th>Point</th><th>Coordinates</th><th>Score</th><th>To fracture</th><th>Bhuvan yield</th><th>${J.isScan ? 'In scan' : 'Our land'}</th></tr>${spotRows}</table>
  <h3 style="margin:10px 0 4px">Expected depths</h3>
  <ul style="margin:4px 0 0 18px;padding:0;font-size:14px"><li>Weathered rock 7–16 ft (case it).</li>${bhuvanLine()}<li>CGWB Ashti test bores${J.isScan ? ' (used as a guide outside Ashti)' : ''}: first water usually 130–330 ft; drill 300–450 ft; stop near 500 ft if dry.</li><li>Record the depth of every water strike and the air-lift yield.</li></ul>
  <p class="note">Sources: ISRO Bhuvan (groundwater prospects, structures), NASA SRTM 30 m heights, CGWB Ashti exploration. Fracture positions are mapped at 1:50,000 and may be about 100 m off, which is why the lines cross them.</p>`;
  const msg = document.getElementById('repMsg');
  document.getElementById('repPrint').onclick = () => { try { window.print(); } catch (e) { msg.textContent = 'Printing is blocked here; open the page in Safari or Chrome.'; } };
  document.getElementById('repPng').onclick = () => { const a = document.createElement('a'); a.href = img; a.download = 'Borewell survey map.png'; document.body.appendChild(a); a.click(); a.remove(); };
  document.getElementById('repWa').onclick = async () => {
    const t = ['Borewell survey brief – ' + J.title, 'Please run resistivity along these lines (across the fracture, ~150 m deep):',
      ...SL.map((l, i) => `Line ${i + 1} (through ${spotName(l.s)}): ${gm(...l.a)} to ${gm(...l.b)}`), 'Candidate points:', ...SPOTS.slice(0, 3).map(s => `${spotName(s)} (score ${factorsAt(s).score}): ${gm(s.lat, s.lng)}`),
      'Expected: first water 130–330 ft, drill 300–450 ft, stop ~500 ft if dry.'].join('\n');
    try { await navigator.clipboard.writeText(t); msg.textContent = 'Copied – paste into WhatsApp.'; } catch (e) { msg.textContent = 'Copy blocked by the browser.'; }
  };
}

// ---------- 10. Camera arrow (AR)
function initAR() {
  const sel = fillSpotSelect('arSpot'), v = document.getElementById('arV'), cv = document.getElementById('arC'), g = cv.getContext('2d'), note = document.getElementById('arNote');
  let pos = null, hd = null, run = false;
  document.getElementById('arGo').onclick = async () => {
    if (run) return; run = true; note.textContent = 'Starting…';
    try { if (window.DeviceOrientationEvent && DeviceOrientationEvent.requestPermission) await DeviceOrientationEvent.requestPermission(); } catch (e) { }
    const h = e => { const x = e.webkitCompassHeading != null ? e.webkitCompassHeading : (e.absolute && e.alpha != null ? 360 - e.alpha : null); if (x != null) hd = (x + ((screen.orientation && screen.orientation.angle) || 0)) % 360; };
    addEventListener('deviceorientationabsolute', h, true); addEventListener('deviceorientation', h, true);
    try { v.srcObject = await navigator.mediaDevices.getUserMedia({ video: { facingMode: 'environment' }, audio: false }); await v.play(); } catch (e) { note.textContent = 'Camera not available (' + e.name + '). The arrow still works over the blank view.'; }
    if (navigator.geolocation) navigator.geolocation.watchPosition(p => pos = [p.coords.latitude, p.coords.longitude, p.coords.accuracy], () => note.textContent = 'Location is off – allow it for this site.', { enableHighAccuracy: true, maximumAge: 2000 });
    draw();
  };
  function draw() {
    const W = cv.width = cv.clientWidth * devicePixelRatio, H = cv.height = cv.clientHeight * devicePixelRatio, k = devicePixelRatio; g.clearRect(0, 0, W, H);
    const s = SPOTS[+sel.value];
    if (!pos) { banner(g, W, k, 'Waiting for GPS…'); requestAnimationFrame(draw); return; }
    const dm = distM(pos[0], pos[1], s.lat, s.lng), brg = bearingTo(pos[0], pos[1], s.lat, s.lng);
    banner(g, W, k, `${spotName(s)} · ${Math.round(dm)} m ${dirName(brg)} · GPS ±${Math.round(pos[2])} m`);
    if (dm < 8) { big(g, W, H, k, 'You are on the spot', '#1b9e5a'); }
    else if (hd == null) { big(g, W, H, k, `Walk ${dirName(brg)} (${Math.round(brg)}°)`, '#0b3d4f'); note.textContent = 'No compass reading yet – move the phone in a figure of eight.'; }
    else {
      const rel = ((brg - hd + 540) % 360) - 180, FOV = 60;
      if (Math.abs(rel) < FOV / 2) {
        const x = W / 2 + rel / (FOV / 2) * W / 2, y = H * .55, r = Math.max(26, 70 - dm / 8) * k;
        g.fillStyle = 'rgba(25,179,198,.9)'; g.beginPath(); g.moveTo(x, y + r * 1.6); g.arc(x, y, r, Math.PI * .8, Math.PI * .2); g.closePath(); g.fill();
        g.fillStyle = '#fff'; g.font = `bold ${18 * k}px sans-serif`; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(s.n, x, y);
        g.fillStyle = '#fff'; g.strokeStyle = '#0008'; g.lineWidth = 4 * k; g.font = `bold ${20 * k}px sans-serif`; g.strokeText(Math.round(dm) + ' m ahead', x, y + r * 2.2); g.fillText(Math.round(dm) + ' m ahead', x, y + r * 2.2);
        note.textContent = Math.abs(rel) < 8 ? 'Straight ahead – walk.' : `Turn slightly ${rel < 0 ? 'left' : 'right'}.`;
      } else {
        const right = rel > 0; g.save(); g.translate(right ? W - 70 * k : 70 * k, H / 2); g.rotate(right ? 0 : Math.PI);
        g.fillStyle = 'rgba(25,179,198,.95)'; g.beginPath(); g.moveTo(40 * k, 0); g.lineTo(-20 * k, -36 * k); g.lineTo(-20 * k, 36 * k); g.closePath(); g.fill(); g.restore();
        big(g, W, H, k, `Turn ${right ? 'right' : 'left'} ${Math.round(Math.abs(rel))}°`, '#0b3d4f'); note.textContent = 'Turn until the marker appears.';
      }
    }
    requestAnimationFrame(draw);
  }
  function banner(g, W, k, t) { g.fillStyle = 'rgba(11,61,79,.85)'; g.fillRect(0, 0, W, 44 * k); g.fillStyle = '#fff'; g.font = `bold ${15 * k}px sans-serif`; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(t, W / 2, 22 * k); }
  function big(g, W, H, k, t, c) { g.font = `bold ${22 * k}px sans-serif`; const w = g.measureText(t).width + 30 * k; g.fillStyle = c; g.globalAlpha = .88; g.fillRect((W - w) / 2, H - 80 * k, w, 48 * k); g.globalAlpha = 1; g.fillStyle = '#fff'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(t, W / 2, H - 56 * k); }
}
init('v3d');
}
