'use strict';
/* 3D view of a calculated structure and of its vibrations, drawn on a canvas. No external library. */
const ELEMENT = { O: ['#e0483e', .62], C: ['#5b5f66', .55], Ca: ['#3f9b57', 1], Mg: ['#c98a00', .8], Si: ['#4a7fc1', .7], Ti: ['#7b68b5', .85], Sn: ['#4f8f96', .95] };
const look = e => ELEMENT[e] || (l => [l[0], Math.min(1, .2 + .6 * l[1])])(V3.data[V3.id].look[e]);
const dark = c => { const [r, g, b] = [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16)); return .3 * r + .6 * g + .1 * b < 150; };
const V3 = { data: {}, want: null, id: null, mode: null, comp: 0, rot: null, zoom: 1, phase: 0, play: !matchMedia('(prefers-reduced-motion: reduce)').matches, last: 0, raf: 0 };
const mul = (A, B) => A.map(r => [0, 1, 2].map(j => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j]));
const turnX = a => [[1, 0, 0], [0, Math.cos(a), -Math.sin(a)], [0, Math.sin(a), Math.cos(a)]];
const turnY = a => [[Math.cos(a), 0, Math.sin(a)], [0, 1, 0], [-Math.sin(a), 0, Math.cos(a)]];
const START = mul(turnX(.18), mul(turnY(-.45), [[1, 0, 0], [0, 0, 1], [0, -1, 0]]));   /* c axis up */
const shade = (hex, k) => '#' + [1, 3, 5].map(i => Math.round(Math.max(0, Math.min(255, parseInt(hex.slice(i, i + 2), 16) * (k < 0 ? 1 + k : 1 - k) + (k > 0 ? 255 * k : 0)))).toString(16).padStart(2, '0')).join('');
const modeOf = (mat, b) => { const s = V3.data && mat && V3.data[mat.id]; return s && b ? s.modes.find(m => Math.abs(m.f - b[0]) < .3 && m.raman === b[2]) || null : null; };
const moving = m => !m.share ? '' : Object.entries(m.share).sort((a, b) => b[1] - a[1]).filter(x => x[1] >= .005).map(([e, v]) => `${V3.data[V3.id].look[e][2]} ${Math.round(100 * v)}%`).join(', ');

/* The structure files are read one by one, when they are needed. */
async function structureOf(id) { if (id && DB.have.has(id) && !V3.data[id]) { try { V3.data[id] = await load(`structures/${id}.json`); } catch (e) { return null; } } return V3.data[id] || null; }
function setStructure(id) {
  const s = id ? V3.data[id] : null;
  $('view3d').hidden = !s; $('no3d').hidden = !!s;
  if (!s) { V3.id = null; cancelAnimationFrame(V3.raf); V3.raf = 0; drawInfrared(); return; }
  if (V3.id === id) return;
  V3.id = id; V3.rot = START; V3.zoom = 1; V3.comp = 0;
  const P = s.atoms.map(a => a.slice(1, 4)), c = s.cell ? [0, 1, 2].map(i => (s.cell[0][i] + s.cell[1][i] + s.cell[2][i]) / 2) : [0, 0, 0], src = SOURCE[s.method], still = !s.modes[0].u;
  if (!s.cell) V3.rot = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  $('moves').hidden = still; $('static').hidden = !still;
  V3.center = c; V3.radius = Math.max(...P.map(p => Math.hypot(p[0] - c[0], p[1] - c[1], p[2] - c[2]))) + .9;
  $('mode').innerHTML = s.modes.map((m, i) => `<option value="${i}">${m.f.toFixed(0)} cm⁻¹, ${esc(m.label || 'no label')}, ${m.raman === 1 ? 'Raman active' : m.raman === -1 ? 'Raman activity unknown' : m.ir ? 'infrared only' : 'silent'}</option>`).join('');
  $('s-info').innerHTML = `${sub(s.formula)}, ${s.cell ? `space group ${esc(s.sg_name)} (${s.sg}). ${esc(s.cell_kind)}: a = ${s.lengths[0].toFixed(3)}, b = ${s.lengths[1].toFixed(3)}, c = ${s.lengths[2].toFixed(3)} Å` : 'isolated molecule'}. This is the calculated structure of record ${esc(id)} (${esc(src.functional)}), from <a href="${src.data}">${src.short}</a>.${s.method === 'PBEsol' ? ` The identifier leads to the <a href="https://next-gen.materialsproject.org/materials/${esc(id)}">Materials Project page</a>.` : ''}${s.unstable && s.unstable.length ? ` <strong>Caution:</strong> this calculation has ${count(s.unstable.length, 'unstable vibration')}, not shown here. The perfect crystal is then not the most stable structure for this functional.` : ''}`;
  $('atoms-key').innerHTML = [...new Set(s.atoms.map(a => a[0]))].map(e => `<span><i style="background:${look(e)[0]}"></i>${e}, ${s.look[e][2]}</span>`).join('');
  const best = s.modes.filter(m => m.raman === 1), strong = mat && mat.bands.reduce((a, b) => (b[1] || 0) > (a[1] || 0) ? b : a);
  setMode(modeOf(mat, strong) || best[0] || s.modes[0]);
}
function setMode(m, comp = 0) {
  const s = V3.data[V3.id]; if (!s || !m) return;
  V3.mode = m; V3.comp = comp; $('mode').value = s.modes.indexOf(m);
  const nu = m.u ? m.u.length : 1; $('comp').hidden = nu < 2; $('comp').textContent = `Show the next vibration of the same frequency (${comp + 1} of ${nu})`;
  $('mode-info').innerHTML = `<strong>Vibration calculated at ${m.f} cm⁻¹${m.label ? ', symmetry ' + esc(m.label) : ''}.</strong>${m.share ? ` Share of each element in the motion: ${moving(m)}.` : ''} ${m.raman === 1 ? 'It is active in Raman.' : m.raman === -1 ? 'Its Raman activity is unknown.' : m.share ? 'It is not active in Raman, so no Raman band is expected at this position.' : 'Its calculated Raman intensity is negligible.'}${m.ir ? ` It is active in infrared${m.v === null ? '.' : `, with a calculated intensity of ${percent(m.v)} of the strongest infrared band.`}` : m.share ? ' It is not active in infrared.' : ' Its calculated infrared intensity is negligible.'}`;
  render3d(); loop3d(); drawInfrared();
}
function render3d() {
  const s = V3.data && V3.data[V3.id], cv = $('cv'); if (!s || !cv.clientWidth) return;
  const dpr = Math.min(2, devicePixelRatio || 1), W = cv.clientWidth, H = cv.clientHeight, g = cv.getContext('2d');
  if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
  g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
  const css = getComputedStyle(document.documentElement), ink = css.getPropertyValue('--ink').trim(), ink2 = css.getPropertyValue('--ink2').trim();
  const k = Math.min(W, H) / 2 / V3.radius * V3.zoom * .97, R = V3.rot, c = V3.center;
  const proj = p => { const q = [p[0] - c[0], p[1] - c[1], p[2] - c[2]], z = R.map(r => r[0] * q[0] + r[1] * q[1] + r[2] * q[2]), w = 1 / (1 - z[2] / (V3.radius * 7)); return [W / 2 + z[0] * k * w, H / 2 - z[1] * k * w, z[2], w]; };
  const rest = [0, 0, 0], u = V3.mode.u ? V3.mode.u[V3.comp] || V3.mode.u[0] : [], amp = +$('amp').value / 100, A = amp * Math.sin(V3.phase);
  const pos = s.atoms.map(a => { const d = u[a[4]] || rest; return [a[1] + A * d[0], a[2] + A * d[1], a[3] + A * d[2]]; }), P = pos.map(proj), items = [];
  /* cell */
  if (s.cell) {
  const K = s.cell, corner = (i, j, l) => proj([0, 1, 2].map(q => i * K[0][q] + j * K[1][q] + l * K[2][q]));
  g.strokeStyle = ink2; g.globalAlpha = .5; g.lineWidth = 1;
  for (const [a, b] of [[0, 1], [0, 2], [0, 4], [1, 3], [1, 5], [2, 3], [2, 6], [3, 7], [4, 5], [4, 6], [5, 7], [6, 7]]) {
    const p = corner(a & 1, a >> 1 & 1, a >> 2), q = corner(b & 1, b >> 1 & 1, b >> 2);
    g.beginPath(); g.moveTo(p[0], p[1]); g.lineTo(q[0], q[1]); g.stroke();
  }
  g.globalAlpha = 1; g.fillStyle = ink; g.font = 'italic 600 14px system-ui,sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle';
  const o = corner(0, 0, 0);
  [['a', [1, 0, 0]], ['b', [0, 1, 0]], ['c', [0, 0, 1]]].forEach(([n, v]) => { const p = corner(...v), L = Math.hypot(p[0] - o[0], p[1] - o[1]) || 1; g.fillText(n, p[0] + (p[0] - o[0]) / L * 13, p[1] + (p[1] - o[1]) / L * 13); });
  }
  g.textAlign = 'center'; g.textBaseline = 'middle';
  /* atoms and half bonds, far to near */
  s.bonds.forEach(([i, j]) => { const m = [0, 1, 2].map(q => (pos[i][q] + pos[j][q]) / 2), M = proj(m); [[i, P[i]], [j, P[j]]].forEach(([n, p]) => items.push({ z: (p[2] + M[2]) / 2 - .05, p, M, e: s.atoms[n][0] })); });
  s.atoms.forEach((a, i) => items.push({ z: P[i][2], p: P[i], e: a[0], i }));
  items.sort((a, b) => a.z - b.z);
  const arrows = $('arrows').checked;
  for (const t of items) {
    const [col, r] = look(t.e), fog = .55 + .45 * Math.min(1, Math.max(0, (t.z + V3.radius) / V3.radius)); g.globalAlpha = fog;
    if (t.M) { g.strokeStyle = shade(col, -.15); g.lineWidth = Math.max(2, .2 * k * t.p[3]); g.lineCap = 'butt'; g.beginPath(); g.moveTo(t.p[0], t.p[1]); g.lineTo(t.M[0], t.M[1]); g.stroke(); continue; }
    const q = r * .62 * k * t.p[3], [x, y] = t.p, gr = g.createRadialGradient(x - q * .35, y - q * .4, q * .1, x, y, q);
    gr.addColorStop(0, shade(col, .6)); gr.addColorStop(.45, col); gr.addColorStop(1, shade(col, -.4));
    g.globalAlpha = 1; g.fillStyle = gr; g.beginPath(); g.arc(x, y, q, 0, 7); g.fill();
    if (q > 8) { g.fillStyle = dark(col) ? '#fff' : '#191919'; g.font = `600 ${Math.min(13, q * .95)}px system-ui,sans-serif`; g.fillText(t.e, x, y + .5); }
    if (arrows) {
      const a = s.atoms[t.i], d = u[a[4]] || rest, n = Math.hypot(...d); if (n < .04) continue;
      const e = proj([a[1] + 1.5 * d[0], a[2] + 1.5 * d[1], a[3] + 1.5 * d[2]]), b = proj(a.slice(1, 4)), an = Math.atan2(e[1] - b[1], e[0] - b[0]), L = Math.hypot(e[1] - b[1], e[0] - b[0]);
      g.strokeStyle = g.fillStyle = ink; g.lineWidth = 2; g.beginPath(); g.moveTo(b[0], b[1]); g.lineTo(e[0], e[1]); g.stroke();
      if (L > 6) { g.beginPath(); g.moveTo(e[0] + 5 * Math.cos(an), e[1] + 5 * Math.sin(an)); for (const w of [2.4, -2.4]) g.lineTo(e[0] + 5 * Math.cos(an + w), e[1] + 5 * Math.sin(an + w)); g.fill(); }
    }
  }
  g.globalAlpha = 1;
}
function loop3d() {
  cancelAnimationFrame(V3.raf); V3.raf = 0; $('play').textContent = V3.play ? 'Pause' : 'Play'; V3.last = 0;
  if (!V3.play || !V3.mode.u) return;
  const step = t => {
    if (!V3.play || $('spectra').hidden || !V3.id) { V3.raf = 0; return; }
    if (V3.last) V3.phase = (V3.phase + Math.min(60, t - V3.last) * 2 * Math.PI / 1500) % (2 * Math.PI);
    V3.last = t; const b = $('cv').getBoundingClientRect(); if (b.bottom > 0 && b.top < innerHeight) render3d();
    V3.raf = requestAnimationFrame(step);
  };
  V3.raf = requestAnimationFrame(step);
}
function start3d() {
  const cv = $('cv'), turn = (dx, dy) => { V3.rot = mul(turnX(dy), mul(turnY(dx), V3.rot)); render3d(); }; let p = null;
  cv.addEventListener('pointerdown', e => { p = [e.clientX, e.clientY]; cv.setPointerCapture(e.pointerId); });
  cv.addEventListener('pointermove', e => { if (p) { turn((e.clientX - p[0]) * .01, (e.clientY - p[1]) * .01); p = [e.clientX, e.clientY]; } });
  for (const k of ['pointerup', 'pointercancel']) cv.addEventListener(k, () => { p = null; });
  cv.addEventListener('keydown', e => { const d = { ArrowLeft: [-.15, 0], ArrowRight: [.15, 0], ArrowUp: [0, -.15], ArrowDown: [0, .15] }[e.key]; if (d) { e.preventDefault(); turn(...d); } });
  $('play').addEventListener('click', () => { V3.play = !V3.play; loop3d(); });
  $('zin').addEventListener('click', () => { V3.zoom = Math.min(4, V3.zoom * 1.25); render3d(); });
  $('zout').addEventListener('click', () => { V3.zoom = Math.max(.5, V3.zoom / 1.25); render3d(); });
  $('amp').addEventListener('input', render3d); $('arrows').addEventListener('change', render3d);
  $('mode').addEventListener('change', e => setMode(V3.data[V3.id].modes[+e.target.value]));
  $('comp').addEventListener('click', () => setMode(V3.mode, (V3.comp + 1) % (V3.mode.u || [0]).length));
  addEventListener('resize', render3d);
}
