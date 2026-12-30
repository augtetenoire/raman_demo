'use strict';
const $ = id => document.getElementById(id);
const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c])).replace(/cm-1/g, 'cm⁻¹');
const COMMON = { 'C Ca O3': 'CaCO3', 'C2 Ca Mg O6': 'CaMg(CO3)2', 'C2 Ba Ca O6': 'BaCa(CO3)2', 'O2 Si': 'SiO2', 'O2 Ti': 'TiO2', 'O2 Sn': 'SnO2', 'Ca N2 O6': 'Ca(NO3)2', 'Ca H8 N2 O10': 'Ca(NO3)2 · 4 H2O', 'Ba N2 O6': 'Ba(NO3)2' };
const sub = f => COMMON[f] ? COMMON[f].replace(/([A-Za-z)])(\d+)/g, '$1<sub>$2</sub>') : esc(f).replace(/([A-Za-z])(\d+(?:\.\d+)?)/g, '$1<sub>$2</sub>').replace(/ /g, '');
const load = async f => { const r = await fetch('data/' + f); if (!r.ok) throw new Error(f); return r.json(); };
const DB = {}, curves = {};
const SYM = { observed: '●', 'not observed': '○', 'not measured': '▨', unexplained: '?' };
const NAME = { observed: 'Observed', 'not observed': 'Not observed', 'not measured': 'Region not measured', unexplained: 'Unexplained' };
const count = (n, w = 'record') => `${n} ${w}${n === 1 ? '' : 's'}`;

/* One-to-one pairing of two sorted lists: most pairs within tol, then smallest total distance. */
function pair(a, b, tol) {
  const n = a.length, m = b.length;
  const T = Array.from({ length: n + 1 }, () => Array.from({ length: m + 1 }, () => [0, 0, 0]));
  const better = (p, q) => p[0] > q[0] || (p[0] === q[0] && p[1] < q[1] - 1e-9);
  for (let i = 1; i <= n; i++) for (let j = 1; j <= m; j++) {
    let best = [T[i - 1][j][0], T[i - 1][j][1], 1];
    if (better(T[i][j - 1], best)) best = [T[i][j - 1][0], T[i][j - 1][1], 2];
    const d = Math.abs(a[i - 1] - b[j - 1]);
    if (d <= tol) {
      const c = [T[i - 1][j - 1][0] + 1, T[i - 1][j - 1][1] + d, 3];
      if (better(c, best)) best = c;
    }
    T[i][j] = best;
  }
  const out = [];
  let i = n, j = m;
  while (i && j) {
    const w = T[i][j][2];
    if (w === 3) out.push([--i, --j]); else if (w === 1) i--; else j--;
  }
  return out.reverse();
}

function compare(spec, mat, lo, hi, tol) {
  const calc = mat ? mat.bands : [];
  const inside = calc.filter(b => b[0] >= lo && b[0] <= hi), meas = spec.bands.filter(b => b[0] >= lo && b[0] <= hi);
  const P = pair(inside.map(b => b[0]), meas.map(b => b[0]), tol), used = new Set(P.map(p => p[1]));
  const rows = calc.map(c => {
    const i = inside.indexOf(c), p = P.find(q => q[0] === i);
    return { calc: c, meas: i >= 0 && p ? meas[p[1]] : null, status: i < 0 ? 'not measured' : p ? 'observed' : 'not observed' };
  });
  meas.forEach((m, j) => { if (!used.has(j)) rows.push({ calc: null, meas: m, status: mat ? 'unexplained' : 'no calculation' }); });
  return rows.sort((x, y) => (x.calc || x.meas)[0] - (y.calc || y.meas)[0]);
}

/* The librarian: a search returns records only. */
const plain = f => (f || '').replace(/ /g, '');
const atoms = f => (f.match(/[A-Z][a-z]?\d*\.?\d*/g) || []).sort().join(' ');
async function find(name, w) {
  if (name === 'calculated' && !DB.calculated) DB.calculated = (await load('calculated.json')).materials;
  const list = k => [].concat(w[k]);
  return DB[name].filter(r => {
    if (w.id && !list('id').includes(r.id)) return false;
    if (w.mineral && !(r.mineral || '').toLowerCase().startsWith(w.mineral)) return false;
    if (w.formula && !list('formula').includes(r.formula)) return false;
    if (w.group && r.group !== w.group) return false;
    if (w.covers && !(r.range && r.range[0] <= w.covers && r.range[1] >= w.covers)) return false;
    if (w.band) {
      const [v, t] = w.band;
      if (r.bands) { if (!r.bands.some(b => Math.abs(b[0] - v) <= t)) return false; }
      else if (!(name === 'literature' && r.range[0] <= v + t && r.range[1] >= v - t)) return false;
    }
    if (w.text) {
      const q = w.text.trim(), f = plain(r.formula);
      const hay = [r.id, r.mineral, r.sample, r.title, r.group, r.result].join(' ').toLowerCase();
      if (!hay.includes(q.toLowerCase()) && !(f && atoms(q) && atoms(q) === atoms(f))) return false;
    }
    return true;
  });
}
const where = w => Object.entries(w).map(([k, v]) => k === 'covers' ? `range includes ${v} cm⁻¹`
  : k === 'band' ? `band at ${v[0]} ± ${v[1]} cm⁻¹` : `${k} = ${[].concat(v).join(' or ')}`).join(', ');

const HEAD = {
  spectra: ['Entry', 'Mineral', 'Formula', 'Laser (nm)', 'Range (cm⁻¹)', 'Bands (cm⁻¹)', 'Source'],
  calculated: ['Material', 'Formula', 'Space group', 'Strongest calculated bands (cm⁻¹)'],
  analyses: ['Record', 'Subject', 'Method', 'Result', 'Label'],
  literature: ['Record', 'Group', 'Region (cm⁻¹)', 'Raman', 'Infrared', 'Source']
};
const CELLS = {
  spectra: r => [`<button type="button" class="link" data-open="${esc(r.id)}">${esc(r.id)}</button>${r.flag ? '<br>⚑ label to check' : ''}`,
    esc(r.mineral), sub(r.formula), r.laser_nm, `${r.range[0]} to ${r.range[1]}`, r.bands.map(b => b[0]).join(', '),
    `<a href="${esc(r.url)}">ROD</a>, ${esc(r.year)}`],
  calculated: r => [esc(r.id), sub(r.formula), `${esc(r.sg_name)} (${r.sg})`,
    r.bands.filter(b => b[1] !== null).sort((a, b) => b[1] - a[1]).slice(0, 6).map(b => b[0]).sort((a, b) => a - b).join(', ') || 'intensity not available'],
  analyses: r => [r.id, r.title, r.method, r.result, r.label].map(esc),
  literature: r => [r.id, esc(r.group), `${r.range[0]} to ${r.range[1]}`, esc(r.raman || 'not given'), esc(r.ir), `${esc(r.source)} p. ${r.page}`]
};
function table(name, rows, max = 100) {
  if (!rows.length) return '<p>No record matches. This gap is itself a result.</p>';
  return `<div class="scroll"><table><thead><tr>${HEAD[name].map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${
    rows.slice(0, max).map(r => `<tr>${CELLS[name](r).map(c => `<td>${c}</td>`).join('')}</tr>`).join('')
  }</tbody></table></div>${rows.length > max ? `<p class="small">The first ${max} records are shown.</p>` : ''}`;
}

/* Ask */
let turn = 0;
async function ask(id) {
  const q = DB.answers.items.find(x => x.id === id), t = ++turn;
  document.querySelectorAll('#questions button').forEach(b => b.setAttribute('aria-pressed', b.dataset.q === id));
  const back = DB.analyses.filter(a => a.question === id);
  const li = r => `<li>${r.status === 'done' ? '✓ Done' : '◌ Open'}. <strong>${esc(r.type)}.</strong> ${esc(r.text)}${r.result ? ` Record ${esc(r.result)}.` : ''}</li>`;
  $('answer').innerHTML = `<div class="card"><h3>${esc(q.question)}</h3><p class="verdict">${esc(q.short)}</p><p><strong>Strength of the evidence:</strong> ${esc(q.strength)}.</p></div>
  <div class="step"><h3>1. Librarian <span>finds the records (live search)</span></h3><div id="found"><p>Searching the database.</p></div></div>
  <div class="step"><h3>2. Analyzer <span>draws a conclusion (recorded answer)</span></h3><ul>${q.points.map(p => `<li>${esc(p)}</li>`).join('')}</ul><p><strong>Limits.</strong> ${esc(q.limits)}</p></div>
  <div class="step"><h3>3. Requests <span>ask for what is missing</span></h3><ul>${q.requests.map(li).join('')}</ul></div>
  <div class="step"><h3>4. Return <span>adds the results to the database</span></h3>${back.length ? table('analyses', back) : '<p>Nothing yet. The open requests have not been performed.</p>'}</div>`;
  const parts = await Promise.all(q.plan.map(async p => {
    try {
      const r = await find(p.table, p.where);
      return `<details><summary>${esc(p.text)}: <strong>${count(r.length)}</strong></summary><p class="small">Search in the table "${esc(p.table)}": ${esc(where(p.where))}</p>${table(p.table, r)}</details>`;
    } catch (e) { return `<p>${esc(p.text)}: the search could not read the database.</p>`; }
  }));
  if (t === turn) $('found').innerHTML = parts.join('');
}

/* Spectra */
let cur, mat, rows = [], picked = -1;
function fillSpectra(m) {
  $('spectrum').innerHTML = DB.spectra.filter(s => s.mineral === m).map(s => `<option value="${s.id}">${s.id}, ${s.laser_nm} nm, ${s.range[0]} to ${s.range[1]}${s.flag ? ' ⚑' : ''}</option>`).join('');
}
async function open(id) {
  const s = DB.spectra.find(x => x.id === id);
  cur = s; mat = DB.phases.find(m => s.calculated.includes(m.id)); picked = -1;
  $('mineral').value = s.mineral; fillSpectra(s.mineral); $('spectrum').value = id;
  for (const k of ['lo', 'hi']) { $(k).min = Math.floor(s.range[0]); $(k).max = Math.ceil(s.range[1]); }
  $('lo').value = Math.floor(s.range[0]); $('hi').value = Math.ceil(s.range[1]);
  $('flag').hidden = !s.flag; $('flag').textContent = s.flag ? '⚑ ' + s.flag : '';
  $('meta').innerHTML = `${sub(s.formula)}, ${s.sg_name ? 'space group ' + esc(s.sg_name) : 'space group not given'}. Sample: ${esc(s.sample || 'not given')}. Laser: ${s.laser_nm} nm. Measured from ${s.range[0]} to ${s.range[1]} cm⁻¹. ${esc(s.authors.join('; '))} (${esc(s.year)}). <em>${esc(s.title)}</em>. ${esc(s.journal)}. <a href="${esc(s.url)}">Entry ${esc(s.id)}</a>. ${esc(s.license)}.`;
  if (!curves[id]) { try { curves[id] = await load(`curves/${id}.json`); } catch (e) { curves[id] = null; } }
  if (cur === s) draw();
}
function draw() {
  const s = cur, lo = +$('lo').value, hi = +$('hi').value, tol = +$('tol').value;
  $('lo-out').textContent = lo + ' cm⁻¹'; $('hi-out').textContent = hi + ' cm⁻¹'; $('tol-out').textContent = '± ' + tol + ' cm⁻¹';
  rows = compare(s, mat, lo, hi, tol);
  const n = k => rows.filter(r => r.status === k).length;
  $('summary').innerHTML = mat ? Object.keys(SYM).map(k => `<b>${SYM[k]} ${NAME[k]}: ${n(k)}</b>`).join(' ')
    : `The database has no calculated spectrum for this phase. ${count(rows.length, 'measured band')} to explain.`;
  plot(s, lo, hi); bandTable(); evidence();
}
function plot(s, lo, hi) {
  const W = Math.max(320, Math.min(1050, $('plot').clientWidth || 900)), H = 330, L = 12, T = 24, base = 230, foot = 298, w = W - 2 * L;
  const x1 = Math.max(1200, Math.min(2000, Math.max(s.range[1], ...(mat ? mat.bands.map(b => b[0]) : [])) + 40)), X = v => L + w * v / x1;
  const c = curves[s.id] || { x: [], y: [] };
  const pts = c.x.map((x, i) => [x, c.y[i]]).filter(p => p[0] >= lo && p[0] <= hi && p[0] <= x1 && p[1] !== 0);
  const mn = Math.min(...pts.map(p => p[1])), mx = Math.max(...pts.map(p => p[1])), root = $('root').checked;
  const Y = v => { const t = (v - mn) / (mx - mn || 1); return base - (root ? Math.sqrt(t) : t) * (base - T - 16); };
  let g = '<defs><pattern id="hx" width="7" height="7" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="7" stroke="var(--hatch)" stroke-width="2"/></pattern></defs>';
  const zone = (a, b) => {
    if (b <= a) return;
    g += `<rect x="${X(a)}" y="${T}" width="${X(b) - X(a)}" height="${foot - T}" fill="url(#hx)" opacity=".55"/>`;
    if (X(b) - X(a) > 90) g += `<text x="${(X(a) + X(b)) / 2}" y="${T - 8}" text-anchor="middle">not measured</text>`;
  };
  zone(0, Math.min(lo, x1)); zone(hi, x1);
  for (let v = 0; v <= x1; v += W < 520 ? 400 : 200) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${foot}" y2="${foot + 5}" stroke="var(--ink2)"/><text x="${X(v)}" y="${foot + 18}" text-anchor="${!v ? 'start' : X(v) > W - 24 ? 'end' : 'middle'}">${v}</text>`;
  g += `<line x1="${L}" x2="${W - L}" y1="${base + 2}" y2="${base + 2}" stroke="var(--line)"/><line x1="${L}" x2="${W - L}" y1="${foot}" y2="${foot}" stroke="var(--ink2)"/>`;
  if (pts.length) g += `<path d="M${pts.map(p => X(p[0]).toFixed(1) + ',' + Y(p[1]).toFixed(1)).join('L')}" fill="none" stroke="var(--blue)" stroke-width="2" stroke-linejoin="round"/>`;
  else g += `<text x="${W / 2}" y="120" text-anchor="middle">The curve could not be loaded.</text>`;
  const at = v => pts.reduce((a, p) => Math.abs(p[0] - v) < Math.abs(a[0] - v) ? p : a, pts[0]);
  rows.forEach((r, i) => {
    const on = i === picked;
    if (r.calc && r.calc[0] <= x1) {
      const x = X(r.calc[0]), h = 10 + 46 * Math.sqrt(r.calc[1] ?? 0);
      g += `<g data-row="${i}" style="cursor:pointer"><rect x="${x - 6}" y="${base + 4}" width="12" height="${foot - base - 4}" fill="transparent"/><line x1="${x}" x2="${x}" y1="${foot}" y2="${foot - h}" stroke="var(--orange)" stroke-width="${on ? 5 : 2.5}"${r.status === 'observed' ? '' : ' stroke-dasharray="3 3"'}/><title>Calculated ${r.calc[0]} cm⁻¹: ${NAME[r.status]}</title></g>`;
    }
    if (r.meas && r.meas[0] <= x1 && pts.length) {
      const x = X(r.meas[0]), y = Y(at(r.meas[0])[1]) - 9;
      g += r.status === 'observed'
        ? `<g data-row="${i}" style="cursor:pointer"><circle cx="${x}" cy="${y}" r="11" fill="transparent"/><circle cx="${x}" cy="${y}" r="${on ? 6 : 4}" fill="var(--ink)" stroke="var(--card)" stroke-width="2"/><title>Measured ${r.meas[0]} cm⁻¹: observed</title></g>`
        : `<text data-row="${i}" x="${x}" y="${y + 4}" text-anchor="middle" style="cursor:pointer;font-weight:700;font-size:${on ? 20 : 15}px;fill:var(--ink)">?<title>Measured ${r.meas[0]} cm⁻¹: unexplained</title></text>`;
    }
  });
  g += `<line id="cross" y1="${T}" y2="${foot}" stroke="var(--ink2)" stroke-dasharray="2 3" visibility="hidden" pointer-events="none"/><text id="cross-t" y="${T + 10}" visibility="hidden" pointer-events="none"></text>`;
  $('plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Measured spectrum of ${esc(s.mineral)}, entry ${esc(s.id)}, with the calculated bands below. The table lists all the bands.">${g}</svg>`;
  $('caption').textContent = `Blue curve: measured spectrum, entry ${s.id}. ` + (mat ? `Black dots: observed bands. Orange lines: calculated bands of ${mat.id}, taller when stronger, dashed when no measured band is paired. ` : '')
    + 'Hatched: region not measured. Horizontal axis: Raman shift (cm⁻¹).' + (hi > x1 ? ` The plot stops at ${Math.round(x1)} cm⁻¹. The table lists the bands above it.` : '');
  const svg = $('plot').firstElementChild, l = svg.querySelector('#cross'), t = svg.querySelector('#cross-t');
  svg.addEventListener('pointermove', e => {
    const b = svg.getBoundingClientRect(), v = ((e.clientX - b.left) * W / b.width - L) / w * x1;
    if (v < 0 || v > x1) return;
    const x = X(v), right = x > W - 170;
    l.setAttribute('x1', x); l.setAttribute('x2', x);
    t.setAttribute('x', x + (right ? -6 : 6)); t.setAttribute('text-anchor', right ? 'end' : 'start');
    t.textContent = `${Math.round(v)} cm⁻¹${v < lo || v > hi ? ', not measured' : ''}`;
    l.setAttribute('visibility', 'visible'); t.setAttribute('visibility', 'visible');
  });
  svg.addEventListener('pointerleave', () => { l.setAttribute('visibility', 'hidden'); t.setAttribute('visibility', 'hidden'); });
}
function bandTable() {
  const num = b => b ? b[0].toFixed(0) : '–';
  const diff = r => { if (!r.calc || !r.meas) return '–'; const d = Math.round(r.meas[0] - r.calc[0]); return d > 0 ? '+' + d : d < 0 ? '−' + -d : '0'; };
  const note = r => !r.calc ? '' : r.calc[2] === -1 ? '<br><span class="small">activity unknown</span>' : r.calc[1] !== null && r.calc[1] < .01 ? '<br><span class="small">calculated as very weak</span>' : '';
  $('bands').innerHTML = `<div class="scroll"><table><thead><tr><th scope="col">Status</th><th scope="col" class="n">Calculated</th><th scope="col" class="n">Measured</th><th scope="col" class="n">Difference</th></tr></thead><tbody>${rows.map((r, i) =>
    `<tr class="${i === picked ? 'on' : ''}"><td><button type="button" class="link" data-row="${i}">${SYM[r.status] || '?'} ${NAME[r.status] || 'No calculation'}</button>${note(r)}</td><td class="n">${num(r.calc)}</td><td class="n">${num(r.meas)}</td><td class="n">${diff(r)}</td></tr>`).join('')}</tbody></table></div>`;
}
function evidence() {
  const r = rows[picked], lo = +$('lo').value, hi = +$('hi').value, tol = $('tol').value;
  if (!r) { $('evidence').innerHTML = '<h3>Evidence</h3><p>No band selected.</p>'; return; }
  const v = (r.meas || r.calc)[0], group = /^C2? .*O[36]$/.test(cur.formula) ? 'carbonate' : / N2 O/.test(cur.formula) ? 'nitrate' : null;
  const cut = lo > Math.floor(cur.range[0]) || hi < Math.ceil(cur.range[1]);
  const say = {
    observed: `A measured band lies within ${tol} cm⁻¹ of the calculation.`,
    'not observed': `The region was measured, and no free band was found within ${tol} cm⁻¹. The band can be weak, hidden, or shifted by more than the tolerance. It is not proven absent.`,
    'not measured': 'This spectrum says nothing about this band. A new measurement is needed in this region.',
    unexplained: 'No calculated band is paired with this one. Possible origins: overtone, impurity, other phase, or a calculated position too far away.'
  }[r.status] || 'The database has no calculation for this phase. A calculation is needed.';
  const books = group ? DB.literature.filter(l => l.group === group && l.raman && v >= l.range[0] && v <= l.range[1]) : [];
  const items = [`<strong>Range.</strong> ${lo} to ${hi} cm⁻¹${cut ? ', shortened with the controls' : ''}.`];
  if (r.meas) items.push(`<strong>Observation.</strong> Band at ${r.meas[0]} cm⁻¹, height ${(100 * r.meas[1]).toFixed(0)}% of the strongest band. Source: <a href="${esc(cur.url)}">entry ${esc(cur.id)}</a>.`);
  if (r.calc) items.push(`<strong>Calculation.</strong> Mode at ${r.calc[0]} cm⁻¹, ${r.calc[2] === -1 ? 'Raman activity unknown' : 'active in Raman'}${r.calc[1] === null ? '' : `, intensity ${r.calc[1] < .01 ? 'below 1' : (100 * r.calc[1]).toFixed(0)}% of the strongest`}. Source: ${esc(mat.id)}, <a href="https://doi.org/10.24435/materialscloud:pg-h3">Bagheri and Komsa</a>.`);
  books.forEach(l => items.push(`<strong>Handbook.</strong> Region of the ${l.group} ion, ${l.range[0]} to ${l.range[1]} cm⁻¹, ${esc(l.raman)} in Raman. Source: Socrates (2001), p. ${l.page}.`));
  if (r.calc && r.meas) items.push(`<strong>Assignment.</strong> This pair is an interpretation. Author: automatic. Method: position within ${tol} cm⁻¹, one to one.`);
  $('evidence').innerHTML = `<h3>${SYM[r.status] || '?'} ${NAME[r.status] || 'No calculation'}: ${v.toFixed(0)} cm⁻¹</h3><p>${say}</p><ul>${items.map(i => `<li>${i}</li>`).join('')}</ul>`;
}

/* Navigation and start */
function show() {
  const ids = ['ask', 'spectra', 'database', 'about'], [h, arg] = location.hash.slice(1).split('/');
  if (h === 'main') return;
  const id = ids.includes(h) ? h : 'ask';
  ids.forEach(i => { $(i).hidden = i !== id; });
  document.querySelectorAll('nav a').forEach(a => a.getAttribute('href') === '#' + id ? a.setAttribute('aria-current', 'page') : a.removeAttribute('aria-current'));
  if (id === 'spectra') open(DB.spectra.some(s => s.id === arg) ? arg : cur ? cur.id : '1000438');
  if (id === 'ask') { if (DB.answers.items.some(q => q.id === arg)) ask(arg); else if (!turn) ask(DB.answers.items[0].id); }
}
async function start() {
  try {
    const [s, p, a, l, n] = await Promise.all(['spectra.json', 'phases.json', 'answers.json', 'literature.json', 'analyses.json'].map(load));
    Object.assign(DB, { spectra: s.spectra, phases: p.materials, answers: a, literature: l, analyses: n });
  } catch (e) {
    $('error').hidden = false;
    $('error').textContent = location.protocol === 'file:' ? 'The database cannot be read from a local file. Open the site through a web server.' : 'The database could not be loaded. Please reload the page.';
    return;
  }
  const A = DB.answers;
  $('recorded').innerHTML = `Choose a question. The searches run live. The conclusions are <strong>recorded answers</strong> of ${esc(A.model)}, ${esc(A.date)}. ${esc(A.checked)}.`;
  $('ai').textContent = `${A.model} wrote the code of this site and the recorded answers. ${A.how} ${A.checked}.`;
  $('questions').innerHTML = A.items.map(q => `<button type="button" data-q="${q.id}" aria-pressed="false">${esc(q.question)}</button>`).join('');
  $('mineral').innerHTML = [...new Set(DB.spectra.map(x => x.mineral))].sort().map(m => `<option>${esc(m)}</option>`).join('');
  document.addEventListener('click', e => {
    const q = e.target.closest('[data-q]'), o = e.target.closest('[data-open]'), r = e.target.closest('[data-row]');
    if (q) ask(q.dataset.q);
    if (o) location.hash = 'spectra/' + o.dataset.open;
    if (r) {
      const button = r.tagName === 'BUTTON';
      picked = +r.dataset.row; draw();
      if (button) document.querySelector(`#bands [data-row="${picked}"]`).focus({ preventScroll: true });
    }
  });
  $('mineral').addEventListener('change', e => { location.hash = 'spectra/' + DB.spectra.find(s => s.mineral === e.target.value).id; });
  $('spectrum').addEventListener('change', e => { location.hash = 'spectra/' + e.target.value; });
  for (const k of ['lo', 'hi']) $(k).addEventListener('input', () => {
    if (+$('hi').value - +$('lo').value < 50) $(k).value = k === 'lo' ? +$('hi').value - 50 : +$('lo').value + 50;
    picked = -1; draw();
  });
  $('tol').addEventListener('input', () => { picked = -1; draw(); });
  $('root').addEventListener('change', draw);
  $('reset').addEventListener('click', () => { $('tol').value = 30; $('root').checked = true; open(cur.id); });
  let wait;
  addEventListener('resize', () => { clearTimeout(wait); wait = setTimeout(() => { if (!$('spectra').hidden && cur) draw(); }, 150); });
  $('search').addEventListener('submit', async e => {
    e.preventDefault();
    const t = $('s-table').value, w = {};
    if ($('s-text').value.trim()) w.text = $('s-text').value;
    if ($('s-band').value) w.band = [+$('s-band').value, +$('s-tol').value || 10];
    if ($('s-cov').value && t === 'spectra') w.covers = +$('s-cov').value;
    $('results').innerHTML = '<p>Searching the database.</p>';
    try { const r = await find(t, w); $('results').innerHTML = `<p><strong>${count(r.length)}</strong></p>` + table(t, r); }
    catch (err) { $('results').innerHTML = '<p>This table could not be loaded.</p>'; }
  });
  addEventListener('hashchange', show);
  show();
  document.documentElement.dataset.ready = 'yes';
}
start();
