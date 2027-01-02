'use strict';
const $ = id => document.getElementById(id);
const esc = s => String(s ?? '').replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c])).replace(/cm-1/g, 'cm⁻¹');
const COMMON = { 'C Ca O3': 'CaCO3', 'C2 Ca Mg O6': 'CaMg(CO3)2', 'C2 Ba Ca O6': 'BaCa(CO3)2', 'O2 Si': 'SiO2', 'O2 Ti': 'TiO2', 'O2 Sn': 'SnO2', 'Ca N2 O6': 'Ca(NO3)2', 'Ca H8 N2 O10': 'Ca(NO3)2 · 4 H2O', 'Ba N2 O6': 'Ba(NO3)2' };
const sub = f => COMMON[f] ? COMMON[f].replace(/([A-Za-z)])(\d+)/g, '$1<sub>$2</sub>') : esc(f).replace(/([A-Za-z])(\d+(?:\.\d+)?)/g, '$1<sub>$2</sub>').replace(/ /g, '<wbr>');
const load = async f => { const r = await fetch('data/' + f); if (!r.ok) throw new Error(f); return r.json(); };
const DB = {}, curves = {};
const SYM = { observed: '●', 'not observed': '○', 'not measured': '▨', unexplained: '?' };
const NAME = { observed: 'Observed', 'not observed': 'Not observed', 'not measured': 'Region not measured', unexplained: 'Unexplained' };
const count = (n, w = 'record') => `${n.toLocaleString('en-US')} ${w}${n === 1 ? '' : 's'}`;
const KIND = { mineral: 'Minerals and inorganic compounds', solvent: 'Solvents and reagents', aromatic: 'Aromatic molecules' };
const SOURCE = {
  PBEsol: { functional: 'PBEsol functional', short: 'Bagheri and Komsa (2023)', url: 'https://doi.org/10.1038/s41597-023-01988-5', data: 'https://doi.org/10.24435/materialscloud:pg-h3' },
  PBE0: { functional: 'PBE0 functional', short: 'Li et al. (2024)', url: 'https://doi.org/10.1038/s41597-024-02924-x', data: 'https://github.com/caneparesearch/project_Raman' },
  B3LYP: { functional: 'B3LYP functional', short: 'the Zenodo record 20448730 (2026)', url: 'https://zenodo.org/records/20448730', data: 'https://zenodo.org/records/20448730' }
};
const laser = s => s.laser_nm ? s.laser_nm + ' nm' : 'laser not given', LIMIT = s => s.kind === 'mineral' ? 2000 : 3500;
/* Carbonate or nitrate: three oxygen atoms for each carbon or nitrogen, and only metals besides. */
function ionOf(f) {
  const n = {}; (f || '').replace(/([A-Z][a-z]?)([\d.]*)/g, (_, e, q) => { n[e] = +(q || 1); });
  const other = Object.keys(n).some(e => ['H', 'B', 'F', 'Si', 'P', 'S', 'Cl', 'As', 'Se', 'Br', 'I'].includes(e));
  if (f === 'Ca H8 N2 O10') return 'nitrate';
  return other || n.C && n.N ? null : n.C && Math.abs(n.O - 3 * n.C) < 1e-6 ? 'carbonate' : n.N && n.O === 3 * n.N ? 'nitrate' : null;
}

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
  if (name === 'calculated' && !DB.calculated) { const N = new Map(DB.phases.map(p => [p.id, p.name])), C = (await load('calculated.json')).materials; C.forEach(m => { m.mineral = N.get(m.id); }); DB.calculated = C; }
  if (name === 'gold' && !DB.gold) DB.gold = (await load('gold.json')).records.map(g => ({ ...g, gold: true, bands: g.modes.map(m => [m[0], m[2]]) }));   // positions and intensities unchanged
  const list = k => [].concat(w[k]);
  return DB[name].filter(r => {
    if (w.id && !list('id').includes(r.id)) return false;
    if (w.mineral && !(r.mineral || '').toLowerCase().startsWith(w.mineral)) return false;
    if (w.formula && !list('formula').includes(r.formula)) return false;
    if (w.sg && r.sg !== w.sg) return false;
    if (w.kind && r.kind !== w.kind) return false;
    if (w.group && r.group !== w.group) return false;
    if (w.covers && !(r.range && r.range[0] <= w.covers && r.range[1] >= w.covers)) return false;
    if (w.band) {
      const [v, t] = w.band;
      if (typeof r.band === 'number') { if (Math.abs(r.band - v) > t) return false; }
      else if (r.bands) { if (!r.bands.some(b => Math.abs(b[0] - v) <= t)) return false; }
      else if (!(name === 'literature' && r.range[0] <= v + t && r.range[1] >= v - t)) return false;
    }
    if (w.text) {
      const q = w.text.trim(), f = plain(r.formula);
      const hay = [r.id, r.mineral, r.sample, r.title, r.group, r.result, r.spectrum, r.proposal, r.words, r.method, r.system].join(' ').toLowerCase();
      if (!hay.includes(q.toLowerCase()) && !(f && atoms(q) && atoms(q) === atoms(f))) return false;
    }
    return true;
  });
}
const where = w => Object.entries(w).map(([k, v]) => k === 'covers' ? `range includes ${v} cm⁻¹`
  : k === 'band' ? `band at ${v[0]} ± ${v[1]} cm⁻¹` : k === 'sg' ? `space group number ${v}` : `${k} = ${[].concat(v).join(' or ')}`).join(', ');

const HEAD = {
  all: ['Record', 'Type', 'Name', 'Formula', 'Laser or functional', 'Bands (cm⁻¹)', 'Source'],
  spectra: ['Entry', 'Sample', 'Formula', 'Laser (nm)', 'Range (cm⁻¹)', 'Bands (cm⁻¹)', 'Source'],
  calculated: ['Material', 'Functional', 'Formula', 'Space group', 'Strongest calculated bands (cm⁻¹)'],
  gold: ['Record', 'System', 'Formula', 'Method', 'Strongest calculated bands (cm⁻¹)', 'Source'],
  analyses: ['Record', 'Subject', 'Method', 'Result', 'Label'],
  literature: ['Record', 'Group', 'Region (cm⁻¹)', 'Raman', 'Infrared', 'Source']
};
/* The strongest bands of a record, in order of position. */
const strongest = (r, n) => [...r.bands].filter(b => b[1] !== null).sort((a, b) => b[1] - a[1]).slice(0, n).map(b => b[0]).sort((a, b) => a - b).join(', ') + (r.bands.length > n ? ` (strongest of ${r.bands.length})` : '') || 'intensity not available';
const GOLD = '<a href="https://doi.org/10.1039/d6cp02208a">Tetenoire et al. (2026)</a>, <a href="https://creativecommons.org/licenses/by-nd/4.0/">CC BY-ND 4.0</a>';
const CELLS = {
  all: r => r.range ? [`<button type="button" class="link" data-open="${esc(r.id)}">${esc(r.id)}</button>${r.flag ? '<br>⚑ label to check' : ''}`, '● Measured', esc(r.mineral), sub(r.formula), laser(r), strongest(r, 6), `<a href="${esc(r.url)}">${r.kind === 'mineral' ? 'ROD' : esc(r.journal)}</a>, ${esc(r.year)}`]
    : r.gold ? [esc(r.id), '○ Calculated', esc(r.system), r.formula ? sub(r.formula) : '–', esc(r.method), strongest(r, 6), GOLD] : [esc(r.id), '○ Calculated', esc(r.mineral || '–'), sub(r.formula), esc(r.method), strongest(r, 6), `<a href="${SOURCE[r.method].url}">${SOURCE[r.method].short}</a>`],
  spectra: r => [`<button type="button" class="link" data-open="${esc(r.id)}">${esc(r.id)}</button>${r.flag ? '<br>⚑ label to check' : ''}`,
    esc(r.mineral), sub(r.formula), r.laser_nm || 'not given', `${r.range[0]} to ${r.range[1]}`, r.bands.length > 20 ? [...r.bands].sort((a, b) => b[1] - a[1]).slice(0, 20).map(b => b[0]).sort((a, b) => a - b).join(', ') + ` (the 20 strongest of ${r.bands.length})` : r.bands.map(b => b[0]).join(', '),
    `<a href="${esc(r.url)}">${r.kind === 'mineral' ? 'ROD' : esc(r.journal)}</a>, ${esc(r.year)}`],
  calculated: r => [esc(r.id), esc(r.method), sub(r.formula), `${esc(r.sg_name)} (${r.sg})`,
    r.bands.filter(b => b[1] !== null).sort((a, b) => b[1] - a[1]).slice(0, 6).map(b => b[0]).sort((a, b) => a - b).join(', ') || 'intensity not available'],
  gold: r => [esc(r.id), esc(r.system), r.formula ? sub(r.formula) : '–', esc(r.method), strongest(r, 6), GOLD],
  analyses: r => [r.id, r.title, r.method, r.result, r.label].map(esc),
  literature: r => [r.id, esc(r.group), `${r.range[0]} to ${r.range[1]}`, esc(r.raman || 'not given'), esc(r.ir), `${esc(r.source)} p. ${r.page}`]
};
function table(name, rows, max = 100) {
  if (!rows.length) return '<p>No record matches. This gap is itself a result.</p>';
  return `<div class="scroll"><table><thead><tr>${HEAD[name].map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${
    rows.slice(0, max).map(r => `<tr>${CELLS[name](r).map(c => `<td>${c}</td>`).join('')}</tr>`).join('')
  }</tbody></table></div>${rows.length > max ? `<p class="small">The first ${max} records are shown.</p>` : ''}`;
}

/* Query */
let turn = 0;
const EFFECT = { for: '▲ Supports', against: '▼ Against', neutral: '◆ Neutral' };
const list = a => a.length === 1 ? `<p>${esc(a[0])}</p>` : `<ul>${a.map(x => `<li>${esc(x)}</li>`).join('')}</ul>`;
const rich = s => esc(s).replace(/(CO|NO|TiO)(\d)(?:\)(\d))?/g, (_, a, n, m) => `${a}<sub>${n}</sub>${m ? `)<sub>${m}</sub>` : ''}`);
async function ask(id) {
  const q = DB.answers.items.find(x => x.id === id), t = ++turn;
  document.querySelectorAll('#questions button').forEach(b => b.setAttribute('aria-pressed', b.dataset.q === id));
  const back = DB.analyses.filter(a => a.question === id), open = q.requests.filter(r => r.status !== 'done').length;
  const request = r => `<div class="box"><h4>${esc(r.type)} <span class="tag ${r.status === 'done' ? 'c4' : 'c3'}">${r.status === 'done' ? '✓ Done' : '○ Open, not sent'}</span></h4><dl>
    <dt>What is missing</dt><dd>${rich(r.missing)}</dd><dt>What has to be done</dt><dd>${rich(r.action)}</dd><dt>Who can do it</dt><dd>${esc(r.who)}</dd>
    <dt>How to read the result</dt><dd><ul>${r.read.map(x => `<li>${rich(x)}</li>`).join('')}</ul></dd>${r.result ? `<dt>Result</dt><dd>Record ${esc(r.result)}, shown in step 4.</dd>` : ''}</dl></div>`;
  $('answer').innerHTML = `<div class="card answer"><h3>${rich(q.question)}</h3><p class="verdict">${rich(q.short)}</p>${q.answer.map(p => `<p>${esc(p)}</p>`).join('')}
    <p><strong>Strength of the evidence:</strong> ${rich(q.strength)}.</p>
    <p><button type="button" data-go="compare/${q.compare.join(',')}">Superimpose the spectra of this question</button>${q.view ? ` <button type="button" data-go="spectra/${q.view.join('/')}">See this vibration move</button>` : ''}</p></div>
  <div class="step c1"><h3>1. Librarian <span>finds the records (live search)</span></h3><p>The question becomes searches in the tables. Nothing is interpreted here. Open a line to see the records.</p><div id="found"><p>Searching the database.</p></div></div>
  <div class="step c2"><h3>2. Analyzer <span>weighs the evidence (recorded answer)</span></h3><p>Each step looks at some records, and says if they support the answer.</p>
    ${q.steps.map((s, i) => `<div class="box"><h4>${i + 1}. ${rich(s.title)} <span class="tag">${EFFECT[s.effect]}</span></h4><p><strong>The records say:</strong> ${rich(s.found)}</p><p><strong>This means:</strong> ${rich(s.means)}</p></div>`).join('')}
    <h4>Other explanations</h4>${list(q.alternatives)}<h4>Limits</h4><p>${rich(q.limits)}</p><h4>What would change this answer</h4><p>${rich(q.change)}</p></div>
  <div class="step c3"><h3>3. Advisor <span>proposes what to do next</span></h3><p>When the records are not enough, the advisor writes a request, from the cheapest step to the most expensive: a quick analysis, a calculation, a measurement, and a direct test as the last recourse. A person always decides. <strong>You have nothing to do:</strong> the open requests show what the advisor would ask to a laboratory.</p>${q.requests.map(request).join('')}</div>
  <div class="step c4"><h3>4. Return <span>stores the new result</span></h3><p>A finished request becomes a new record of the database, with its method and its origin. The next question can use it.</p>
    ${back.length ? `<p><strong>${count(back.length, 'new record')}:</strong></p><div class="box">${table('analyses', back)}</div><p><strong>What it changed.</strong> ${rich(q.returned)}</p>` : '<p><strong>No new record yet.</strong> No request of this question has been performed.</p>'}
    ${open ? `<p><strong>Still waiting:</strong> ${count(open, 'open request')}. The answer above can change when a result arrives.</p>` : ''}</div>`;
  const parts = await Promise.all(q.plan.map(async p => {
    try {
      const r = await find(p.table, p.where);
      return `<details class="box"><summary>${esc(p.text)}: <strong>${count(r.length)}</strong></summary><p class="small">Search in the table "${esc(p.table)}": ${esc(where(p.where))}</p>${table(p.table, r)}</details>`;
    } catch (e) { return `<p>${esc(p.text)}: the search could not read the database.</p>`; }
  }));
  if (t === turn) $('found').innerHTML = parts.join('');
}

/* Spectra */
let cur, mat, rows = [], picked = -1, allBands = false, restOpen = false;      // restOpen: the evidence below the score is unfolded
const FIRST = 10;                                       // bands listed before the table is expanded
function fillSpectra(m) {
  $('spectrum').innerHTML = DB.spectra.filter(s => s.mineral === m).map(s => `<option value="${s.id}">${s.id}, ${laser(s)}, ${s.range[0]} to ${s.range[1]}${s.flag ? ' ⚑' : ''}</option>`).join('');
}
async function open(id, freq, use) {
  const s = DB.spectra.find(x => x.id === id);
  const fit = s.calculated.map(i => DB.phases.find(m => m.id === i));
  if (cur !== s) allBands = false; restOpen = false;
  cur = s; mat = fit.find(m => m.id === use) || fit[0]; picked = -1;
  $('calc-box').hidden = fit.length < 2; $('calc').innerHTML = fit.map(m => `<option value="${m.id}"${m === mat ? ' selected' : ''}>${m.id}, ${SOURCE[m.method].functional}</option>`).join('');
  $('mineral').value = s.mineral; fillSpectra(s.mineral); $('spectrum').value = id;
  for (const k of ['lo', 'hi']) { $(k).min = Math.floor(s.range[0]); $(k).max = Math.ceil(s.range[1]); }
  $('lo').value = Math.floor(s.range[0]); $('hi').value = Math.ceil(s.range[1]);
  $('flag').hidden = !s.flag; $('flag').textContent = s.flag ? '⚑ ' + s.flag : '';
  $('meta').innerHTML = `${sub(s.formula)}${s.kind !== 'mineral' ? '' : s.sg_name ? ', space group ' + esc(s.sg_name) : ', space group not given'}. Sample: ${esc(s.sample || 'not given')}. Laser: ${s.laser_nm ? s.laser_nm + ' nm' : 'not given'}. Measured from ${s.range[0]} to ${s.range[1]} cm⁻¹. ${s.note ? esc(s.note) + ' ' : ''}${esc(s.authors.join('; '))} (${esc(s.year)}). <em>${esc(s.title)}</em>. ${esc(s.journal)}. <a href="${esc(s.url)}">Entry ${esc(s.id)}</a>. ${esc(s.license)}.`;
  cmpDefault(s);
  const mine = mat; await Promise.all([curveOf(id), mat && structureOf(mat.id), mat && positions()]);
  if (cur !== s || mat !== mine) return;
  draw(); setStructure(mat && mat.id);
  // One band is open at the start, so that its evidence and its score are visible: the one asked for, or the strongest band with an assignment
  const best = rows.reduce((a, r, i) => r.calc && r.meas && (a < 0 || r.meas[1] > rows[a].meas[1]) ? i : a, -1), asked = freq ? rows.findIndex(r => r.calc && Math.abs(r.calc[0] - freq) < .3) : -1;
  picked = asked >= 0 ? asked : best; if (picked >= 0) { draw(); if (asked < 0) setMode(modeOf(mat, rows[picked].calc)); }
  const m = freq && V3.id && mat && V3.id === mat.id && V3.data[V3.id].modes.find(q => Math.abs(q.f - freq) < .3);
  if (m) { setMode(m); $('h-3d').scrollIntoView(); }
}
function draw() {
  const s = cur, lo = +$('lo').value, hi = +$('hi').value, tol = +$('tol').value;
  $('lo-out').textContent = lo + ' cm⁻¹'; $('hi-out').textContent = hi + ' cm⁻¹'; $('tol-out').textContent = '± ' + tol + ' cm⁻¹';
  rows = compare(s, mat, lo, hi, tol);
  const n = k => rows.filter(r => r.status === k).length;
  $('summary').innerHTML = mat ? Object.keys(SYM).map(k => `<b>${SYM[k]} ${NAME[k]}: ${n(k)}</b>`).join(' ')
    : `The database has no calculated spectrum for this compound. ${count(rows.length, 'measured band')} to explain.`;
  plot(s, lo, hi); bandTable(); evidence();
}
function plot(s, lo, hi) {
  const W = Math.max(320, Math.min(1050, $('plot').clientWidth || 900)), H = 366, L = 40, T = 24, base = 246, foot = 314, w = W - L - 12;
  const x1 = Math.max(1200, Math.min(LIMIT(s), Math.max(s.range[1], ...(mat ? mat.bands.map(b => b[0]) : [])) + 40)), X = v => L + w * v / x1;
  const c = curves[s.id] || { x: [], y: [] };
  const pts = c.x.map((x, i) => [x, c.y[i]]).filter(p => p[0] >= lo && p[0] <= hi && p[0] <= x1 && p[1] !== 0);
  const mn = Math.min(...pts.map(p => p[1])), mx = Math.max(...pts.map(p => p[1])), root = $('root').checked;
  const Y = v => { const t = (v - mn) / (mx - mn || 1); return base - (root ? Math.sqrt(t) : t) * (base - T - 34); };
  let g = '<defs><pattern id="hx" width="7" height="7" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="7" stroke="var(--hatch)" stroke-width="2"/></pattern></defs>';
  const zone = (a, b) => {
    if (b <= a) return;
    g += `<rect x="${X(a)}" y="${T}" width="${X(b) - X(a)}" height="${foot - T}" fill="url(#hx)" opacity=".55"/>`;
    if (X(b) - X(a) > 90) g += `<text x="${(X(a) + X(b)) / 2}" y="${T - 8}" text-anchor="middle">not measured</text>`;
  };
  zone(0, Math.min(lo, x1)); zone(hi, x1);
  for (let v = 0; v <= x1; v += (W < 520 ? 400 : 200) * (x1 > 2400 ? 2 : 1)) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${foot}" y2="${foot + 5}" stroke="var(--ink2)"/><text x="${X(v)}" y="${foot + 18}" text-anchor="${!v ? 'start' : X(v) > W - 24 ? 'end' : 'middle'}">${v}</text>`;
  g += `<line x1="${L}" x2="${W - 12}" y1="${base + 2}" y2="${base + 2}" stroke="var(--line)"/><line x1="${L}" x2="${W - 12}" y1="${foot}" y2="${foot}" stroke="var(--ink2)"/>`
    + `<text class="axis" x="${L + w / 2}" y="${H - 8}" text-anchor="middle">Raman shift (cm⁻¹)</text><text class="axis" transform="translate(14 ${(T + base) / 2}) rotate(-90)" text-anchor="middle">Measured intensity</text><text class="axis" transform="translate(14 ${foot - 30}) rotate(-90)" text-anchor="middle">Calc.</text><line x1="26" x2="26" y1="${T + 4}" y2="${base - 4}" stroke="var(--blue)" stroke-width="3"/><line x1="26" x2="26" y1="${base + 8}" y2="${foot}" stroke="var(--orange)" stroke-width="3"/>`;
  if (pts.length) g += `<path d="M${pts.map(p => X(p[0]).toFixed(1) + ',' + Y(p[1]).toFixed(1)).join('L')}" fill="none" stroke="var(--blue)" stroke-width="2" stroke-linejoin="round"/>`;
  else g += `<text x="${W / 2}" y="120" text-anchor="middle">The curve could not be loaded.</text>`;
  const at = v => pts.reduce((a, p) => Math.abs(p[0] - v) < Math.abs(a[0] - v) ? p : a, pts[0]);
  rows.forEach((r, i) => {
    const on = i === picked;
    if (r.calc && r.calc[0] <= x1) {
      const x = X(r.calc[0]), v1 = r.calc[1] ?? 0, h = 10 + 46 * (root ? Math.sqrt(v1) : v1);
      g += `<g data-row="${i}" style="cursor:pointer"><rect x="${x - 6}" y="${base + 4}" width="12" height="${foot - base - 4}" fill="transparent"/><line x1="${x}" x2="${x}" y1="${foot}" y2="${foot - h}" stroke="var(--orange)" stroke-width="${on ? 5 : 2.5}"${r.status === 'observed' ? '' : ' stroke-dasharray="3 3"'}/><title>Calculated ${r.calc[0]} cm⁻¹: ${NAME[r.status]}</title></g>`;
    }
    if (r.meas && r.meas[0] <= x1 && pts.length) {
      const x = X(r.meas[0]), y = Y(at(r.meas[0])[1]) - 9;
      g += r.status === 'observed'
        ? `<g data-row="${i}" style="cursor:pointer"><circle cx="${x}" cy="${y}" r="11" fill="transparent"/><circle cx="${x}" cy="${y}" r="${on ? 6 : 4}" fill="var(--ink)" stroke="var(--card)" stroke-width="2"/><title>Measured ${r.meas[0]} cm⁻¹: observed</title></g>`
        : `<text data-row="${i}" x="${x}" y="${y + 4}" text-anchor="middle" style="cursor:pointer;font-weight:700;font-size:${on ? 20 : 15}px;fill:var(--ink)">?<title>Measured ${r.meas[0]} cm⁻¹: unexplained</title></text>`;
    }
  });
  const tags = [];
  rows.map((r, i) => [r, i]).filter(([r]) => r.meas && r.meas[0] <= x1 && pts.length).sort((a, b) => (b[1] === picked) - (a[1] === picked) || b[0].meas[1] - a[0].meas[1]).forEach(([r]) => {
    const x = Math.max(L + 14, Math.min(W - 26, X(r.meas[0]))), y = Y(at(r.meas[0])[1]) - 20;
    if (tags.some(q => Math.abs(q[0] - x) < 32 && Math.abs(q[1] - y) < 14)) return;
    tags.push([x, y]); g += `<text class="peak" x="${x}" y="${y}" text-anchor="middle" pointer-events="none">${r.meas[0].toFixed(0)}</text>`;
  });
  g += `<line id="cross" y1="${T}" y2="${foot}" stroke="var(--ink2)" stroke-dasharray="2 3" visibility="hidden" pointer-events="none"/><text id="cross-t" y="${T + 10}" visibility="hidden" pointer-events="none"></text>`;
  $('plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Measured spectrum of ${esc(s.mineral)}, entry ${esc(s.id)}, with the calculated bands below. The table lists all the bands.">${g}</svg>`;
  $('caption').textContent = `Blue curve: measured spectrum, entry ${s.id}, in arbitrary units. The numbers give the positions of the measured bands. ` + (mat ? `Black dots: observed bands. Orange lines: calculated bands of ${mat.id}, taller when stronger, dashed when no measured band is paired. ` : '')
    + 'Hatched: region not measured.' + (hi > x1 ? ` The plot stops at ${Math.round(x1)} cm⁻¹. The table lists the bands above it.` : '');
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
  const ahead = mat && PR.pos && PR.pos.materials[mat.id], fore = r => { const p = predicted(mat, r.calc); return p ? `${p.at.toFixed(0)} ± ${p.half.toFixed(0)}` : '–'; };
  $('bands').innerHTML = `<div class="scroll"><table><thead><tr><th scope="col">Status</th>${mat ? '<th scope="col">Reliability (0 to 5)</th>' : ''}<th scope="col" class="n">Calculated</th>${ahead ? '<th scope="col" class="n">Predicted</th>' : ''}<th scope="col" class="n">Measured</th><th scope="col" class="n">Difference</th></tr></thead><tbody>${rows.map((r, i) =>
    `<tr class="${i === picked ? 'on' : ''}"${i >= FIRST && !allBands ? ' hidden' : ''}><td><button type="button" class="link" data-row="${i}">${SYM[r.status] || '?'} ${NAME[r.status] || 'No calculation'}</button>${note(r)}</td>${mat ? `<td>${r.calc && r.meas ? (k => `<button type="button" class="bare" data-row="${i}" data-score aria-label="${k === null ? 'Score not calculated. Why?' : `Score ${k} of 5. How was it given?`}">${scoreMark(k)}</button>`)(rate(cur, mat, r.calc[0], r.meas[0], +$('tol').value).score) : '–'}</td>` : ''}<td class="n">${num(r.calc)}</td>${ahead ? `<td class="n">${fore(r)}</td>` : ''}<td class="n">${num(r.meas)}</td><td class="n">${diff(r)}</td></tr>`).join('')}</tbody></table></div>${rows.length > FIRST ? `<p><button type="button" id="more" aria-expanded="${allBands}">${allBands ? 'Show the first 10 bands only' : `Show all ${rows.length} bands`}</button></p>` : ''}`;
}
function evidence() {
  const r = rows[picked], lo = +$('lo').value, hi = +$('hi').value, tol = $('tol').value;
  if (!r) { $('evidence').innerHTML = '<h3>Evidence</h3><p>No band selected.</p>'; return; }
  const v = (r.meas || r.calc)[0], group = ionOf(cur.formula);
  const cut = lo > Math.floor(cur.range[0]) || hi < Math.ceil(cur.range[1]), m = r.calc && modeOf(mat, r.calc);
  const say = {
    observed: 'A measured band and a calculated vibration are found at close positions.',
    'not observed': `The spectrum covers this position, and no free band was found within ${tol} cm⁻¹. The band can be weak, hidden, or shifted by more than the tolerance. It is not proven absent.`,
    'not measured': `The spectrum ${cut ? 'is shortened with the controls and ' : ''}covers ${lo} to ${hi} cm⁻¹ only. The band is expected outside, so this spectrum says nothing about it. A new measurement is needed in this region.`,
    unexplained: 'A band is measured here, and no calculated vibration is paired with it. Possible origins: overtone, impurity, other phase, or a calculated position too far away.'
  }[r.status] || 'The database has no calculation for this compound. A calculation is needed.';
  const books = group ? DB.literature.filter(l => l.group === group && l.raman && v >= l.range[0] && v <= l.range[1]) : [];
  const box = (c, title, text, link) => `<div class="ev ${c}"><h4>${title}</h4><p>${text}</p>${link ? `<p class="small">Source: ${link}</p>` : ''}</div>`;
  const entry = `<a href="${esc(cur.url)}">${cur.kind === 'mineral' ? 'Raman Open Database, entry ' + esc(cur.id) : esc(cur.journal) + ', record ' + esc(cur.id) + ' of this site'}</a> (${esc(cur.authors[0] || 'author not given')}${cur.authors.length > 1 ? ' et al.' : ''}, ${esc(cur.year)})`;
  const calcs = mat && `<a href="${SOURCE[mat.method].url}">${SOURCE[mat.method].short}</a>, <a href="${SOURCE[mat.method].data}">data</a>, ${SOURCE[mat.method].functional}, record ${esc(mat.id)}`;
  let h = '', top = '';
  if (r.meas) h += box('c1', 'Measured', `Band at <strong>${r.meas[0]} cm⁻¹</strong>. Its height is ${r.meas[1] < .01 ? 'below 1' : (100 * r.meas[1]).toFixed(0)}% of the strongest band.`, entry);
  if (r.calc) h += box('c3', 'Calculated', `Vibration at <strong>${r.calc[0]} cm⁻¹</strong>${m && m.label ? `, symmetry ${esc(m.label)}` : ''}, ${r.calc[2] === -1 ? 'Raman activity unknown' : 'active in Raman'}${r.calc[1] === null ? '' : `, intensity ${r.calc[1] < .01 ? 'below 1' : (100 * r.calc[1]).toFixed(0)}% of the strongest`}.${m && m.u ? ` Share of the motion: ${moving(m)}. <button type="button" class="link" data-3d>See it move</button>` : ''}`, calcs);
  const pre = predicted(mat, r.calc);
  if (pre) h += box('c3', 'Predicted position', `A random forest expects the measured band at <strong>${pre.at.toFixed(0)} ± ${pre.half.toFixed(0)} cm⁻¹</strong>. ${r.meas ? Math.abs(r.meas[0] - pre.at) <= pre.half ? 'The measured band is inside this interval.' : 'The measured band is outside this interval, so the pair needs caution.' : 'This is the region to look at.'} This is a 95% interval. The forest did not see this compound. <a href="#prediction/${cur.id}">Precision of the forest</a>`, '');
  if (r.calc && r.meas) {
    const d = r.meas[0] - r.calc[0];
    h += box('c2', 'Assignment (an interpretation)', `The measured band at ${r.meas[0]} cm⁻¹ is <strong>proposed</strong> to be the vibration calculated at ${r.calc[0]} cm⁻¹. Reason: the positions differ by ${Math.abs(d).toFixed(1)} cm⁻¹, less than the tolerance of ${tol} cm⁻¹, and each band is used once. Intensity and symmetry were not checked.`,
      `automatic pairing of this site, not the authors of the spectrum. <a href="#method">Method and limits</a>`);
    top = weighBox(cur, mat, r.calc[0], r.meas[0], +tol);
  } else if (r.meas) h += box('c2', 'Assignment (an interpretation)', 'None is proposed. The band stays visible, because it can carry information.', '');
  books.forEach(l => { h += box('c4', 'Handbook', `Bands of the ${l.group} ion are expected from ${l.range[0]} to ${l.range[1]} cm⁻¹, ${esc(l.raman)} in Raman. This is a wide region, so it supports the type of vibration only.`, `Socrates (2001), p. ${l.page}. Printed book, no link. <a href="#about">Full reference</a>`); });
  $('evidence').innerHTML = `<h3>${SYM[r.status] || '?'} ${NAME[r.status] || 'No calculation'}: ${v.toFixed(0)} cm⁻¹</h3>${top ? `${top}<details id="rest"${restOpen ? ' open' : ''}><summary>Evidence: measured, calculated, predicted, assignment</summary><p>${say}</p>${h}</details>` : `<p>${say}</p>${h}`}`;
}

/* Navigation and start */
function show() {
  const ids = ['database', 'check', 'spectra', 'prediction', 'ask', 'method', 'about']; let [h, arg, extra] = location.hash.slice(1).split('/');
  if (h === 'main') return;
  const pick = h === 'compare' ? (arg || '').split(',').filter(i => DB.spectra.some(s => s.id === i)) : [];
  if (pick.length) { h = 'spectra'; arg = pick[0]; }
  const id = ids.includes(h) ? h : 'database';
  ids.forEach(i => { $(i).hidden = i !== id; });
  document.querySelectorAll('nav a').forEach(a => a.getAttribute('href') === '#' + id ? a.setAttribute('aria-current', 'page') : a.removeAttribute('aria-current'));
  if (id === 'spectra') open(DB.spectra.some(s => s.id === arg) ? arg : cur ? cur.id : '1000438', +extra).then(() => { if (pick.length) { $('cmp-box').open = true; cmpSet(pick); $('cmp-box').scrollIntoView(); } });
  if (id === 'method' && !$('m-scatter').textContent) { const a = DB.rel.between_samples, b = DB.rel.between_laboratories; reliabilityTest(); $('m-scatter').textContent = `${a.median} cm⁻¹ (median of ${a.pairs.toLocaleString('en-US')} pairs), and by less than ${a.p95} cm⁻¹ for 95% of them. Between two laboratories, the median is ${b.median} cm⁻¹ (${b.pairs.toLocaleString('en-US')} pairs)`; }
  if (id === 'method' && arg === 'reliability') $('m-rel').scrollIntoView();
  if (id === 'check') showCheck();
  if (id === 'prediction') showPrediction(arg);
  if (id === 'database' && !$('results').innerHTML) search();
  if (id === 'ask') { if (DB.answers.items.some(q => q.id === arg)) ask(arg); else if (!turn) ask(DB.answers.items[0].id); }
}
let tableName = 'all', searchTurn = 0, found = [], pageNo = 0;
const PAGE = 50, TABLES = { all: ['All', 'measured and calculated'], spectra: ['Measured spectra', 'with range, conditions and source'], calculated: ['Calculated crystals', 'with their Raman bands'], gold: ['Gold systems', 'calculated, with four methods'] };
/* One page of the results, 50 records at most. */
function showPage(n, focus) {
  const last = Math.max(0, Math.ceil(found.length / PAGE) - 1); pageNo = Math.max(0, Math.min(last, n)); const a = pageNo * PAGE, t = tableName;
  const pager = last ? `<nav class="pager" aria-label="Pages of the results"><button type="button" data-page="0"${pageNo ? '' : ' disabled'}>First</button><button type="button" data-page="${pageNo - 1}"${pageNo ? '' : ' disabled'}>‹ Previous</button><span>Page ${pageNo + 1} of ${last + 1}</span><button type="button" data-page="${pageNo + 1}"${pageNo < last ? '' : ' disabled'}>Next ›</button><button type="button" data-page="${last}"${pageNo < last ? '' : ' disabled'}>Last</button></nav>` : '';
  $('results').innerHTML = `<p id="res-h" tabindex="-1"><strong>${TABLES[t][0]}: ${count(found.length)}</strong>${last ? `, ${(a + 1).toLocaleString('en-US')} to ${Math.min(a + PAGE, found.length).toLocaleString('en-US')} shown` : ''}${t === 'calculated' || t === 'gold' ? '' : '. Select an entry to see its spectrum.'}</p>` + (t === 'gold' ? '<p class="small">Positions and Raman intensities as given by the source, without any change. Negative positions are unstable or residual vibrations of the calculation. These records have no measured spectrum here, so they have no reliability score.</p>' : '') + pager + table(t, found.slice(a, a + PAGE)) + pager;
  if (focus) { $('res-h').focus({ preventScroll: true }); $('res-h').scrollIntoView(); }
}
async function search() {
  const t = tableName, n = ++searchTurn, w = {};
  document.querySelectorAll('#tables button').forEach(b => b.setAttribute('aria-pressed', b.dataset.table === t));
  const calcOnly = t === 'calculated' || t === 'gold'; $('cov-box').hidden = $('kind-box').hidden = calcOnly;
  if ($('s-text').value.trim()) w.text = $('s-text').value;
  if ($('s-band').value) w.band = [+$('s-band').value, +$('s-tol').value || 10];
  if ($('s-cov').value && !calcOnly) w.covers = +$('s-cov').value;
  if ($('s-kind').value && !calcOnly) w.kind = $('s-kind').value;
  $('results').innerHTML = '<p>Searching the database.</p>';
  let r = null;
  try { r = t === 'all' ? (await Promise.all([find('spectra', w), find('calculated', w), find('gold', w)])).flat() : await find(t, w); } catch (err) { r = null; }
  if (n !== searchTurn) return;
  if (r) { found = r; showPage(0); } else $('results').innerHTML = '<p>The records could not be loaded.</p>';
}
async function start() {
  try {
    const [s, p, a, l, n, r, q] = await Promise.all(['spectra.json', 'phases.json', 'answers.json', 'literature.json', 'analyses.json', 'structures.json', 'reliability.json'].map(load));
    Object.assign(DB, { spectra: s.spectra, phases: p.materials, answers: a, literature: l, analyses: n, have: new Set(r), rel: q });
  } catch (e) {
    $('error').hidden = false;
    $('error').textContent = location.protocol === 'file:' ? 'The database cannot be read from a local file. Open the site through a web server.' : 'The database could not be loaded. Please reload the page.';
    return;
  }
  const A = DB.answers;
  $('recorded').innerHTML = `Choose a question. The searches run live. The conclusions are <strong>recorded answers</strong> of ${esc(A.model)}, ${esc(A.date)}. ${esc(A.checked)}.`;
  $('ai').textContent = `${A.model} wrote the code of this site and the recorded answers. ${A.how} ${A.checked}.`;
  $('tables').innerHTML = Object.entries(TABLES).map(([k, v]) => `<button type="button" data-table="${k}" aria-pressed="false"><b>${(k === 'all' ? A.counts.spectra + A.counts.calculated + A.counts.gold : A.counts[k]).toLocaleString('en-US')}</b>${v[0]}<br><span>${v[1]}</span></button>`).join('');
  $('questions').innerHTML = A.items.map(q => `<button type="button" data-q="${q.id}" aria-pressed="false">${esc(q.question)}</button>`).join('');
  $('mineral').innerHTML = Object.entries(KIND).map(([k, v]) => `<optgroup label="${v}">${[...new Set(DB.spectra.filter(x => x.kind === k).map(x => x.mineral))].sort((p, q) => p.localeCompare(q)).map(m => `<option value="${esc(m)}">${esc(m)}</option>`).join('')}</optgroup>`).join('');
  $('s-kind').innerHTML = '<option value="">All</option>' + Object.entries(KIND).map(([k, v]) => `<option value="${k}">${v}</option>`).join('');
  document.addEventListener('click', e => {
    const q = e.target.closest('[data-q]'), o = e.target.closest('[data-open]'), r = e.target.closest('[data-row]');
    const tb = e.target.closest('[data-table]'), go = e.target.closest('[data-go]');
    if (tb) { tableName = tb.dataset.table; search(); }
    const pg = e.target.closest('[data-page]'); if (pg) showPage(+pg.dataset.page, true);
    if (e.target.id === 'more') { allBands = !allBands; bandTable(); $('more').focus({ preventScroll: true }); }
    if (go) location.hash = go.dataset.go;
    if (e.target.closest('[data-how]')) $('how').open = !$('how').open;
    if (e.target.closest('[data-3d]')) $('h-3d').scrollIntoView();
    if (q) ask(q.dataset.q);
    if (o) location.hash = 'spectra/' + o.dataset.open;
    if (r) {
      const button = r.tagName === 'BUTTON'; restOpen = !('score' in r.dataset);          // a score shows the score only, a band shows its evidence
      picked = +r.dataset.row; if (picked >= FIRST) allBands = true; draw();
      if (rows[picked].calc) setMode(modeOf(mat, rows[picked].calc));
      if ('score' in r.dataset) { $('how').open = true; $('how').firstElementChild.focus({ preventScroll: true }); $('evidence').scrollIntoView({ block: 'start' }); }
      else if (button) document.querySelector(`#bands [data-row="${picked}"]`).focus({ preventScroll: true });
    }
  });
  $('mineral').addEventListener('change', e => { location.hash = 'spectra/' + DB.spectra.find(s => s.mineral === e.target.value).id; });
  $('spectrum').addEventListener('change', e => { location.hash = 'spectra/' + e.target.value; });
  $('calc').addEventListener('change', e => open(cur.id, 0, e.target.value));
  for (const k of ['lo', 'hi']) $(k).addEventListener('input', () => {
    if (+$('hi').value - +$('lo').value < 50) $(k).value = k === 'lo' ? +$('hi').value - 50 : +$('lo').value + 50;
    picked = -1; draw();
  });
  $('tol').addEventListener('input', () => { picked = -1; draw(); });
  $('root').addEventListener('change', draw);
  $('reset').addEventListener('click', () => { $('tol').value = 30; $('root').checked = false; open(cur.id, 0, mat && mat.id); });
  let wait;
  addEventListener('resize', () => { clearTimeout(wait); wait = setTimeout(() => { if (!$('spectra').hidden && cur) { draw(); drawCompare(); }
    if (!$('prediction').hidden && PR.id) { drawPosition(PR.id, PR.vib); positionTest(); if (PR.fam && $('fam-box').open) { drawFamily(PR.rec); drawMap(); } } if (!$('check').hidden && CK.round.length && !$('ck-item').hidden && !CK.said[CK.at]) drawItem(); }, 150); });
  $('search').addEventListener('submit', e => { e.preventDefault(); search(); });
  $('s-clear').addEventListener('click', () => { $('search').reset(); search(); });
  startCompare(); start3d(); startCheck(); startPrediction();
  $('cmp-box').addEventListener('toggle', () => { if ($('cmp-box').open && cur) drawCompare(); });
  addEventListener('hashchange', show);
  show();
  document.documentElement.dataset.ready = 'yes';
}
start();
