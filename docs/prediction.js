'use strict';
/* Random forests, groups and principal components. All are stored. Each prediction comes from a forest that never saw the compound. */
const PR = { fam: null, all: null, pos: null, rec: null, map: null };
const cent = v => Math.round(100 * v) + '%', an = w => (/^[aeiou]/.test(w) ? 'an ' : 'a ') + w;
async function positions() { if (!PR.pos) { try { PR.pos = await load('prediction_position.json'); } catch (e) { PR.pos = { materials: {} }; } } return PR.pos; }
/* Prediction for one calculated band: position, and interval of two sigma. */
const predicted = (mat, b) => { const l = PR.pos && mat && PR.pos.materials[mat.id], p = l && b && l.find(q => Math.abs(q[0] - b[0]) < .05); return p ? { at: p[1], half: 2 * p[2] } : null; };
const won = r => r[2].indexOf(Math.max(...r[2]));
function famList(name) { $('p-spec').innerHTML = DB.spectra.filter(s => s.mineral === name && PR.map.has(s.id)).map(s => `<option value="${s.id}">${s.id}, ${laser(s)}</option>`).join(''); }
async function drawFamily(id) {
  const r = PR.map.get(id), s = DB.spectra.find(x => x.id === id), C = PR.fam.classes, [lo, , w] = PR.fam.windows, k = won(r), ok = k === r[1]; PR.rec = id;
  $('p-min').value = s.mineral; famList(s.mineral); $('p-spec').value = id;
  const span = i => `${lo + i * w} to ${lo + (i + 1) * w} cm⁻¹`, order = C.map((c, i) => i).sort((a, b) => r[2][b] - r[2][a]);
  $('p-says').innerHTML = `<p class="verdict">${C[k][0].toUpperCase() + C[k].slice(1)}</p><p><strong>${ok ? '✓ Right' : '✗ Wrong'}.</strong> ${esc(s.mineral)}, ${sub(s.formula)}, is ${an(C[r[1]])}.</p>
    <h4>Votes of the trees</h4><div class="bars">${order.map(i => `<div class="bar"><span>${C[i]}${i === r[1] ? ' <span class="small">(true)</span>' : ''}</span><i><b class="${i === k ? 'top' : ''}" style="width:${Math.max(.5, 100 * r[2][i])}%"></b></i><span class="n">${cent(r[2][i])}</span></div>`).join('')}</div>`;
  $('p-why').innerHTML = `<h4>What weighed the most</h4><ul>${r[3].map(([i, h, e]) => `<li>${span(i)}: ${h ? `a band, ${cent(h)} of the strongest` : 'no band'}. ${e > 0 ? '▲ For' : '▼ Against'} ${C[k]}.</li>`).join('')}</ul>
    ${r[4] ? `<h4>One tree, step by step</h4><ol>${r[4][0].map(([i, t, yes]) => `<li>Is there a band from ${span(i)}${t >= .01 ? `, above ${cent(t)} of the strongest` : ''}? <strong>${yes ? 'Yes' : 'No'}.</strong></li>`).join('')}</ol><p>This tree votes for <strong>${C[k]}</strong>. It is one of the shortest. The others ask other questions, and the forest counts all the votes.</p>` : ''}`;
  const c = await curveOf(id); if (PR.rec !== id) return;
  smallPlot($('p-plot'), c, Math.max(s.range[0], lo), Math.min(s.range[1], PR.fam.windows[1]), { zones: r[3].map(([i]) => [Math.max(s.range[0], lo + i * w), Math.min(s.range[1], lo + (i + 1) * w), span(i)]), height: 330, label: `Measured spectrum of ${s.mineral}, with the windows that weighed the most` });
}
function familyTest() {
  const t = PR.fam.test, C = PR.fam.classes, r = v => v[0].toFixed(2) === v[1].toFixed(2) ? cent(v[0]) : `${Math.round(100 * v[0])} to ${cent(v[1])}`;
  $('p-short').textContent = `Right for ${r(t.forest)} of the spectra`;
  $('p-test').innerHTML = `<p>${t.spectra} spectra of ${t.compounds} compounds. Each compound is predicted by a forest that never saw it. The test was repeated with ${t.splits} different divisions.</p>
   <div class="scroll"><table><thead><tr><th scope="col">Method</th><th scope="col" class="n">Right answers</th><th scope="col" class="n">Mean over the families</th></tr></thead><tbody><tr><td><strong>Random forest</strong></td><td class="n"><strong>${r(t.forest)}</strong></td><td class="n"><strong>${r(t.forest_balanced)}</strong></td></tr><tr><td>Family of the most similar spectrum</td><td class="n">${r(t.nearest)}</td><td class="n">${r(t.nearest_balanced)}</td></tr><tr><td>Always the most common family</td><td class="n">${cent(t.most_common)}</td><td class="n">${cent(1 / C.length)}</td></tr></tbody></table></div>
   <h4>Can its confidence be trusted?</h4><div class="scroll"><table><thead><tr><th scope="col">Share of the votes for the winner</th><th scope="col" class="n">Spectra</th><th scope="col" class="n">Right answers</th></tr></thead><tbody>${t.by_vote.map(b => `<tr><td>${cent(b[0])} to ${cent(b[1])}</td><td class="n">${b[2]}</td><td class="n">${cent(b[4])}</td></tr>`).join('')}</tbody></table></div><p class="small">The forest is cautious: it is right more often than its share of the votes suggests.</p>
   <details><summary>Which families are confused</summary><div class="scroll"><table><thead><tr><th scope="col">True family</th>${C.map(c => `<th scope="col" class="n">${c}</th>`).join('')}</tr></thead><tbody>${t.confusion.map((l, i) => `<tr><th scope="row">${C[i]}</th>${l.map((v, j) => `<td class="n">${i === j ? `<strong>${v}</strong>` : v || '–'}</td>`).join('')}</tr>`).join('')}</tbody></table></div><p class="small">Each line is a true family, and each column is an answer of the forest. Right answers are in bold.</p></details>`;
}
function positionTest() {
  const t = PR.pos.test; if (!t) { $('q-test').innerHTML = '<p>The test could not be loaded.</p>'; return; } const E = t.error, row = (n, e) => `<tr><td>${n}</td><td class="n">${e.mean_absolute}</td><td class="n">${e.center > 0 ? '+' : e.center < 0 ? '−' : ''}${Math.abs(e.center).toFixed(1)}</td><td class="n">${e.width}</td></tr>`;
  $('q-test').innerHTML = `<p>${t.bands} bands of ${t.compounds} compounds. Each compound is predicted by a forest that never saw it.</p><div class="scroll"><table><thead><tr><th scope="col">Position taken from</th><th scope="col" class="n">Mean error (cm⁻¹)</th><th scope="col" class="n">Center (cm⁻¹)</th><th scope="col" class="n">Width (cm⁻¹)</th></tr></thead><tbody>${row('Calculation, unchanged', E.raw)}${row('Calculation × one factor', E.scaling)}${row('<strong>Random forest</strong>', E.forest)}</tbody></table></div>
   <p><strong>The position: ${t.gain[1] > 0 ? 'a small gain' : 'no proven gain'}.</strong> The forest is ${Math.abs(t.gain[0])} cm⁻¹ ${t.gain[0] >= 0 ? 'better' : 'worse'} than the simple factor on average, and the 95% interval goes from ${String(t.gain[1]).replace('-', '−')} to ${t.gain[2]} cm⁻¹. ${t.gain[1] > 0 ? '' : 'More data are needed to beat it.'}</p>
   <p><strong>The interval: realistic.</strong> ${cent(t.inside)} of the measured bands are inside the announced interval, for about 95% expected. The reduced χ² is ${t.chi2}. A value near 1 means that the announced errors have the right size. Well above 1, the forest would be overconfident.</p>`;
  const W = Math.max(300, Math.min(700, $('q-plot').clientWidth || 600)), H = 270, L = 44, T = 14, B = 218, w = W - L - 12, e = t.edges, X = v => L + w * (v - e[0]) / (e[e.length - 1] - e[0]), top = Math.ceil(Math.max(...t.histogram) * 1.12 / 20) * 20, Y = v => B - (B - T) * v / top; let g = '';
  for (let v = 0; v <= top; v += top > 120 ? 40 : 20) g += `<line x1="${L}" x2="${W - 12}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)"/><text x="${L - 6}" y="${Y(v) + 4}" text-anchor="end">${v}</text>`;
  t.histogram.forEach((n, i) => { const x = X(e[i]) + 1, q = X(e[i + 1]) - X(e[i]) - 2; g += `<g><rect x="${x - 1}" y="${T}" width="${q + 2}" height="${B - T}" fill="transparent"/><rect x="${x}" y="${Y(n)}" width="${q}" height="${B - Y(n)}" rx="2" fill="var(--blue)"/><title>${e[i]} to ${e[i + 1]} cm⁻¹: ${n} bands</title></g>`; });
  const m = E.forest, f = v => t.bands * (e[1] - e[0]) * Math.exp(-((v - m.center) ** 2) / 2 / m.width ** 2) / m.width / Math.sqrt(2 * Math.PI);
  g += `<path d="M${Array.from({ length: 81 }, (_, i) => -40 + i).map(v => X(v).toFixed(1) + ',' + Y(f(v)).toFixed(1)).join('L')}" fill="none" stroke="var(--ink)" stroke-width="2" pointer-events="none"/>`;
  for (let v = -40; v <= 40; v += 20) g += `<text x="${X(v)}" y="${B + 17}" text-anchor="middle">${v < 0 ? '−' + -v : v}</text>`;
  g += `<line x1="${L}" x2="${W - 12}" y1="${B}" y2="${B}" stroke="var(--ink2)"/><text class="axis" x="${L + w / 2}" y="${H - 14}" text-anchor="middle">Measured minus predicted position (cm⁻¹)</text><text class="axis" transform="translate(13 ${(T + B) / 2}) rotate(-90)" text-anchor="middle">Number of bands</text>`;
  $('q-plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Distribution of the errors of the forest, centered near ${m.center} cm-1 with a width of ${m.width} cm-1">${g}</svg>`;
  $('q-cap').textContent = `Blue: errors of the forest, by steps of 5 cm⁻¹. Black line: normal law with the same center and the same width.${t.outside_plot ? ` ${t.outside_plot} bands are outside the plot.` : ''}`;
}
async function showPrediction(id) {
  if (!PR.fam) {
    try { [PR.fam, PR.all] = await Promise.all(['prediction_family.json', 'prediction_map.json'].map(load)); } catch (e) { $('p-says').innerHTML = '<p>The predictions could not be loaded.</p>'; return; }
    PR.map = new Map(PR.fam.records.map(r => [r[0], r]));
    $('p-min').innerHTML = [...new Set(DB.spectra.filter(s => PR.map.has(s.id)).map(s => s.mineral))].sort((a, b) => a.localeCompare(b)).map(m => `<option value="${esc(m)}">${esc(m)}</option>`).join('');
    familyTest(); startMap();
  }
  drawFamily(PR.map.has(id) ? id : PR.rec || (PR.map.has('1000438') ? '1000438' : PR.fam.records[0][0]));
}
function startPrediction() {
  const any = f => { const l = PR.fam.records.filter(r => r[0] !== PR.rec && f(r)); drawFamily(l[Math.floor(Math.random() * l.length)][0]); };
  $('p-min').addEventListener('change', e => drawFamily(DB.spectra.find(s => s.mineral === e.target.value && PR.map.has(s.id)).id));
  $('p-spec').addEventListener('change', e => drawFamily(e.target.value));
  $('p-any').addEventListener('click', () => PR.fam && any(() => true)); $('p-bad').addEventListener('click', () => PR.fam && any(r => won(r) !== r[1]));
}

/* Section 2: map of the compounds, colored by k-means group. A shape and a label repeat the color. */
const GROUP = ['var(--s1)', 'var(--hatch)', 'var(--s2)', 'var(--s3)', 'var(--s7)'], plural = c => c === 'oxide or hydroxide' ? 'oxides or hydroxides' : c + 's';
const shape = (n, x, y, r) => [`M${x - r},${y}a${r},${r} 0 1,0 ${2 * r},0a${r},${r} 0 1,0 ${-2 * r},0`, `M${x - r * .8},${y - r * .8}h${1.6 * r}v${1.6 * r}h${-1.6 * r}z`, `M${x},${y - 1.2 * r}L${x + 1.15 * r},${y + .85 * r}H${x - 1.15 * r}z`, `M${x},${y - 1.3 * r}L${x + 1.3 * r},${y}L${x},${y + 1.3 * r}L${x - 1.3 * r},${y}z`, `M${x},${y + 1.2 * r}L${x + 1.15 * r},${y - .85 * r}H${x - 1.15 * r}z`][n];
const middle = l => { const a = [...l].sort((p, q) => p - q); return a[a.length >> 1]; };
function drawMap() {
  const A = PR.all, C = A.classes, pick = $('k-fam').value === '' ? -1 : +$('k-fam').value, W = Math.max(300, Math.min(760, $('k-plot').clientWidth || 600)), H = Math.round(Math.min(520, W * .8)), X = v => 18 + v * (W - 36), Y = v => H - 16 - v * (H - 40), P = A.points;
  let g = P.map((p, i) => [p, i]).sort((a, b) => (a[0][1] === pick) - (b[0][1] === pick)).map(([p, i]) => `<path data-pt="${i}" d="${shape(p[2], X(p[3]), Y(p[4]), pick === p[1] ? 7 : 5.5)}" fill="${GROUP[p[2]]}" stroke="${pick === p[1] ? 'var(--ink)' : 'var(--card)'}" stroke-width="1.5" opacity="${pick < 0 || pick === p[1] ? 1 : .22}"/>`).join('');
  A.groups.forEach((q, n) => { const l = P.filter(p => p[2] === n), x = X(middle(l.map(p => p[3]))), y = Y(middle(l.map(p => p[4]))); g += `<text class="tagtext" x="${Math.max(46, Math.min(W - 46, x))}" y="${y + 5}" text-anchor="middle" pointer-events="none">Group ${n + 1}</text>`; });
  $('k-plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Map of ${A.compounds} compounds in five groups of similar spectra. The list describes the groups.">${g}<text id="k-tip" class="tagtext" visibility="hidden" pointer-events="none"></text></svg>`;
  const svg = $('k-plot').firstElementChild, tip = svg.querySelector('#k-tip'), nearest = e => { const r = svg.getBoundingClientRect(), x = (e.clientX - r.left) * W / r.width, y = (e.clientY - r.top) * W / r.width; let b = -1, d = 196; P.forEach((p, i) => { const q = (X(p[3]) - x) ** 2 + (Y(p[4]) - y) ** 2; if (q < d && (pick < 0 || p[1] === pick)) { d = q; b = i; } }); return b; };
  svg.addEventListener('pointermove', e => { const i = nearest(e); svg.style.cursor = i < 0 ? '' : 'pointer'; tip.setAttribute('visibility', i < 0 ? 'hidden' : 'visible'); if (i < 0) return; const p = P[i], x = X(p[3]), right = x > W / 2; tip.textContent = `${p[0].length > 34 ? p[0].slice(0, 32) + '…' : p[0]}, ${C[p[1]]}`; tip.setAttribute('x', x + (right ? -10 : 10)); tip.setAttribute('y', Math.max(14, Y(p[4]) - 8)); tip.setAttribute('text-anchor', right ? 'end' : 'start'); });
  svg.addEventListener('pointerleave', () => tip.setAttribute('visibility', 'hidden'));
  svg.addEventListener('click', e => { const i = nearest(e); if (i >= 0) location.hash = 'spectra/' + P[i][5]; });
  $('k-list').innerHTML = `<h4>The five groups</h4>${A.groups.map((q, n) => { const o = q.family.map((v, f) => [v, f]).sort((a, b) => b[0] - a[0]).filter(v => v[0] >= .2 * q.size); return `<p class="grp"><svg width="18" height="18" aria-hidden="true"><path d="${shape(n, 9, 9, 6)}" fill="${GROUP[n]}"/></svg><span><strong>Group ${n + 1}, near ${q.band} cm⁻¹</strong><br>${pick < 0 ? `${q.size} compounds, with ` + o.map(v => `${v[0]} ${plural(C[v[1]])}`).join(' and ') : `${q.family[pick]} of the ${A.size[pick]} ${plural(C[pick])}`}</span></p>`; }).join('')}`;
  drawAxes(); drawRegions();
}
/* Section 3: weight of each position in the three first components. */
function drawAxes() {
  const A = PR.all, C = A.classes, W = Math.max(300, Math.min(1050, $('a-plot').clientWidth || 900)), h = 92, L = 12, H = 3 * h + 44, w = W - 2 * L, [lo, hi, st] = A.range, X = v => L + w * (v - lo) / (hi - lo), top = Math.max(...A.axes.flatMap(a => a.loading.map(Math.abs))); let g = '';
  for (let v = 300; v <= hi; v += W < 520 ? 200 : 100) g += `<line x1="${X(v)}" x2="${X(v)}" y1="4" y2="${3 * h}" stroke="var(--line)"/><text x="${X(v)}" y="${3 * h + 17}" text-anchor="${X(v) > W - 26 ? 'end' : 'middle'}">${v}</text>`;
  A.axes.forEach((a, n) => {
    const y0 = h * n + h - 24, Y = v => y0 - v / top * (h - 46), pt = a.loading.map((v, i) => [X(lo + i * st), Y(Math.max(v, 0))]), x = X(a.peak), left = x > W * .5, words = a.family.map(f => plural(C[f])).join(' and ');
    g += `<path d="M${X(lo)},${y0}L${pt.map(p => p[0].toFixed(1) + ',' + p[1].toFixed(1)).join('L')}L${X(hi)},${y0}z" fill="var(--blue)" opacity=".25"/><path d="M${a.loading.map((v, i) => X(lo + i * st).toFixed(1) + ',' + Y(v).toFixed(1)).join('L')}" fill="none" stroke="var(--blue)" stroke-width="2"/><line x1="${L}" x2="${W - L}" y1="${y0}" y2="${y0}" stroke="var(--ink2)"/><text class="tagtext" x="${x + (left ? -34 : 34)}" y="${y0 - h + 62}" text-anchor="${left ? 'end' : 'start'}">${a.peak} cm⁻¹: ${words}</text>`;
  });
  $('a-plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${A.axes.map(a => `${a.peak} cm-1: ${a.family.map(f => C[f]).join(' and ')}`).join('. ')}">${g}<text class="axis" x="${W / 2}" y="${H - 6}" text-anchor="middle">Raman shift (cm⁻¹)</text></svg>`;
}
/* Share of the compounds of each family with a band in each region. */
function drawRegions() {
  const A = PR.all, C = A.classes, E = A.edges, n = E.length - 1, W = Math.max(620, Math.min(1050, $('r-plot').clientWidth || 900)), L = 142, h = 30, T = 4, c = (W - L - 14) / n, H = T + h * C.length + 44; let g = '', f = '';
  C.forEach((k, i) => {
    g += `<text class="axis" x="${L - 8}" y="${T + h * i + 20}" text-anchor="end">${k}</text>`;
    A.share[i].forEach((v, j) => { const x = L + c * j, y = T + h * i; g += `<g><rect x="${x + 1}" y="${y + 1}" width="${c - 2}" height="${h - 2}" rx="2" fill="${v === null ? 'none' : 'var(--blue)'}" fill-opacity="${v === null ? 1 : .04 + .96 * v}" stroke="var(--line)" stroke-width=".5"/><title>${k}, ${E[j]} to ${E[j + 1]} cm⁻¹: ${v === null ? 'too few spectra cover this region' : `${cent(v)} of the compounds`}</title></g>`; if (A.marker[i][0] === j) f += `<rect x="${x + 1}" y="${y + 1}" width="${c - 2}" height="${h - 2}" rx="3" fill="none" stroke="var(--ink)" stroke-width="2.5" pointer-events="none"/>`; });
  });
  E.forEach((v, j) => { if (j % 2 === 0) g += `<text x="${L + c * j}" y="${T + h * C.length + 16}" text-anchor="${j === n ? 'end' : 'middle'}">${v}</text>`; });
  $('r-plot').innerHTML = `<svg width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Share of the compounds of each family with a band, by region of 50 cm-1. The table below gives the best region of each family.">${g}${f}<text class="axis" x="${L + (W - L) / 2}" y="${H - 6}" text-anchor="middle">Raman shift (cm⁻¹)</text></svg>`;
}
function startMap() {
  const A = PR.all, C = A.classes, pc = A.axes.map(a => cent(a.share)), all = cent(A.axes.reduce((s, a) => s + a.share, 0));
  $('k-fam').innerHTML = '<option value="">All</option>' + C.map((c, i) => `<option value="${i}">${c} (${A.size[i]})</option>`).join('');
  $('k-fam').addEventListener('change', drawMap);
  $('k-how').innerHTML = `<ul><li>${A.spectra} spectra of ${A.compounds} compounds, from ${A.range[0]} to ${A.range[1]} cm⁻¹, the range that every spectrum covers. The spectra of one compound are averaged. Part 1 counts ${PR.fam.test.compounds} compounds, because it joins those with the same formula.</li><li>K-means puts similar spectra in the same group. The number of groups is chosen: five is a compromise. With more groups, the result changes more from one run to the next.</li><li>The groups overlap. They follow the main band, and not exactly the chemical family.</li><li>The map (t-SNE) keeps neighbors together. The distance between two far groups has no meaning.</li></ul>`;
  $('a-how').innerHTML = `<ul><li>Same spectra as in part 2. Each curve is one principal component. A high curve means that a band there separates the spectra.</li><li>The three components hold ${pc.join(', ')} of the differences, ${all} in total. The rest is spread over many weaker bands.</li><li>In the second graph, a band counts from 5% of the strongest one. Only the spectra that cover a region count for it.</li><li>These graphs describe this database. They are not a test on new compounds, as in part 1.</li></ul>`;
  $('r-table').innerHTML = `<div class="scroll"><table><thead><tr><th scope="col">Family</th><th scope="col">Best region (cm⁻¹)</th><th scope="col" class="n">In the family</th><th scope="col" class="n">In the others</th></tr></thead><tbody>${C.map((c, i) => `<tr><td>${c}</td><td>${A.edges[A.marker[i][0]]} to ${A.edges[A.marker[i][0] + 1]}</td><td class="n">${cent(A.marker[i][1])}</td><td class="n">${cent(A.marker[i][2])}</td></tr>`).join('')}</tbody></table></div>`;
  drawMap();
}
