'use strict';
/* Check values: a short task, similar to a captcha. Nothing is sent or stored. */
const CK = { items: null, round: [], at: 0, said: [], rounds: 0 };
const SAY = { yes: 'Yes', no: 'No', unsure: 'Cannot tell' };
/* Small plot of a measured curve between two positions. mark: one value. zones: windows used by the forest. */
function smallPlot(box, c, lo, hi, { mark = null, zones = [], label = '', height = 250 } = {}) {
  const W = Math.max(300, Math.min(900, box.clientWidth || 600)), H = height, L = 30, T = 26, B = H - 42, w = W - L - 12, X = v => L + w * (v - lo) / (hi - lo);
  const p = c ? c.x.map((x, i) => [x, c.y[i]]).filter(q => q[0] >= lo && q[0] <= hi) : [];
  if (!p.length) { box.innerHTML = '<p>The curve could not be loaded.</p>'; return; }
  const a = Math.min(...p.map(q => q[1])), b = Math.max(...p.map(q => q[1])), Y = v => B - (v - a) / (b - a || 1) * (B - T - 8), st = [20, 50, 100, 200, 400].find(x => (hi - lo) / x <= (W < 520 ? 5 : 9)) || 500;
  let g = zones.map(z => `<rect x="${X(z[0])}" y="${T}" width="${X(z[1]) - X(z[0])}" height="${B - T}" fill="var(--c2b)" stroke="var(--c2)" stroke-dasharray="3 3"><title>${esc(z[2])}</title></rect>`).join('');
  for (let v = Math.ceil(lo / st) * st; v <= hi; v += st) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${B}" y2="${B + 5}" stroke="var(--ink2)"/><text x="${X(v)}" y="${B + 18}" text-anchor="${X(v) > W - 26 ? 'end' : 'middle'}">${v}</text>`;
  g += `<line x1="${L}" x2="${W - 12}" y1="${B}" y2="${B}" stroke="var(--ink2)"/><path d="M${p.map(q => X(q[0]).toFixed(1) + ',' + Y(q[1]).toFixed(1)).join('L')}" fill="none" stroke="var(--blue)" stroke-width="2" stroke-linejoin="round"/>`
    + `<text class="axis" x="${L + w / 2}" y="${H - 6}" text-anchor="middle">Raman shift (cm⁻¹)</text><text class="axis" transform="translate(16 ${(T + B) / 2}) rotate(-90)" text-anchor="middle">Measured intensity</text>`;
  if (mark !== null) g += `<line x1="${X(mark)}" x2="${X(mark)}" y1="${T}" y2="${B}" stroke="var(--ink)" stroke-width="2" stroke-dasharray="5 4"/><text class="axis" x="${X(mark)}" y="${T - 9}" text-anchor="middle">${mark} cm⁻¹</text>`;
  g += `<line class="cr" y1="${T}" y2="${B}" stroke="var(--ink2)" stroke-dasharray="2 3" visibility="hidden" pointer-events="none"/><text class="ct" y="${B - 6}" visibility="hidden" pointer-events="none"></text>`;
  box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(label)}">${g}</svg>`;
  const svg = box.firstElementChild, l = svg.querySelector('.cr'), t = svg.querySelector('.ct'), vis = s => [l, t].forEach(q => q.setAttribute('visibility', s));
  svg.addEventListener('pointermove', e => { const r = svg.getBoundingClientRect(), x = (e.clientX - r.left) * W / r.width; if (x < L || x > W - 12) return vis('hidden'); const right = x > W - 90; l.setAttribute('x1', x); l.setAttribute('x2', x); t.setAttribute('x', x + (right ? -5 : 5)); t.setAttribute('text-anchor', right ? 'end' : 'start'); t.textContent = Math.round(lo + (x - L) / w * (hi - lo)) + ' cm⁻¹'; vis('visible'); });
  svg.addEventListener('pointerleave', () => vis('hidden'));
}
const shuffle = a => { a = [...a]; for (let i = a.length - 1; i > 0; i--) { const j = Math.floor(Math.random() * (i + 1)); [a[i], a[j]] = [a[j], a[i]]; } return a; };
function newRound() {
  const C = CK.items, get = id => C.items.find(i => i.id === id);
  if (!CK.rounds) CK.round = C.first_round.map(get);
  else {
    const last = new Set(CK.round.map(i => i.id)), from = f => shuffle(C.items.filter(i => f(i) && !last.has(i.id)))[0];
    CK.round = shuffle([from(i => i.type === 'chart' && i.truth === 'yes'), from(i => i.type === 'chart' && i.truth === 'no'), from(i => i.truth === null), from(i => i.type === 'text'), from(i => i.type === 'table')]);
  }
  CK.rounds++; CK.at = 0; CK.said = []; drawItem();
}
async function drawItem(focus) {
  const i = CK.round[CK.at], box = $('ck-item'); $('ck-end').hidden = true; box.hidden = false;
  const source = i.type === 'chart' ? '<div id="ck-plot"></div>' : i.type === 'text' ? `<pre class="source">${i.lines.map((l, n) => n === i.line ? `<mark>${esc(l)}</mark>` : esc(l)).join('\n')}</pre>` : `<div class="scroll"><table><thead><tr>${i.head.map(h => `<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody><tr>${i.row.map(c => `<td>${esc(c)}</td>`).join('')}</tr></tbody></table></div>`;
  const where = i.type === 'chart' ? `Measured spectrum of ${esc(i.name)}, record ${esc(i.spectrum)}` : i.type === 'text' ? `File of entry ${esc(i.spectrum)}, ${esc(i.name)}, Raman Open Database` : 'Product list of the solvents, Flanagan and Glavin (2025)';
  const claim = i.type === 'chart' ? `Band at <strong>${i.value} cm⁻¹</strong> (dashed line)` : `${esc(i.field)}: <strong>${esc(i.value)}</strong>`;
  box.innerHTML = `<h3 id="ck-h" tabindex="-1">Item ${CK.at + 1} of ${CK.round.length}</h3><div class="pairbox"><div><h4>Original</h4>${source}<p class="small">${where}</p></div>
    <div><h4>Extracted value</h4><p class="claim">${claim}</p><p>${i.type === 'chart' ? 'Is there a band at the line?' : i.type === 'text' ? 'Does the marked line say the same?' : `Is it the same in the column "${esc(i.field)}"?`}</p><div class="answers">${Object.entries(SAY).map(([k, v]) => `<button type="button" data-say="${k}">${v}</button>`).join('')}</div><div id="ck-back" aria-live="polite"></div></div></div>`;
  if (i.type === 'chart') { const c = await curveOf(i.spectrum); if (CK.round[CK.at] === i && $('ck-plot')) smallPlot($('ck-plot'), c, ...i.window, { mark: i.value, label: `Part of the measured spectrum of ${i.name}, with a line at ${i.value} cm-1` }); }
  if (focus) $('ck-h').focus({ preventScroll: true });
}
const agreeWord = (a, b) => a === 'unsure' ? 'You could not tell, so the value waits for a third reader.' : a === b ? 'You agree with the second reader, so the value keeps this answer.' : 'You disagree with the second reader, so the value waits for a third reader.';
function say(a) {
  const i = CK.round[CK.at]; if (CK.said[CK.at]) return; CK.said[CK.at] = a;
  document.querySelectorAll('#ck-item [data-say]').forEach(b => { b.disabled = true; b.setAttribute('aria-pressed', b.dataset.say === a); });
  const head = i.truth === null ? '◆ The right answer is not known' : a === 'unsure' ? `– You could not tell. The answer was: ${SAY[i.truth].toLowerCase()}` : a === i.truth ? '✓ Right' : `✗ The answer was: ${SAY[i.truth].toLowerCase()}`;
  $('ck-back').innerHTML = `<p class="notice"><strong>${head}.</strong> ${esc(i.note)}${i.truth === null ? ` Second reader <span class="tag">simulated</span>: ${SAY[i.second].toLowerCase()}. ${agreeWord(a, i.second)}` : ''}</p><p><button type="button" id="ck-next">${CK.at + 1 < CK.round.length ? 'Next item' : 'See the result'}</button></p>`;
  $('ck-next').focus({ preventScroll: true });
}
function endRound() {
  const K = CK.round.map((i, n) => [i, CK.said[n]]), known = K.filter(([i]) => i.truth !== null), right = known.filter(([i, a]) => a === i.truth).length, blank = known.filter(([, a]) => a === 'unsure').length, open = K.filter(([i]) => i.truth === null);
  $('ck-item').hidden = true; $('ck-end').hidden = false;
  $('ck-end').innerHTML = `<h3 id="ck-eh" tabindex="-1">Result of this round</h3><p class="verdict">You: ${right} right of ${known.length} known answers${blank ? `, ${blank} without an answer` : ''}.</p>
    <p>The known answers measure <strong>the reader</strong>. ${right === known.length ? 'Your answer on the unknown value can therefore count.' : 'With an error on a known answer, your other answers count less.'} ${open.map(([i, a]) => `For the band at ${i.value} cm⁻¹ of ${esc(i.name)}: ${agreeWord(a, i.second).replace(/^You/, 'you')}`).join(' ')}</p>
    <div class="scroll"><table><thead><tr><th scope="col">Value</th><th scope="col">Type</th><th scope="col">Your answer</th><th scope="col">Known answer</th><th scope="col">Origin of the value</th></tr></thead><tbody>${K.map(([i, a]) => `<tr><td>${esc(i.name)}: ${esc(i.type === 'chart' ? i.value + ' cm-1' : i.value)}</td><td>${i.type}</td><td>${SAY[a]}</td><td>${i.truth === null ? 'not known' : SAY[i.truth]}</td><td>${{ script: 'database', published: 'list published by the source', altered: 'changed on purpose' }[i.origin]}</td></tr>`).join('')}</tbody></table></div>
    <p><button type="button" id="ck-again">Try five other values</button></p>`;
  $('ck-eh').focus({ preventScroll: true });
}
async function showCheck() {
  if (CK.items) return;
  try { CK.items = await load('check.json'); } catch (e) { $('ck-item').innerHTML = '<p>The values could not be loaded.</p>'; return; }
  $('ck-note').textContent = CK.items.checked;
  $('ck-rates').innerHTML = `<div class="scroll"><table><thead><tr><th scope="col">Type of source</th><th scope="col" class="n">Values tested</th><th scope="col" class="n">Errors</th><th scope="col" class="n">Share</th><th scope="col">How it was measured</th></tr></thead><tbody>${CK.items.extraction.map(r => `<tr><td>${r.type}</td><td class="n">${r.tested ? r.tested.toLocaleString('en-US') : '–'}</td><td class="n">${r.errors ?? '–'}</td><td class="n">${r.tested ? (100 * r.errors / r.tested).toFixed(1) + '%' : 'not tested'}</td><td>${esc(r.how)}</td></tr>`).join('')}</tbody></table></div>`;
  newRound();
}
function startCheck() {
  $('check').addEventListener('click', e => {
    const b = e.target.closest('[data-say]'); if (b) say(b.dataset.say);
    if (e.target.id === 'ck-next') { CK.at++; if (CK.at < CK.round.length) drawItem(true); else endRound(); }
    if (e.target.id === 'ck-again') { newRound(); $('ck-h').focus({ preventScroll: true }); }
  });
}
