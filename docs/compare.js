'use strict';
/* Several measured spectra on one plot, and a table that says if their bands agree. */
const CMP = { ids: [], slot: {}, mineral: null }, GAP = 8;
const DASH = ['', '7 3', '2 3', '9 3 2 3', '', '7 3', '2 3', '9 3 2 3'];
const curveOf = async id => { if (!(id in curves)) { try { curves[id] = await load(`curves/${id}.json`); } catch (e) { curves[id] = null; } } return curves[id]; };
function cmpAdd(id) {
  if (CMP.ids.includes(id)) return;
  CMP.ids.push(id); const used = CMP.ids.map(i => CMP.slot[i]);
  delete CMP.slot[id]; for (let n = 1; n <= 8; n++) if (!used.includes(n)) { CMP.slot[id] = n; break; }
}
function cmpSet(ids) { CMP.ids = []; CMP.slot = {}; ids.forEach(cmpAdd); drawCompare(); }
function cmpDefault(s) {
  if (CMP.mineral === s.mineral && CMP.ids.length) { if (!CMP.ids.includes(s.id)) { cmpAdd(s.id); } drawCompare(); return; }
  CMP.mineral = s.mineral;
  const same = DB.spectra.filter(x => x.mineral === s.mineral && x.id !== s.id), pick = [];
  for (const x of same) if (pick.length < 2 && x.sample !== s.sample && !pick.some(p => p.sample === x.sample)) pick.push(x);
  cmpSet([s.id, ...(pick.length ? pick : same.slice(0, 2)).map(x => x.id)]);
}
/* Background: lowest value within 60 cm-1, then its mean over the same window. */
function flat(c) {
  if (c.flat) return c.flat;
  const n = c.x.length, w = 60, run = (y, f) => { let a = 0, b = 0; return y.map((_, i) => { while (c.x[a] < c.x[i] - w) a++; while (b < n && c.x[b] <= c.x[i] + w) b++; return f(y, a, b); }); };
  const lo = run(c.y, (y, a, b) => { let m = Infinity; for (let i = a; i < b; i++) if (y[i] < m) m = y[i]; return m; });
  const me = run(lo, (y, a, b) => { let t = 0; for (let i = a; i < b; i++) t += y[i]; return t / (b - a); });
  return c.flat = c.y.map((v, i) => v - me[i]);
}
/* Bands of all the spectra, sorted. A new group starts after an empty interval larger than GAP. */
function agree(list) {
  const all = list.flatMap(s => s.bands.map(b => ({ s, p: b[0], h: b[1] }))).sort((a, b) => a.p - b.p), G = [];
  all.forEach(b => { const g = G[G.length - 1]; if (g && b.p - g[g.length - 1].p <= GAP) g.push(b); else G.push([b]); });
  return G.map(g => {
    const p = g.map(b => b.p), lo = p[0], hi = p[p.length - 1], seen = new Set(g.map(b => b.s.id)), cover = list.filter(s => s.range[0] <= lo && s.range[1] >= hi || seen.has(s.id));
    return { mean: p.reduce((a, b) => a + b, 0) / p.length, lo, hi, seen: seen.size, cover: cover.length, out: list.length - cover.length, miss: cover.filter(s => !seen.has(s.id)).map(s => s.id), h: Math.max(...g.map(b => b.h)) };
  });
}
let cmpTurn = 0;
async function drawCompare() {
  const t = ++cmpTurn, list = CMP.ids.map(i => DB.spectra.find(s => s.id === i));
  $('chips').innerHTML = list.map(s => { const n = CMP.slot[s.id]; return `<span class="chip"><svg width="30" height="10" aria-hidden="true"><line x1="1" x2="29" y1="5" y2="5" stroke="${n ? `var(--s${n})` : 'var(--hatch)'}" stroke-width="3" stroke-dasharray="${n ? DASH[n - 1] : ''}"/></svg>${esc(s.mineral)} ${s.id}, ${laser(s)} <button type="button" data-drop="${s.id}" aria-label="Remove ${s.id}">×</button></span>`; }).join('');
  $('c-all').textContent = `Show all spectra of ${cur.mineral} (${DB.spectra.filter(s => s.mineral === cur.mineral).length})`;
  if (!list.length) { $('cplot').innerHTML = '<p>Add a spectrum.</p>'; $('agree').innerHTML = ''; return; }
  await Promise.all(CMP.ids.map(curveOf)); if (t !== cmpTurn) return;
  const W = Math.max(320, Math.min(1050, $('cplot').clientWidth || 900)), stack = $('c-stack').checked, H = stack ? Math.max(340, 90 + 62 * list.length) : 370, L = 36, T = 24, B = H - 46, w = W - L - 12;
  let a = +$('c-lo').value || 0, b = +$('c-hi').value || 0; const full = Math.max(...list.map(s => Math.min(LIMIT(s), s.range[1])));
  if (b <= a + 10) { a = 0; b = full; }
  const X = v => L + w * (v - a) / (b - a), root = $('c-root').checked;
  const data = list.map(s => { const c = curves[s.id]; if (!c) return { s, p: [] }; const y = flat(c), m = Math.max(...y); return { s, p: c.x.map((x, i) => [x, y[i] / m]).filter((q, i) => q[0] >= a && q[0] <= b && c.y[i] !== 0) }; });
  const top = Math.max(...data.flatMap(d => d.p.map(q => q[1])), 1e-6), h = stack ? (B - T) / list.length : B - T;
  const Y = (v, i) => { const u = Math.max(0, v / top); return (stack ? T + h * (i + 1) : B) - (root ? Math.sqrt(u) : u) * (h - 6); };
  let g = ''; const st = [10, 20, 50, 100, 200, 400].find(x => (b - a) / x <= (W < 520 ? 5 : 11)) || 500;
  for (let v = Math.ceil(a / st) * st; v <= b; v += st) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${T}" y2="${B}" stroke="var(--line)"/><text x="${X(v)}" y="${B + 17}" text-anchor="${X(v) > W - 26 ? 'end' : 'middle'}">${v}</text>`;
  g += `<line x1="${L}" x2="${W - 12}" y1="${B}" y2="${B}" stroke="var(--ink2)"/><text class="axis" x="${L + w / 2}" y="${H - 6}" text-anchor="middle">Raman shift (cm⁻¹)</text><text class="axis" transform="translate(16 ${(T + B) / 2}) rotate(-90)" text-anchor="middle">Relative intensity</text>`;
  data.map((d, i) => [d, i]).sort((p, q) => (CMP.slot[p[0].s.id] ? 1 : 0) - (CMP.slot[q[0].s.id] ? 1 : 0)).forEach(([d, i]) => {
    const n = CMP.slot[d.s.id]; if (!d.p.length) return;
    g += `<path d="M${d.p.map(q => X(q[0]).toFixed(1) + ',' + Y(q[1], i).toFixed(1)).join('L')}" fill="none" stroke="${n ? `var(--s${n})` : 'var(--hatch)'}" stroke-width="${n ? 2 : 1.2}" stroke-linejoin="round" stroke-dasharray="${n ? DASH[n - 1] : ''}"><title>${esc(d.s.mineral)} ${d.s.id}</title></path>`;
    if (stack) g += `<text x="${W - 14}" y="${T + h * i + 14}" text-anchor="end">${d.s.id}, ${laser(d.s)}</text>`;
  });
  g += `<line id="cross2" y1="${T}" y2="${B}" stroke="var(--ink2)" stroke-dasharray="2 3" visibility="hidden" pointer-events="none"/><text id="cross2-t" y="${T - 8}" visibility="hidden" pointer-events="none"></text>`;
  $('cplot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${list.length} measured spectra on the same axis. The table below compares their bands.">${g}</svg>`;
  const svg = $('cplot').firstElementChild, l = svg.querySelector('#cross2'), tx = svg.querySelector('#cross2-t');
  svg.addEventListener('pointermove', e => {
    const r = svg.getBoundingClientRect(), v = a + ((e.clientX - r.left) * W / r.width - L) / w * (b - a); if (v < a || v > b) return;
    const no = list.filter(s => v < s.range[0] || v > s.range[1]).length, x = X(v), right = x > W / 2;
    l.setAttribute('x1', x); l.setAttribute('x2', x); tx.setAttribute('x', x + (right ? -6 : 6)); tx.setAttribute('text-anchor', right ? 'end' : 'start');
    tx.textContent = `${Math.round(v)} cm⁻¹${no ? `, not measured in ${no} of ${list.length}` : ''}`; [l, tx].forEach(q => q.setAttribute('visibility', 'visible'));
  });
  svg.addEventListener('pointerleave', () => [l, tx].forEach(q => q.setAttribute('visibility', 'hidden')));
  const G = agree(list), same = G.filter(x => x.cover > 1 && x.seen === x.cover), some = G.filter(x => x.cover > 1 && x.seen < x.cover), alone = G.filter(x => x.cover < 2);
  $('agree').innerHTML = list.length < 2 ? '<p>Add a second spectrum to compare the bands.</p>' : `<p class="summary"><b>= Found in every spectrum that covers the region: ${same.length}</b> <b>≠ Missing in at least one: ${some.length}</b> <b>▨ Covered by one spectrum only: ${alone.length}</b></p>
  ${same.length ? `<p>The bands found everywhere agree within ${Math.max(...same.map(x => x.hi - x.lo)).toFixed(0)} cm⁻¹ at most.</p>` : ''}
  <details open><summary>Bands of the ${list.length} spectra</summary><div class="scroll tall"><table><thead><tr><th scope="col">Result</th><th scope="col" class="n">Mean position</th><th scope="col">Lowest to highest</th><th scope="col">Found in</th><th scope="col">Not measured in</th><th scope="col">Not found in</th></tr></thead><tbody>${G.map(x =>
    `<tr><td>${x.cover < 2 ? '▨ One spectrum' : x.seen === x.cover ? '= Same' : '≠ Differs'}</td><td class="n">${x.mean.toFixed(0)}</td><td>${x.lo.toFixed(0)} to ${x.hi.toFixed(0)}</td><td>${x.seen} of ${x.cover}</td><td>${x.out || '–'}</td><td class="small">${x.miss.join(', ') || '–'}</td></tr>`).join('')}</tbody></table></div></details>
  <p class="small">Bands closer than ${GAP} cm⁻¹ form one group. "Not found" often means that the band is too weak for the noise of that spectrum. It is not proven absent.</p>`;
}
function startCompare() {
  const M = new Map(); DB.spectra.forEach(s => { if (!M.has(s.mineral)) M.set(s.mineral, []); M.get(s.mineral).push(s); });
  $('c-add').innerHTML = '<option value="">Choose a spectrum</option>' + [...M.keys()].sort((a, b) => a.localeCompare(b)).map(m => `<optgroup label="${esc(m)}">${M.get(m).map(s => `<option value="${s.id}">${esc(m)} ${s.id}, ${laser(s)}${s.flag ? ' ⚑' : ''}</option>`).join('')}</optgroup>`).join('');
  $('c-add').addEventListener('change', e => { if (e.target.value) { cmpAdd(e.target.value); e.target.value = ''; drawCompare(); } });
  $('c-all').addEventListener('click', () => cmpSet([cur.id, ...DB.spectra.filter(s => s.mineral === cur.mineral && s.id !== cur.id).map(s => s.id)]));
  $('c-clear').addEventListener('click', () => cmpSet([]));
  for (const k of ['c-stack', 'c-root', 'c-lo', 'c-hi']) $(k).addEventListener('change', drawCompare);
  $('chips').addEventListener('click', e => { const b = e.target.closest('[data-drop]'); if (b) { CMP.ids = CMP.ids.filter(i => i !== b.dataset.drop); drawCompare(); } });
}
