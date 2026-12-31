'use strict';
/* Calculated infrared bands next to the calculated Raman bands. Nothing here is measured. */
const IR_KIND = m => m.raman === 1 && m.ir ? '◆ Raman and infrared' : m.raman === 1 ? '▲ Raman only' : m.ir ? '▼ Infrared only' : m.raman === -1 ? '? Raman activity unknown' : '· Neither';
const percent = v => v <= 0 ? '0' : v < .01 ? 'below 1%' : Math.round(100 * v) + '%';
function drawInfrared() {
  const s = V3.data[V3.id], d = s && s.infrared_by ? s : null;
  $('ir-box').hidden = !d; $('no-ir').hidden = !!d; $('no-ir').textContent = s ? 'The source of this calculation does not give the charges of the atoms, so the infrared bands cannot be calculated.' : 'The database has no calculated structure for this phase, so its infrared bands cannot be calculated.'; if (!d) return;
  $('ir-by').innerHTML = s.infrared_by === 'computed by this site' ? `This site computed the infrared intensities from the calculated charges and vibrations.${s.order > .05 ? ` For this crystal they are less certain, because the source does not say how the charges are written. Another reading changes an intensity by up to ${Math.round(100 * s.order)}% of the strongest band.` : ''}` : `The infrared intensities are given by the source, ${SOURCE[s.method].short}.`;
  const ram = m => { const b = mat.bands.find(q => Math.abs(q[0] - m.f) < .3 && q[2] === m.raman); return b ? b[1] : m.raman ? null : 0; };
  const W = Math.max(320, Math.min(1050, $('ir-plot').clientWidth || 900)), H = 316, L = 44, w = W - L - 12, T = 22, mid = 126, B = 268, x1 = Math.ceil((s.modes[s.modes.length - 1].f + 60) / 100) * 100, X = v => L + w * v / x1;
  const group = ionOf(s.formula), books = DB.literature.filter(l => l.ir && (l.group === group || l.group === 'calcium carbonate' && s.formula === 'C Ca O3'));
  let g = '';
  books.forEach(l => { g += `<rect x="${X(l.range[0])}" y="${mid + 8}" width="${X(Math.min(x1, l.range[1])) - X(l.range[0])}" height="${B - mid - 8}" fill="var(--c4b)" stroke="var(--c4)" stroke-dasharray="3 3"><title>Handbook, ${esc(l.group)}: ${l.range[0]} to ${l.range[1]} cm⁻¹, ${esc(l.ir)} in infrared</title></rect>`; });
  for (let v = 0, st = W < 520 ? 400 : 200; v <= x1; v += st) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${B}" y2="${B + 5}" stroke="var(--ink2)"/><text x="${X(v)}" y="${B + 18}" text-anchor="${X(v) > W - 26 ? 'end' : 'middle'}">${v}</text>`;
  g += `<line x1="${L}" x2="${W - 12}" y1="${mid}" y2="${mid}" stroke="var(--ink2)"/><line x1="${L}" x2="${W - 12}" y1="${B}" y2="${B}" stroke="var(--ink2)"/><text class="axis" x="${L + w / 2}" y="${H - 8}" text-anchor="middle">Calculated position (cm⁻¹)</text>`
    + `<text class="axis" transform="translate(16 ${(T + mid) / 2}) rotate(-90)" text-anchor="middle">Raman</text><text class="axis" transform="translate(16 ${(mid + B) / 2}) rotate(-90)" text-anchor="middle">Infrared</text><line x1="30" x2="30" y1="${T}" y2="${mid - 2}" stroke="var(--orange)" stroke-width="3"/><line x1="30" x2="30" y1="${mid + 6}" y2="${B}" stroke="var(--s7)" stroke-width="3"/>`;
  const tags = [], stick = (m, i, v, base, h, col) => {
    if (!(v > 0)) return; const x = X(m.f), y = base - Math.max(3, h * Math.sqrt(v)), on = m === V3.mode;
    g += `<g data-ir="${i}" style="cursor:pointer"><rect x="${x - 6}" y="${base - h}" width="12" height="${h}" fill="transparent"/><line x1="${x}" x2="${x}" y1="${base}" y2="${y}" stroke="${col}" stroke-width="${on ? 6 : 3}"/><title>${m.f} cm⁻¹, ${esc(m.label || '')}: ${percent(v)} of the strongest</title></g>`;
    tags.push([v + (on ? 2 : 0), x, y - 4, m.f]);
  };
  s.modes.forEach((m, i) => { stick(m, i, ram(m), mid, 82, 'var(--orange)'); stick(m, i, m.v, B, 116, 'var(--s7)'); });
  const put = []; tags.sort((a, b) => b[0] - a[0]).forEach(([v, x, y, f]) => { if (put.some(q => Math.abs(q[0] - x) < 32 && Math.abs(q[1] - y) < 14)) return; put.push([x, y]); g += `<text class="peak" x="${Math.min(W - 26, x)}" y="${y}" text-anchor="middle" pointer-events="none">${f.toFixed(0)}</text>`; });
  $('ir-plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Calculated Raman and infrared bands of ${esc(d.name)}. The table lists them all.">${g}</svg>`;
  $('ir-caption').innerHTML = `Orange: calculated Raman bands. Violet: calculated infrared bands. Each part is scaled to its strongest band, and the heights are square roots, so that weak bands stay visible.${books.length ? ' Green zones: infrared regions given by the handbook (' + [...new Set(books.map(l => `p. ${l.page}`))].join(', ') + ').' : ''}`;
  $('ir-table').innerHTML = `<div class="scroll tall"><table><thead><tr><th scope="col">Seen by</th><th scope="col" class="n">Position</th><th scope="col">Symmetry</th><th scope="col" class="n">Raman</th><th scope="col" class="n">Infrared</th><th scope="col">Atoms that move</th></tr></thead><tbody>${s.modes.map((m, i) => { const r = ram(m); return `<tr class="${m === V3.mode ? 'on' : ''}"><td><button type="button" class="link" data-ir="${i}">${IR_KIND(m)}</button></td><td class="n">${m.f}</td><td>${esc(m.label || '–')}</td><td class="n">${r === null ? 'unknown' : m.raman ? percent(r) : '–'}</td><td class="n">${m.ir ? percent(m.v) : '–'}</td><td>${moving(m) || 'not given'}</td></tr>`; }).join('')}</tbody></table></div>`;
  $('ir-pick').innerHTML = V3.mode ? `Selected: <strong>${V3.mode.f} cm⁻¹</strong>, ${esc(V3.mode.label || 'no symmetry label')}.${V3.mode.u ? ' <button type="button" id="ir-see">See it move</button>' : ''}` : '';
}
function startInfrared() {
  $('ir-box').addEventListener('click', e => {
    if (e.target.closest('#ir-see')) { $('h-3d').scrollIntoView(); return; }
    const t = e.target.closest('[data-ir]'); if (!t) return;
    const i = t.dataset.ir, button = t.tagName === 'BUTTON'; setMode(V3.data[V3.id].modes[+i]);
    if (button) document.querySelector(`#ir-table [data-ir="${i}"]`).focus({ preventScroll: true });
  });
}
