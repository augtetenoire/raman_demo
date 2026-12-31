'use strict';
/* Gold systems: the same molecule calculated with several methods. The values are those of the source, unchanged. */
const GOLD_NAME = { DFTB: 'DFTB (auorg)', 'GFN1-xTB': 'GFN1-xTB', 'GFN2-xTB': 'GFN2-xTB', revPBE: 'DFT, revPBE (reference)' };
const goldTop = m => [...m].filter(b => b[0] >= 50).sort((a, b) => b[2] - a[2]).slice(0, 6).map(b => b[0].toFixed(0)).filter((v, i, a) => a.indexOf(v) === i).sort((a, b) => a - b).join(', ');
function drawGold() {
  if (!DB.gold || $('gold-box').hidden) return;
  const name = $('g-sys').value, list = DB.gold.filter(r => r.system === name), W = Math.max(320, Math.min(1050, $('g-plot').clientWidth || 900)), h = 74, T = 8, L = 14, H = T + h * list.length + 44, w = W - 2 * L, B = T + h * list.length;
  const x1 = Math.ceil((Math.max(...list.flatMap(r => r.modes.map(m => m[0]))) + 60) / 100) * 100, X = v => L + w * v / x1; let g = '';
  for (let v = 0, st = W < 520 ? 1000 : 400; v <= x1; v += st) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${T}" y2="${B}" stroke="var(--line)"/><text x="${X(v)}" y="${B + 17}" text-anchor="${v ? X(v) > W - 26 ? 'end' : 'middle' : 'start'}">${v}</text>`;
  list.forEach((r, i) => {
    const y = T + h * (i + 1), seen = r.modes.filter(m => m[0] >= 50), top = Math.max(...seen.map(m => m[2]));
    g += `<line x1="${L}" x2="${W - L}" y1="${y}" y2="${y}" stroke="var(--ink2)"/><text class="axis" x="${L + 4}" y="${y - h + 16}">${esc(GOLD_NAME[r.method])}</text>`;
    seen.forEach(m => { g += `<line x1="${X(m[0])}" x2="${X(m[0])}" y1="${y}" y2="${y - Math.max(2, (h - 26) * Math.sqrt(m[2] / top))}" stroke="${r.method === 'revPBE' ? 'var(--orange)' : 'var(--blue)'}" stroke-width="2.5"><title>${esc(r.method)}: ${m[0]} cm⁻¹</title></line>`; });
  });
  $('g-plot').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Calculated Raman bands of ${esc(name)} with ${count(list.length, 'method')}. The table below lists the strongest ones.">${g}<text class="axis" x="${W / 2}" y="${H - 6}" text-anchor="middle">Calculated position (cm⁻¹)</text></svg>`;
}
async function showGold(on) {
  $('gold-box').hidden = !on; if (!on) return;
  if (!$('g-sys').innerHTML) { $('g-sys').innerHTML = [...new Set(DB.gold.map(r => r.system))].map(n => { const k = DB.gold.filter(r => r.system === n).length; return `<option value="${esc(n)}">${esc(n)}, ${count(k, 'method')}</option>`; }).join(''); $('g-sys').addEventListener('change', drawGold); addEventListener('resize', drawGold); }
  drawGold();
}
