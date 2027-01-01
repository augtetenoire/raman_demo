'use strict';
/* Reliability of an assignment, from independent evidence. Same rules as scripts/08_reliability.py. */
const SAME = 8, LEVEL = { strong: '● Strong', partial: '◐ Partial', insufficient: '○ Insufficient' };
const phaseOf = s => s.kind === 'mineral' && s.formula && s.sg ? s.formula + '|' + s.sg : s.id;
const sampleOf = s => (s.place || '') + '|' + (s.sample || '').trim().toLowerCase();
function weigh(s, mat, band, tol) {
  const seen = new Map(), place = new Map();
  DB.spectra.forEach(o => {
    if (phaseOf(o) !== phaseOf(s) || sampleOf(o) === sampleOf(s) || o.flag || band < o.range[0] || band > o.range[1]) return;
    const k = sampleOf(o); seen.set(k, seen.get(k) || o.bands.some(b => Math.abs(b[0] - band) <= SAME)); place.set(k, o.place);
  });
  const cover = seen.size, hits = [...seen.keys()].filter(k => seen.get(k)), found = hits.length, labs = found ? new Set([...hits.map(k => place.get(k)), s.place]).size : 1;
  const rivals = mat.bands.filter(b => Math.abs(b[0] - band) <= tol).length, group = ionOf(s.formula);
  const book = group ? DB.literature.filter(l => l.group === group && l.raman && band >= l.range[0] && band <= l.range[1]) : [];
  const other = s.calculated.map(i => DB.phases.find(m => m.id === i)).find(m => m.method !== mat.method), second = other ? other.bands.some(b => Math.abs(b[0] - band) <= tol) : null;
  let level, why;
  if (!found) [level, why] = ['insufficient', 'no other sample shows this band'];
  else if (2 * found < cover) [level, why] = ['partial', 'most of the other samples do not show this band'];
  else if (rivals > 1) [level, why] = ['partial', 'several calculated vibrations are close to this band'];
  else if (book.length || second) [level, why] = ['strong', 'found in other samples, one calculated vibration only, and ' + (book.length ? 'inside the region of the handbook' : 'confirmed by a second functional')];
  else [level, why] = ['partial', 'no handbook region and no second calculation supports it'];
  return { level, why, found, cover, labs, rivals, group, book, second, other };
}
function weighBox(s, mat, band, tol) {
  const w = weigh(s, mat, band, tol), n = (k, t) => `${k} ${t}${k === 1 ? '' : 's'}`;
  const ask = w.level === 'strong' ? 'Nothing more is needed for a first use.'
    : !w.cover ? 'The advisor would first ask for a measurement of another sample.'
    : w.second === null ? 'The advisor would first ask for a calculation with another functional, and keep a direct test for the end.'
    : 'The cheaper steps do not settle this assignment. A direct test would be the last recourse.';
  return `<div class="ev c2"><h4>Reliability of this assignment: ${LEVEL[w.level]}</h4><p>Reason: ${w.why}.</p><ol class="tight">
    <li><strong>Handbook.</strong> ${w.book.length ? `The band is inside a region of the ${w.group} ion.` : w.group ? `The band is outside the Raman regions of the ${w.group} ion. The handbook does not help here.` : 'The database has no handbook region for this compound.'}</li>
    <li><strong>Measurement with calculation.</strong> ${w.cover ? `${n(w.cover, 'other sample')} ${w.cover === 1 ? 'covers' : 'cover'} this position, and ${w.found} ${w.found === 1 ? 'shows' : 'show'} the band${w.found ? ` (${w.labs === 1 ? 'one laboratory' : w.labs + ' laboratories'}, with this one)` : ''}.` : 'No other sample covers this position.'} ${n(w.rivals, 'calculated vibration')} within ± ${tol} cm⁻¹. ${w.second === null ? 'No second functional.' : w.second ? 'A second functional also gives a vibration there.' : 'A second functional gives no vibration there.'}</li>
    <li><strong>Direct test.</strong> None in the database.</li></ol><p>${ask} <a href="#method/reliability">Rules</a></p></div>`;
}
