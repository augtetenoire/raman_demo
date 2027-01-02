'use strict';
/* Reliability score of an assignment, from 0 to 5: the probability that it is right, translated into a score. Same rules as scripts/08_reliability.py.
   Score = 5 x probability, rounded, and 4 at most without a direct test. No probability, no score (null). */
const SAME = 8, CHECKS = ['sample', 'calculation', 'second', 'handbook', 'direct'];
const phaseOf = s => s.kind === 'mineral' && s.formula && s.sg ? s.formula + '|' + s.sg : s.id;
const sampleOf = s => (s.place || '') + '|' + (s.sample || '').trim().toLowerCase();
function weigh(s, mat, band, tol) {
  const seen = new Map(), place = new Map(), proof = new Map();                  // proof: for each sample, one entry and its nearest band
  DB.spectra.forEach(o => {
    if (phaseOf(o) !== phaseOf(s) || sampleOf(o) === sampleOf(s) || o.flag || band < o.range[0] || band > o.range[1]) return;
    const k = sampleOf(o); seen.set(k, seen.get(k) || o.bands.some(b => Math.abs(b[0] - band) <= SAME)); place.set(k, o.place);
    const q = o.bands.reduce((a, b) => a === null || Math.abs(b[0] - band) < Math.abs(a - band) ? b[0] : a, null), old = proof.get(k); if (!old || q !== null && (old[1] === null || Math.abs(q - band) < Math.abs(old[1] - band))) proof.set(k, [o.id, q]);
  });
  const cover = seen.size, hits = [...seen.keys()].filter(k => seen.get(k)), found = hits.length, labs = found ? new Set([...hits.map(k => place.get(k)), s.place]).size : 1;
  const rivals = mat.bands.filter(b => Math.abs(b[0] - band) <= tol).length, group = ionOf(s.formula);
  const book = group ? DB.literature.filter(l => l.group === group && l.raman && band >= l.range[0] && band <= l.range[1]) : [];
  const other = s.calculated.map(i => DB.phases.find(m => m.id === i)).find(m => m.method !== mat.method), second = other ? other.bands.some(b => Math.abs(b[0] - band) <= tol) : null;
  const checks = { sample: cover ? 2 * found >= cover : null, calculation: rivals === 1, second, handbook: group ? book.length > 0 : null, direct: null };
  return { checks, found, cover, labs, rivals, group, book, other, proof: [...proof.values()] };
}
/* Logarithm of the gamma function (Lanczos). */
function lgamma(x) { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, .001208650973866179, -.000005395239384953]; let y = x, t = x + 5.5, s = 1.000000000190015; t -= (x + .5) * Math.log(t); c.forEach(v => { s += v / ++y; }); return -t + Math.log(2.5066282746310005 * s / x); }
/* Probability that the band comes from this crystal, from this vibration, and the same with the weights of the other checks. Then the most probable vibration, if it is another one. Same formula as scripts/mixture.py. */
function chance(s, mat, calc, band, checks) {
  const M = DB.rel.model, hi = Math.min(s.range[1], Math.max(...mat.bands.map(b => b[0])) + 60), lo = s.range[0];
  if (mat.method !== 'PBEsol' || s.kind !== 'mineral' || band < lo || band > hi) return null;
  const pi = 1 / (1 + Math.exp(-M.log_odds[checks.sample === null ? 0 : checks.sample ? 2 : 1])), n = M.nu, k = Math.exp(lgamma((n + 1) / 2) - lgamma(n / 2)) / Math.sqrt(n * Math.PI) / M.scale;
  const use = mat.bands.filter(b => b[0] >= lo - 30 && b[0] <= hi + 30), g = b => ((b[1] === null ? .05 : b[1]) + .01) ** M.power, sum = use.reduce((a, b) => a + g(b), 0);
  const p = b => pi * g(b) / sum * k * (1 + ((band - b[0] * (1 + M.shift_percent / 100)) / M.scale) ** 2 / n) ** (-(n + 1) / 2);
  const all = use.reduce((a, b) => a + p(b), 0), rest = (1 - pi) / (hi - lo), me = use.find(b => b[0] === calc), one = me ? p(me) / (all + rest) : 0;
  const w = Object.entries(DB.rel.weights).reduce((a, [c, v]) => checks[c] === null ? a : a * v[checks[c] ? 0 : 1], 1), odds = one / (1 - one) * w;
  const best = use.reduce((a, b) => p(b) > p(a) ? b : a)[0];
  return [all / (all + rest), one, odds / (1 + odds), best === calc ? null : best];
}
const translate = (p, checks) => p ? Math.min(Math.floor(5 * p[2] + .5), checks.direct ? 5 : DB.rel.highest_without_direct_test) : null;
/* Evidence, probability and score of one assignment. */
function rate(s, mat, calc, band, tol) { const w = weigh(s, mat, band, tol), p = chance(s, mat, calc, band, w.checks); return { ...w, p, score: translate(p, w.checks) }; }
const scoreMark = n => n === null ? '<span class="small">not calculated</span>' : `<span class="score" role="img" aria-label="Score ${n} of 5"><b class="q${n}">${n}</b><span aria-hidden="true">${[1, 2, 3, 4, 5].map(i => `<i class="${i <= n ? 'q' + n : ''}"></i>`).join('')}</span></span>`;
const pc100 = v => v > .99 ? 'above 99%' : v < .01 ? 'below 1%' : Math.round(100 * v) + '%';
function weighBox(s, mat, calc, band, tol) {
  const w = rate(s, mat, calc, band, tol), C = w.checks, n = (k, t) => `${k} ${t}${k === 1 ? '' : 's'}`, p = w.p;
  const text = {
    sample: ['Other samples', w.cover ? `${w.found} of ${n(w.cover, 'other sample')} ${w.found === 1 ? 'shows' : 'show'} the band${w.found ? ` (${w.labs === 1 ? 'one laboratory' : w.labs + ' laboratories'}, with this one)` : ''}.` : 'No other sample covers this position.'],
    calculation: ['Calculation', w.rivals === 1 ? `One calculated vibration only within ± ${tol} cm⁻¹.` : `${w.rivals} calculated vibrations within ± ${tol} cm⁻¹, so the choice is not certain.`],
    second: ['Second functional', C.second === null ? 'Not calculated.' : C.second ? 'It also gives a vibration there.' : 'It gives no vibration there.'],
    handbook: ['Handbook', C.handbook === null ? 'No region in the database for this compound.' : C.handbook ? `Inside a region of the ${w.group} ion.` : `Outside the Raman regions of the ${w.group} ion.`],
    direct: ['Direct test', 'None in the database. An example is isotopic labeling.']
  };
  const ask = C.sample === null ? 'measure another sample' : C.second === null ? 'calculate the vibrations with another functional' : 'perform a direct test, the last and most expensive recourse';
  return `<div class="ev c2"><h4>Reliability score of this assignment</h4>${p ? `<button type="button" class="bare" data-how aria-label="Score ${w.score} of 5. How was it given?">${scoreMark(w.score)}</button><p>Probability that this assignment is right: <strong>${pc100(p[2])}</strong>.</p>${p[3] === null ? '' : `<p>◆ <strong>Another vibration is more probable: ${p[3]} cm⁻¹.</strong> The pairing compares the calculated positions without correction, and uses each band once. The probability corrects their mean shift, and uses the intensities.</p>`}` : '<p><strong>Not calculated.</strong> The model covers the minerals with a PBEsol calculation only, up to 60 cm⁻¹ above their highest vibration. The checks are still shown.</p>'}
    <h4>Evidence</h4><ul class="checks">${CHECKS.map(c => `<li><b role="img" aria-label="${C[c] === null ? 'Not available' : C[c] ? 'Supports' : 'Does not support'}">${C[c] === null ? '–' : C[c] ? '✓' : '✗'}</b><span><strong>${text[c][0]}.</strong> ${text[c][1]}</span></li>`).join('')}</ul><p class="small">✓ supports, ✗ does not support, – not available. A low score can mean "not yet proven".</p>
    ${howBox(s, mat, band, tol, w)}
    <p><strong>Next step:</strong> ${ask}.</p><p><a href="#method/reliability">Rules and limits</a></p></div>`;
}
/* How the score was given: the rule and the records of each check, its effect, then the calculation. Opened by a click on a score. */
const factor = v => v < 1 ? '1/' + Math.round(1 / v) : String(v);
function howBox(s, mat, band, tol, w) {
  const C = w.checks, R = DB.rel, p = w.p, at = l => l.map(b => b[0]).join(', '), close = m => m.bands.filter(b => Math.abs(b[0] - band) <= tol), next = m => m.bands.reduce((a, b) => Math.abs(b[0] - band) < Math.abs(a[0] - band) ? b : a)[0];
  const regions = w.group ? DB.literature.filter(l => l.group === w.group && l.raman) : [], yes = w.proof.filter(p => p[1] !== null && Math.abs(p[1] - band) <= SAME), no = w.proof.filter(p => !yes.includes(p)), entry = p => `<a href="#spectra/${esc(p[0])}">${esc(p[0])}</a>${p[1] === null ? '' : ` (${p[1]})`}`;
  const row = {
    sample: ['Other samples', `At least half of the other samples show a band within ${SAME} cm⁻¹ of ${band}.`, w.cover ? `${w.found} of ${w.cover}. ${yes.length ? `Show it: ${yes.map(entry).join(', ')}. ` : ''}${no.length ? `Do not show it, with their nearest band: ${no.map(entry).join(', ')}.` : ''}` : 'No other sample covers this position.'],
    calculation: ['Calculation', `One calculated vibration only within ± ${tol} cm⁻¹ of ${band}.`, `Record ${esc(mat.id)} gives ${w.rivals}: ${at(close(mat))} cm⁻¹.`],
    second: ['Second functional', `A vibration within ± ${tol} cm⁻¹ of ${band}.`, !w.other ? 'No second calculation in the database.' : C.second ? `Record ${esc(w.other.id)} (${w.other.method}) gives ${at(close(w.other))} cm⁻¹.` : `The nearest vibration of record ${esc(w.other.id)} (${w.other.method}) is at ${next(w.other)} cm⁻¹.`],
    handbook: ['Handbook', 'The band is inside a region of the chemical group.', !w.group ? 'No region in the database for this compound.' : `Regions of the ${w.group} ion: ${regions.map(l => `${l.range[0]} to ${l.range[1]}`).join(', ')} cm⁻¹ (Socrates 2001, p. ${[...new Set(regions.map(l => l.page))].join(', ')}).`],
    direct: ['Direct test', 'An experiment confirms the origin of the band.', 'None in the database.']
  };
  const weight = c => C[c] === null ? 1 : R.weights[c][C[c] ? 0 : 1], effect = c => c === 'sample' ? `a band of this kind comes from the crystal in ${Math.round(100 * R.prior[C.sample === null ? 0 : C.sample ? 2 : 1])}% of the cases, before its position is compared.`
    : c === 'calculation' ? 'the vibrations close to the band share the probability, by position and intensity.' : weight(c) === 1 ? `none${c === 'handbook' && C[c] === false ? ', because the handbook does not list every vibration' : ''}.` : `the odds are multiplied by ${factor(weight(c))}.`;
  const used = ['second', 'handbook', 'direct'].filter(c => weight(c) !== 1), limit = p && Math.floor(5 * p[2] + .5) > w.score;
  return `<details id="how"><summary>How was this score given?</summary><ul class="how">${CHECKS.map(c => `<li><b class="${C[c] ? 'q5' : C[c] === false ? 'q0' : ''}" aria-hidden="true">${C[c] === null ? '–' : C[c] ? '✓' : '✗'}</b><div><strong>${row[c][0]}: ${C[c] === null ? 'not available' : C[c] ? 'supports' : 'does not support'}</strong><br>Question: ${row[c][1]}<br>Found: ${row[c][2]}${p ? `<br>Effect: ${effect(c)}` : ''}</div></li>`).join('')}</ul>${p ? `<ol class="tight calc">
    <li>Positions, intensities and samples: <strong>${pc100(p[1])}</strong> for this vibration.</li>
    <li>${used.length ? `Other checks: odds × ${used.map(c => factor(weight(c))).join(' × ')}, which gives <strong>${pc100(p[2])}</strong>.` : 'Other checks: no effect.'}</li>
    <li>Score: 5 × ${p[2].toFixed(2)} = ${(5 * p[2]).toFixed(1)}, rounded to ${Math.floor(5 * p[2] + .5)}.${limit ? ' Without a direct test, the highest score is 4.' : ''} <strong>Score: ${w.score}.</strong></li></ol>
    <p class="small">The band comes from this crystal, whatever the vibration: ${pc100(p[0])}. Only this part of the model was tested.</p>` : ''}</details>`;
}
/* Method page: distribution of the scores, weight of the second functional, and test of the probability. */
function reliabilityTest() {
  const R = DB.rel, tot = Object.values(R.counts).reduce((a, b) => a + b, 0), N = v => v.toLocaleString('en-US'), c = R.calibration, r = v => Math.round(100 * v), F = R.second_functional, span = ['below 10%', '10 to 30%', '30 to 50%', '50 to 70%', '70% and above', '90% and above, with a direct test'];
  $('rel-counts').innerHTML = `<div class="scroll"><table><thead><tr><th scope="col">Score</th><th scope="col">Probability</th><th scope="col" class="n">Assignments</th></tr></thead><tbody>${[0, 1, 2, 3, 4, 5].map(k => `<tr><td>${scoreMark(k)}</td><td>${span[k]}</td><td class="n">${R.counts[k]}</td></tr>`).join('')}<tr><td>not calculated</td><td>–</td><td class="n">${R.not_calculated}</td></tr></tbody></table></div><p class="small">${N(tot)} of the ${N(tot + R.not_calculated)} assignments have a score, with the tolerance of ${R.rules.tolerance} cm⁻¹. For ${R.more_probable} of them, another vibration is more probable than the paired one, and the site says so.</p>`;
  $('rel-second').textContent = `On ${F.bands} bands of ${F.compounds} compounds, it gives a vibration near the band in ${r(F.right)}% of the cases, and the calculation of a wrong crystal does so in ${r(F.wrong)}%. A positive answer should therefore multiply the odds by about ${F.yes[0].toFixed(1)} (95% interval: ${F.yes[1].toFixed(1)} to ${F.yes[2].toFixed(1)}), and a negative one by about ${F.no[0].toFixed(1)} (${F.no[1].toFixed(1)} to ${F.no[2].toFixed(1)}).`;
  $('rel-test').innerHTML = `<div class="scroll"><table><thead><tr><th scope="col">Announced probability</th><th scope="col" class="n">Bands</th><th scope="col" class="n">Mean announced</th><th scope="col" class="n">Observed</th></tr></thead><tbody>${c.bins.map(b => `<tr><td>${r(b[0])} to ${r(b[1])}%</td><td class="n">${b[2]}</td><td class="n">${r(b[3])}%</td><td class="n">${r(b[4])} to ${r(b[5])}%</td></tr>`).join('')}</tbody></table></div><p class="small">${N(c.bands)} bands of ${c.compounds} compounds, never seen by the model. Observed: lowest and highest value of three random divisions.</p>`;
}
