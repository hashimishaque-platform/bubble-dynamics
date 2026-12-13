// The checks the page runs on load, for Node. Usage: node checks.js
'use strict';
const B = require('./bubble.js');
const w = { rho: 998.2, sigma: 0.0728, mu: 1.002e-3, pv: 2339, c: 1482, p0: 101325, kappa: 1.4 };
const rows = [];
const fmt = (x, d) => Number(x).toPrecision(d);
// 1. small free oscillation, inviscid Rayleigh-Plesset: period against linear theory
{
  const u = Object.assign({}, w, { mu: 0, R0: 3e-6, pA: 0, model: 'RP' });
  const f0 = B.naturalFrequency(u.R0, u);
  const run = B.simulate(B.makeParams(Object.assign({}, u, { f: f0 })), 10, { r0: 1.001 });
  const cr = [];
  for (let i = 1; i < run.r.length; i++) if (run.r[i - 1] > 1 && run.r[i] <= 1) cr.push(run.tau[i - 1] + (run.tau[i] - run.tau[i - 1]) * (run.r[i - 1] - 1) / (run.r[i - 1] - run.r[i]));
  rows.push(['Period of a small free oscillation / linear-theory period', '1', fmt((cr[cr.length - 1] - cr[0]) / (cr.length - 1), 7)]);
}
// 2. Minnaert constant for air in water without surface tension
{
  const u = Object.assign({}, w, { sigma: 0, pv: 0 });
  rows.push(['Minnaert constant f0 R0 (m/s)', fmt(Math.sqrt(3 * 1.4 * 101325 / 998.2) / (2 * Math.PI), 4), fmt(B.naturalFrequency(1e-3, u) * 1e-3, 4)]);
}
// 3. Rayleigh collapse of an almost empty cavity
{
  const R0 = 1e-4, tc = 0.914681 * R0 * Math.sqrt(w.rho / w.p0);
  const run = B.simulate(B.makeParams(Object.assign({}, w, { sigma: 0, mu: 0, pv: 0, R0, pA: 0, model: 'RP', f: 1 / tc, gasScale: 1e-9 })), 1.2, { rtol: 1e-11, atol: 1e-14 });
  let k = 0; for (let i = 0; i < run.r.length; i++) if (run.r[i] < run.r[k]) k = i;
  rows.push(["Collapse time of an empty cavity / Rayleigh's 0.915 R0 (rho/p0)^0.5", '1', fmt(run.tau[k], 6)]);
}
// 4. Blake threshold with slow driving (half a cycle at 20 kHz, 1 um bubble, isothermal gas)
{
  const R0 = 1e-6, wi = Object.assign({}, w, { kappa: 1 });
  const bl = B.blake(R0, wi);
  for (const k of [0.97, 1.03]) {
    const P = B.makeParams(Object.assign({}, wi, { R0, f: 2e4, pA: k * bl.pA, model: 'RP' }));
    const run = B.simulate(P, 0.5, { rStop: 50 });
    const s = B.summarize(P, run);
    rows.push([`Slow driving at ${k} x the Blake threshold: largest radius / R0`, k < 1 ? `below ${fmt(bl.Rc / R0, 3)}` : `far beyond ${fmt(bl.Rc / R0, 3)}`, run.stopped === 'unbounded growth' ? 'unbounded growth' : fmt(s.rmax, 3)]);
  }
}
// 5. Keller-Miksis approaches Rayleigh-Plesset for a very large speed of sound
{
  const base = Object.assign({}, w, { R0: 5e-6, f: 4e4, pA: 1.5e5 });
  const a = B.summarize(B.makeParams(base), B.simulate(B.makeParams(Object.assign({}, base, { model: 'RP' })), 1));
  const b = B.summarize(B.makeParams(base), B.simulate(B.makeParams(Object.assign({}, base, { model: 'KM', c: 1e9 })), 1));
  rows.push(['Largest radius, Keller-Miksis with c = 1e9 m/s / Rayleigh-Plesset', '1', fmt(b.rmax / a.rmax, 7)]);
}
// 6. thermal model against the Python model (python/bubble_dynamics.py, thermal_parameters), water at 20 C
{
  const ref = [[1e-6, 1e6, 1.000788058, 4.091616415e-4], [50e-6, 20e3, 1.135520478, 7.836750135e-2], [500e-6, 10e3, 1.357094000, 4.557023814e-2]];
  for (const [R0, f, k, m] of ref) {
    const t = B.thermalParams(R0, f, w);
    rows.push([`Heat exchange, R0 = ${R0 * 1e6} um, f = ${f / 1e3} kHz: kappa, mu_th (mPa s) vs Python`, `${fmt(k, 7)}, ${fmt(m * 1e3, 7)}`, `${fmt(t.kappa, 7)}, ${fmt(t.muTh * 1e3, 7)}`]);
    if (Math.abs(t.kappa / k - 1) > 1e-7 || Math.abs(t.muTh / m - 1) > 1e-7) { console.error('thermal model differs from the Python model'); process.exitCode = 1; }
  }
}
// 7. limits of the effective exponent: isothermal for a small bubble and slow sound, adiabatic for a large bubble and fast sound
{
  const a = B.thermalParams(0.1e-6, 1e3, w).kappa, b = B.thermalParams(1e-3, 1e6, w).kappa;
  rows.push(['Heat exchange limits: kappa for 0.1 um at 1 kHz, and for 1 mm at 1 MHz', '1, close to 1.4', `${fmt(a, 7)}, ${fmt(b, 4)}`]);
  if (Math.abs(a - 1) > 1e-6 || Math.abs(b - 1.4) > 0.01) { console.error('thermal limits wrong'); process.exitCode = 1; }
}
// 8. the resonant radius with heat exchange lies between the isothermal and the adiabatic one (1 MHz)
{
  const f = 1e6;
  const ri = B.resonantRadius(f, Object.assign({}, w, { kappa: 1 })), ra = B.resonantRadius(f, w), rt = B.resonantRadius(f, Object.assign({}, w, { thermal: true }));
  rows.push(['Resonant radius at 1 MHz with heat exchange (um)', `between ${fmt(ri * 1e6, 4)} and ${fmt(ra * 1e6, 4)}`, fmt(rt * 1e6, 4)]);
  if (!(rt > ri && rt < ra)) { console.error('thermal resonant radius out of bounds'); process.exitCode = 1; }
}
// 9. the threshold figure uses the heat-exchange model: same result as fixed kappa and mu + mu_th
{
  const R0 = 3e-6, f = 1e6, th = B.thermalParams(R0, f, w);
  const a = B.dynamicThreshold(R0, Object.assign({}, w, { f, thermal: true }), 10);
  const b = B.dynamicThreshold(R0, Object.assign({}, w, { f, kappa: th.kappa, mu: w.mu + th.muTh }), 10);
  const c = B.dynamicThreshold(R0, Object.assign({}, w, { f }), 10);
  rows.push(['Threshold, 3 um at 1 MHz, heat exchange / fixed kappa and mu + mu_th (adiabatic, kPa)', `1 (${fmt(c / 1e3, 4)})`, `${fmt(a / b, 7)} (${fmt(a / 1e3, 4)})`]);
  if (Math.abs(a / b - 1) > 1e-12 || !(Math.abs(a / c - 1) > 0.01)) { console.error('threshold does not use the thermal model'); process.exitCode = 1; }
}
// 10. water presets against the IAPWS surface tension (R1-76, 2014) and the vapour pressure equation of Wagner and Pruss (1993)
{
  for (const k of ['water20', 'water40', 'water60']) {
    const L = B.LIQUIDS[k], sg = B.waterSurfaceTension(L.T), pv = B.waterVapourPressure(L.T);
    rows.push([`${L.label}: surface tension (mN/m) and vapour pressure (kPa) vs IAPWS`, `${fmt(sg * 1e3, 4)}, ${fmt(pv / 1e3, 4)}`, `${fmt(L.sigma * 1e3, 4)}, ${fmt(L.pv / 1e3, 4)}`]);
    if (Math.abs(L.sigma / sg - 1) > 2e-4 || Math.abs(L.pv / pv - 1) > 5e-4) { console.error(`${k} preset differs from IAPWS`); process.exitCode = 1; }
  }
}
// 11. static Blake threshold of a 1 um bubble with each preset: warmer water and lower surface tension lower it
{
  const pa = {};
  for (const k of Object.keys(B.LIQUIDS)) pa[k] = B.blake(1e-6, Object.assign({}, B.LIQUIDS[k], { p0: 101325, kappa: 1 })).pA;
  rows.push(['Blake threshold of 1 um, water 20, 40, 60 C and 2-propanol 25 C (kPa)', 'falling', Object.values(pa).map((x) => fmt(x / 1e3, 4)).join(', ')]);
  if (!(pa.water20 > pa.water40 && pa.water40 > pa.water60 && pa.water60 > pa.ipa25)) { console.error('Blake threshold does not fall'); process.exitCode = 1; }
}
// 12. regime map: in each column the threshold found by bisection lies between the highest
// non-inertial and the lowest inertial cell
{
  const R0 = 1e-6, fs = [5e5, 1e6, 2e6], ps = B.logSpace(1e4, 3e6, 30), m = B.regimeMap(R0, Object.assign({}, w, { f: 1e6 }), fs, ps, 10);
  m.step(1e9);
  const res = fs.map((f, i) => {
    const thr = B.dynamicThreshold(R0, Object.assign({}, w, { f }), 10);
    let j = 0; while (j < m.np && m.rmax[j * m.nf + i] < 2) j++;
    if (!(j > 0 && j < m.np && ps[j - 1] < thr && thr <= ps[j] * 1.005)) { console.error(`regime map column ${f} Hz disagrees with dynamicThreshold`); process.exitCode = 1; }
    return `${fmt(ps[j - 1] / 1e3, 3)} < ${fmt(thr / 1e3, 3)} <= ${fmt(ps[j] / 1e3, 3)}`;
  });
  rows.push(['Regime map, 1 um at 0.5, 1, 2 MHz: bisection threshold between column cells (kPa)', 'between', res.join('; ')]);
}
// 13. regime map far below resonance: the boundary lies at the static Blake threshold (isothermal, slow driving)
{
  const R0 = 1e-6, wi = Object.assign({}, w, { kappa: 1, model: 'RP' }), ps = B.logSpace(1e4, 3e6, 30);
  const m = B.regimeMap(R0, wi, [2e4], ps, 0.5);
  m.step(1e9);
  let j = 0; while (j < m.np && m.rmax[j] < 2) j++;
  const pb = B.blake(R0, wi).pA;
  rows.push(['Regime map, 1 um at 20 kHz, half a cycle: boundary cells vs Blake (kPa)', `${fmt(pb / 1e3, 4)} between`, `${fmt(ps[j - 1] / 1e3, 4)}, ${fmt(ps[j] / 1e3, 4)}`]);
  if (!(j > 0 && j < m.np && ps[j - 1] < pb * 1.03 && ps[j] > pb * 0.97)) { console.error('regime map boundary is not at the Blake threshold'); process.exitCode = 1; }
}
// 14. the map is filled in small pieces: with 30 ms per call it needs several calls, none much longer than 30 ms
{
  const u = Object.assign({}, w, { f: 1e6 });
  const m = B.regimeMap(1e-6, u, B.logSpace(2.5e5, 1e7, 36), B.logSpace(1e4, 3e6, 30), 10);
  let calls = 0, worst = 0;
  for (;;) { const t = Date.now(); const done = m.step(30); calls++; worst = Math.max(worst, Date.now() - t); if (done) break; }
  const n = m.rmax.filter((x) => !Number.isNaN(x)).length;
  rows.push(['Regime map of 36 x 30 cells in pieces of 30 ms: calls, longest call (ms), cells filled', '> 1, < 100, 1080', `${calls}, ${worst}, ${n}`]);
  if (!(calls > 1 && worst < 100 && n === 1080)) { console.error('regime map is not computed in small pieces'); process.exitCode = 1; }
}
// 15. size map at 1 MHz: in each column the threshold found by bisection lies between the highest
// non-inertial and the lowest inertial cell
{
  const f = 1e6, Rs = [1e-6, 2e-6, 3e-6], ps = B.logSpace(1e4, 3e6, 30), m = B.sizeMap(f, Object.assign({}, w, { f }), Rs, ps, 10);
  m.step(1e9);
  const res = Rs.map((R0, i) => {
    const thr = B.dynamicThreshold(R0, Object.assign({}, w, { f }), 10);
    let j = 0; while (j < m.np && m.rmax[j * m.nR + i] < 2) j++;
    if (!(j > 0 && j < m.np && ps[j - 1] < thr && thr <= ps[j] * 1.005)) { console.error(`size map column ${R0} m disagrees with dynamicThreshold`); process.exitCode = 1; }
    return `${fmt(ps[j - 1] / 1e3, 3)} < ${fmt(thr / 1e3, 3)} <= ${fmt(ps[j] / 1e3, 3)}`;
  });
  rows.push(['Size map at 1 MHz, 1, 2, 3 um: bisection threshold between column cells (kPa)', 'between', res.join('; ')]);
}
// 16. the two maps agree where they meet: the 1 um column of the size map at 1 MHz equals the
// 1 MHz column of the frequency map for 1 um
{
  const u = Object.assign({}, w, { f: 1e6 }), ps = B.logSpace(1e4, 3e6, 30);
  const a = B.sizeMap(1e6, u, [0.5e-6, 1e-6], ps, 10), b = B.regimeMap(1e-6, u, [5e5, 1e6], ps, 10);
  a.step(1e9); b.step(1e9);
  let same = 0;
  for (let j = 0; j < ps.length; j++) if (a.rmax[j * 2 + 1] === b.rmax[j * 2 + 1]) same++;
  rows.push(['Size map column 1 um at 1 MHz vs frequency map column 1 MHz for 1 um: equal cells', '30 of 30', `${same} of 30`]);
  if (same !== 30) { console.error('size map and frequency map disagree'); process.exitCode = 1; }
}
// 17. size map with slow driving (20 kHz, half a cycle, isothermal gas): in each column the boundary
// lies at the static Blake threshold of that bubble
{
  const wi = Object.assign({}, w, { kappa: 1, model: 'RP' }), Rs = [0.5e-6, 1e-6, 2e-6, 5e-6], ps = B.logSpace(1e4, 3e6, 30);
  const m = B.sizeMap(2e4, wi, Rs, ps, 0.5);
  m.step(1e9);
  const res = Rs.map((R0, i) => {
    let j = 0; while (j < m.np && m.rmax[j * m.nR + i] < 2) j++;
    const pb = B.blake(R0, wi).pA;
    if (!(j > 0 && j < m.np && ps[j - 1] < pb * 1.03 && ps[j] > pb * 0.97)) { console.error(`size map boundary at ${R0} m is not at the Blake threshold`); process.exitCode = 1; }
    return `${fmt(ps[j - 1] / 1e3, 3)} < ${fmt(pb / 1e3, 4)} < ${fmt(ps[j] / 1e3, 3)}`;
  });
  rows.push(['Size map at 20 kHz, half a cycle, 0.5, 1, 2, 5 um: Blake between boundary cells (kPa)', 'between', res.join('; ')]);
}
// 18. the size map is filled in small pieces as well
{
  const u = Object.assign({}, w, { f: 1e6 });
  const m = B.sizeMap(1e6, u, B.logSpace(0.1e-6, 20e-6, 36), B.logSpace(1e4, 3e6, 30), 10);
  let calls = 0, worst = 0;
  for (;;) { const t = Date.now(); const done = m.step(30); calls++; worst = Math.max(worst, Date.now() - t); if (done) break; }
  const n = m.rmax.filter((x) => !Number.isNaN(x)).length;
  rows.push(['Size map of 36 x 30 cells in pieces of 30 ms: calls, longest call (ms), cells filled', '> 1, < 100, 1080', `${calls}, ${worst}, ${n}`]);
  if (!(calls > 1 && worst < 100 && n === 1080)) { console.error('size map is not computed in small pieces'); process.exitCode = 1; }
}
// 19. rectified diffusion against a published value: Hilgenfeldt, Lohse and Brenner (1996), Phys. Fluids 8, 2808,
// Appendix B: an argon bubble of ambient radius 6.097 um at 26.5 kHz and 1.15 atm is in diffusive equilibrium
// (<p>_4 / P0 = c_inf / c0, eq. 4.11) at c_inf / c0 = 0.035. Their model: Rayleigh-Plesset with the R/c term,
// isothermal gas with gas pressure P0 at R0 and a hard core h = R0 / 8.86, water with rho = 1000 kg/m^3,
// c = 1481 m/s, nu = 1e-6 m^2/s, sigma = 0.073 N/m, P0 = 1 atm, no vapour pressure.
{
  const P0 = 101325, R0 = 6.097e-6, sigma = 0.073;
  const u = { rho: 1000, sigma, mu: 1e-3, pv: 0, c: 1481, p0: P0, kappa: 1, f: 26.5e3, model: 'KM', hardCore: 1 / 8.86, gasScale: P0 / (P0 + 2 * sigma / R0) };
  const thr = B.rectifiedThreshold(R0, u, 0.035);
  const avg = B.gasPressureAverage4(B.makeParams(Object.assign({}, u, { R0, pA: 1.15 * P0 })), 20);
  rows.push(['Rectified diffusion, 6.097 um argon bubble at 26.5 kHz (HLB 1996): threshold (atm) for c/c0 = 0.035; <p>_4/P0 at 1.15 atm', '1.15; 0.035', `${fmt(thr / P0, 4)}; ${fmt(avg, 4)}`]);
  if (!(Math.abs(thr / (1.15 * P0) - 1) < 0.01 && Math.abs(avg / 0.035 - 1) < 0.02)) { console.error('rectified diffusion threshold disagrees with Hilgenfeldt, Lohse and Brenner (1996)'); process.exitCode = 1; }
}
// 20. without sound the weighted average is the gas pressure at rest, p0 + 2 sigma / R0 - p_v, so a bubble
// in a saturated liquid dissolves; a liquid supersaturated beyond that makes it grow without sound (threshold 0)
{
  const u = Object.assign({}, w, { f: 1e6 }), R0 = 3e-6, still = (w.p0 + 2 * w.sigma / R0 - w.pv) / w.p0;
  const avg = B.gasPressureAverage4(B.makeParams(Object.assign({}, u, { R0, pA: 0 })), 20);
  const t0 = B.rectifiedThreshold(R0, u, still * 1.01);
  rows.push(['Rectified diffusion, 3 um at 1 MHz without sound: <p_g>_4/p0; threshold for c/c0 just above it', `${fmt(still, 7)}; 0`, `${fmt(avg, 7)}; ${t0}`]);
  if (!(Math.abs(avg / still - 1) < 1e-9 && t0 === 0)) { console.error('rectified diffusion without sound is wrong'); process.exitCode = 1; }
}
const wid = Math.max(...rows.map((r) => r[0].length));
console.log('Check'.padEnd(wid), '| Expected       | This program');
for (const r of rows) console.log(r[0].padEnd(wid), '|', r[1].padEnd(14), '|', r[2]);
