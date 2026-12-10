'use strict';
// Differential evolution (rand/1/bin) + pattern search for the damped P1-19 instances.
// Usage: node opt_kk.js <seed> <gens> <A> <out.json> [start designs JSON: {"name": [r...], ...}]
// Search accuracy h = 0.02 (DE) and 0.01 (pattern search); final values come from check.py.
const fs = require('fs');
const { simulate } = require('./sim_kk.js');
const seed = +process.argv[2] || 1, GENS = +process.argv[3] || 300, A = +process.argv[4], OUT = process.argv[5];
const starts = process.argv[6] ? JSON.parse(fs.readFileSync(process.argv[6], 'utf8')) : {};
const N = 19, RMIN = 0.135, RMAX = 1, SUM = 7.88;
let s = seed >>> 0;
const rnd = () => { s = (s + 0x6D2B79F5) >>> 0; let t = s; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const clamp01 = z => Math.min(1, Math.max(0, z));
function decode(x) {
  let r = x.map(xi => RMIN + clamp01(xi) * (RMAX - RMIN));
  const tot = r.reduce((p, q) => p + q, 0);
  if (tot > SUM) { const lam = (SUM - N * RMIN) / (tot - N * RMIN); r = r.map(ri => RMIN + lam * (ri - RMIN)); }
  return r;
}
const encode = r => r.map(ri => clamp01((ri - RMIN) / (RMAX - RMIN)));
let evals = 0;
function cost(x, h = 0.02) {
  evals++;
  const res = simulate(decode(x), { A, h, maxSteps: 4e6 });
  return res.ok ? res.J : 10 + (res.J || 0);
}
const NP = 40, CR = 0.9;
let pop = Array.from({ length: NP }, () => Array.from({ length: N }, rnd));
const names = Object.keys(starts);
// seed half of the population with the known designs and jittered copies of them
for (let q = 0; q < Math.min(NP / 2, 2 * names.length); q++) {
  const base = encode(starts[names[q % names.length]]);
  pop[q] = q < names.length ? base : base.map(z => clamp01(z + 0.05 * (rnd() - 0.5)));
}
let fit = pop.map(x => cost(x));
let best = fit.indexOf(Math.min(...fit));
const t0 = Date.now();
const save = (stage, J, x) => {
  const out = { seed, A, stage, gen: GENS, evals, seconds: (Date.now() - t0) / 1000, J, r: decode(x).map(v => +v.toFixed(6)) };
  if (OUT) fs.writeFileSync(OUT, JSON.stringify(out, null, 1));
};
for (let g = 0; g < GENS; g++) {
  const F = 0.5 + 0.3 * rnd(); // dithered scale factor
  for (let i = 0; i < NP; i++) {
    let a, b, c;
    do { a = Math.floor(rnd() * NP); } while (a === i);
    do { b = Math.floor(rnd() * NP); } while (b === i || b === a);
    do { c = Math.floor(rnd() * NP); } while (c === i || c === a || c === b);
    const jr = Math.floor(rnd() * N);
    const y = pop[i].map((xi, j) => (rnd() < CR || j === jr) ? clamp01(pop[a][j] + F * (pop[b][j] - pop[c][j])) : xi);
    const fy = cost(y);
    if (fy <= fit[i]) { pop[i] = y; fit[i] = fy; if (fy < fit[best]) best = i; }
  }
  if (g % 20 === 0 || g === GENS - 1) {
    save('de', fit[best], pop[best]);
    console.log(`seed ${seed} gen ${g} J=${fit[best].toFixed(6)} evals ${evals} ${((Date.now() - t0) / 1000).toFixed(0)} s`);
  }
}
// pattern search on the decoded radii at h = 0.01, steps halved down to 1e-6
let x = pop[best].slice(), fx = cost(x, 0.01);
for (let step = 0.02; step > 1e-6; step /= 2) {
  let improved = true;
  while (improved) {
    improved = false;
    for (let j = 0; j < N; j++) {
      for (const sgn of [1, -1]) {
        const y = x.slice(); y[j] = clamp01(y[j] + sgn * step);
        const fy = cost(y, 0.01);
        if (fy < fx - 1e-12) { x = y; fx = fy; improved = true; }
      }
    }
  }
  save('pattern', fx, x);
}
console.log(`seed ${seed} final J=${fx.toFixed(7)} evals ${evals} ${((Date.now() - t0) / 1000).toFixed(0)} s`);
