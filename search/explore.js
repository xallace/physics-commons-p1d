// Exploration: does Kuwabara–Kono damping change which P1-19 designs are good?
// Usage: node explore.js <designs.json from physics-commons-p1> <out.json>
'use strict';
const fs = require('fs');
const { simulate, calibrateA, restitutionWall } = require('./sim_kk.js');

const designs = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const extra = {
  pc851_389_mattioni: [0.886873, 0.135, 0.135, 1, 1, 0.810814, 0.135564, 0.135445, 0.693609, 0.135915, 0.13874, 0.135311, 0.167055, 0.138218, 0.135, 0.136146, 0.135878, 0.140783, 0.135695],
  pc851_392_misterjac: [0.52967341, 0.13720095, 0.22881788, 1, 1, 1, 0.14397871, 0.135, 0.135, 0.77490083, 0.135, 0.135, 0.13628482, 0.14553782, 0.13616975, 0.135, 0.135, 0.135, 0.135],
};
const all = {};
for (const [k, d] of Object.entries(designs)) all[k] = d.r;
Object.assign(all, extra);

// Richardson-extrapolated J from h = 0.01 and 0.005 (as in check.py)
const J = (r, A) => {
  const c = simulate(r, { A, h: 0.01 }), f = simulate(r, { A, h: 0.005 });
  return { J: f.J + (f.J - c.J) / 3, diff: Math.abs(f.J - c.J), bal: f.balanceErr, ke: f.ke, ok: c.ok && f.ok };
};

const levels = [1.0, 0.95, 0.9, 0.8, 0.7];
const out = { levels: [], rows: {} };
for (const e of levels) {
  const A = e === 1 ? 0 : calibrateA(e);
  out.levels.push({ e, A, e_check: restitutionWall(A), bare: J([], A).J });
}
console.log('levels', out.levels.map(l => `e=${l.e} A=${l.A.toPrecision(6)} bareJ=${l.bare.toFixed(5)}`).join(' | '));
for (const [name, r] of Object.entries(all)) {
  out.rows[name] = out.levels.map(l => J(r, l.A));
  console.log(name.padEnd(24), out.rows[name].map(x => `${x.J.toFixed(5)}${x.ok ? '' : '!'}`).join('  '),
              ' bal', out.rows[name].map(x => x.bal.toExponential(1)).join(' '));
}
fs.writeFileSync(process.argv[3], JSON.stringify(out, null, 1));
