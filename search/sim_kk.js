// Dimensionless Hertz chain with Kuwabara–Kono contact damping against a rigid wall (search copy of check.py).
// Body 0 = striker (radius 1, mass 1, speed 1 towards the wall), bodies 1..N = beads, then the wall.
// Contact force (tensionless): F = max(0, kappa * sqrt(d) * (d + A * ddot)), kappa = sqrt(Ri Rj/(Ri+Rj)),
// wall kappa = 2 sqrt(R_N). A = 0 is exactly the elastic model of PC-851 (P1-19).
// Integrator: velocity Verlet; the damping force uses the predicted velocity v + a dt (second order).
'use strict';
const F_REF = 2 * Math.pow(5 / 8, 0.6); // elastic peak force of the striker hitting the bare wall

function setup(r) {
  const N = r.length, R = [1, ...r], n = N + 1;
  const m = R.map(x => x * x * x);
  const k = new Float64Array(n);
  for (let j = 1; j < n; j++) k[j] = Math.sqrt(R[j - 1] * R[j] / (R[j - 1] + R[j]));
  const kw = 2 * Math.sqrt(R[N]);
  let tau = Infinity;
  const vmax = m.map(x => 1 / Math.sqrt(x));
  for (let j = 1; j < n; j++) {
    const mu = m[j - 1] * m[j] / (m[j - 1] + m[j]);
    tau = Math.min(tau, Math.pow(mu / k[j], 0.4) * Math.pow(vmax[j - 1] + vmax[j], -0.2));
  }
  tau = Math.min(tau, Math.pow(m[N] / kw, 0.4) * Math.pow(vmax[N], -0.2));
  return { N, n, R, m, k, kw, tau };
}

function simulate(r, opt = {}) {
  const A = opt.A ?? 0, h = opt.h ?? 0.02, tmax = opt.tmax ?? 1e5, maxSteps = opt.maxSteps ?? 5e7;
  const S = setup(r), { N, n, m, k, kw } = S, dt = h * S.tau;
  const u = new Float64Array(n), v = new Float64Array(n), a = new Float64Array(n), f = new Float64Array(n);
  const vp = new Float64Array(n);
  v[0] = 1;
  let t = 0, steps = 0, jumps = 0, fmax = 0, tpeak = 0, fwPrev2 = 0, fwPrev1 = 0, wdiss = 0, pdPrev = 0;
  // forces at positions u and velocities w; returns wall force, overlap flag and dissipated power
  const forces = (w) => {
    f.fill(0);
    let any = false, pd = 0;
    for (let j = 1; j < n; j++) {
      const d = u[j - 1] - u[j];
      if (d > 0) {
        const sd = Math.sqrt(d), dd = w[j - 1] - w[j];
        let F = k[j] * sd * (d + A * dd);
        if (F < 0) F = 0;
        f[j - 1] -= F; f[j] += F; any = true;
        pd += (F - k[j] * d * sd) * dd;
      }
    }
    let fw = 0;
    const dw = u[N];
    if (dw > 0) {
      const sd = Math.sqrt(dw);
      fw = kw * sd * (dw + A * w[N]);
      if (fw < 0) fw = 0;
      f[N] -= fw; any = true;
      pd += (fw - kw * dw * sd) * w[N];
    }
    return { fw, any, pd };
  };
  let st = forces(v);
  for (let i = 0; i < n; i++) a[i] = f[i] / m[i];
  while (true) {
    if (!st.any) {
      let tn = Infinity;
      for (let j = 1; j < n; j++) {
        const c = v[j - 1] - v[j];
        if (c > 0) tn = Math.min(tn, Math.max(0, -(u[j - 1] - u[j]) / c));
      }
      if (v[N] > 0) tn = Math.min(tn, Math.max(0, -u[N] / v[N]));
      if (tn === Infinity) break;
      if (tn > 0) { for (let i = 0; i < n; i++) u[i] += v[i] * tn; t += tn; jumps++; }
      pdPrev = 0;
    }
    for (let i = 0; i < n; i++) { u[i] += v[i] * dt + 0.5 * a[i] * dt * dt; vp[i] = v[i] + a[i] * dt; }
    st = forces(vp);
    for (let i = 0; i < n; i++) { const an = f[i] / m[i]; v[i] += 0.5 * (a[i] + an) * dt; a[i] = an; }
    wdiss += 0.5 * (pdPrev + st.pd) * dt; pdPrev = st.pd;
    t += dt; steps++;
    const fw = st.fw;
    if (fwPrev1 > 0 && fwPrev1 >= fwPrev2 && fwPrev1 >= fw) {
      const den = 2 * fwPrev1 - fwPrev2 - fw;
      const pk = den > 0 ? fwPrev1 + (fw - fwPrev2) ** 2 / (8 * den) : fwPrev1;
      if (pk > fmax) { fmax = pk; tpeak = t - dt; }
    }
    fwPrev2 = fwPrev1; fwPrev1 = fw;
    if (t > tmax || steps > maxSteps) return { ok: false, reason: 'tmax', J: fmax / F_REF, t, steps };
  }
  let ke = 0;
  for (let i = 0; i < n; i++) ke += 0.5 * m[i] * v[i] * v[i];
  return { ok: true, J: fmax / F_REF, fmax, tpeak, t, steps, jumps, ke, wdiss,
           balanceErr: Math.abs(ke + wdiss - 0.5) / 0.5, vfinal: Array.from(v) };
}

// coefficient of restitution of the striker on the bare wall at unit speed
function restitutionWall(A, h = 0.002) {
  const res = simulate([], { A, h });
  return -res.vfinal[0];
}

// A such that the bare-wall restitution equals e (bisection; e decreases with A)
function calibrateA(e, h = 0.002) {
  let lo = 0, hi = 1;
  while (restitutionWall(hi, h) > e) hi *= 2;
  for (let i = 0; i < 60; i++) {
    const mid = 0.5 * (lo + hi);
    if (restitutionWall(mid, h) > e) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

module.exports = { simulate, setup, restitutionWall, calibrateA, F_REF };
