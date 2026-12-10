"""Independent cross-check of the damped model with SciPy DOP853 (adaptive, tight tolerances).

Same physics as sim_kk.js / check.py: F = max(0, kappa sqrt(d) (d + A d')), wall kappa = 2 sqrt(R_N).
Different integrator and peak search (dense output on a fine grid, then bounded maximisation).
Usage: python indep_kk_dop853.py <A> <t_end> <radii as comma list or 'bare'> ...   (needs NumPy and SciPy)
Prints J (peak wall force / elastic bare-wall peak) and, for 'bare', the restitution coefficient.
"""
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

F_REF = 2.0 * (5.0 / 8.0) ** 0.6


def run(radii, A, t_end):
    R = np.array([1.0] + list(radii))
    n = len(R)
    m = R ** 3
    k = np.sqrt(R[:-1] * R[1:] / (R[:-1] + R[1:]))
    kw = 2.0 * math.sqrt(R[-1])

    def contact(d, dd, kap):
        F = kap * np.sqrt(d) * (d + A * dd)
        return np.where(d > 0.0, np.maximum(F, 0.0), 0.0)

    def rhs(t, y):
        u, v = y[:n], y[n:]
        d = np.maximum(u[:-1] - u[1:], 0.0)
        F = contact(d, v[:-1] - v[1:], k)
        f = np.zeros(n)
        f[:-1] -= F
        f[1:] += F
        f[-1] -= contact(np.array([max(u[-1], 0.0)]), np.array([v[-1]]), kw)[0]
        return np.concatenate([v, f / m])

    def fwall(y):
        u, v = y[:n], y[n:]
        return contact(np.array([max(u[-1], 0.0)]), np.array([v[-1]]), kw)[0]

    y0 = np.zeros(2 * n)
    y0[n] = 1.0
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    ts = np.linspace(0.0, t_end, 400001)
    Y = sol.sol(ts)
    fw = np.array([fwall(Y[:, i]) for i in range(0, len(ts))])
    i = int(np.argmax(fw))
    lo, hi = ts[max(i - 2, 0)], ts[min(i + 2, len(ts) - 1)]
    r = minimize_scalar(lambda t: -fwall(sol.sol(t)), bounds=(lo, hi), method="bounded", options={"xatol": 1e-11})
    return -r.fun / F_REF, r.x, sol.sol(t_end)[n:]


A = float(sys.argv[1])
t_end = float(sys.argv[2])
for arg in sys.argv[3:]:
    if arg == "bare":
        J, tp, vf = run([], A, 10.0)
        print("bare wall: J = %.8f at t = %.4f, restitution e = %.8f" % (J, tp, -vf[0]))
    else:
        radii = [float(x) for x in arg.split(",")]
        J, tp, vf = run(radii, A, t_end)
        print("J = %.8f at t = %.4f (first radius %.4f)" % (J, tp, radii[0]))
