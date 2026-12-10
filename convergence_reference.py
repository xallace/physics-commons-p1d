"""Independent reference values for convergence.py (SciPy DOP853, adaptive, two tolerances).

Same physics as check.py, different integrator and peak search: DOP853 with dense output, the wall
force sampled on a fine grid over the whole wall-contact period, then a bounded scalar maximisation.
The integration runs to t_last_wall + 1 of the check.py run at h = 0.005 (after the last wall
contact the wall force is zero, so the maximum cannot change). The two tolerances (rtol 1e-10 and
1e-12) give an estimate of the reference's own error.

Usage:  uv run --with numpy --with scipy python convergence_reference.py [--jobs 8]
writes convergence_reference.json. Needs NumPy and SciPy; check.py itself stays dependency-free.
"""
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

import check
import convergence

F_REF = 2.0 * (5.0 / 8.0) ** 0.6


def peak(radii, A, t_stop, rtol):
    R = np.array([1.0] + list(radii))
    n = len(R)
    m = R ** 3
    k = np.sqrt(R[:-1] * R[1:] / (R[:-1] + R[1:]))
    kw = 2.0 * math.sqrt(R[-1])

    def rhs(t, y):
        u, v = y[:n], y[n:]
        d = u[:-1] - u[1:]
        dp = np.maximum(d, 0.0)
        F = np.where(d > 0.0, np.maximum(k * np.sqrt(dp) * (dp + A * (v[:-1] - v[1:])), 0.0), 0.0)
        f = np.zeros(n)
        f[:-1] -= F
        f[1:] += F
        if u[-1] > 0.0:
            f[-1] -= max(0.0, kw * math.sqrt(u[-1]) * (u[-1] + A * v[-1]))
        return np.concatenate([v, f / m])

    def fwall_vec(Y):
        uw, vw = Y[n - 1], Y[2 * n - 1]
        up = np.maximum(uw, 0.0)
        return np.where(uw > 0.0, np.maximum(kw * np.sqrt(up) * (up + A * vw), 0.0), 0.0)

    y0 = np.zeros(2 * n)
    y0[n] = 1.0
    sol = solve_ivp(rhs, (0.0, t_stop), y0, method="DOP853", rtol=rtol, atol=rtol * 1e-2, dense_output=True)
    ts = np.linspace(0.0, t_stop, int(t_stop / 2e-3) + 2)
    fw = fwall_vec(sol.sol(ts))
    i = int(np.argmax(fw))
    lo, hi = ts[max(i - 2, 0)], ts[min(i + 2, len(ts) - 1)]
    r = minimize_scalar(lambda t: -float(fwall_vec(sol.sol(t).reshape(-1, 1))[0]), bounds=(lo, hi),
                        method="bounded", options={"xatol": 1e-12})
    return -r.fun / F_REF, float(r.x), int(sol.nfev)


def run_one(task):
    inst, name, radii = task
    A = check.INSTANCES[inst]["A"]
    v = check.simulate(radii, 0.005, A)
    t_stop = (v["t_last_wall"] or v["t_end"]) + 1.0
    J10, tp10, nf10 = peak(radii, A, t_stop, 1e-10)
    J12, tp12, nf12 = peak(radii, A, t_stop, 1e-12)
    return inst, name, {"J_rtol1e-10": J10, "J_rtol1e-12": J12, "t_peak": tp12, "nfev_1e-12": nf12,
                        "t_stop": t_stop, "verlet_t_peak_h0.005": v["t_peak"]}


def main(argv):
    jobs = 8
    if "--jobs" in argv:
        jobs = int(argv[argv.index("--jobs") + 1])
    ds = convergence.designs()
    tasks = [(inst, name, r) for inst in check.INSTANCES for name, r in ds.items()]
    out = {"J_ref": {}, "detail": {}}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for inst, name, res in ex.map(run_one, tasks):
            out["J_ref"].setdefault(inst, {})[name] = res["J_rtol1e-12"]
            out["detail"].setdefault(inst, {})[name] = res
            print("%s %-20s J(1e-12)=%.12f  J(1e-10)-J(1e-12)=%.1e  t_peak %.4f (Verlet %.4f)" % (
                inst, name, res["J_rtol1e-12"], res["J_rtol1e-10"] - res["J_rtol1e-12"], res["t_peak"],
                res["verlet_t_peak_h0.005"]), flush=True)
    with open("convergence_reference.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    print("wrote convergence_reference.json")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
