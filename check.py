#!/usr/bin/env python3
"""Checker for the proposed Physics Commons problem
"Size-optimal granular protector with contact dissipation" (working name P1D, a damped variant of PC-851).

Model (dimensionless, see problem statement):
  * body 0 is the striker: radius 1, mass 1, initial speed 1 towards the wall;
  * bodies 1..N are beads of radii r_1..r_N (same material, mass r_i^3), initially at rest,
    touching each other, the striker and the wall, without precompression;
  * contacts are tensionless Hertz contacts with Kuwabara-Kono damping:
        F = max(0, kappa * sqrt(delta) * (delta + A * d(delta)/dt))   for overlap delta > 0,
    kappa = sqrt(R_i R_j / (R_i + R_j)) between spheres and kappa = 2 sqrt(R_N) against the rigid flat
    wall. A is one dimensionless damping constant for all contacts, fixed by the instance;
  * no gravity, motion along the chain axis only. A = 0 is exactly the elastic model of PC-851.
  The objective J is the largest wall force over the whole event (from the impact until no further
  contact is possible), divided by the ELASTIC bare-wall peak F_ref = 2 (5/8)^(3/5), as in PC-851.
  For A > 0, J depends on A (equivalently on the impact speed); the instance fixes A.

Usage:
  python check.py submission.json            check a submission, print a JSON verdict
  python check.py --selftest                 run the self-tests
Submission format:
  {"instance": "P1D-19-e90", "radii": [r_1, ..., r_N], "claimed_J": 0.0598}
  r_1 is the bead touching the striker, r_N the bead touching the wall. claimed_J is optional.

Status of the numbers: J is a numerical benchmark value, not a validated enclosure. It comes from a
velocity-Verlet-type predictor-corrector at two step sizes (h and h/2 of the smallest contact time
scale; the damping force at the new positions uses the predicted velocity v + a dt). For smooth forces
this scheme is second order, but no convergence order is claimed for the present tensionless
Kuwabara-Kono law: contact onset (sqrt(delta)), the clamp at F = 0 and separation are not smooth, so
the observed order can differ from 2 (see convergence.py / convergence.md for an empirical study).
The two runs are combined by nominal second-order Richardson extrapolation, and |J_h - J_h/2| / 3 is
reported as an error estimate; both are heuristics, not error bounds. A design gets a benchmark value
only if both runs reach the end of the event and agree within TOL_CONV. The verdict reports stopping
and energy-balance diagnostics (kinetic energy left + dissipated work = initial energy) and the
wall-contact episodes with their peaks.

Acceptance is defined relative to this fixed benchmark (h = 0.01 and 0.005, Richardson value), not
relative to the continuous-time peak force. A finer step or another integrator may change J slightly,
and for a design within that change of the acceptance threshold it could reverse the decision.

Pure Python 3.8+, no dependencies. Walter Lehn (xallace), 2026-12-10, written with the help of
Claude (Anthropic). Built on the PC-851 checker (github.com/xallace/physics-commons-p1).
"""
import json
import math
import sys

F_REF = 2.0 * (5.0 / 8.0) ** 0.6

# Instance data. A is the dimensionless Kuwabara-Kono constant; e_wall is, for information only, the
# coefficient of restitution of the striker on the bare wall at unit speed for that A (computed by
# this model, see the self-test). record_J is the reference score: the benchmark value of the
# proposer's record design (0.05754254 for e90, 0.04361365 for e70, see example_e90.json and
# example_e70.json), rounded up to six decimals. accept_max_J = record_J - RECORD_MARGIN, written out
# as an exact decimal: a submission improves the record if its benchmark J is <= accept_max_J.
# Box and length constraints are those of PC-851 (P1-19).
INSTANCES = {
    "P1D-19-e90": {"N": 19, "rmin": 0.135, "rmax": 1.0, "sum_max": 7.88, "A": 0.07036, "e_wall": 0.9000,
                   "record_J": 0.057543, "accept_max_J": 0.057443},
    "P1D-19-e70": {"N": 19, "rmin": 0.135, "rmax": 1.0, "sum_max": 7.88, "A": 0.2508, "e_wall": 0.7000,
                   "record_J": 0.043614, "accept_max_J": 0.043514},
}

H_COARSE = 0.01        # time step as a fraction of the smallest contact time scale
H_FINE = 0.005
MAX_STEPS = 6_000_000  # per run; designs that do not finish within this get no benchmark value
TOL_CONV = 1e-5        # max |J(h) - J(h/2)| for an accepted benchmark value
TOP_PEAKS = 5          # number of largest wall-contact episodes reported per run
TOL_CLAIM = 1e-5       # max |claimed_J - J| for the claim to be accepted
RECORD_MARGIN = 1e-4   # a new record must be below the old one by at least this much
BOUND_TOL = 1e-12      # tolerance on the box and length constraints


def _setup(radii, v0=1.0, kscale=1.0):
    R = [1.0] + [float(x) for x in radii]
    n = len(R)
    m = [x * x * x for x in R]
    k = [0.0] * n
    for j in range(1, n):
        k[j] = kscale * math.sqrt(R[j - 1] * R[j] / (R[j - 1] + R[j]))
    kw = 2.0 * kscale * math.sqrt(R[-1])
    # contact time scale (mu/kappa)^(2/5) w^(-1/5), w bounds the approach speed (energy v0^2/2)
    vmax = [v0 / math.sqrt(x) for x in m]
    tau = math.inf
    for j in range(1, n):
        mu = m[j - 1] * m[j] / (m[j - 1] + m[j])
        tau = min(tau, (mu / k[j]) ** 0.4 * (vmax[j - 1] + vmax[j]) ** -0.2)
    tau = min(tau, (m[-1] / kw) ** 0.4 * vmax[-1] ** -0.2)
    return R, m, k, kw, tau


def f_ref(v0=1.0, kscale=1.0):
    """Elastic peak force of the striker (mass 1) hitting the rigid wall at speed v0."""
    kw = 2.0 * kscale
    dmax = (5.0 * v0 * v0 / (4.0 * kw)) ** 0.4
    return kw * dmax ** 1.5


def simulate(radii, h, A, v0=1.0, kscale=1.0, max_steps=MAX_STEPS):
    """Velocity Verlet with exact free-flight jumps. Returns a dict with J and diagnostics.

    The damping force at the new positions uses the predicted velocity v + a dt. The event ends when
    no body overlaps another or the wall and no gap can close any more, i.e. all overlaps are <= 0,
    v_0 <= v_1 <= ... <= v_N and v_N <= 0. Diagnostics: final time and step count, number of exact
    free-flight jumps, final overlaps and approach speeds (both must be <= 0), energy balance
    (kinetic energy left plus dissipated work against the initial energy), impulse taken by the wall,
    time and pair of the last contact, and the wall-contact episodes with their peaks.
    """
    R, m, k, kw, tau = _setup(radii, v0, kscale)
    n = len(R)
    N = n - 1
    dt = h * tau
    hdt2 = 0.5 * dt * dt
    invm = [1.0 / x for x in m]
    u = [0.0] * n
    v = [0.0] * n
    v[0] = v0
    a = [0.0] * n
    t = 0.0
    steps = 0
    jumps = 0
    fmax = 0.0
    tpeak = 0.0
    fw1 = fw2 = 0.0
    contact = False
    wdiss = 0.0
    pd_prev = 0.0
    in_wall = False
    n_episodes = 0
    ep_start = ep_peak = ep_tpk = 0.0
    top = []
    t_first_wall = t_last_wall = t_last_contact = None
    last_pair = t_last_pair = None
    fr = f_ref(v0, kscale)
    sqrt = math.sqrt
    while True:
        if not contact:
            tn = math.inf
            for j in range(1, n):
                c = v[j - 1] - v[j]
                if c > 0.0:
                    tj = -(u[j - 1] - u[j]) / c
                    if tj < tn:
                        tn = tj
            if v[N] > 0.0:
                tj = -u[N] / v[N]
                if tj < tn:
                    tn = tj
            if tn == math.inf:
                break  # every gap is open and non-decreasing: no further contact
            if tn > 0.0:
                for i in range(n):
                    u[i] += v[i] * tn
                t += tn
                jumps += 1
            pd_prev = 0.0
        vp = [0.0] * n
        for i in range(n):
            u[i] += v[i] * dt + a[i] * hdt2
            vp[i] = v[i] + a[i] * dt
        f = [0.0] * n
        contact = False
        pd = 0.0
        for j in range(1, n):
            d = u[j - 1] - u[j]
            if d > 0.0:
                sd = sqrt(d)
                dd = vp[j - 1] - vp[j]
                F = k[j] * sd * (d + A * dd)
                if F < 0.0:
                    F = 0.0
                f[j - 1] -= F
                f[j] += F
                pd += (F - k[j] * d * sd) * dd
                contact = True
                last_pair = j
        fw = 0.0
        d = u[N]
        if d > 0.0:
            sd = sqrt(d)
            fw = kw * sd * (d + A * vp[N])
            if fw < 0.0:
                fw = 0.0
            f[N] -= fw
            pd += (fw - kw * d * sd) * vp[N]
            contact = True
            last_pair = N + 1
        for i in range(n):
            an = f[i] * invm[i]
            v[i] += 0.5 * (a[i] + an) * dt
            a[i] = an
        wdiss += 0.5 * (pd_prev + pd) * dt
        pd_prev = pd
        t += dt
        steps += 1
        if contact:
            t_last_contact = t
            t_last_pair = last_pair
        # peak of the sampled wall force, refined by a parabola through three samples
        if fw1 > 0.0 and fw1 >= fw2 and fw1 >= fw:
            den = 2.0 * fw1 - fw2 - fw
            pk = fw1 + (fw - fw2) ** 2 / (8.0 * den) if den > 0.0 else fw1
            if pk > ep_peak:
                ep_peak = pk
                ep_tpk = t - dt
            if pk > fmax:
                fmax = pk
                tpeak = t - dt
        if fw > 0.0:
            t_last_wall = t
            if not in_wall:
                in_wall = True
                n_episodes += 1
                ep_start, ep_peak, ep_tpk = t, 0.0, t
                if t_first_wall is None:
                    t_first_wall = t
        elif in_wall:
            in_wall = False
            top.append((ep_peak, ep_tpk, ep_start, t_last_wall))
            top.sort(reverse=True)
            del top[TOP_PEAKS:]
        fw2, fw1 = fw1, fw
        if steps >= max_steps:
            return {"ok": False, "reason": "event not finished within %d steps" % max_steps,
                    "J_so_far": fmax / fr, "t": t, "steps": steps}
    if in_wall:  # cannot happen at a regular end (no overlap left); kept for safety
        top.append((ep_peak, ep_tpk, ep_start, t_last_wall))
        top.sort(reverse=True)
        del top[TOP_PEAKS:]
    ke = 0.5 * sum(mi * vi * vi for mi, vi in zip(m, v))
    e0 = 0.5 * m[0] * v0 * v0
    overlaps = [u[j - 1] - u[j] for j in range(1, n)] + [u[N]]
    approach = [v[j - 1] - v[j] for j in range(1, n)] + [v[N]]
    peaks = [{"J": p / fr, "t_peak": tp, "t_start": ts, "t_stop": te} for p, tp, ts, te in top]
    return {"ok": True, "J": fmax / fr, "t_peak": tpeak, "t_end": t,
            "steps": steps, "free_flight_jumps": jumps,
            "kinetic_energy_left": ke / e0, "dissipated_fraction": wdiss / e0,
            "energy_balance_error": abs(ke + wdiss - e0) / e0,
            "max_final_overlap": max(overlaps), "max_final_approach_speed": max(approach),
            "wall_impulse": m[0] * v0 - math.fsum(mi * vi for mi, vi in zip(m, v)),
            "wall_episodes": n_episodes, "t_first_wall": t_first_wall, "t_last_wall": t_last_wall,
            "t_last_contact": t_last_contact,
            "last_contact": None if t_last_pair is None else (
                "bead %d and wall" % N if t_last_pair == N + 1 else "bodies %d and %d" % (t_last_pair - 1, t_last_pair)),
            "wall_peaks": peaks,
            "J_second_episode": peaks[1]["J"] if len(peaks) > 1 else 0.0, "v_final": v}


RUN_KEYS = ("J", "t_peak", "t_end", "steps", "free_flight_jumps", "kinetic_energy_left", "dissipated_fraction",
            "energy_balance_error", "max_final_overlap", "max_final_approach_speed", "wall_impulse",
            "wall_episodes", "t_first_wall", "t_last_wall", "t_last_contact", "last_contact", "wall_peaks",
            "J_second_episode", "v_final")


def evaluate(radii, A, max_steps=MAX_STEPS):
    """J at two step sizes; accepted as a benchmark value if both runs finish and agree within TOL_CONV."""
    c = simulate(radii, H_COARSE, A, max_steps=max_steps)
    if not c["ok"]:
        return {"accepted": False, "reason": "coarse run: " + c["reason"]}
    f = simulate(radii, H_FINE, A, max_steps=2 * max_steps)
    if not f["ok"]:
        return {"accepted": False, "reason": "fine run: " + f["reason"]}
    diff = abs(c["J"] - f["J"])
    # nominal second-order Richardson extrapolation of the two runs (a heuristic: the observed order of
    # the nonsmooth damped contact law is not guaranteed to be 2); diff / 3 is the matching heuristic
    # error estimate of the fine run, not an error bound
    out = {"J": f["J"] + (f["J"] - c["J"]) / 3.0, "J_h": c["J"], "J_h2": f["J"], "error_estimate": diff / 3.0,
           "t_peak": f["t_peak"], "t_end": f["t_end"], "steps_fine": f["steps"],
           "dissipated_fraction": f["dissipated_fraction"], "energy_balance_error": f["energy_balance_error"],
           "runs": {"h=%g" % H_COARSE: {k: c[k] for k in RUN_KEYS},
                    "h=%g" % H_FINE: {k: f[k] for k in RUN_KEYS}}}
    if diff > TOL_CONV:
        out.update(accepted=False, reason="J changes by %.3g between h and h/2 (limit %.1g)" % (diff, TOL_CONV))
    else:
        out["accepted"] = True
    return out


def validate(sub):
    """Return (instance, radii, claimed, problems)."""
    problems = []
    if not isinstance(sub, dict):
        return None, None, None, ["submission must be a JSON object"]
    name = sub.get("instance")
    if name not in INSTANCES:
        return None, None, None, ["unknown instance %r (known: %s)" % (name, ", ".join(INSTANCES))]
    inst = INSTANCES[name]
    radii = sub.get("radii")
    if not isinstance(radii, list) or len(radii) != inst["N"]:
        return inst, None, None, ["radii must be a list of exactly %d numbers" % inst["N"]]
    clean = []
    for i, x in enumerate(radii):
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
            problems.append("radius %d is not a finite number" % (i + 1))
            continue
        x = float(x)
        if x < inst["rmin"] - BOUND_TOL or x > inst["rmax"] + BOUND_TOL:
            problems.append("radius %d = %.12g outside [%g, %g]" % (i + 1, x, inst["rmin"], inst["rmax"]))
        clean.append(x)
    if not problems:
        total = math.fsum(clean)
        if total > inst["sum_max"] + BOUND_TOL:
            problems.append("sum of radii %.12g exceeds %g" % (total, inst["sum_max"]))
    claimed = sub.get("claimed_J")
    if claimed is not None and (isinstance(claimed, bool) or not isinstance(claimed, (int, float))
                                or not math.isfinite(claimed)):
        problems.append("claimed_J must be a finite number")
    return inst, clean, claimed, problems


def check(sub, max_steps=MAX_STEPS):
    inst, radii, claimed, problems = validate(sub)
    verdict = {"valid": False, "instance": sub.get("instance") if isinstance(sub, dict) else None}
    if problems:
        verdict["reasons"] = problems
        return verdict
    verdict["A"] = inst["A"]
    cert = evaluate(radii, inst["A"], max_steps=max_steps)
    verdict.update({k: v for k, v in cert.items() if k not in ("accepted", "reason")})
    verdict["sum_r"] = math.fsum(radii)
    if not cert["accepted"]:
        verdict["reasons"] = ["no benchmark value: " + cert["reason"]]
        return verdict
    reasons = []
    if claimed is not None and abs(claimed - cert["J"]) > TOL_CLAIM:
        reasons.append("claimed_J %.8g does not match the computed J %.8g (tolerance %.0e)"
                       % (claimed, cert["J"], TOL_CLAIM))
    verdict["valid"] = not reasons
    rec = inst.get("record_J")
    thr = inst.get("accept_max_J")
    verdict["record_J"] = rec
    verdict["accept_max_J"] = thr
    verdict["improves_record"] = bool(verdict["valid"] and thr is not None and cert["J"] <= thr)
    if verdict["improves_record"] or (thr is not None and abs(cert["J"] - thr) <= 1e-6):
        verdict["note"] = ("benchmark verdict only; J lies within 1e-6 of accept_max_J or improves the record: "
                           "a finer step or an independent integration is recommended and is reported separately")
    if reasons:
        verdict["reasons"] = reasons
    return verdict


# ----------------------------------------------------------------------------- self-tests

# PC-851 record design (P1-19) and its benchmark value from the PC-851 checker (record_verdict.json
# of github.com/xallace/physics-commons-p1 at a6b7b93): J = 0.0699046599314381.
PC851_RECORD = [0.528123, 0.135, 0.227808, 0.999127, 1, 1, 0.150356, 0.135073, 0.135, 0.775921,
                0.135, 0.135, 0.135618, 0.147556, 0.135, 0.135, 0.135, 0.136261, 0.135]
PC851_RECORD_J = 0.0699046599314381


def restitution_bare_wall(A, h=0.0005, v0=1.0):
    """Coefficient of restitution of the striker on the bare wall (no beads) for damping A."""
    r = simulate([], h, A, v0=v0)
    return -r["v_final"][0] / v0


def _rk4_peak(radii, A, h, window):
    """Independent fixed-step RK4 (no free-flight jumps), used only by the self-test."""
    R, m, k, kw, tau = _setup(radii)
    n = len(R)
    dt = h * tau

    def acc(u, v):
        f = [0.0] * n
        for j in range(1, n):
            d = u[j - 1] - u[j]
            if d > 0.0:
                F = max(0.0, k[j] * math.sqrt(d) * (d + A * (v[j - 1] - v[j])))
                f[j - 1] -= F
                f[j] += F
        fw = 0.0
        if u[-1] > 0.0:
            fw = max(0.0, kw * math.sqrt(u[-1]) * (u[-1] + A * v[-1]))
        f[-1] -= fw
        return [fi / mi for fi, mi in zip(f, m)], fw

    u = [0.0] * n
    v = [0.0] * n
    v[0] = 1.0
    fs = []
    for _ in range(int(window / dt)):
        a1, fw = acc(u, v)
        fs.append(fw)
        u2 = [x + 0.5 * dt * y for x, y in zip(u, v)]
        v2 = [x + 0.5 * dt * y for x, y in zip(v, a1)]
        a2, _ = acc(u2, v2)
        u3 = [x + 0.5 * dt * y for x, y in zip(u, v2)]
        v3 = [x + 0.5 * dt * y for x, y in zip(v, a2)]
        a3, _ = acc(u3, v3)
        u4 = [x + dt * y for x, y in zip(u, v3)]
        v4 = [x + dt * y for x, y in zip(v, a3)]
        a4, _ = acc(u4, v4)
        u = [x + dt / 6.0 * (p + 2 * q + 2 * r + s) for x, p, q, r, s in zip(u, v, v2, v3, v4)]
        v = [x + dt / 6.0 * (p + 2 * q + 2 * r + s) for x, p, q, r, s in zip(v, a1, a2, a3, a4)]
    i = max(range(1, len(fs) - 1), key=lambda j: fs[j])
    y0, y1, y2 = fs[i - 1], fs[i], fs[i + 1]
    den = 2 * y1 - y0 - y2
    return (y1 + (y2 - y0) ** 2 / (8 * den) if den > 0 else y1) / F_REF


def selftest():
    results = []

    def rec(name, ok, detail):
        results.append((name, bool(ok), detail))

    # 0. acceptance thresholds are exactly record_J - RECORD_MARGIN
    for name, inst in INSTANCES.items():
        rec("%s: accept_max_J = record_J - 1e-4" % name,
            abs(inst["accept_max_J"] - (inst["record_J"] - RECORD_MARGIN)) < 1e-15,
            "record_J %.6f, accept_max_J %.6f" % (inst["record_J"], inst["accept_max_J"]))
    # 1. A = 0 reproduces PC-851: bare wall J = 1 and the PC-851 record value
    r = evaluate([], 0.0)
    rec("A = 0: bare wall gives J = 1", r["accepted"] and abs(r["J"] - 1) < 1e-6, "J = %.9f" % r["J"])
    r = evaluate(PC851_RECORD, 0.0)
    rec("A = 0: PC-851 record value reproduced", r["accepted"] and abs(r["J"] - PC851_RECORD_J) < 1e-9,
        "J = %.16g (PC-851 checker %.16g)" % (r["J"], PC851_RECORD_J))
    # 2. restitution of the instance constants (information values in INSTANCES)
    for name, inst in INSTANCES.items():
        e = restitution_bare_wall(inst["A"])
        rec("%s: bare-wall restitution e = %.4f" % (name, inst["e_wall"]), abs(e - inst["e_wall"]) < 5e-5,
            "e = %.6f for A = %g" % (e, inst["A"]))
    # 3. damping lowers the bare-wall peak and dissipates the lost energy
    A = INSTANCES["P1D-19-e90"]["A"]
    rb = simulate([], H_FINE, A)
    e = -rb["v_final"][0]
    rec("bare wall: kinetic energy left = e^2, rest dissipated",
        abs(rb["kinetic_energy_left"] - e * e) < 1e-12 and rb["energy_balance_error"] < 1e-5 and rb["J"] < 1,
        "J = %.6f, KE left %.6f, dissipated %.6f, balance error %.1e"
        % (rb["J"], rb["kinetic_energy_left"], rb["dissipated_fraction"], rb["energy_balance_error"]))
    # 4. scaling: J is invariant if A is scaled with the contact time unit (m/kappa)^(2/5) v0^(-1/5)
    design = [0.9, 0.5, 0.8, 0.3, 0.6]
    base = simulate(design, H_FINE, A)["J"]
    v0, ks = 0.37, 4.2
    other = simulate(design, H_FINE, A * ks ** -0.4 * v0 ** -0.2, v0=v0, kscale=ks)["J"]
    rec("J invariant under speed/modulus with A scaled", abs(base - other) < 1e-6, "%.9f vs %.9f" % (base, other))
    # 5. energy balance and termination for a damped chain
    rr = simulate(design, H_FINE, A)
    vf = rr["v_final"]
    ordered = all(vf[i] <= vf[i + 1] + 1e-12 for i in range(len(vf) - 1)) and vf[-1] <= 1e-12
    stop_ok = (rr["max_final_overlap"] <= 0.0 and rr["max_final_approach_speed"] <= 0.0
               and rr["wall_episodes"] >= 1 and rr["t_last_wall"] <= rr["t_last_contact"] <= rr["t_end"]
               and abs(rr["wall_peaks"][0]["J"] - rr["J"]) < 1e-15)
    rec("energy balance closes, final state ordered, diagnostics consistent",
        rr["energy_balance_error"] < 1e-5 and ordered and stop_ok,
        "balance error %.1e, dissipated %.4f, %d wall episodes"
        % (rr["energy_balance_error"], rr["dissipated_fraction"], rr["wall_episodes"]))
    # 6. step-size agreement for a damped chain (an empirical check, not a proof of an order)
    r90 = evaluate(PC851_RECORD, A)
    rec("damped run converges (|J(h) - J(h/2)| <= TOL_CONV)", r90["accepted"],
        "J(h) %.9f, J(h/2) %.9f" % (r90["J_h"], r90["J_h2"]))
    # 7. independent RK4 integrator agrees (first wall loading dominates for this design)
    j_rk4 = _rk4_peak(design, A, 0.01, 60.0)
    rec("RK4 cross-check (damped)", abs(j_rk4 - base) < 2e-5, "Verlet %.8f, RK4 %.8f" % (base, j_rk4))
    # 8. rejections
    inst = INSTANCES["P1D-19-e90"]
    good = [inst["sum_max"] / inst["N"]] * inst["N"]
    bad_cases = {
        "too few radii": {"instance": "P1D-19-e90", "radii": good[:-1]},
        "radius below rmin": {"instance": "P1D-19-e90", "radii": [0.1] + good[1:]},
        "radius above rmax": {"instance": "P1D-19-e90", "radii": [1.2] + good[1:]},
        "length exceeded": {"instance": "P1D-19-e90", "radii": [0.5] * 19},
        "NaN radius": {"instance": "P1D-19-e90", "radii": [float("nan")] + good[1:]},
        "string radius": {"instance": "P1D-19-e90", "radii": ["0.4"] + good[1:]},
        "unknown instance": {"instance": "P1-19", "radii": good},
        "false claim": {"instance": "P1D-19-e70", "radii": good, "claimed_J": 0.2},
    }
    for name, sub in bad_cases.items():
        v = check(sub)
        rec("rejects: " + name, not v["valid"], "; ".join(v.get("reasons", [])))
    v = check({"instance": "P1D-19-e90", "radii": good}, max_steps=2000)
    rec("rejects: event not finished within the step budget", not v["valid"], "; ".join(v.get("reasons", [])))
    for name in INSTANCES:
        v = check({"instance": name, "radii": good})
        rec("accepts the uniform chain (%s)" % name, v["valid"], "J = %.8f" % v.get("J", float("nan")))
    width = max(len(n) for n, _, _ in results)
    for name, ok, detail in results:
        print("%s  %-*s  %s" % ("PASS" if ok else "FAIL", width, name, detail))
    failed = sum(not ok for _, ok, _ in results)
    print("%d/%d passed" % (len(results) - failed, len(results)))
    return failed == 0


def main(argv):
    if len(argv) == 2 and argv[1] == "--selftest":
        return 0 if selftest() else 1
    if len(argv) != 2:
        print(__doc__)
        return 2
    with open(argv[1], encoding="utf-8") as fh:
        sub = json.load(fh)
    verdict = check(sub)
    print(json.dumps(verdict, indent=1))
    return 0 if verdict["valid"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
