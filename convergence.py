#!/usr/bin/env python3
"""Step-size convergence study for the P1D checker (revision 1 of issue #475).

Runs check.simulate at h = 0.02, 0.01, 0.005, 0.0025, 0.00125 (fractions of the smallest contact time
scale) for a fixed set of designs and both instances and reports, for every design:
  * J_h at each step size,
  * successive differences D_h = J_h - J_{h/2},
  * the observed order p_obs = log2(|D_h| / |D_{h/2}|) from each triple (h, h/2, h/4),
  * the nominal second-order Richardson value of each neighbouring pair, and
  * if reference.json exists (written by convergence_reference.py, SciPy DOP853), the errors
    J_h - J_ref and the order observed from those errors.

The observed order is an empirical diagnostic. It is not a proof of a convergence order: the contact
law is not smooth at contact onset (sqrt(delta)), at the clamp F = 0, and at separation, and the wall
peak is refined by a parabola through three samples. Differences close to the round-off level
(|D| below about 1e-10) make p_obs meaningless; they are reported as such.

Usage:  python convergence.py [--jobs 8]    writes convergence.json and convergence.md
Pure Python 3.8+, uses only check.py and the standard library.
"""
import json
import math
import os
import random
import sys
from concurrent.futures import ProcessPoolExecutor

import check

HS = [0.02, 0.01, 0.005, 0.0025, 0.00125]
NOISE = 1e-10  # |D| below this is treated as round-off for p_obs
HERE = os.path.dirname(os.path.abspath(__file__))


def random_designs(count=4, seed=475):
    """Feasible random chains: radii uniform in [rmin, rmax], shrunk towards rmin if the sum is too large."""
    rng = random.Random(seed)
    out = {}
    for i in range(count):
        r = [rng.uniform(0.135, 1.0) for _ in range(19)]
        s = sum(r)
        if s > 7.88:
            lam = (7.88 - 19 * 0.135) / (s - 19 * 0.135)
            r = [0.135 + lam * (x - 0.135) for x in r]
        out["random_%d" % (i + 1)] = [round(x, 6) for x in r]
    return out


def designs():
    with open(os.path.join(HERE, "designs.json"), encoding="utf-8") as fh:
        d = json.load(fh)

    def radii(entry):
        return entry["r"] if isinstance(entry, dict) else entry

    out = {"bare_wall": []}
    for name in ("record_e90", "record_e70", "pc851_389", "uniform_full_length", "fpd_tapered_q09",
                 "two_subchain_best"):
        out[name] = [float(x) for x in radii(d[name])]
    out.update(random_designs())
    return out


def run_one(task):
    inst, name, radii, h = task
    A = check.INSTANCES[inst]["A"]
    r = check.simulate(radii, h, A, max_steps=check.MAX_STEPS * 16)
    keep = ("ok", "J", "t_peak", "t_end", "steps", "wall_episodes", "energy_balance_error")
    return inst, name, h, {k: r.get(k) for k in keep}


def order(d1, d2):
    if abs(d1) < NOISE or abs(d2) < NOISE:
        return None
    return math.log2(abs(d1) / abs(d2))


def analyse(Js, ref=None):
    D = [Js[i] - Js[i + 1] for i in range(len(Js) - 1)]
    p = [order(D[i], D[i + 1]) for i in range(len(D) - 1)]
    rich = [Js[i + 1] + (Js[i + 1] - Js[i]) / 3.0 for i in range(len(Js) - 1)]
    out = {"J": Js, "D": D, "p_obs": p, "richardson_pairs": rich}
    if ref is not None:
        err = [x - ref for x in Js]
        out["J_ref"] = ref
        out["err"] = err
        out["p_err"] = [order(err[i], err[i + 1]) for i in range(len(err) - 1)]
        out["richardson_err"] = [x - ref for x in rich]
        # benchmark of check.py = Richardson pair of (0.01, 0.005)
        out["bench_err"] = rich[1] - ref
        out["bench_est"] = abs(D[1]) / 3.0  # the checker's error_estimate
    return out


def fmt(x, spec="%.2e"):
    return "–" if x is None else spec % x


def main(argv):
    jobs = 8
    if "--jobs" in argv:
        jobs = int(argv[argv.index("--jobs") + 1])
    ds = designs()
    refs = {}
    refs_unc = {}
    ref_path = os.path.join(HERE, "convergence_reference.json")
    if os.path.exists(ref_path):
        with open(ref_path, encoding="utf-8") as fh:
            refdata = json.load(fh)
        refs = refdata["J_ref"]
        for inst, dd in refdata["detail"].items():
            for name, x in dd.items():
                refs_unc.setdefault(inst, {})[name] = abs(x["J_rtol1e-10"] - x["J_rtol1e-12"])
    tasks = [(inst, name, r, h) for inst in check.INSTANCES for name, r in ds.items() for h in HS]
    tasks.sort(key=lambda t: t[3])  # smallest h (longest runs) first, for load balancing
    raw = {}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for inst, name, h, res in ex.map(run_one, tasks):
            raw.setdefault(inst, {}).setdefault(name, {})["%g" % h] = res
            print("%s %-20s h=%-8g J=%.12f steps=%s" % (inst, name, h, res["J"], res["steps"]), flush=True)
    results = {}
    for inst in check.INSTANCES:
        for name in ds:
            runs = raw[inst][name]
            Js = [runs["%g" % h]["J"] for h in HS]
            ref = refs.get(inst, {}).get(name)
            results.setdefault(inst, {})[name] = dict(analyse(Js, ref), runs=runs)
    out = {"h": HS, "noise_floor": NOISE, "designs": ds, "results": results,
           "note": "Observed orders are empirical diagnostics, not a proof of a convergence order."}
    with open(os.path.join(HERE, "convergence.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    lines = ["# Step-size convergence study (check.py velocity-Verlet predictor-corrector)", "",
             "Generated by `python convergence.py`. h is the step as a fraction of the smallest contact time scale.",
             "D(h) = J(h) - J(h/2). p_obs = log2(|D(h)|/|D(h/2)|), shown as – when a difference is below %g." % NOISE,
             "err = J(h) - J_ref with J_ref from SciPy DOP853 (`convergence_reference.py`, rtol 1e-12) where available.",
             "bench err = (Richardson value of h = 0.01 and 0.005, i.e. the checker benchmark) - J_ref.",
             "est = |J(0.01) - J(0.005)| / 3, the checker's error_estimate; ratio = |bench err| / est "
             "(> 1 means the estimate understates the deviation from the reference).",
             "ref unc = |J_ref(rtol 1e-10) - J_ref(rtol 1e-12)|, a rough size of the reference's own error.", ""]
    for inst in check.INSTANCES:
        lines += ["## %s (A = %g)" % (inst, check.INSTANCES[inst]["A"]), "",
                  "| design | J(0.005) | D(0.02) | D(0.01) | D(0.005) | D(0.0025) | p_obs (0.02/0.01/0.005) "
                  "| err(0.01) | err(0.005) | err(0.00125) | p_err (0.02→0.00125) | bench err | est | ratio | ref unc |",
                  "|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---:|"]
        for name in ds:
            r = results[inst][name]
            p = "/".join(fmt(x, "%.2f") for x in r["p_obs"])
            if "err" in r:
                e = r["err"]
                pe = "/".join(fmt(x, "%.2f") for x in r["p_err"])
                unc = refs_unc.get(inst, {}).get(name)
                tail = "%s | %s | %s | %s | %s | %s | %s | %s" % (
                    fmt(e[1]), fmt(e[2]), fmt(e[4]), pe, fmt(r["bench_err"]), fmt(r["bench_est"]),
                    fmt(abs(r["bench_err"]) / r["bench_est"] if r["bench_est"] > 0 else None, "%.2f"), fmt(unc, "%.1e"))
            else:
                tail = "– | – | – | – | – | – | – | –"
            lines.append("| %s | %.10f | %s | %s | %s | %s | %s | %s |" % (
                name, r["J"][2], fmt(r["D"][0]), fmt(r["D"][1]), fmt(r["D"][2]), fmt(r["D"][3]), p, tail))
        lines.append("")
    # elastic control: bare wall with A = 0, exact J = 1
    Je = [check.simulate([], h, 0.0)["J"] for h in HS]
    ee = [x - 1.0 for x in Je]
    pe = [order(ee[i], ee[i + 1]) for i in range(len(ee) - 1)]
    out["elastic_control_bare_wall"] = {"J": Je, "err": ee, "p_err": pe}
    with open(os.path.join(HERE, "convergence.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    lines += ["## Elastic control (A = 0, bare wall, exact J = 1)", "",
              "| h | " + " | ".join("%g" % h for h in HS) + " |", "|---|" + "---:|" * len(HS),
              "| J(h) - 1 | " + " | ".join(fmt(x) for x in ee) + " |", "",
              "p_err (0.02→0.00125): " + "/".join(fmt(x, "%.2f") for x in pe), ""]
    with open(os.path.join(HERE, "convergence.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))
    print("wrote convergence.json and convergence.md")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
