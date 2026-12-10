#!/usr/bin/env python3
"""Benchmark the comparison designs (designs.json) with check.py: elastic (A = 0, = PC-851) and both damped
instances. Writes comparison.json and comparison.md next to this file. Usage: python compare.py
Runs the designs in parallel processes (standard library only)."""
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))  # also under python -I, which leaves the script folder off sys.path
import check  # noqa: E402
COLUMNS = [("elastic (PC-851)", 0.0)] + [(name, inst["A"]) for name, inst in check.INSTANCES.items()]


def run(job):
    name, col, A, radii = job
    r = check.evaluate(radii, A)
    return name, col, {"J": r.get("J"), "error_estimate": r.get("error_estimate"), "accepted": r["accepted"],
                       "reason": r.get("reason"), "dissipated_fraction": r.get("dissipated_fraction")}


def main():
    designs = json.loads((HERE / "designs.json").read_text(encoding="utf-8"))
    jobs = [(name, col, A, d["r"]) for name, d in designs.items() for col, A in COLUMNS]
    table = {name: {} for name in designs}
    with ProcessPoolExecutor() as pool:
        for name, col, res in pool.map(run, jobs):
            table[name][col] = res
    (HERE / "comparison.json").write_text(json.dumps(table, indent=1), encoding="utf-8")
    lines = ["# Benchmark values of the comparison designs", "",
             "J = largest wall force over the whole event / elastic bare-wall peak, from `check.py` "
             "(Richardson value of h = 0.01 and 0.005). The elastic column is PC-851 (A = 0). "
             "A dash means the checker gave no benchmark value. Lowest value per column in bold.", "",
             "| Design | Σr | " + " | ".join(c for c, _ in COLUMNS) + " | Note |",
             "|---|---:|" + "---:|" * len(COLUMNS) + "---|"]
    best = {c: min((table[n][c]["J"] for n in designs if table[n][c]["accepted"]), default=None) for c, _ in COLUMNS}
    for name, d in designs.items():
        cells = []
        for c, _ in COLUMNS:
            res = table[name][c]
            if not res["accepted"]:
                cells.append("–")
            else:
                s = "%.6f" % res["J"]
                cells.append("**%s**" % s if res["J"] == best[c] else s)
        lines.append("| %s | %.4f | %s | %s |" % (name, math.fsum(d["r"]), " | ".join(cells), d.get("note", "")))
    (HERE / "comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
