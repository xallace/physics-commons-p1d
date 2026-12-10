# Size-optimal granular protector with contact dissipation (P1D-19)

These are the materials for a problem proposed to Physics Commons on 2026-12-10 ([issue #475](https://github.com/OpenRSI-Foundation/physics-commons/issues/475)) as a damped variant of [PC-851](https://github.com/OpenRSI-Foundation/physics-commons/issues/178), the size-optimal Hertzian granular protector. They contain the checker, example submissions, benchmark values for comparison designs, the record designs and the search code that found them.

## Problem

A striker hits a straight chain of 19 spheres that rests against a rigid wall. The task is to choose the sphere radii so that the largest force the wall ever feels is as small as possible. The contacts now dissipate energy.

The model is the PC-851 model with one change, the contact law:

- **Striker:** radius 1, mass 1, speed 1 towards the wall.
- **Beads:** radii r_1 … r_19, same material, masses r_i³. At the start the beads are at rest and touch each other, the striker and the wall, without precompression.
- **Contacts:** tensionless Hertz contacts with Kuwabara–Kono damping, F = max(0, κ √δ (δ + A δ̇)) for overlap δ > 0.
  - Between spheres: κ = sqrt(r_i r_j / (r_i + r_j)). Against the rigid wall: κ = 2 sqrt(r_19).
  - A is one dimensionless damping constant for all contacts. A = 0 is exactly PC-851.
- **Excluded effects:** gravity, plasticity, friction, rotation.
- **Objective:** J is the maximum wall force over the whole event (until no further contact is possible), divided by the **elastic** bare-wall peak F_ref = 2 (5/8)^{3/5}, the same reference as in PC-851.
- **Instances:** 0.135 ≤ r_i ≤ 1 and Σ r_i ≤ 7.88 as in PC-851, with
  - **P1D-19-e90:** A = 0.07036. The striker rebounds from the bare wall with restitution e = 0.9000.
  - **P1D-19-e70:** A = 0.2508, e = 0.7000.

The damping law is the viscoelastic contact force of Kuwabara & Kono (1987) and Brilliantov et al. (1996). Brilliantov et al. write it as F = κ (ξ^{3/2} + (3/2) A_B √ξ ξ̇) (their eq. 24), so A here equals (3/2) A_B. A is a material time constant. In the dimensionless units it scales as A_phys · (κ/m)^{2/5} v_0^{1/5}, so for A > 0 the result depends on the impact speed. The instances fix A through the bare-wall restitution, which is easier to picture.

## Check a design

You need Python 3.8 or later and the standard library only.

```console
python check.py --selftest
python check.py example_e90.json
python check.py example_e70.json
```

The submission format is `{"instance": "P1D-19-e90", "radii": [r_1, …, r_19], "claimed_J": …}`. Here r_1 touches the striker and r_19 the wall, and `claimed_J` is optional.

The checker works like the PC-851 checker:

1. It verifies the bounds and the length constraint.
2. It integrates with velocity Verlet at two step sizes, h = 0.01 and h = 0.005 of the smallest contact time scale. The damping force at the new positions uses the predicted velocity v + a·dt, which keeps the scheme second order. Free flight between contacts is advanced exactly. The run ends when no further contact is possible.
3. It refines the wall-force peak with a parabola and combines the two runs by Richardson extrapolation.

A design gets a benchmark value only if both runs finish within the step budget and differ by at most 10⁻⁵. A claim must match the benchmark value to within 10⁻⁵, and a new record must beat the old one by at least 10⁻⁴.

**Status of the values.** J is a numerical benchmark, not a validated enclosure. The verdict reports, for both runs, the stopping diagnostics, the energy balance (kinetic energy left plus dissipated work against the initial energy) and the wall-contact episodes with their peaks.

`python check.py --selftest` runs 20 tests (output in `selftest_output.txt`):

- A = 0 gives the bare-wall value J = 1 and reproduces the PC-851 record value;
- the bare-wall restitution matches e for both instances, and the kinetic energy left is e²;
- J is invariant under speed and modulus scaling;
- the energy balance closes, and the step size converges;
- an independent RK4 integrator agrees;
- nine false submissions are rejected, and the uniform chain is accepted for both instances.

A check takes about 7 s per design.

## Results so far

Records (2026-12-10, differential evolution plus pattern search, four seeds per instance; confirmed with SciPy DOP853 to 8 digits):

| Instance | benchmark J | Σr | design |
|---|---:|---:|---|
| P1D-19-e90 | 0.05754254 | 6.3229 | `example_e90.json` |
| P1D-19-e70 | 0.04361365 | 7.2564 | `example_e70.json` |

The comparison of all designs is in `comparison.md`. The main observations:

- **Damping reorders the designs.** The best elastic design (PC-851 solution #389) lies 4.0 % above the e90 record and 43 % above the e70 record. The e70 record is 56 % worse than #389 in the elastic problem.
- **More damping does not always lower the peak.** From e90 to e70, J falls for every design except the four of the elastic-optimum family, where it rises. For two of them the e70 value lies above the elastic one.
- **Many local optima**, especially at e70: four seeds, three different front-block arrangements, J between 0.043614 and 0.043897.

## Files

| File | Content |
|---|---|
| `check.py` | checker, standard library only |
| `example_e90.json`, `example_e70.json` | record submissions |
| `record_verdict_e90.json`, `record_verdict_e70.json` | full checker output for the records |
| `selftest_output.txt` | output of `check.py --selftest` |
| `designs.json` | radii of all comparison designs and the records |
| `compare.py` → `comparison.md`, `comparison.json` | benchmark values of all designs, elastic and both instances |
| `search/sim_kk.js` | fast simulator (Node.js), same model as `check.py` |
| `search/explore.js` | first exploration at e = 1, 0.95, 0.9, 0.8, 0.7 (output `search/results/explore.json`) |
| `search/opt_kk.js`, `search/starts.json` | record search: differential evolution and pattern search, seeded with the comparison designs |
| `search/results/` | results and logs of the eight record searches (seeds 11–14 per instance) |
| `search/indep_kk_dop853.py` | independent check with SciPy DOP853 |
| `log.md` | work log |
| `LICENSE` | MIT licence for the code |

Reproduce the search, for example: `node search/opt_kk.js 11 300 0.2508 out.json search/starts.json` (about 15 min).

## Licence

The code (`check.py`, `compare.py` and everything in `search/`) is under the MIT licence, see `LICENSE`. The text of the Physics Commons issue is published there under CC BY 4.0.

## Sources

- F. Fraternali, M. A. Porter, C. Daraio, *Optimal Design of Composite Granular Protectors*, Mech. Adv. Mater. Struct. 17 (2010) 1–19, [doi:10.1080/15376490802710779](https://doi.org/10.1080/15376490802710779), [author copy](https://www.math.ucla.edu/~mason/papers/opt_fernando.pdf). Sec. 2: "We also ignore dissipative effects"; dissipation "is expected to enhance the effectiveness of the protector".
- PC-851 and its solutions: [issue #178](https://github.com/OpenRSI-Foundation/physics-commons/issues/178), [#315](https://github.com/OpenRSI-Foundation/physics-commons/issues/315), [#389](https://github.com/OpenRSI-Foundation/physics-commons/issues/389), [#392](https://github.com/OpenRSI-Foundation/physics-commons/issues/392); checker [xallace/physics-commons-p1](https://github.com/xallace/physics-commons-p1).
- G. Kuwabara, K. Kono, *Restitution Coefficient in a Collision between Two Spheres*, Jpn. J. Appl. Phys. 26 (1987) 1230, [doi:10.1143/JJAP.26.1230](https://doi.org/10.1143/JJAP.26.1230).
- N. V. Brilliantov, F. Spahn, J.-M. Hertzsch, T. Pöschel, *Model for collisions in granular gases*, Phys. Rev. E 53 (1996) 5382, [doi:10.1103/PhysRevE.53.5382](https://doi.org/10.1103/PhysRevE.53.5382), [arXiv:cond-mat/0203598](https://arxiv.org/abs/cond-mat/0203598), eqs. (23)–(25).
- A. Rosas, A. H. Romero, V. F. Nesterenko, K. Lindenberg, *Observation of Two-Wave Structure in Strongly Nonlinear Dissipative Granular Chains*, Phys. Rev. Lett. 98 (2007) 164301, [doi:10.1103/PhysRevLett.98.164301](https://doi.org/10.1103/PhysRevLett.98.164301).
- E. B. Herbold, V. F. Nesterenko, *Shock wave structure in a strongly nonlinear lattice with viscous dissipation*, Phys. Rev. E 75 (2007) 021304, [doi:10.1103/PhysRevE.75.021304](https://doi.org/10.1103/PhysRevE.75.021304).
- Zhou et al., *One-dimensional granular chains as transmitted force attenuators*, Nonlinear Dyn. (2023), [doi:10.1007/s11071-023-08658-6](https://doi.org/10.1007/s11071-023-08658-6): optimal heavy/light design at fixed length; damping only estimated from experiments.
- H. Wang, B. Wu, X. Liu, C. He, *Material optimization of the square composite granular structure composed of viscoelastic spheres …*, Granular Matter 24 (2022), [doi:10.1007/s10035-022-01217-7](https://doi.org/10.1007/s10035-022-01217-7) (title and record only, not read).
