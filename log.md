# P1D-19 | Work log

**Scope:** problem design, checker, comparison benchmarks and a record search for a damped variant of PC-851. Nothing posted. Prepared on 2026-12-10 by Claude Code (Claude Opus 5.5) on Walter Lehn's request ("run P1 check first and then option B").

1. **PC-851 solutions re-checked** with the PC-851 checker (xallace/physics-commons-p1 @ a6b7b93) and an independent SciPy DOP853 integrator (rtol 1e-12):
   - #389 (Mattioni): check.py J = 0.06618641, DOP853 0.06618666 (difference within the h/h2 spread; two nearly equal maxima, see the issue).
   - #392 (Damböck/misterjac): 0.06968030 in both.
   - #315 (Titov): `verify.py` (exact rational certificate) passes. The analytic argument itself was not reviewed line by line.
2. **Prior art** (lit_search.py over OpenAlex + arXiv, Semantic Scholar rate-limited; plus direct reads):
   - Fraternali, Porter & Daraio (2010), journal author copy, Sec. 2: "We also ignore dissipative effects"; dissipation "is expected to enhance the effectiveness of the protector". Listed as future work in Sec. 4.
   - Zhou et al. (2023), abstract via the Springer page (headless Edge): optimal heavy/light design at fixed length; damping only estimated from experiments.
   - Wang et al. (2022, Granular Matter): material optimisation of a 2D square packing of viscoelastic spheres (title and record only).
   - Dissipative chains: Rosas et al. (2007), Herbold & Nesterenko (2007) (records checked via Crossref, not read).
   - No size optimisation of a protector chain with a viscoelastic contact law was found. The novelty claim is limited to a pinned dimensionless instance with a checker.
3. **Damping law** checked against Brilliantov et al. (1996), arXiv cond-mat/0203598, eqs. (23)–(25): F = κ (ξ^{3/2} + (3/2) A_B √ξ ξ̇). Here A = (3/2) A_B. Tensionless clamp F ≥ 0 added.
4. **Exploration** (`search/sim_kk.js`, `search/explore.js`): A = 0 reproduces the PC-851 values (0.06990, 0.06619, 0.06968). Bare-wall restitution e = 0.95/0.90/0.80/0.70 needs A = 0.03394/0.07036/0.1524/0.2508. Damping reorders the designs: the PC-851 proposer record goes 0.0699 → 0.0661 (e = 0.9) → 0.0724 (e = 0.7), while the ordered two-subchain design goes 0.106 → 0.0749 → 0.0571. Checked with DOP853 (`search/indep_kk_dop853.py`): agreement to about 1e-5 for all five checked values and the restitution calibration.
5. **Instances pinned:** A = 0.07036 (e = 0.899998) and A = 0.2508 (e = 0.699985), named e90 and e70.
6. **check.py** written from the PC-851 checker: damping with a predicted velocity, energy balance with dissipated work, same stopping rule, same tolerances. With A = 0 it reproduces the PC-851 record value to 1.4e-15.
7. **Record search** (`search/opt_kk.js`): differential evolution (40 × 300, dithered F, seeded with the comparison designs) and pattern search, 4 seeds per instance, 8 processes, 18 min.
   - e90: 0.0575424 / 0.0575429 / 0.0575474 / 0.0577542, three of them nearly the same design, close to #389.
   - e70: 0.0436137 / 0.0436352 / 0.0437380 / 0.0438969, three front-block arrangements.
   - The best design of each instance was confirmed with check.py (e90 0.05754254, e70 0.04361365, error estimate ≤ 5e-9) and DOP853 (same 8 digits). record_J is set rounded up: 0.057543 and 0.043614.
8. **Comparison** (`compare.py` → `comparison.md`): 13 designs × (elastic, e90, e70). From e90 to e70, J falls for every design except the four of the elastic-optimum family (#389, #392, the proposer record, record_e90). The PC-851 proposer record and #392 lie above their elastic values at e70.
9. **Literature follow-up:** FPD quotes verified word for word in the journal PDF (p. 3; Sec. 4 on p. 18). Extra OpenAlex queries found two closer titles, both two-dimensional: Wang et al. 2022 and Salazar de Troya 2015 (UIUC thesis; IDEALS returns 403 to scripts and to headless Edge, so at first not even the abstract could be read). Walter then supplied the thesis PDF (39 pages), and it was read: it covers 2-D packings with an elasto-plastic contact law, with intruder placement and plastic precompression as design variables and adjoint sensitivities. Chain bead sizes are not design variables, so there is no overlap with P1D. Its introduction states that "Design approaches presented to date do not consider plastic deformation". Wang et al. 2022 remains title and record only.
10. **Issue draft** in the current form `submit-problem.yml` (Materials, Tools used and AI trajectory fields added 2026-12-06). The math renders on GitHub (`gh api markdown`: 125 math blocks for 123 inline + 2 display). The draft is not part of this repository; the posted issue is the published text.
11. **Publication** (Walter Lehn, 2026-12-10): MIT licence for the code, this repository made public, the issue posted only after his explicit OK to the final text.
12. **Revision 1** (2026-12-10, Antigravity on Walter Lehn's request, answering the maintainer's revision request on #475):
    - Wording: no second-order claim for the damped tensionless contact law in `check.py`, `README.md` and the issue; Richardson extrapolation and error estimate described as heuristics.
    - Reference scores made explicit: `record_J` 0.057543 / 0.043614 (record benchmarks rounded up), new field `accept_max_J` 0.057443 / 0.043514 in `INSTANCES` and in every verdict; `improves_record` now compares with `accept_max_J` (identical decisions up to one ulp). Verdicts within 1e-6 of `accept_max_J`, and record claims, get a note recommending refinement. Self-test 20 → 22 tests (threshold consistency). All J values in the pinned verdicts are unchanged bit for bit.
    - Convergence study (`convergence.py`, `convergence_reference.py`, results in `convergence.md`): damped bare wall order ≈ 1.5 against elastic control 2.0; chain orders irregular (≈ 0–3.4); the error estimate understates the DOP853 deviation in 7 of 22 cases (up to factor 3.2); all chain deviations ≤ 1.4e-8, records −2.2e-9 / +4.0e-10.
    - `regen_outputs.py` regenerates the pinned outputs as UTF-8 with LF line endings.
