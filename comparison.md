# Benchmark values of the comparison designs

J = largest wall force over the whole event / elastic bare-wall peak, from `check.py` (Richardson value of h = 0.01 and 0.005). The elastic column is PC-851 (A = 0). A dash means the checker gave no benchmark value. Lowest value per column in bold.

| Design | Σr | elastic (PC-851) | P1D-19-e90 | P1D-19-e70 | Note |
|---|---:|---:|---:|---:|---|
| uniform_full_length | 7.8800 | 0.390698 | 0.220780 | 0.147079 | all r_i = 0.414736 (just below 7.88/19, length bound active) [from physics-commons-p1 designs.json] |
| fpd_tapered_q09 | 7.7842 | 0.229841 | 0.089142 | 0.059816 | r_i = 0.9^i, the 10 % tapered chain of Fraternali et al. Sec. 3.2 (5 mm striker, length 77.84 mm) [from physics-commons-p1 designs.json] |
| best_taper_down | 2.6928 | 0.114120 | 0.080901 | 0.074603 | best geometric taper r_1 q^(i-1) with q<1 on a grid (q=0.9975, r_1=0.1449) [from physics-commons-p1 designs.json] |
| best_decorated_tapered | 3.5451 | 0.133315 | 0.087428 | 0.076190 | best decorated tapered chain on a grid (q=0.905, r_1=0.350, f=0.950) [from physics-commons-p1 designs.json] |
| all_minimum | 2.5650 | 0.107100 | 0.079124 | 0.073606 | all r_i = 0.135; also the best uniform, geometric-taper-up and decorated chain on the grids [from physics-commons-p1 designs.json] |
| block_family_best | 7.5820 | 0.075516 | 0.061865 | 0.059828 | best of: bead 1 = a, block of b beads r=1 from site p, rest 0.135 (a=0.827, p=5, b=5) [from physics-commons-p1 designs.json] |
| pc851_proposer_record | 6.3158 | 0.069905 | 0.066125 | 0.072364 | PC-851 record at proposal time (Lehn, issue #178): differential evolution (6 runs x 400 generations) + coordinate search; own calculation [from physics-commons-p1 designs.json] |
| fpd_ga_journal | 7.7066 | 0.085235 | 0.084288 | 0.080405 | GA design of Fraternali et al. 2010 Sec. 3.2 (journal version): printed genes x_opt, r_i = (0.675 + 4.325 x_i) mm / 5 mm; length 77.0656 mm [from physics-commons-p1 designs.json] |
| two_subchain_best | 5.1600 | 0.106412 | 0.074889 | 0.057069 | best ordered heavy/light two-subchain design on a grid (Zhou et al. 2023 family): 3 x 1.0, then 16 x 0.135 [from physics-commons-p1 designs.json] |
| pc851_389 | 6.3310 | **0.066186** | 0.059835 | 0.062376 | best elastic design known (PC-851 solution #389, C. Mattioni, 2026-12-09, elastic J = 0.06618641) |
| pc851_392 | 6.3126 | 0.069680 | 0.066106 | 0.072029 | PC-851 solution #392 (J. Damböck, 2026-12-09, elastic J = 0.06968030) |
| record_e90 | 6.3229 | 0.071392 | **0.057543** | 0.061598 | proposer record for P1D-19-e90 (DE + pattern search, search/opt_kk.js seed 14); own calculation |
| record_e70 | 7.2564 | 0.103375 | 0.069250 | **0.043614** | proposer record for P1D-19-e70 (DE + pattern search, search/opt_kk.js seed 11); own calculation |
