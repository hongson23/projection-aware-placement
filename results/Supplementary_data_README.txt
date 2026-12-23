Supplementary data: per-unit results (Supplementary_data_per_unit.csv, UTF-8, comma-separated, decimal point)
One row per method and unit, for the nine cell scenes, the two smaller synthetic scenes D1 and D4 (counted runs, and on D1 also the first run of PAR-Pack) and the housing Ed; values are rounded as in the paper's tables: values of at least 1 to three significant digits, values below 1 to four significant digits with trailing zeros dropped beyond the fourth decimal place (so 0.0300 and 0.0002 keep four decimal places).
scene: K08, K10, K09, D5 (synthetic animal cells), N14, Allen15 (segmented cells), PC (plant cell), D4A2_N1, D5_N1 (N1 scenes), D1, D4 (smaller synthetic scenes), Ed (housing).
unit: the seed, or the cell identifier in N14 and Allen15; units with the same scene and unit are paired across methods.
method: name as in the paper (NR: no relocation move; NR0: also lambda=0; DR: relocation drawn by the estimated displacement; RS: rejection sampling); at Ed, PA-PLACE was run with lambda=0.1 (the setting used in all housings) and with lambda=1 (the value of PAR-Pack; this run is the budget reference at Ed and the one compared in the main text).
group: ours (PAR-Pack, PLACE, PA-PLACE), ablation (NR, NR0, DR), baseline_other_work (SA, RS, CXe, CX2e and CX2b, our implementations on the same objective; Packmol and cellPACK, the released packers).
lost_volume_pct: lost volume %V, in percent, measured as in the main table for each scene family.
HD: largest Hausdorff distance over the parts; HD_unit: um (micrometre) in the cell scenes, mm at Ed.
r: budget ratio, penalty evaluations of the method divided by those of refinement alone (PA-PLACE; at Ed the lambda=1 run) on the same unit; empty for Packmol and cellPACK (not applicable).
budget_outside_range: 1 if r is outside [0.95, 1.10] after the single re-run allowed for a unit, 0 otherwise, computed from the unrounded r (e.g. 1.10 printed for 1.102); empty where r is empty.
Win/loss/tie counts in the paper compare lost volumes unit by unit; two values tie when they differ by at most 0.01 %V (the voxel floor); HD values tie only when equal.
checker_R_raw, checker_R_repaired: hard-rule violation count R of the independent checker before and after the uniform mesh repair, given for D1 and D4 (other scenes: Supplementary Tables S2 and S3).
An empty value means the quantity is not available for that run.
