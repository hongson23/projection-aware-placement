# analysis/ — from run outputs to the reviewed result files

The scripts were run on the compute server: they read the run outputs by their server paths and wrote the files stored in `results/` (under their run names; `CODE_EQUIVALENCE.tsv` maps each stored file to its server path). Where a script reuses code of another script (`exec` of a part of it, a module loaded from a server path, an import through a `sys.path` entry of the server), it uses the run version of that script from the server tree, as the run did: path, module name and md5 as run, and the names it uses on that code kept as run. Run them on that tree; modules of their own folder are imported under their released names.

| script | writes | paper |
|---|---|---|
| `table_parpack.py` (with `two_phase_results.py`, `dr_full_common.py`) | `RESULTS_A2X.json`, `TABLE_A2X.md` | Tables 1 and 2, Supplementary S7 |
| `table_dr_full.py`, `dr.py` | `RESULTS_DR_FULL.json`, `TABLE_DR_FULL.md` | variant DR, Supplementary S8 |
| `table_checker_parpack.py` | `RESULTS_CHECK_A2.json`, `TABLE_CHECK_A2.md` | checker verdicts, Section 6.1, Supplementary S1 |
| `table_timing.py` | `RESULTS_TIMING.json`, `TABLE_TIMING.md` | run times, Supplementary S5 |
| `analyze_dhat_calib_parpack.py`, `analyze_dhat_calib.py`, `review_dhat_calib*.py` | `CALIBRATE_A2.json`, `e2a.json`, `review_e2a*.json` | calibration, Supplementary S11 |
| `table_rigid_box.py`, `rigid_box_jobs.py` | `RESULTS_CAPACITY.json`, `TABLE_CAPACITY.md` | rigid-part box, Figure 3, Supplementary S12 |
| `table_ablation_cells.py`, `table_rigid_box_ablation.py`, `analyze_ablation_rigid_box.py`, `rigid_box_jobs_ablation.py` | NR0 at K09/Allen15 and NR/NR0 in the rigid-part box (neither result file is in `results/` yet) | Table 2, Supplementary S9, S12 |
| `table_dp.py` | `TABLE_DP.json`, `TABLE_DP.md` | differentiable projection, Supplementary S10 |
| `analyze_batch1.py`, `analyze_batch2.py`, `measures_batch1.py`, `review_*.py` | `supp.json`, `Batch2_*.json`, `review_*.json` | Supplementary S4, S15 |
| `analyze_n1.py`, `analyze_n14_density.py`, `n14_feasibility.py`, `analyze_u5_plant.py`, `u5_plant_common.py` | N1, N14 and plant tables | Supplementary S4, S6, S11 |
| `compartment_fit.py`, `make_fit_jobs.py`, `ch_fit_n50.py`, `ch_fit_n50_v2.py` | `results_all.json`, `results.json`, `results_v2.json` | compartment fit in CH, Supplementary S14 |
| `diagnose_ribbed_parts.py` | `part_ed.json` | calibration in Ed, Supplementary S11 |
| `nr.py`, `table_nr2.py`, `select_tuning.py`, `gate_tolerance.py` | run definitions, measures and tuning records used by the scripts above | |
