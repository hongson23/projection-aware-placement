# results/ — reviewed result files

`commands.tsv`: command of every counted run (1164 runs) as run on the compute server (working directory: the project root there), with script paths mapped to this repository, released option names, and the scene and method labels of the paper (24 calibration and gate rows carry a descriptive method label); input and output paths, environment variables and choice values are as run. 40 rows (Packmol, cellPACK) describe one job of the external queue script named in the row. The 80 runs of the ablation chain used in Table 2 and in the rigid-part box (NR0 at K09 and Allen15; NR and NR0 in the box) finished after the list was generated and are marked `done`; the tables use the rerun `_r2` where it exists (18 reruns, all in the rigid-part box; commands not listed yet). Result files not yet here: the cell ablation of Table 2 (NR0 at K09 and Allen15), NR and NR0 in the rigid-part box, PAR-Pack with lambda = 0 (two files), and every method at D1 and D4; see the main README, "Not yet in this repository". `Supplementary_data_per_unit.csv` (with its README) is the per-unit table of the supplementary material.

| file | contents |
|---|---|
| `RESULTS_A2X.json`, `TABLE_A2X.md` | main comparison: per-unit lost volume, HD and budget ratio of every method in the cell scenes and Ed; W/L/T; majority counts |
| `RESULTS_DR_FULL.json`, `TABLE_DR_FULL.md` | variant DR |
| `RESULTS_CHECK_A2.json`, `TABLE_CHECK_A2.md`, `GROUP*.json` | checker verdicts (feasibility, violated rule instances before and after the mesh repair) |
| `RESULTS_TIMING.json`, `TABLE_TIMING.md` | run times with one run per GPU |
| `CALIBRATE_A2.json`, `e2a.*`, `review_e2a*.json`, `part_ed.json` | calibration of the estimated displacement |
| `RESULTS_CAPACITY.json`, `TABLE_CAPACITY.md`, `ROUND_N*.json`, `ASSIGN_FIT.json`, `CHECK_PART.json`, `LOT_CERT.json`, `POSES_FIT.json`, `RESULTS_CHECK_E7L_CPU.json` | rigid-part box: carving-free seeds per part count, budgets, compartment assignment, part checks, certified poses. The N50 point estimates and bootstrap intervals in `TABLE_CAPACITY.md` are not used; the paper reports N50 only as a bracket on the grid of N |
| `results_all.json`, `results.json`, `results_v2.json` | compartment fit in CH: inputs, first run, second run. In `results.json` the four jobs on template `ck_t72093` used an inverted mesh and are superseded by `results_v2.json` |
| `TABLE_DP.*`, `T_NR.json` | differentiable projection |
| `supp.*`, `Batch2_E6a.*`, `Batch2_E6b.*`, `review_*.json`, `FINAL_NR.json`, `RESULT_FULL.json` | further experiments of the supplementary material |

The keys and values inside these files are those of the run records and use the internal labels (`TV` = PC, `VM` = CH, `TL` = RS, `HP` = NR, `HP0` = NR0, `HP-R` = DR, `A2` = PAR-Pack, `E7L` = Box; in `RESULTS_A2X.json` the key `HP-R` denotes PAR-Pack and `abl:HP-R` the variant DR).

The Markdown tables (`TABLE_*.md`) and several JSON files are records of the runs and are in Vietnamese where the run wrote Vietnamese. `RESULTS_CHECK_E7L_CPU.json` has the server account path replaced by `<ROOT>`.
