# checker/ — independent rule checker v3

The checker shares no code with the builders. It reads the frozen rule files, reconstructs each template at its saved pose and returns a verdict per rule and part.

* `score_one.py <run_dir> [--vat dong_vat|thuc_vat] [--lop CLASS]` scores one finished run: it reads `mesh_vo_bao.npz` and `thong_tin.json` and writes `kiem3.json` / `kiem3.csv` to `cham_ra/<parent>__<run>/` next to itself (names as run).
* Rule logic: `check_v3.py` (animal), `check_plant.py` (plant), `check_v2.py` (mesh measures), `measure_template.py` (template deviation), `check_speedup.py` (GPU/CPU acceleration), `rules_v12.py` (loads `rules_v12/`, the copies of the rule files that the checker reads; `rules_plant_v14_text.json`, `rules_v41.json`: rule text).
* Preprocessing applied to every method: `mesh_sanitation.py` and `mesh_repair.py` (the uniform mesh repair).
* Batch scripts: `score_batch.sh`, `score_batch_sanitized.sh`, `score_batch_repaired.sh`; `run_gpu.sh` reserves a GPU for one command.
* Frozen md5 lists of the released files, checked by the batch scripts before scoring: `FROZEN_CHECKER_V3.txt`, `MESH_SANITATION_MD5.txt`, `MESH_REPAIR_MD5.txt`.
* `make_blind_copy.py <runs> <out>` writes the blinded copy of a run set before scoring (`mu_sau/`, `mu_truoc/`, `ds_sau.txt`, `ds_truoc.txt`, `khoa/KHOA_MU.json`, as run).
* The frozen rule names composed at run time (`kiem.tv.TV_*`), the module function `check_v3.kiem3` and the output names keep their run spelling: the frozen parameter file and the stored verdicts use them.
* `extra/`: scoring and measurement scripts of single experiments (run on the compute server; they read the run tree by its server paths) (rigid-part box certification and compartment fit, measures of the compartmented housing `measure_ch_extra.py`, N1 Hausdorff distances, the additional scoring of PAR-Pack and of the baselines, the plant N2 measure for NR/NR0).
* `extra/dry_run_dp_cpu.py <builder>` checks functions cut from the run version of the differentiable-projection builder (as run): its stub objects and the options of its check C7 keep the run names.
