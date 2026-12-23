# PAR-Pack: rule-checked packing of 3D parts in nested containers

Code, frozen rule files, scene specifications and reviewed results for the paper

> H. S. Hoang, T. T. Dang, D. H. Nguyen. *PAR-Pack: rule-checked packing of 3D parts in nested containers.* Submitted to Computer-Aided Design, 2026.

Parts are signed distance field (SDF) templates placed as rigid bodies in nested, closed, non-convex containers under hard containment, disjointness and clearance rules. A layout goes through one pipeline for every method:

```
placement  ->  PROJECT (weighted field projection)  ->  marching cubes  ->  uniform mesh repair  ->  independent rule checker
```

## Methods

| method | what it is | builders |
|---|---|---|
| **PLACE** | gradient placement with rule-derived initial poses and re-draws of violating parts (P4: K = 4 restarts) | `place_*`, `builder_*` (`--method tu_dong`) |
| **PA-PLACE** | PLACE with the closed-form projection-aware term U; restarts ranked by the estimated displacement | same, with `--u5` |
| **PAR-Pack** | simulated annealing with a relocation move for high-penalty parts, then projection-aware refinement of the smaller parts | `parpack_*` |
| NR, NR0 | ablations of PAR-Pack: no relocation move; no relocation move and lambda = 0 | `nr_*`, `builder_animal_log`, `parpack_*` with flags |
| DR | variant of PAR-Pack: relocation drawn by the estimated displacement instead of the penalty | `dr_*` |
| SA, RS, CX | baselines from other work, our implementations: simulated annealing, rejection sampling, ComPLx-style placement | `builder_*`, `sa_ribbed`, `cx_animal` |
| Packmol, cellPACK | released packers, run through bridges | `baselines/` |

Scenes: synthetic animal cells K08, K10, K09, D5 and the N1 scenes D4A2_N1, D5_N1; segmented cells N14 and Allen15; plant cell PC; ribbed housing Ed; compartmented housing CH; rigid-part box (Box).

## Layout

| folder | contents |
|---|---|
| `parpack/` | four base builders, 29 builder variants stored as patches (`variants/`), `build_variants.py`, local-grid modules |
| `checker/` | independent rule checker v3 (`score_one.py`), mesh sanitation, the uniform mesh repair, frozen md5 lists, `run_gpu.sh`; `extra/`: scoring and measurement scripts of single experiments |
| `rules/` | frozen fact-rule files v1.2 and their SHA-256 record |
| `scenes/` | scene specifications (`cells/`, `segmented/`, `housings/`, `rigid_box/`), AI-generated templates (`templates/`), pinned run settings (`settings/`) |
| `baselines/` | Packmol and cellPACK bridges, the cellPACK GPU patch (byte-identical to the run) and its license |
| `analysis/` | scripts that turned per-run outputs into the reviewed result files |
| `results/` | reviewed result files behind the tables; `commands.tsv` (command of each of the 1164 counted runs) |
| `environment/` | frozen package lists and hardware |

Each folder has a short README (`environment/`: `ENVIRONMENT.md`).

## Quick start

```
pip install -r environment/requirements_minimal.txt     # exact environment: environment/ENVIRONMENT.md
python3 parpack/build_variants.py                         # writes the 29 builder variants; each is checked by md5
awk -F'\t' '$1=="a2_k08_6511"{print $6}' results/commands.tsv   # command of one PAR-Pack run (K08, seed 6511), as run on the server
python3 checker/score_one.py <run_dir>                     # checker verdicts for one finished run
```

A builder writes `mesh_vo_bao.npz` (final meshes), `mesh_vo_bao_truoc.npz` (meshes before PROJECT) and `thong_tin.json` (run record) to its `--out` folder; `score_one.py` reads these files and writes `kiem3.csv` (one row per rule and verdict) to `checker/cham_ra/<parent>__<run>/`. These names are those of the runs (see below). The commands of `results/commands.tsv` were run from the project root of the compute server and read their inputs (specifications, templates, cached fields) from that tree; the copies of these inputs in this repository are listed in `CODE_EQUIVALENCE.tsv`. Placement needs a CUDA GPU (24 GB was used); `parpack/cpu_runner.py` runs a builder on CPU for small trials.

## Which builder produced which result

From `results/commands.tsv` (method columns as in the paper; `–`: not run in that scene):

| scene | PAR-Pack | DR | NR | NR0 | PA-PLACE | PLACE (P4) | SA | RS | CX | Packmol / cellPACK |
|---|---|---|---|---|---|---|---|---|---|---|
| K08 | `parpack_animal` | `dr_animal` | `builder_animal_log`, `nr_animal` | `builder_animal_log`, `nr_animal` | `place_animal_v122u5e` | `place_animal_v122u5e` | `builder_animal_log`, `sa_ribbed` | – | `cx_animal` | – |
| K10 | `parpack_animal` | `dr_animal` | `builder_animal_log` | `builder_animal_log` | `place_animal_v122u5f` | `place_animal_v122u5f` | `builder_animal_log` | – | – | – |
| K09 | `parpack_animal` | `dr_animal` | `builder_animal_log` | `parpack_animal` | `builder_animal_log` | `builder_animal_log` | `builder_animal_log` | – | – | – |
| D5 | `parpack_animal` | `dr_animal` | `builder_animal_log` | – | `place_animal_v122u5e` | `place_animal_v122u5e` | `builder_animal_log` | – | – | – |
| D4A2_N1, D5_N1 | `parpack_animal` | `dr_animal` | – | – | `place_animal_v122u5f` | `builder_n1_v122e3` | `builder_n1_v122e3` | `builder_n1_v122e3` | – | `bridge_packmol`, `run_cellpack_gpu` |
| N14 | `parpack_n14` | `dr_n14` | `nr_n14` | `nr_n14` | `builder_n14` | `builder_n14` | `builder_n14` | `builder_n14` | – | – |
| Allen15 | `parpack_allen15` | `dr_allen15` | `nr_allen15` | `parpack_allen15` | `nr_allen15` | `builder_n14` | `builder_n14` | – | – | – |
| PC | `parpack_plant` | `dr_plant` | `nr_plant` | `nr_plant` | `builder_plant` | `builder_plant` | `builder_plant` | `builder_plant` | – | – |
| Ed | `parpack_animal` | `dr_animal` | `builder_animal_log`, `nr_animal` | `builder_animal_log`, `nr_animal` | `place_ribbed` | `place_ribbed` | `sa_ribbed` | `place_ribbed` | – | – |
| CH | `parpack_ch` | `dr_ch` | `builder_ch` | `builder_ch` | `builder_ch` | `builder_ch` | `builder_ch` | – | – | – |
| Box | `parpack_rigid_box` | `dr_rigid_box` | `parpack_rigid_box` | `parpack_rigid_box` | `builder_rigid_box` | `builder_rigid_box` | `builder_rigid_box` | – | – | – |

`parpack/variants/VARIANTS.tsv` lists the base and patch of each builder.

## Relation to the code that was run

The released code is the code that produced the numbers in the paper. It was renamed from Vietnamese into English by a tool that keeps everything the code exchanges with data, files and other programs at run time exactly as it was run.

**Translated.** Identifiers (one table for every file), module and code-file names with their imports, the names of the argparse options (an option follows the attribute that the code reads: `--cach` became `--method` because `ARG.cach` became `ARG.method`), printed messages, help texts and docstrings (except the module docstrings that four scripts write into their run records with `__doc__`, and the verbatim cellPACK patch), and the file names of the data files stored in this repository. Comments were removed. `RENAME_MAP.tsv` is the glossary of these renames (kinds `module`, `identifier`, `flag`, `file`); it is one table, used for every file.

**Kept as run.** Everything that is data at run time keeps its run value, so that the released code reads and writes the same files as the runs and can read the run outputs on the server:

* choice values and sub-commands: `--method tu_dong` / `u_nhiet` / `ngau_nhien` / `tay` (PLACE / simulated annealing / rejection sampling / manual), the bridge sub-commands `xuat` / `chon` / `nhap` (export / select / import), `--chieu kkt` / `cu`, and every other value compared in the code;
* every path that does not resolve to a file of this repository: paths of the compute server, output files (`mesh_vo_bao.npz`, `mesh_vo_bao_truoc.npz`, `thong_tin.json`, `kiem3.csv`, ...), run folders and run labels (`hp`, `hp0`, `un1x`, ...), marker files of the queue scripts (`XONG_*` done, `LOI_*` failed, `DUNG_*` stop, `BAT_DAU_GPU` started) and their folders (`xong/`, `loi/`, `khoa/`, `<list>.ket_qua/`), log files;
* environment variables (`DS_AI`, `IGL_PHU`, `IGL_PHU_LUONG`, `BS`, `CHUNG`, `GB_TOI_DA`, ...), as in `results/commands.tsv`;
* the keys and values of the specifications, rule files and run records, and every identifier spelled like one of them (for example `lon`, `ten`, `loai`); names that the code reaches by string (`getattr`, `globals()`, namespaces of `exec`, keys composed at run time such as `"kiem.tv." + name`); keyword names passed to external functions (for example the array names of `np.savez`); names used on modules and objects of the run version that a script loads from the server tree (see below). `RENAME_MAP.tsv` (kind `kept`) lists, with the reason, the identifiers of the translation table that were left as run; identifiers that are data keys were never put in the table;
* the AI-generated templates (`scenes/templates/`, names such as `ti_the_s1.npz`, as named in the frozen rule files of the checker) and the cellPACK GPU patch (`baselines/cellpack/v4_gpu_tang_toc.py`, `v4.diff`, `v4.md5`, byte-identical);
* md5 constants that check a file of the server tree (several analysis scripts check the run version of another script before they use it).

**Where the release differs from a rename.** `CODE_EQUIVALENCE.tsv` gives, per file, the md5 of the run file and of the released file, the server path of the run file, and what changed. Besides the renames:

1. `parpack/local_grid_plant.py` starts `igl_worker.py` from its own folder (the run version started `../tang_dg/u5tv/igl_tho.py`, the location of the same file on the server); the builders execute `local_grid.py` / `local_grid_plant.py` from their own folder.
2. The bridges (`baselines/packmol/bridge_packmol.py`, `baselines/cellpack/bridge_cellpack.py`, `verify_bridge_cellpack.py`) cut and execute the released builder `parpack/builder_n1_v122e3.py`: their cut marks and code strings are written in the names of that builder, the md5 they check is the md5 of the released builder, and their default `--builder` is `bo_dung_chung/ma3/builder_n1_v122e3.py` under the server root (put the file built by `build_variants.py` there, or pass `--builder`).
3. The checker reads its rule files from `checker/rules_v12/` and `checker/rules_*.json` under their English names; the contents are byte-identical.
4. Shell scripts keep every name and value of the run: variables, functions, environment variables, flag values, markers, folders, output and log names. A released line differs from the run line only (a) inside the text of a message (`echo`, `printf` or a log function of the script; not an `echo` whose output the script uses as a value), with every expansion and every option-like token (`-x`, `--x`) in that text unchanged, or (b) by one of the explicit substitutions listed in `SHELL_SUBSTITUTIONS.json` (each with the run line, the released line and the reason: paths and names of code of this repository, the interpreter `${PYTHON:-python3}`, the options and md5 of the released scripts that are called, their process names, and the "not watertight" message of the released bridges). Comment lines and trailing comments of the run are replaced by an English header; a message that could not be translated under rule (a) stays as run. `baselines/packmol/import_packmol_nloop2000.sh` has no substitution other than the interpreter and the project root: it imports exports of the run with the run bridge and builder of the server tree and checks `MD5_DOT2.txt` there (to use the released bridge, export again with `baselines/packmol/queue_packmol_n1.sh`).
5. Builder variants are stored as patches against four base builders; `parpack/build_variants.py` rebuilds each variant and checks its md5 (the md5 of the released variant, given in `parpack/variants/VARIANTS.tsv`).

**Checks made when the release was built** (build tools of the release, not part of this repository): the syntax tree of every released Python file equals that of the run file under `RENAME_MAP.tsv` (docstrings and comments excluded; one documented layout change, item 1); every string constant that is not a message is equal to the run file, except the documented items above (bridges, local-grid and rule-file names, and the names of the checker files fingerprinted by `checker/check_speedup.py`); every Python command of `results/commands.tsv` passes the argparse of its released script; every cut mark of the bridges occurs once in the released builder and every cut mark of the analysis scripts once in its run target; the names read from those `exec` namespaces, and the attributes used on run-version modules that can be resolved to a run file, exist there; keyword arguments match the parameters of the released callee; every code line of every shell script is the run line, a listed substitution or a message-only change, every variable a script expands is defined, and the environment variables and flags that the shell scripts share with the Python they run match; and, on a machine without GPU, the blind copy, the checker modules, the bridges (up to the check of the cached membrane field) and the generator of the CH specification give the same results as the run version. Builders, the scoring chain and the bridges need the GPU environment; they were compared on the compute server (below).

**Comparison on the compute server** (22/12/2026, GPU, run inputs, reduced settings: `--K 1`, fewer parts, 60/120 annealing rounds). For one counted run each of `parpack_animal`, `parpack_n14`, `parpack_plant`, `place_animal_v122u5e` and `builder_n1_v122e3` (SA), the run version and the released version wrote bit-identical meshes (`mesh_vo_bao.npz`, `mesh_vo_bao_truoc.npz`) and the same run records once the volatile keys listed in the comparison script (`VOLATILE` in `tools/difftest/run_difftest.py` of the build tools: times, paths, commands, processes, devices, memory, code md5; this filter also set aside the soft-rule entries `luat_mem`, `mem_lon`, `mem_nho`) were removed, the only other difference being the md5 of its own source file that `parpack_animal` records; a second run of the run version was identical as well. The checker chain of both versions (`make_blind_copy.py`, `mesh_sanitation.py`, `score_one.py`, animal rule set) gave the same `kiem3.csv` on these 20 meshes: 18,400 of 18,400 data cells agree, the column of random blind codes excluded. The export step `xuat` of both bridges wrote identical files. Not compared on the server: the select and import steps of the bridges (`chon`, `nhap`), the uniform mesh repair (`mesh_repair.py`), the plant rule set and the scene generators. After the comparison, the Python code was edited only in module docstrings of 34 files (syntax trees without docstrings unchanged); the md5 lists and the md5 prefixes checked by the queue scripts were updated; and the shell scripts were regenerated under rule 4 above, which set back to their run names a few shell names that an earlier version had renamed. None of the shell scripts was part of the comparison.

**Analysis and supplementary checker scripts** (`analysis/`, `checker/extra/`, the preparation scripts of `scenes/`) were run on the compute server and read the run outputs there by their server paths. Where one of them reuses another script (an import through a `sys.path` entry of the server, a module loaded from a server path, or `exec` of a part of it), it uses the run version of that script from the server tree, as the runs did (path, module name and md5 as run; the names it uses on that code are kept as run). These scripts are therefore meant to be run on that tree; modules of their own folder are imported under their released names.

**Labels.** The paper uses PC (plant cell), CH (compartmented housing), RS (rejection sampling), NR, NR0 and DR. In the code, in the stored records (`results/`) and in the run folders of `results/commands.tsv`, the same scenes and methods carry their internal labels: `TV`/`tv` = PC, `VM`/`vm` = CH, `TL` = RS, `HP`/`hp` = NR, `HP0`/`hp0` = NR0, `HP-R`/`hpr` = DR, `A2` = PAR-Pack, `E7L` = Box. In `RESULTS_A2X.json` the key `HP-R` denotes PAR-Pack and `abl:HP-R` the variant DR.

**Commands.** `results/commands.tsv` holds the command of each of the 1164 counted runs. 1124 rows are single commands as run (working directory: the project root on the server), with the interpreter written `python`, the script paths mapped to this repository and the options of the repository scripts under their released names (`RENAME_MAP.tsv`, kind `flag`); environment variables, values and data/output paths are as run. 40 rows (Packmol and cellPACK) describe one job of the external queue script named in the row. The 80 runs of the ablation chain for Table 2 and the rigid-part box (NR0 at K09 and Allen15; NR and NR0 in the box) were still running when the list was generated and finished afterwards (98 GPU runs = these 80 plus 18 reruns `_r2` under the budget rule of the chain, no failure); they are marked `done`. Where a rerun `_r2` exists the tables use it; the 18 rerun commands are not listed yet.

**md5 lists.** `analysis/MD5_AB22.txt`, `baselines/cellpack/v4.md5` and `baselines/packmol/MD5_PACKMOL_BINARY.txt` are lists of the runs with paths relative to folders of the server (`md5sum -c` from that folder). `checker/FROZEN_CHECKER_V3.txt`, `checker/MESH_SANITATION_MD5.txt`, `checker/MESH_REPAIR_MD5.txt` and `baselines/packmol/MD5_BATCH2.txt` were regenerated for this repository (paths and md5 of the released files). `rules/FROZEN_Fact_rules_v1_2.txt` is the record of the runs (Vietnamese, with the run file names; the comparison note it mentions is not part of this release).

**Server paths.** Code and specifications contain paths of the compute server (`~/Vision_team_data_189/sonhh20/ch3_tebao_dep`, written `<ROOT>` in `CODE_EQUIVALENCE.tsv`); the segmented-cell specifications keep absolute paths under the server account because the builders read them, `analysis/u5_plant_common.py` names the interpreter of the runs by its absolute path (`PYB`), and the run lines quoted in `SHELL_SUBSTITUTIONS.json` contain such paths as well. The shell scripts take the project root on the server from `PARPACK_ROOT` (default `~/Vision_team_data_189/sonhh20/ch3_tebao_dep`) and the interpreter from `PYTHON` (default `python3`). In three record files that no code of this repository reads (`scenes/segmented/SELECTION_CELLS_NEW.json`, `scenes/segmented/DENSITY_NEW.json`, `results/RESULTS_CHECK_E7L_CPU.json`) the account path was replaced by `<ROOT>`, so their md5 differ from the run files.

## Not yet in this repository

The following are not yet in this repository; their result files and commands will be added in a later commit:

* the result file of the cell ablation of Table 2 (NR0 at K09 and Allen15; written by `analysis/table_ablation_cells.py`);
* the result file of NR and NR0 in the rigid-part box (written by `analysis/table_rigid_box_ablation.py` and `analysis/analyze_ablation_rigid_box.py`), and the 18 rerun commands `_r2` of that chain (all in the rigid-part box; see **Commands** above);
* the runs of PAR-Pack with lambda = 0 (rigid-part box and K08) and their two result files;
* the runs at D1 and D4: PAR-Pack, its first run at D1, and the runs of the other methods used there (PLACE, SA, RS, PA-PLACE, Packmol, cellPACK), with their commands and results.

Planned additions, not used in the paper at the time of this release: an ablation chain still running (NR0 at D5; NR and NR0 at D4A2_N1 and D5_N1).

## Data not included

* **Thingi10K meshes** (rigid-part box): only the 40 object IDs and their scales are given (`scenes/rigid_box/`); the meshes are available from Thingi10K under their individual licenses.
* **Allen Institute cell segmentations** (N14, Allen15): only the cell IDs and derived metadata are given (`scenes/segmented/`); the images are available from the Allen Institute for Cell Science hiPSC single-cell image dataset under its terms of use.
* **Run outputs** (meshes and fields of every run) are not included because of their size.
* **Packmol 100.0.0** binary and the **cellPACK** source (commit `a576c5c`) are not redistributed; see `baselines/README.md`.

## License and citation

MIT License (`LICENSE`); the cellPACK patch is under the cellPACK license (`baselines/cellpack/LICENSE.cellpack`). If you use this code, please cite the paper (`CITATION.cff`).
