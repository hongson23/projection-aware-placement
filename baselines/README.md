# baselines/ — Packmol and cellPACK

* `packmol/`: bridge between a scene specification and Packmol 100.0.0 (`write_packmol_input.py`, `read_packmol_output.py`, `bridge_packmol.py`), the N1 queue (`queue_packmol_n1.sh`), and the run with four times the default iteration limit (`run_packmol_nloop2000.sh`, `packmol_nloop2000_steps.py`, `pk2k_config.json`). The Packmol binary is not redistributed; `SHA256SUMS.txt` and `MD5_PACKMOL_BINARY.txt` hold the checksums of the official release.
* `cellpack/`: bridge to cellPACK (`bridge_cellpack.py`, `select_equiv_pairs.py`, `verify_bridge_cellpack.py`), the runner `run_cellpack_gpu.py`, the N1 queue, and the GPU port of the grid construction (`v4_gpu_tang_toc.py` = `cellpack/autopack/gpu_tang_toc.py` of the patched tree, and `v4.diff` against cellPACK commit `a576c5c`, both byte-identical to the run and checked by `v4.md5`; `compare_cellpack_runs.py` compares the original and GPU runs). The cellPACK source is not redistributed; its license is `LICENSE.cellpack`, and `pip_freeze_cellpack.txt` is its environment.

The output of both packers goes through the same PROJECT, mesh repair and checker as every other method.

The bridges cut and execute the released builder `parpack/builder_n1_v122e3.py` (built by `parpack/build_variants.py`) and check its md5.
Their option `--builder` defaults to `bo_dung_chung/ma3/builder_n1_v122e3.py` under the server root. Sub-commands `xuat` / `chon` / `nhap` (export / select / import) and the output names are as run. `v4.md5` and `MD5_PACKMOL_BINARY.txt` use paths relative to folders of the server.
