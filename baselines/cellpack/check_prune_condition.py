"""rs_dieu_kien_m.py — PRE-check (reads dau_vao_cellpack.json only, does not run cellPACK) of the pruning condition −m < dpad − margin of
co_va_cham_cat_tia (gpu_tang_toc.py:380-383).
Bound: m ≥ −max_r  (initial distance ≥ 0 [Compartment.py:792-815, distance to surface points]; interior points get d = |P−c|−r ≥ −r
     [multi_sphere.py:217-233 + Ingredient.py:987-991]; influenced points get d > 0) with max_r = the largest deepest-level sphere over ALL parts (all compartments);
     dpad = min_radius + max_radius + jitter (Ingredient.py:1520-1523), min_radius ≥ min r of the part itself, max_radius ≥ its own R0
     (it is still active, Environment.get_dpad:1601-1621), jitter = max(max_jitter)·spacing = spacing (Ingredient.py:735-739), spacing = smallest r.
The condition holds (at all times) if  max_r < min_b (min r_b + R0_b) + spacing − 1e-6·(1+dpad)."""
import json, glob, os, sys
R = os.path.dirname(os.path.abspath(__file__))
fs = sys.argv[1:] or sorted(glob.glob(f"{R}/nhat_ky/vao/*/dau_vao_cellpack.json"))
for f in fs:
    dv = json.load(open(f)); bp = dv["bo_phan"]
    max_r = max(max(b["r"]) for b in bp); sp = min(min(b["r"]) for b in bp)
    dpad_lo = min(min(b["r"]) + b["R0"] for b in bp) + sp
    bien = 1e-6 * (1 + dpad_lo)
    print(f"{os.path.basename(os.path.dirname(f)):28s} n={len(bp):3d}  max_r={max_r:.3f}  dpad_min={dpad_lo:.3f}  le={dpad_lo - bien - max_r:+.3f}  -> {'LUON DU (khong bao gio roi ve GPU/CPU du phong)' if max_r < dpad_lo - bien else 'CO THE ROI VE DUONG DU PHONG'}")
