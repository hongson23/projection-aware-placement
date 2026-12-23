"""chon_cap_v122.py <thu_v122> — selects original ↔ v4 equivalence-test pairs on v12.2 inputs by the PRE-REGISTERED rule of the independent review
RA_SOAT_V4.md §7.2 (rule of rs_chon_cap.py, only the directory-name parsing changed): for each cell D4A2, D5, over the v4 runs of the main configuration (cp_chinh):
 (i) the run with the most parts (ties: more rejections); (ii) the run with the most rejections; (iii) a 'typical' run: smallest seed ≥ 6205, smallest k;
 (iv) EVERY run with a nonzero counter (v3_va_cham_du_phong, va_cham_cpu_du_phong, chua_mo_ho, chua_broken, v3_chua_mo_ho, gpu_kiem, cellpack_file outside ban/v4),
      at most 2 per cell; more than 2 ⇒ print DUNG_RA_LAI (stop the import queue, PI review).
Prints to stdout lines 'G <cell> <seed> <k> <reason>' (duplicates merged, reasons combined); stderr: table of all runs. Reads JSON only."""
import json, glob, os, re, sys
COUNTERS = ["v3_va_cham_du_phong", "va_cham_cpu_du_phong", "chua_mo_ho", "chua_broken", "v3_chua_mo_ho"]
rows = []
for d in sorted(glob.glob(f"{sys.argv[1]}/*_*_k*/cp_chinh")):
    m = re.fullmatch(r"(D4A2|D5)_(\d+)_k(\d+)", os.path.basename(os.path.dirname(d)))
    if not m or not (os.path.exists(f"{d}/van_tay.json") and os.path.exists(f"{d}/tu_the_cp.json")): continue
    v = json.load(open(f"{d}/van_tay.json")); t = json.load(open(f"{d}/tu_the_cp.json")); st = v.get("gpu_thong_ke") or {}
    bad = {c: st.get(c) for c in COUNTERS if st.get(c)}
    if v.get("gpu_kiem"): bad["gpu_kiem"] = True
    if "ban/v4/" not in str(v.get("cellpack_file")): bad["cellpack_file"] = v.get("cellpack_file")
    rows.append(dict(o=m.group(1), s=int(m.group(2)), k=int(m.group(3)), n=t.get("so_yeu_cau") or 0, loai=t.get("so_lan_loai") or 0, bad=bad))
    print(f"{m.group(0):16s} n={rows[-1]['n']} loai={rows[-1]['loai']} {'BO_DEM ' + str(bad) if bad else 'bo_dem=0'}", file=sys.stderr)
out = {}
for o in ("D5", "D4A2"):
    R_ = [r for r in rows if r["o"] == o]
    if not R_: continue
    def them(r, why): out.setdefault((o, r["s"], r["k"]), []).append(why)
    them(max(R_, key=lambda r: (r["n"], r["loai"])), "i_nhieu_bo_phan"); them(max(R_, key=lambda r: r["loai"]), "ii_nhieu_loai")
    th = sorted([r for r in R_ if r["s"] >= 6205], key=lambda r: (r["s"], r["k"]))
    if th: them(th[0], "iii_thuong")
    xau = [r for r in R_ if r["bad"]]
    if len(xau) > 2: print(f"DUNG_RA_LAI {o} {len(xau)}")
    for r in xau[:2]: them(r, "iv_bo_dem_khac_0")
for (o, s, k), why in out.items(): print(f"G {o} {s} {k} {'+'.join(why)}")
