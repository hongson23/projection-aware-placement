"""score_one.py — scores ONE cell from a builder output directory (mesh_vo_bao.npz + thong_tin.json) or a directory in checker format
(mesh.npz + loai.json):
  1) (for a builder directory) build the checker directory cham_ra/<ten>/ next to this script (bo_kiem_v3/cham_ra/ on the server): mesh.npz = link to mesh_vo_bao.npz,
     loai.json inferred from part NAMES (numeric suffix dropped, as in tv_conv.py) — the builder's 'loai'/'cha' fields are not read;
  2) kiem3 (fact rules v1.2, two verdicts) → kiem3.json / kiem3.csv;
  3) (if thong_tin.json["tu_the"] exists) do_khuon → D_i per part, G_c; append rows 'G_c' and 'D_i' to kiem3.csv.
  4) (NEN=1, default, 15/11) delete kiem2_dang_chay.json, kiem2_bo_dem.pkl; gzip kiem2.json, kiem3.json, do_khuon.json (kiem3.csv kept).
Usage: python score_one.py <thu_muc> [--vat dong_vat|thuc_vat] [--lop Sinh10]"""
import os, sys, json, csv, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)

def chuan_bi(d, vat, lop):
    d = os.path.abspath(d)
    if os.path.exists(os.path.join(d, "mesh.npz")) and os.path.exists(os.path.join(d, "loai.json")):
        return d, None
    if not os.path.exists(os.path.join(d, "mesh_vo_bao.npz")):
        raise FileNotFoundError("no mesh.npz/loai.json or mesh_vo_bao.npz in %s" % d)
    ten = os.path.basename(os.path.dirname(d)) + "__" + os.path.basename(d)
    o = os.path.join(HERE, "cham_ra", ten); os.makedirs(o, exist_ok=True)
    if not os.path.lexists(os.path.join(o, "mesh.npz")):
        os.symlink(os.path.join(d, "mesh_vo_bao.npz"), os.path.join(o, "mesh.npz"))
    z = np.load(os.path.join(d, "mesh_vo_bao.npz"))
    ns = sorted(set(k.rsplit("__", 1)[0] for k in z.files))
    loai = {n: n.rstrip("0123456789").rstrip("_") for n in ns}
    json.dump({"lop": lop or "Sinh10", "loai": loai, "bo_phan_du_kien": loai, "nguon": d}, open(os.path.join(o, "loai.json"), "w"), ensure_ascii=False, indent=1)
    return o, d

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("thu_muc"); ap.add_argument("--vat", default="dong_vat"); ap.add_argument("--lop", default=None)
    a = ap.parse_args()
    o, goc = chuan_bi(a.thu_muc, a.vat, a.lop)
    import check_v3
    out = check_v3.kiem3(o, a.vat, a.lop)
    if goc and os.path.exists(os.path.join(goc, "thong_tin.json")) and "tu_the" in json.load(open(os.path.join(goc, "thong_tin.json"))):
        import measure_template
        g = measure_template.measure_cell(goc, a.vat)
        json.dump(g, open(os.path.join(o, "do_khuon.json"), "w"), ensure_ascii=False, indent=1)
        with open(os.path.join(o, "kiem3.csv"), "a", newline="") as f:
            w = csv.writer(f)
            w.writerow([out["te_bao"], a.vat, out["lop"], "G_c", "khuon", "gia_tri_um", g["G_c_um"], g["so_bo_phan_do"], sum(1 for v in g["bo_phan"].values() if (v.get("D_um") or 0) > g["h_um"]), "h=%g" % g["h_um"], ""])
            for n, v in g["bo_phan"].items():
                w.writerow([out["te_bao"], a.vat, out["lop"], "D_i", "khuon", n, v.get("D_um", v.get("trang_thai")), v.get("so_diem", 0), int((v.get("D_um") or 0) > g["h_um"]), v.get("khuon"), ""])
        print("   G_c = %.4f µm (h = %g), D_max = %s" % (g["G_c_um"], g["h_um"], g["D_max_um"]))
    if os.environ.get("NEN", "1") == "1":
        import gzip, shutil
        for f in ("kiem2_dang_chay.json", "kiem2_bo_dem.pkl"):
            try: os.remove(os.path.join(o, f))
            except FileNotFoundError: pass
        for f in ("kiem2.json", "kiem3.json", "do_khuon.json"):
            p_ = os.path.join(o, f)
            if os.path.exists(p_):
                with open(p_, "rb") as x, gzip.open(p_ + ".gz", "wb") as y: shutil.copyfileobj(x, y)
                os.remove(p_)
