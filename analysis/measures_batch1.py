"""thuoc_bs.py (08/12/2026) — measures of Batch 1, taking VERBATIM the definitions already used for the table (no home-made measures):
  * record r built from thong_tin.json with exactly the lines of tang_dg/u5v2/phan_tich_doc_lap_u5.py::mot() for the keys
    hd_ts_tat_ca / hd_ts_theo_loai / hd_ts_tu_the (from ban_u5b.hd_truoc_sau) and V_mat_ti_le_tat_ca / V_mat_ti_le_tu_the (from the_tich_truoc_sau);
  * THUOC obtained by exec of the head of tang_dg/u5v2/phan_tich_rong.py (md5 b4f56e61, as in phan_tich_u5c.py): HD_max_tat_ca, Vmat_tat_ca_pt, …
  * measures that need the checker (n_mat_kiem, Gc_K, V_test) taken from u5v2/doc_lap/<id>.json once the checker has scored (DOC_LAP_BS), otherwise None.
Read-only."""
import os, json, collections, hashlib
import numpy as np
R = os.environ.get("CH3_GOC", os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep")); O = R + "/bo_dung_chung/tang_dg"
BS = os.environ.get("BS_TUYET_DOI", O + "/bs1208"); RESULTS_SUPP = BS + "/kq"; RESULTS_OLD = O + "/kq"
_PR = O + "/u5v2/phan_tich_rong.py"; _src = open(_PR).read()
assert hashlib.md5(_src.encode()).hexdigest() == "b4f56e61649750a448c5fdc8b0c82b85", "phan_tich_rong.py changed"
_ns = {"np": np, "os": os, "json": json, "glob": __import__("glob"), "collections": collections, "math": __import__("math")}
exec(_src.split("\nCAP = [")[0].split("import numpy as np", 1)[1], _ns)
THUOC = _ns["THUOC"]; wilcoxon = _ns.get("wilcoxon"); H = _ns["H"]
DOC_LAP_BS = os.environ.get("DOC_LAP_BS", BS + "/doc_lap")
def thong_ke(xs):
    xs = [x for x in xs if x is not None]
    if not xs: return None
    a = np.asarray(xs, float)
    return {"n": len(a), "max": float(a.max()), "p95": float(np.percentile(a, 95)), "p50": float(np.median(a)), "tong": float(a.sum()),
            "n_tren_h": int((a > H).sum()), "n_tren_h2": int((a > H / 2).sum()), "vuot_h": float(np.maximum(a - H, 0).sum()),
            "vuot_h2": float(np.maximum(a - H / 2, 0).sum())}
def record(id_, kq=None):
    """doc_lap-style record (the part not needing the checker) + the checker part if available. None if thong_tin.json does not exist yet."""
    kq = kq or (RESULTS_SUPP if id_.startswith("bs_") else RESULTS_OLD); p = f"{kq}/{id_}/thong_tin.json"
    if not os.path.exists(p): return None
    tt = json.load(open(p)); tu = tt["tu_the"]; lo = tt["loai"]; lo.setdefault("luoi_noi_chat", "luoi_noi_chat")
    type_of = lambda k: lo.get(k, k.rstrip("0123456789").rstrip("_"))
    vol = tt.get("the_tich_truoc_sau") or {}
    Vt_all = sum(a for a, b in vol.values()); Vm_all = sum(max(a - b, 0) for a, b in vol.values())
    Vt_posed = sum(a for k, (a, b) in vol.items() if k in tu); Vm_posed = sum(max(a - b, 0) for k, (a, b) in vol.items() if k in tu)
    b = tt["bao_cao_bo_tri"]
    out = {"id": id_, "V_mat_ti_le_tat_ca": Vm_all / max(Vt_all, 1e-12), "V_mat_ti_le_tu_the": Vm_posed / max(Vt_posed, 1e-12),
           "mat_bo_phan_bd": tt.get("mat_bo_phan"), "con_lai_duoi_50pt": tt.get("con_lai_duoi_50pt"), "vo_manh": tt.get("vo_manh"),
           "P": b.get("phat_cung_day_du"), "k_chon": b.get("cau_hinh_chon"), "giay_dat": b.get("giay_dat"), "giay_chieu": tt.get("giay_chieu"),
           "giay_tong": tt.get("giay_tong"), "danh_gia_phat": b.get("danh_gia_phat"), "con_vp_max_um": tt.get("con_vp_max_um"),
           "u5g": b.get("u5g"), "u5_cau_hinh": [{kk: c.get(kk) for kk in ("k", "P", "G_du_bao", "G_alt", "n_tren_h")} for c in (b.get("u5") or {}).get("cau_hinh", [])]}
    hd_ba = (tt.get("ban_u5b") or {}).get("hd_truoc_sau")
    if hd_ba:
        byt = collections.defaultdict(list)
        for k, v in hd_ba.items():
            if k.startswith("_") or not v: continue
            byt[type_of(k)].append(max(v))
        out["hd_ts_theo_loai"] = {l: thong_ke(v) for l, v in byt.items()}; out["hd_ts_tat_ca"] = thong_ke([x for v in byt.values() for x in v])
        out["hd_ts_tu_the"] = thong_ke([max(v) for k, v in hd_ba.items() if not k.startswith("_") and v and k in tu])
    dl = f"{DOC_LAP_BS}/{id_}.json" if id_.startswith("bs_") else f"{O}/u5v2/doc_lap/{id_}.json"
    if os.path.exists(dl):
        d = json.load(open(dl))
        for kk in ("Gc_K", "V_test", "V_test_tru_43b_duoi_luoi", "n_mat_kiem", "mat_kiem", "n_43b_duoi_luoi", "luat_truot"): out[kk] = d.get(kk)
    return out
def gia_tri(r, m):
    if r is None: return None
    try: return THUOC[m](r)
    except (KeyError, TypeError): return None
def trung_vi(xs):
    xs = [x for x in xs if x is not None and x == x]; return float(np.median(xs)) if xs else None
