import json, os
import numpy as np
from scipy.stats import wilcoxon
O = "bo_dung_chung/tang_dg"; BS = O + "/bs1208"; OUT_DIR = BS + "/ra_soat_0812"
EV = range(6511, 6521)
ARMS = {"PA-PLACE": (O + "/kq/u5_r_U5b_k08_", O + "/u5v2/doc_lap/u5_r_U5b_k08_"), "P4": (O + "/kq/u5_r_P4_k08_", O + "/u5v2/doc_lap/u5_r_P4_k08_"),
      "L3": (BS + "/kq/bs_L3_k08_", BS + "/doc_lap/bs_L3_k08_"), "L10": (BS + "/kq/bs_L10_k08_", BS + "/doc_lap/bs_L10_k08_")}
out = {}; meta = {}
for n, (kq, dl) in ARMS.items():
    rs = {}
    for s in EV:
        t = json.load(open(f"{kq}{s}/thong_tin.json")); hd_ba = t["ban_u5b"]["hd_truoc_sau"]
        vals = [max(v) for k, v in hd_ba.items() if not k.startswith("_") and v]
        nNone = sum(1 for k, v in hd_ba.items() if not k.startswith("_") and not v)
        vol = t["the_tich_truoc_sau"]; V0 = sum(a for a, b in vol.values()); VL = sum(max(a - b, 0) for a, b in vol.values())
        p = f"{dl}{s}.json"; lost = json.load(open(p))["n_mat_kiem"] if os.path.exists(p) else None
        extra = sorted(k for k in hd_ba if k not in t["tu_the"])
        rs[s] = {"HDmax": max(vals), "Vlost": 100 * VL / V0, "half": len(t["con_lai_duoi_50pt"]), "lost": lost, "mat_bd": len(t["mat_bo_phan"]), "nNone": nNone}
        b = t["bao_cao_bo_tri"]
        meta.setdefault(n, []).append({"s": s, "ban": t["ban"], "Lam": t.get("trong_so"), "dac_ta": t["dac_ta"], "pb": t["phien_ban_dac_ta"], "K": t["K"], "N1": t["N1"],
                                       "so_luong": t["so_luong"], "u5": bool(b.get("u5")), "k": b["cau_hinh_chon"], "danh_gia": b.get("danh_gia_phat"), "extra": extra, "seed": t["seed"]})
    out[n] = rs
res = {"theo_seed": out, "tom": {}, "cap": {}}
for n, rs in out.items():
    lst = [rs[s]["lost"] for s in EV]
    res["tom"][n] = {"HDmax_tv": float(np.median([rs[s]["HDmax"] for s in EV])), "Vlost_tv": float(np.median([rs[s]["Vlost"] for s in EV])),
                     "half_tong": sum(rs[s]["half"] for s in EV), "half_tv": float(np.median([rs[s]["half"] for s in EV])),
                     "lost_tong": (sum(lst) if None not in lst else f"thieu {lst.count(None)} seed"), "mat_bd_tong": sum(rs[s]["mat_bd"] for s in EV),
                     "nNone_tong": sum(rs[s]["nNone"] for s in EV)}
for a, b in [("PA-PLACE", "P4"), ("PA-PLACE", "L3"), ("PA-PLACE", "L10"), ("L3", "P4"), ("L10", "P4")]:
    for m in ("HDmax", "Vlost"):
        d = np.array([out[a][s][m] - out[b][s][m] for s in EV])
        w = wilcoxon(d, alternative="two-sided", method="exact")
        res["cap"][f"{a}-{b}|{m}"] = {"thang_A": int((d < 0).sum()), "thua_A": int((d > 0).sum()), "hoa": int((d == 0).sum()), "tv_hieu": round(float(np.median(d)), 4), "p_exact": round(float(w.pvalue), 5)}
res["meta"] = {n: {"ban": sorted(set(x["ban"] for x in v)), "Lam": [x["Lam"] for x in v][:1], "dac_ta": sorted(set(x["dac_ta"] for x in v)), "pb": sorted(set(x["pb"] for x in v)),
                   "K": sorted(set(x["K"] for x in v)), "N1": sorted(set(x["N1"] for x in v)), "so_luong": [x["so_luong"] for x in v][:1], "so_luong_giong": len(set(json.dumps(x["so_luong"], sort_keys=True) for x in v)),
                   "u5": sorted(set(x["u5"] for x in v)), "k": [x["k"] for x in v], "danh_gia": [x["danh_gia"] for x in v], "extra": v[0]["extra"]} for n, v in meta.items()}
json.dump(res, open(f"{OUT_DIR}/rs_e1.json", "w"), indent=1, ensure_ascii=False, default=str)
print(json.dumps({k: res[k] for k in ("tom", "cap")}, indent=0, ensure_ascii=False))
for n, v in res["meta"].items(): print(n, v)
for s in EV: print(s, {n: round(out[n][s]["HDmax"], 4) for n in out}, {n: out[n][s]["half"] for n in out}, {n: out[n][s]["lost"] for n in out})
