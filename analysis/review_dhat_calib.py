import json, glob, os, hashlib, collections
import numpy as np
from scipy.stats import spearmanr, kendalltau
O = "bo_dung_chung/tang_dg"; BS = O + "/bs1208"; OUT_DIR = BS + "/ra_soat_0812"
out = {}; rows = []; kiem = collections.Counter(); lech = []
for f in sorted(glob.glob(f"{BS}/kq/bs_e2_*/thong_tin_dubao.json")):
    id_ = os.path.basename(os.path.dirname(f)); d = json.load(open(f)); p = id_.split("_")
    if p[2] == "tv": grp, mth, sd = "TV", {"u5ktt": "PA-PLACE+F", "td": "PLACE"}[p[3]], int(p[4])
    else: grp, mth, sd = p[3], {"U5b": "PA-PLACE", "P4": "P4"}[p[2]], int(p[4])
    src_p = d["tu_the_tu"]; raw = open(src_p, "rb").read(); src = json.loads(raw)
    kiem["md5_ok"] += hashlib.md5(raw).hexdigest() == d["md5_tu_the_tu"]
    kiem["seed_ok"] += (src["seed"] == sd == d["seed"])
    kiem["knap_ok"] += int(d["k_nap"]) == int(src["bao_cao_bo_tri"]["cau_hinh_chon"])
    hd_src = (src.get("ban_u5b") or {}).get("hd_truoc_sau") or {}
    kiem["hd_copy_ok"] += (d["hd_truoc_sau_nguon"] == hd_src)
    cg = d["cong"]; lech.append(abs(cg["P_dung"] - cg["P_luu"]) / abs(cg["P_luu"]))
    kiem["M4096"] += (d["ket_qua"]["M4096"]["M_nho"] == 4096 and d["ket_qua"]["M4096"]["M_lon"] == 4096)
    bp = d["ket_qua"]["M4096"]["bo_phan"]; tu = set(src["tu_the"])
    kiem["bp_eq_tuthe"] += set(bp) == tu
    kiem["ER_in_bp"] += ("luoi_noi_chat" in bp)
    n2 = None
    if grp == "TV":
        nh = {"PA-PLACE+F": "u5ktt", "PLACE": "td"}[mth]; n2 = json.load(open(f"{O}/kq/u5_tv_c_real_{nh}_{sd}/n2.json"))["bo_phan"]
    for q, (Dh, ma, lt) in bp.items():
        v = hd_src.get(q); HD = max(v) if v else None; HDn2 = None
        if n2 is not None and q in n2 and n2[q]["hd"] is not None: HDn2 = max(n2[q]["hd"])
        if HD is not None and HDn2 is not None: kiem["n2_vs_bd_maxlech"] = max(kiem.get("n2_vs_bd_maxlech", 0), round(abs(HD - HDn2) * 1e6))
        rows.append(dict(g=grp, m=mth, s=sd, q=q, loai=d["loai"].get(q), D=Dh, ma=ma, lt=lt, HD=HD, HDn2=HDn2, h=d["h1"],
                         Dgoc=d["ket_qua"]["goc"]["bo_phan"][q][0]))
out["kiem"] = dict(kiem); out["kiem"]["lech_P_max"] = max(lech); out["kiem"]["n_luot"] = len(lech)
def sp(x, y):
    if len(x) < 3: return None
    return round(float(spearmanr(x, y)[0]), 3)
def thongke(rs, key):
    co = [r for r in rs if r[key] is not None]
    D = np.array([r["D"] for r in co]); H = np.array([r[key] for r in co]); M = np.array([r["ma"] for r in co]); h = co[0]["h"]
    vu = H > D + h
    res = {"n": len(co), "n_thieu": len(rs) - len(co), "rho": sp(D, H), "tau": round(float(kendalltau(D, H)[0]), 3),
           "rho_m1": sp(D[M == 1], H[M == 1]), "n_m1": int((M == 1).sum()), "rho_m2": sp(D[M == 2], H[M == 2]), "n_m2": int((M == 2).sum()),
           "rho_m3": sp(D[M >= 3], H[M >= 3]), "n_m3": int((M >= 3).sum()), "n_m0": int((M == 0).sum()),
           "n_vuot": int(vu.sum()), "pt_vuot": round(100 * vu.mean(), 2), "pt_m2_trong_vuot": round(100 * (M[vu] >= 2).mean(), 1) if vu.any() else None,
           "pt_D0": round(100 * (D == 0).mean(), 1), "pt_H0": round(100 * (H == 0).mean(), 1), "pt_H_lt_h": round(100 * (H < h).mean(), 1),
           "HD_q": [round(float(x), 4) for x in np.percentile(H, [25, 50, 75, 95, 100])], "D_q": [round(float(x), 4) for x in np.percentile(D, [25, 50, 75, 95, 100])],
           "n_HD_distinct": int(len(np.unique(H))), "rho_D_gt0": sp(D[D > 0], H[D > 0]), "rho_H_gt_h": sp(D[H > h], H[H > h]), "n_H_gt_h": int((H > h).sum()),
           "rho_H_le_h": sp(D[H <= h], H[H <= h]), "rho_m0_excl": sp(D[M > 0], H[M > 0])}

    L = collections.defaultdict(list)
    for r in co: L[r["loai"]].append(r)
    wl = [(len(v), sp([r["D"] for r in v], [r[key] for r in v])) for v in L.values() if len(v) >= 20]
    wl = [(n, x) for n, x in wl if x is not None and x == x]
    res["rho_trong_loai_tb_trong_so"] = round(sum(n * x for n, x in wl) / sum(n for n, _ in wl), 3) if wl else None
    res["loai_lon_nhat"] = sorted(((k, len(v)) for k, v in L.items()), key=lambda t: -t[1])[:4]

    res["rho_theo_seed"] = [sp([r["D"] for r in co if r["s"] == s], [r[key] for r in co if r["s"] == s]) for s in sorted(set(r["s"] for r in co))]
    return res
G = collections.defaultdict(list)
for r in rows: G[(r["g"], r["m"])].append(r)
out["chinh"] = {f"{g}|{m}": thongke(v, "HD") for (g, m), v in sorted(G.items())}

for (g, m), v in G.items():
    if g != "TV": continue
    for r in v: r["HDfull"] = r["HD"] if r["HD"] is not None else r["HDn2"]
    out[f"TV_day_du|{m}"] = thongke(v, "HDfull")
    miss = [r for r in v if r["HD"] is None]; out[f"TV_thieu_khoa|{m}"] = {"n": len(miss), "HDn2_0": sum(r["HDn2"] == 0 for r in miss), "HDn2_None": sum(r["HDn2"] is None for r in miss),
        "D0": sum(r["D"] == 0 for r in miss), "m0": sum(r["ma"] == 0 for r in miss), "D_max": max(r["D"] for r in miss), "D_gt_h": sum(r["D"] > r["h"] for r in miss)}

for g in ("D5", "k08", "TV"):
    a = [r for r in G[(g, "PA-PLACE" if g != "TV" else "PA-PLACE+F")] if r["HD"] is not None]; b = [r for r in G[(g, "P4" if g != "TV" else "PLACE")] if r["HD"] is not None]
    hi = np.percentile([r["HD"] for r in a], 95); bb = [r for r in b if r["HD"] <= hi]
    out[f"han_che_mien|{g}"] = {"HD_p95_PAPLACE": round(float(hi), 4), "n_P4_trong_mien": len(bb), "rho_P4_trong_mien": sp([r["D"] for r in bb], [r["HD"] for r in bb]),
        "rho_P4_HD_le_h": sp([r["D"] for r in b if r["HD"] <= r["h"]], [r["HD"] for r in b if r["HD"] <= r["h"]])}

    rng = np.random.default_rng(0); ha = np.array([r["HD"] for r in a]); edges = np.unique(np.percentile(ha, np.linspace(0, 100, 21)))
    hb = np.array([r["HD"] for r in b]); Db = np.array([r["D"] for r in b]); idx = []
    for lo_, hi_ in zip(edges[:-1], edges[1:]):
        na = int(((ha >= lo_) & (ha <= hi_)).sum()); cand = np.where((hb >= lo_) & (hb <= hi_))[0]
        if len(cand): idx += list(rng.choice(cand, min(na, len(cand)), replace=len(cand) < na))
    idx = np.array(idx); out[f"han_che_mien|{g}"]["rho_P4_ghep_phan_bo_HD"] = sp(Db[idx], hb[idx]); out[f"han_che_mien|{g}"]["n_ghep"] = len(idx)
os.makedirs(OUT_DIR, exist_ok=True); json.dump(out, open(f"{OUT_DIR}/rs_e2a.json", "w"), indent=1, ensure_ascii=False, default=str)
print(json.dumps(out, ensure_ascii=False, default=str, indent=0))
