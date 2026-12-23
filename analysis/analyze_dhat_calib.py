"""phan_tich_e2a.py (08/12/2026) — E2(a) calibration of the proxy D̂ (NOT YET cross-reviewed; numbers for review only, not for decisions).
Source: BS/kq/bs_e2_*/thong_tin_dubao.json (u5g/v123u5d --predict_only). HD_q = max(hd_truoc_sau_nguon[q]) of the source run (two-sided Hausdorff
between the builder's before/after-projection meshes). Parts: every part in tu_the (large + small); ER, membrane, dependent regions are NOT included (not in bo_phan).
Parts without HD (lost mesh or missing key) ⇒ counted separately, excluded from Spearman. Plant cell: parts unchanged by projection have HD = 0 by construction (kept).
Sample sets: "M4096" (4096 fixed surface samples per part, per the advisor — MAIN); "goc" (1024 small / full surface large = the D̂ the method uses — SECONDARY).
Advisor's measures: Spearman(D̂, HD) overall and by m_active ∈ {1, 2, ≥3}; fraction of parts with HD > D̂ + h, and among them % with m_active ≥ 2.
Also recorded: Spearman on parts with D̂ > 0; counts by argmax partner type. Output: BS/phan_tich/e2a.json, e2a.md, e2a_bo_phan.csv (for Fig. 7 / script B1)."""
import os, json, glob, csv, collections
import numpy as np
O = "bo_dung_chung/tang_dg"; BS = os.environ.get("BS", O + "/bs1208"); OUT_DIR = BS + "/phan_tich"
try:
    from scipy.stats import spearmanr
except Exception: spearmanr = None
def _rank(a):
    a = np.asarray(a, float); o = np.argsort(a, kind="mergesort"); r = np.empty(len(a)); i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and a[o[j + 1]] == a[o[i]]: j += 1
        r[o[i:j + 1]] = (i + j) / 2.0; i = j + 1
    return r
def spearman(x, y):
    if len(x) < 3: return None
    if spearmanr is not None:
        r = spearmanr(x, y); return {"rho": float(r[0]), "p": float(r[1]), "n": len(x)}
    return {"rho": float(np.corrcoef(_rank(x), _rank(y))[0, 1]), "p": None, "n": len(x)}
def nhan(id_):
    p = id_.split("_")
    if p[2] == "tv": return "TV-real", {"u5ktt": "PA-PLACE+F", "td": "PLACE"}[p[3]], int(p[4])
    return {"k08": "K08", "D5": "D5"}[p[3]], {"U5b": "PA-PLACE", "P4": "P4"}[p[2]], int(p[4])
import sys as _sys; _sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gate_tolerance as DS
def gate_pass(d):
    if d["cong"].get("co_log_u5"): return DS.gate_load_pose(d)[0]
    cg = d["cong"]; return bool(cg.get("D_goc_trung_du_bao_gc")) and bool(cg.get("G_goc_trung_du_bao_gc")) and DS.p_load(cg["P_dung"], cg["P_luu"])
def chay():
    rows, cong_truot = [], []
    for f in sorted(glob.glob(f"{BS}/kq/bs_e2_*/thong_tin_dubao.json")):
        id_ = os.path.basename(os.path.dirname(f)); d = json.load(open(f)); nh, pp, sd = nhan(id_); h = d["h1"]; hd = d.get("hd_truoc_sau_nguon") or {}
        if not gate_pass(d): cong_truot.append(id_); continue
        for bo, kq in d["ket_qua"].items():
            for ten, (Dh, ma, lt) in kq["bo_phan"].items():
                v = hd.get(ten); H_ = max(v) if v else None
                rows.append({"nhom": nh, "phuong_phap": pp, "seed": sd, "bo_mau": bo, "ten": ten, "loai": d["loai"].get(ten), "D_hat": Dh,
                             "m_active": ma, "loai_doi_tac": lt, "HD": H_, "h": h})
    os.makedirs(OUT_DIR, exist_ok=True)
    if rows:
        with open(f"{OUT_DIR}/e2a_bo_phan.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    G = collections.defaultdict(list)
    for x in rows: G[(x["nhom"], x["phuong_phap"], x["bo_mau"])].append(x)
    KQ = {"trang_thai": "CHƯA rà soát chéo", "cong_truot": cong_truot, "nhom": {}}
    for (nh, pp, bo), ds in sorted(G.items()):
        co = [x for x in ds if x["HD"] is not None]; h = ds[0]["h"]
        def sp(sel):
            s_ = [x for x in co if sel(x)]; return spearman([x["D_hat"] for x in s_], [x["HD"] for x in s_])
        vuot = [x for x in co if x["HD"] > x["D_hat"] + h]
        KQ["nhom"][f"{nh}|{pp}|{bo}"] = {
            "n_bo_phan": len(ds), "n_co_HD": len(co), "n_khong_HD": len(ds) - len(co), "h": h, "seed": sorted(set(x["seed"] for x in ds)),
            "spearman_tong": sp(lambda x: True), "spearman_D_duong": sp(lambda x: x["D_hat"] > 0),
            "spearman_m1": sp(lambda x: x["m_active"] == 1), "spearman_m2": sp(lambda x: x["m_active"] == 2), "spearman_m_ge3": sp(lambda x: x["m_active"] >= 3),
            "n_theo_m": {"0": sum(x["m_active"] == 0 for x in co), "1": sum(x["m_active"] == 1 for x in co), "2": sum(x["m_active"] == 2 for x in co), ">=3": sum(x["m_active"] >= 3 for x in co)},
            "n_HD_vuot_D_cong_h": len(vuot), "ti_le_HD_vuot_D_cong_h": len(vuot) / max(len(co), 1),
            "ti_le_m_ge2_trong_so_vuot": (sum(x["m_active"] >= 2 for x in vuot) / len(vuot)) if vuot else None,
            "doi_tac_argmax": dict(collections.Counter(x["loai_doi_tac"] or "-" for x in co)),
            "doi_tac_argmax_khi_vuot": dict(collections.Counter(x["loai_doi_tac"] or "-" for x in vuot))}
    json.dump(KQ, open(f"{OUT_DIR}/e2a.json", "w"), indent=1, ensure_ascii=False)
    f4 = lambda s: "–" if not s else f"{s['rho']:.3f} (n={s['n']})"
    pc = lambda v: "–" if v is None else f"{100 * v:.1f} %"
    L = ["# E2(a) calibration D̂ — CHƯA rà soát chéo", "", f"Lượt có cổng trượt (đã loại): {cong_truot or 'không'}", "",
         "| nhóm | phương pháp | bộ mẫu | n có HD | ρ tổng | ρ D̂>0 | ρ m=1 | ρ m=2 | ρ m≥3 | HD > D̂+h | trong đó m≥2 |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, r in KQ["nhom"].items():
        nh, pp, bo = k.split("|")
        L.append(f"| {nh} | {pp} | {bo} | {r['n_co_HD']} | {f4(r['spearman_tong'])} | {f4(r['spearman_D_duong'])} | {f4(r['spearman_m1'])} | {f4(r['spearman_m2'])} | "
                 f"{f4(r['spearman_m_ge3'])} | {pc(r['ti_le_HD_vuot_D_cong_h'])} ({r['n_HD_vuot_D_cong_h']}) | {pc(r['ti_le_m_ge2_trong_so_vuot'])} |")
    open(f"{OUT_DIR}/e2a.md", "w").write("\n".join(L) + "\n"); print("\n".join(L))
if __name__ == "__main__": chay()
