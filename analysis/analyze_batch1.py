"""phan_tich_bs.py (08/12/2026) — automatic table for E1, E6e, K10, E6f-1 (animal cell, seeds 6511–6520). NOT YET cross-reviewed: for review only.
Measures taken verbatim from thuoc_bs.py (phan_tich_rong.THUOC + the lines of phan_tich_doc_lap_u5.mot): HD_max_tat_ca, Vmat_tat_ca_pt,
con_lai_duoi_50pt; number of lost parts: n_mat_kiem (checker v3) if scored, otherwise left blank (NOT replaced by the builder's number).
Statistics (to be replaced by the advisor's B2 script when available): median, IQR, win/loss/tie per seed (smaller A = A wins), two-sided Wilcoxon
(zero_method="wilcox", as in phan_tich_u5c), bootstrap 95 % CI of the median paired difference (10 000 resamples, seed 20261208).
A1/A2 rule (advisor, E1): A1 if PA-PLACE has lower HD max than a1-rowtype (tuned) on ≥ 8/10 seeds AND Wilcoxon p < 0,05; otherwise A2.
Batch 0 run names (MUST match tao_viec of Batch 0): bs_L3_k08_, bs_L10_k08_, bs_pr_k08_, bs_k10_{U5b,P4,P8}_. Output: BS/phan_tich/bs.json, bs.md"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import measures_batch1 as TB
EVAL = list(range(6511, 6521)); OUT_DIR = TB.BS + "/phan_tich"
NHANH = {
    "PA-PLACE K08": "u5_r_U5b_k08_", "P4 K08": "u5_r_P4_k08_", "P8 K08": "u5_r_P8_k08_",
    "a1-rowtype K08": "bs_a1rt_k08_", "maxpen K08": "bs_mp_k08_", "L3 K08": "bs_L3_k08_", "L10 K08": "bs_L10_k08_", "pa-penrank K08": "bs_pr_k08_",
    "PA-PLACE K08 rút cố định": "bs_fd_U5b_k08_", "P4 K08 rút cố định": "bs_fd_P4_k08_", "P8 K08 rút cố định": "bs_fd_P8_k08_",
    "PA-PLACE D5": "u5_r_U5b_D5_", "P4 D5": "u5_r_P4_D5_", "P8 D5": "u5_r_P8_D5_",
    "PA-PLACE K10": "bs_k10_U5b_", "P4 K10": "bs_k10_P4_", "P8 K10": "bs_k10_P8_",
    "PLACE-infl K08": "bs_inf_k08_", "PLACE-infl D5": "bs_inf_D5_", "PLACE-infl K10": "bs_inf_k10_"}
CAP = [("E1", "PA-PLACE K08", b) for b in ("a1-rowtype K08", "maxpen K08", "L3 K08", "L10 K08", "pa-penrank K08")] + \
      [("E6e", "PA-PLACE K08 rút cố định", "P4 K08 rút cố định"), ("E6e", "PA-PLACE K08 rút cố định", "P8 K08 rút cố định"),
       ("E6e", "PA-PLACE K08 rút cố định", "PA-PLACE K08"), ("E6e", "P4 K08 rút cố định", "P4 K08"), ("E6e", "P8 K08 rút cố định", "P8 K08")] + \
      [("K10", "PA-PLACE K10", b) for b in ("P4 K10", "P8 K10", "PLACE-infl K10")] + \
      [("infl", f"PA-PLACE {o}", f"PLACE-infl {o}") for o in ("K08", "D5", "K10")] + [("infl", f"PLACE-infl {o}", f"P4 {o}") for o in ("K08", "D5", "K10")]
THUOC = ["HD_max_tat_ca", "Vmat_tat_ca_pt", "con_lai_duoi_50pt", "n_mat_kiem", "HD_tu_p95", "giay_dat", "giay_tong"]
def bootstrap_ci(d, n=10000, hat=20261208):
    if len(d) < 2: return None
    rg = np.random.default_rng(hat); d = np.asarray(d, float); m = np.median(d[rg.integers(0, len(d), (n, len(d)))], axis=1)
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]
def tk(xs):
    xs = [x for x in xs if x is not None and x == x]
    if not xs: return None
    a = np.asarray(xs, float); return {"n": len(a), "tv": float(np.median(a)), "q1": float(np.percentile(a, 25)), "q3": float(np.percentile(a, 75))}
def chay():
    RECORDS = {ten: {s: TB.record(tt + str(s)) for s in EVAL} for ten, tt in NHANH.items()}
    out = {"trang_thai": "CHƯA rà soát chéo", "nhanh": {}, "cap": {}, "quyet_dinh_E1": None}
    for ten, rs in RECORDS.items():
        co = {s: r for s, r in rs.items() if r is not None}
        out["nhanh"][ten] = {"seed_co": sorted(co), **{m: tk([TB.gia_tri(r, m) for r in co.values()]) for m in THUOC},
                             "danh_gia_phat": sorted(set(r.get("danh_gia_phat") for r in co.values() if r.get("danh_gia_phat") is not None))[:3]}
    for nhom, a, b in CAP:
        A, B = RECORDS[a], RECORDS[b]; ss = [s for s in EVAL if A[s] is not None and B[s] is not None]; res = {}
        for m in THUOC:
            pr = [(TB.gia_tri(A[s], m), TB.gia_tri(B[s], m)) for s in ss]; pr = [(x, y) for x, y in pr if x is not None and y is not None]
            if not pr: continue
            d = np.array([x - y for x, y in pr], float); p = None
            if TB.wilcoxon is not None and np.any(np.abs(d) > 1e-12):
                try: p = float(TB.wilcoxon(d, zero_method="wilcox", alternative="two-sided").pvalue)
                except Exception: p = None
            res[m] = {"n": len(pr), "tv_A": float(np.median([x for x, _ in pr])), "tv_B": float(np.median([y for _, y in pr])),
                      "thang_A": int((d < -1e-9).sum()), "thua_A": int((d > 1e-9).sum()), "hoa": int((np.abs(d) <= 1e-9).sum()),
                      "tv_hieu": float(np.median(d)), "ci95_tv_hieu": bootstrap_ci(d), "p_wilcoxon": p}
        out["cap"][f"{nhom}|{a}|{b}"] = {"seed": ss, "thuoc": res}
    e = out["cap"].get("E1|PA-PLACE K08|a1-rowtype K08", {}).get("thuoc", {}).get("HD_max_tat_ca")
    if e and e["n"] == 10:
        a1 = e["thang_A"] >= 8 and e["p_wilcoxon"] is not None and e["p_wilcoxon"] < 0.05
        out["quyet_dinh_E1"] = {"chon": "A1" if a1 else "A2", "thang_PA_PLACE": e["thang_A"], "p": e["p_wilcoxon"], "trang_thai": "CHƯA rà soát chéo — không dùng để quyết định trước khi rà"}
    os.makedirs(OUT_DIR, exist_ok=True); json.dump(out, open(f"{OUT_DIR}/bs.json", "w"), indent=1, ensure_ascii=False)
    f4 = lambda x: "–" if x is None else f"{x:.4g}"
    L = ["# Bảng tự động Đợt 0 + 1 (động vật) — CHƯA rà soát chéo", "", f"Quyết định E1 (quy tắc của thầy): {out['quyet_dinh_E1']}", "",
         "| nhánh | seed có | HD max tv [IQR] | %V mất tv | <50 % (tv) | mất (bộ kiểm, tv) |", "|---|---|---|---|---|---|"]
    for ten, r in out["nhanh"].items():
        h = r["HD_max_tat_ca"]; v = r["Vmat_tat_ca_pt"]; c = r["con_lai_duoi_50pt"]; mk = r["n_mat_kiem"]
        hs = "–" if not h else "%.4g [%.3g, %.3g]" % (h["tv"], h["q1"], h["q3"]); g_ = lambda z: "–" if not z else f4(z["tv"])
        L.append(f"| {ten} | {len(r['seed_co'])} | {hs} | {g_(v)} | {g_(c)} | {g_(mk)} |")
    L += ["", "| nhóm | A | B | thước | n | tv A | tv B | A thắng/thua/hoà | tv hiệu [CI95] | p |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k, v in out["cap"].items():
        nhom, a, b = k.split("|")
        for m in ("HD_max_tat_ca", "Vmat_tat_ca_pt"):
            x = v["thuoc"].get(m)
            if x: L.append(f"| {nhom} | {a} | {b} | {m} | {x['n']} | {f4(x['tv_A'])} | {f4(x['tv_B'])} | {x['thang_A']}/{x['thua_A']}/{x['hoa']} | {f4(x['tv_hieu'])} {x['ci95_tv_hieu']} | {f4(x['p_wilcoxon'])} |")
    open(f"{OUT_DIR}/bs.md", "w").write("\n".join(L) + "\n"); print("\n".join(L[:12]))
if __name__ == "__main__": chay()
