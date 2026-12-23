"""bang_e7l.py (18/12/2026) — E7 LIGHT table (GhiTruoc_E7Nhe_20261218.md §4) = bang_succhua3.py + E7 measures: HD max (mm and /h, h = 0,5 mm), topology change (voxel b0/b1,
watertight mesh), density φ of the NO-CARVE layout (Σ V of parts after projection / inner box V 3 000 cm³), discretization error (roi_rac.HD_max_mm). Secondary N* over 10 seeds:
N*_majority (≥ 4/6) and N*_S7 (monotone ≥ 5/6) — PhuLuc2: 6 seeds. NOT cross-reviewed. Original version:
bang_succhua3.py
Usage: bang_succhua3.py chinh | sobo (seed 8401–8403, no TL) | khong_tl (no TL yet).  ⇒ bang/BANG_SC.md (+ _SOBO, _KHONG_TL) and bang/KQ_SC*.json.
NO CARVE (S7): HD.max_mm ≤ 0,05 & lost_vox_pt ≤ 0,01 & n_thieu_mesh = 0 & kha_thi. Completely failed run / missing measurement ⇒ ✗. Version _r2 if the budget gate produces _r2.
MAIN: N50 = the N at which P(no carve) = 0,5 under the logistic regression P = σ(a + b·N), MLE (Newton) over ALL runs of the method (5 seeds at every level; 10 seeds at
  N ∈ {10,15,20,25} for A2, HP-R, P4, SA). 95 % CI: bootstrap over seeds (seeds resampled with replacement within each method, 2 000 times, RNG 20261218), percentiles;
  non-estimable resamples (b ≥ 0 or complete separation) are counted and dropped. If the original sample is completely separated: report N50 ∈ (highest all-✓ level, lowest all-✗ level).
SECONDARY: k/n table + Clopper–Pearson CI per (method, N); N* (≥ 3/5, 5 main seeds 8401–8405) and N*_S7 (monotone ≥ 4/5, 5 main seeds); sensitivity grid.
'CLEAN RESTART' ANALYSIS (A2, HP-R): each run has R = 4 restarts (chosen k + 3 re-PROJECTed restarts); fraction with '≥ 1 no-carve restart' by N, p̂ = fraction of
  no-carve restarts (pooled), and 1 − (1 − p̂)^R for R = 1…8 (reliability if the first clean restart is taken; assumes independence — descriptive only)."""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigid_box_jobs_ablation as S
O = S.O; MODE = sys.argv[1] if len(sys.argv) > 1 else "chinh"
LV = S.NS; S5 = S.SEEDS; HMM = 0.5; V_BOX = 3000.0; METHODS_B = S.PP if MODE == "chinh" else [m for m in S.PP if m != "tl"]
NAMES = {"a2": "A2", "hpr": "HP-R", "sa": "SA", "pa": "PA-PLACE λ0,1 (ablation)", "p4": "PLACE (P4)", "tl": "Thử–loại (TL, K = 6)", "hp": "HP (bỏ dời chỗ; ablation)", "hp0": "HP0 (bỏ dời chỗ, λ = 0; ablation)"}
GV = S.doc(S.GAN_TEP) or {"bang": {}}
def seeds(m, N):
    s = list(S5) + (S.S_THEM if (m in S.PP_THEM and N in S.NS_THEM) else [])
    return [x for x in s if x in S.KHOI1] if MODE == "sobo" else s
def khong_got(d, tau=0.05, lo=0.01):
    if not d: return False
    h = d.get("HD") or {}
    return h.get("max_mm") is not None and h["max_mm"] <= tau and d.get("lost_vox_pt") is not None and d["lost_vox_pt"] <= lo and h.get("n_thieu_mesh") == 0 and bool(d.get("kha_thi"))
def cp(k, n, a=0.05):
    if n == 0: return (0.0, 1.0)
    def cdf(x, p): return sum(math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(0, x + 1))
    def resolve(f):
        lo_, hi_ = 0.0, 1.0
        for _ in range(100):
            m_ = (lo_ + hi_) / 2
            if f(m_): lo_ = m_
            else: hi_ = m_
        return (lo_ + hi_) / 2
    return (0.0 if k == 0 else resolve(lambda p: 1 - cdf(k - 1, p) < a / 2), 1.0 if k == n else resolve(lambda p: cdf(k, p) > a / 2))
def med(x):
    x = sorted(v for v in x if v is not None)
    if not x: return None
    n = len(x); return x[n // 2] if n % 2 else (x[n // 2 - 1] + x[n // 2]) / 2
def f3(x): return "—" if x is None else f"{x:.4g}"
KQ = {}
for m in METHODS_B:
    for N in LV:
        for s in seeds(m, N):
            i = S.chon(S.id_sc(m, N, s)); d = S.doc(f"{O}/do/{i}.json"); dv = S.doc(f"{O}/do/{i}_vm.json") or {}; t = S.doc(f"{O}/kq/{i}/thong_tin.json")
            penalty_evals = (t or {}).get("bao_cao_bo_tri", {}).get("danh_gia_phat"); T = S.T_pa(N, s)
            parts_info = (d or {}).get("chi_tiet") or {}; V_after = sum((c.get("V") or [0, 0])[1] or 0 for c in parts_info.values())
            KQ[(m, N, s)] = {"id": i, "co_so": d is not None, "phi": V_after / V_BOX if d else None, "topo": ((d or {}).get("topo_vox") or {}).get("n_doi_b0_hoac_b1"),
                             "topo_mesh": ((d or {}).get("topo_mesh_kin") or {}).get("n_doi"), "roi_rac": ((d or {}).get("roi_rac") or {}).get("HD_max_mm"), "chan": bool(S.chan(m, N)), "zc": khong_got(d), "lost": (d or {}).get("lost_vox_pt"),
                             "hd": ((d or {}).get("HD") or {}).get("max_mm"), "kha_thi": (d or {}).get("kha_thi"), "n_sai_ngan": dv.get("n_sai_ngan"),
                             "r": (penalty_evals / T) if (penalty_evals and T) else None, "md5_rut": dv.get("md5_rut_cac_k"), "dem_mien": dv.get("dem_mien_gan"),
                             "nhay": {f"{tau}|{lo}": khong_got(d, tau, lo) for tau in (0.001, 0.005, 0.05) for lo in (0.0, 0.01, 0.1)}}
            KQ[(m, N, s)]["zc_ngan"] = KQ[(m, N, s)]["zc"] and KQ[(m, N, s)]["n_sai_ngan"] == 0
def logit_fit(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float); X = np.c_[np.ones_like(x), (x - 30) / 10]; w = np.zeros(2)
    if y.min() == y.max(): return None
    for _ in range(100):
        p = 1 / (1 + np.exp(-X @ w)); g = X.T @ (y - p); Hm = X.T @ (X * (p * (1 - p))[:, None])
        try: st = np.linalg.solve(Hm + 1e-12 * np.eye(2), g)
        except np.linalg.LinAlgError: return None
        w = w + st
        if np.abs(st).max() < 1e-10: break
        if np.abs(w).max() > 50: return None
    a, b = w; b_ = b / 10; a_ = a - 30 * b_
    if b_ >= 0: return None
    return {"a": a_, "b": b_, "N50": -a_ / b_}
def n50(m):
    xs, ys, sd = [], [], []
    for N in LV:
        for s in seeds(m, N): xs.append(N); ys.append(int(KQ[(m, N, s)]["zc"])); sd.append(s)
    f = logit_fit(xs, ys); out = {"n": len(xs), "fit": f}
    if f is None:
        tv = [N for N in LV if all(KQ[(m, N, s)]["zc"] for s in seeds(m, N))]; tx = [N for N in LV if not any(KQ[(m, N, s)]["zc"] for s in seeds(m, N))]
        out["khoang_tach"] = [max(tv) if tv else None, min(tx) if tx else None]; return out
    rng = np.random.default_rng(20261218); us = sorted(set(sd)); bs = []; hong = 0
    for _ in range(2000):
        pick = rng.choice(us, len(us), replace=True); X_, Y_ = [], []
        for s in pick:
            for x, y, ss in zip(xs, ys, sd):
                if ss == s: X_.append(x); Y_.append(y)
        g = logit_fit(X_, Y_)
        if g is None: hong += 1
        else: bs.append(g["N50"])
    out["CI95"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))] if bs else None; out["bootstrap_hong"] = hong; return out
def n_star(m, can, mono=False, key="zc", nh=None):
    best = None
    for N in LV:
        k = sum(1 for s in S5 if (KQ[(m, N, s)]["nhay"][nh] if nh else KQ[(m, N, s)][key])) if MODE != "sobo" else 0
        if k >= can: best = N
        elif mono: break
    return best if best is not None else f"<{LV[0]}"
L = [f"# E7 nhẹ (hộp 200×150×100 mm, 2 ngăn cố định) — {dict(chinh='BẢNG CHÍNH', sobo='SƠ BỘ (8101–8105, không TL, chỉ mô tả)', khong_tl='TRUNG GIAN (chưa TL)')[MODE]}",
     "", "> Sinh tự động từ dữ liệu gốc. **CHƯA rà soát chéo.** Ghi trước: GhiTruoc_E7Nhe_20261218.md.", ""]
N50 = {}
if MODE != "sobo":
    L += ["## Chính: N50 (logistic P(không gọt) theo N)", "", "| Phương pháp | số lượt | N50 | CI 95 % (bootstrap theo seed) | a, b | ghi chú |", "|---|---|---|---|---|---|"]
    for m in METHODS_B:
        r = n50(m); N50[m] = r; f = r["fit"]
        if f: L.append(f"| {NAMES[m]} | {r['n']} | {f['N50']:.1f} | {('[%.1f; %.1f]' % tuple(r['CI95'])) if r.get('CI95') else '—'} | {f['a']:.3f}, {f['b']:.4f} | bootstrap không ước được: {r['bootstrap_hong']} |")
        else: L.append(f"| {NAMES[m]} | {r['n']} | không ước được (tách hoàn toàn) | N50 ∈ ({r['khoang_tach'][0]}, {r['khoang_tach'][1]}) | — | |")
    L += ["", "## Phụ: N* (6 seed 8101–8106; PhuLuc2)", "", "| Phương pháp | N\\*_đa số (≥ 4/6) | N\\*_S7 (đơn điệu ≥ 5/6) | N\\* đa số kèm đúng ngăn |", "|---|---|---|---|"]
    for m in METHODS_B: L.append(f"| {NAMES[m]} | **{n_star(m, 4)}** | {n_star(m, 5, True)} | {n_star(m, 4, key='zc_ngan')} |")
L += ["", "## Đường cong đầy đủ + thước E7", "", "| N | Phương pháp | ✓/✗ theo seed | k/n | CI 95 % CP | kha_thi | %V mất (tv) | HD max tv (mm; /h) | đổi topo voxel (Σ) | φ bố trí không gọt (tv) | rời rạc hoá HD tv (mm) | Σ n_sai_ngan | r tv | ghi chú |",
      "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for N in LV:
    for m in METHODS_B:
        ss = seeds(m, N); es = [KQ[(m, N, s)] for s in ss]; k = sum(e["zc"] for e in es); n = len(es); lo_, hi_ = cp(k, n); k5 = sum(KQ[(m, N, s)]["zc"] for s in ss if s in S5)
        gc = []
        if any(e["chan"] for e in es): gc.append("bị chặn")
        if any(not e["co_so"] for e in es): gc.append(f"thiếu số đo {sum(not e['co_so'] for e in es)} (✗)")
        if any(e["id"].endswith("_r2") for e in es): gc.append(f"_r2 ×{sum(e['id'].endswith('_r2') for e in es)}")
        hdm = med([e['hd'] for e in es])
        L.append(f"| {N} | {NAMES[m]} | {' '.join('✓' if e['zc'] else ('·' if not e['co_so'] else '✗') for e in es)} | {k}/{n} | [{lo_:.2f}; {hi_:.2f}] | "
                 f"{sum(1 for e in es if e['kha_thi'])}/{n} | {f3(med([e['lost'] for e in es]))} | {f3(hdm)}; {f3(hdm / HMM if hdm is not None else None)} | {sum(e['topo'] or 0 for e in es)} | "
                 f"{f3(med([e['phi'] for e in es if e['zc']]))} | {f3(med([e['roi_rac'] for e in es]))} | {sum(e['n_sai_ngan'] or 0 for e in es)} | {f3(med([e['r'] for e in es]))} | {'; '.join(gc)} |")
ks = [f"{tau}|{lo}" for tau in (0.001, 0.005, 0.05) for lo in (0.0, 0.01, 0.1)]
L += ["", "## Lưới độ nhạy (số lượt không gọt; τ mm | ngưỡng lost %)", "", "| N | Phương pháp | " + " | ".join(ks) + " |", "|---|---|" + "---|" * len(ks)]
for N in LV:
    for m in METHODS_B: L.append(f"| {N} | {NAMES[m]} | " + " | ".join(str(sum(KQ[(m, N, s)]["nhay"][x] for s in seeds(m, N))) for x in ks) + " |")

RS = {}
if MODE == "chinh":
    L += ["", "## Phân tích lấy restart sạch (A2, HP-R; R = 4 restart mỗi lượt)", "", "| N | Phương pháp | lượt có ≥ 1 restart sạch / lượt | k chọn sạch | p̂ restart sạch (gộp) | 1−(1−p̂)^R, R = 1, 2, 4, 8 |", "|---|---|---|---|---|---|"]
    for m in ("a2", "hpr"):
        for N in LV:
            co, chosen_s, n_best, n_clean, n_l = 0, 0, 0, 0, 0
            for s in seeds(m, N):
                i = KQ[(m, N, s)]["id"]; ck = S.doc(f"{O}/kq/{i}/tu_the_cac_k.json")
                if not ck: continue
                zs = [KQ[(m, N, s)]["zc"]]
                for k in ck["cac_k"]:
                    if int(k) == int(ck["cau_hinh_chon"]): continue
                    d = S.doc(f"{O}/do/rp_{i}_k{k}.json"); zs.append(khong_got(d))
                n_l += 1; co += any(zs); chosen_s += zs[0]; n_best += len(zs); n_clean += sum(zs)
            p = n_clean / n_best if n_best else None; RS[f"{m}|{N}"] = {"n": n_l, "co_restart_sach": co, "chon_sach": chosen_s, "p": p}
            L.append(f"| {N} | {NAMES[m]} | {co}/{n_l} | {chosen_s}/{n_l} | {f3(p)} | " + (", ".join(f"{1 - (1 - p) ** R_:.3f}" for R_ in (1, 2, 4, 8)) if p is not None else "—") + " |")
TV = {}; loi = []
for N in LV:
    for s in sorted(set(S5 + S.S_THEM)):
        md = {m: tuple(KQ[(m, N, s)]["md5_rut"] or []) for m in METHODS_B if (m, N, s) in KQ and KQ[(m, N, s)]["md5_rut"]}
        dm = {m: json.dumps(KQ[(m, N, s)]["dem_mien"], sort_keys=True) for m in METHODS_B if (m, N, s) in KQ and KQ[(m, N, s)]["dem_mien"]}
        if not md: continue
        TV[f"{N}_{s}"] = {"md5_rut_trung": len(set(md.values())) <= 1, "gan_ngan_trung": len(set(dm.values())) <= 1}
        if not TV[f"{N}_{s}"]["md5_rut_trung"] or not TV[f"{N}_{s}"]["gan_ngan_trung"]: loi.append(f"N{N} s{s}")
L += ["", "## Toàn vẹn", "", f"- md5_rut và đếm gán ngăn trùng giữa nhánh ở mọi (N, seed): {not loi} {loi[:10]}", f"- Bảng gán: GAN_VUA.json md5 {S.GAN_MD5}; chứng nhận: dau/CHUNG_NHAN_OK"]
os.makedirs(f"{O}/bang", exist_ok=True); ten = {"chinh": "BANG_SC", "sobo": "BANG_SC_SOBO", "khong_tl": "BANG_SC_KHONG_TL"}[MODE]
open(f"{O}/bang/{ten}.md", "w").write("\n".join(L) + "\n")
json.dump({"mode": MODE, "kq": {f"{m}|{N}|{s}": v for (m, N, s), v in KQ.items()}, "N50": N50, "restart": RS, "toan_ven": TV,
           "N_sao": {m: {"da_so_4of6": n_star(m, 4), "s7_5of6": n_star(m, 5, True)} for m in METHODS_B} if MODE != "sobo" else None},
          open(f"{O}/bang/KQ_{ten[5:] if MODE != 'chinh' else 'SC'}.json", "w"), ensure_ascii=False, indent=1, default=str)
print("ghi", f"{O}/bang/{ten}.md")
