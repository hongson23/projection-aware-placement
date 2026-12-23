"""ketqua_haipha.py (13/12/2026) — builds ALL result tables of the TWO-PHASE program per the frozen pre-registration
GhiTruoc_HaiPha_DayDu_FINAL_20261212.md (6bfe0043) + PhuLuc1 (f8ec693a) + PhuLuc2 (3619702c). READ-ONLY; CPU (nice 19, cores 24–31).
Measures = definitions of bang_hp.py (b2735d0b) + hp.py (10f91102), extended with: Ĝ, rule violations (raw doc_lap / repaired doc_lap_sb),
time, r, TV-real (n2.json), S3, S-λ, S5, S6, S7 (+Clopper–Pearson, McNemar), S4t (+pose reproducibility check), convergence data.
Statistics (§6): win/loss/tie (tie |d| ≤ 1e-9·max(|a|,|b|) or both 0); exact two-sided Wilcoxon, tied pairs DROPPED, mid-ranks,
exact sign permutation; 95 % CI by percentile bootstrap of the median paired ratio (10 000 resamples, RNG 20261212 RESET for each comparison;
if any value ≤ 0 ⇒ use the difference). Output: hp/ketqua/KETQUA_HP.json + BANG_HP.md + HOI_TU.json. Status: NOT YET cross-reviewed."""
import json, os, sys, math, ast, itertools, statistics as st, importlib.util, hashlib
import numpy as np
from scipy.stats import beta as _beta, binom
sys.argv = [sys.argv[0], "khong"]
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
spec = importlib.util.spec_from_file_location("hp", "bo_dung_chung/tang_dg/bs1208/hp/ma/hp.py"); hp = importlib.util.module_from_spec(spec); spec.loader.exec_module(hp)
TG, E, L0, L00, O = hp.TG, hp.E, hp.L0, hp.L00, hp.O
OUT = f"{O}/ketqua"; os.makedirs(OUT, exist_ok=True)
doc = hp.doc; chon = hp.chon; INF = float("inf")
def tt(d): return doc(f"{d}/thong_tin.json")
def ch(t):
    u = (t or {}).get("bao_cao_bo_tri", {}).get("u5")
    if not u: return None
    c = u["cau_hinh"]; return ast.literal_eval(c) if isinstance(c, str) else c
LAM = doc(f"{O}/dau/LAMBDA_HP.json"); assert LAM["Ed"] == 1.0
GHI = []

def hoa(a, b): return (a == 0 and b == 0) or a == b or (math.isfinite(a) and math.isfinite(b) and abs(a - b) <= 1e-9 * max(abs(a), abs(b)))
def wilcoxon_exact(pairs):
    d = []
    for a, b in pairs:
        if hoa(a, b): continue
        x = a - b if (math.isfinite(a) and math.isfinite(b)) else (1e300 if not math.isfinite(a) else -1e300)
        d.append(x)
    n = len(d)
    if n == 0: return 1.0, 0
    a_ = sorted(range(n), key=lambda j: abs(d[j])); rk = [0.0] * n; j = 0
    while j < n:
        k = j
        while k + 1 < n and abs(abs(d[a_[k + 1]]) - abs(d[a_[j]])) <= 1e-12 * max(abs(d[a_[j]]), 1e-300): k += 1
        for m in range(j, k + 1): rk[a_[m]] = (j + k) / 2 + 1
        j = k + 1
    Wp = sum(r for r, x in zip(rk, d) if x > 0); tot = sum(rk); c = abs(Wp - tot / 2); ext = 0
    for sg in itertools.product((0, 1), repeat=n):
        w = sum(r for r, s_ in zip(rk, sg) if s_)
        if abs(w - tot / 2) >= c - 1e-9: ext += 1
    return ext / 2 ** n, n
def ci_median(a, b):
    a, b = np.array(a, float), np.array(b, float)
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))): return None
    if np.any(b <= 0) or np.any(a <= 0): x = a - b; ten = "hieu"
    else: x = a / b; ten = "ti_so"
    rng = np.random.default_rng(20261212)
    bs = [np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(10000)]
    return {"loai": ten, "tv": float(np.median(x)), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]}
def so(A, B, m, larger_better=False):
    p = [(x[m], y[m]) for x, y in zip(A, B) if x and y and x.get(m) is not None and y.get(m) is not None]
    if not p: return None
    if larger_better: p = [(-x, -y) for x, y in p]
    w = sum(1 for x, y in p if not hoa(x, y) and x < y); l = sum(1 for x, y in p if not hoa(x, y) and x > y); h = len(p) - w - l
    pv, nn = wilcoxon_exact(p)
    a, b = [x for x, _ in p], [y for _, y in p]
    if larger_better: a, b = [-x for x in a], [-y for y in b]
    return {"n": len(p), "w": w, "l": l, "h": h, "p": pv, "n_bo": len(p) - nn, "ci": ci_median(a, b)}
def tv(v):
    v = [x for x in v if x is not None]
    if not v: return None
    v = sorted(v); n = len(v); return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2

def doclap(ten, source_raw, source_sb):
    r = None; s = None
    for p in source_raw:
        r = doc(f"{p}/{ten}.json")
        if r: break
    for p in source_sb:
        s = doc(f"{p}/{ten}.json")
        if s: break
    return r, s
INDEP_RAW_NEW = [f"{O}/doc_lap"]; INDEP_SB_NEW = [f"{O}/doc_lap_sb"]
DL_RAW_OLD = [f"{TG}/u5v2/doc_lap", f"{TG}/bs1208/doc_lap"]
DL_SB_OLD = [f"{TG}/bs1208/doc_lap_sb_k08goc", f"{TG}/bs1208/phan_tich/bo_sung_1210/doc_lap_sb_p8k08/doc_lap_sb", f"{TG}/bs1208/doc_lap_sb"]
def m_cell(d, dl=None, G_outside=None, T=None):
    t = tt(d)
    if t is None: return None
    h = {k: max(v) for k, v in t["ban_u5b"]["hd_truoc_sau"].items() if not k.startswith("_") and v}
    vol = t["the_tich_truoc_sau"]; b = t["bao_cao_bo_tri"]; hp95 = [v for k, v in h.items() if k != "luoi_noi_chat"]
    k = int(b["cau_hinh_chon"]); c = ch(t); u = b.get("u5") or {}
    G = (c[k].get("G_du_bao") if c else None)
    if G is None and G_outside is not None: G = G_outside
    out = {"dir": d, "lost": 100 * sum(max(a - c_, 0) for a, c_ in vol.values()) / sum(a for a, c_ in vol.values()), "HD": max(h.values()), "HD_ER": h.get("luoi_noi_chat"),
           "HDp95": float(np.percentile(hp95, 95)), "u50": len(t.get("con_lai_duoi_50pt") or []), "mat": len(t.get("mat_bo_phan") or []),
           "phi": (t.get("ti_le_chiem") or {}).get("chiem"), "P": b["phat_cung_day_du"], "G": G, "dgp": b["danh_gia_phat"], "k": k,
           "vp_con": t.get("diem_vi_pham_con_lai"), "vp_con_um": t.get("con_vp_max_um"), "kha_thi": t.get("kha_thi"),
           "t_dat": b.get("giay_dat"), "t_xep": u.get("giay_du_bao"), "t_chieu": t.get("giay_chieu"), "t_tong": t.get("giay_tong")}
    if T: out["r"] = b["danh_gia_phat"] / T
    if dl:
        r, s = dl
        out["R_tho"] = r.get("V_test_tru_43b_duoi_luoi") if r else None; out["Gc"] = r.get("Gc_K") if r else None
        out["R_sb"] = s.get("V_test_tru_43b_duoi_luoi") if s else None; out["Gc_sb"] = s.get("Gc_K") if s else None
    return out
def m_ed(base, i, G_outside=None, T=None):
    d = doc(f"{base}/do/{i}.json"); t = tt(f"{base}/kq/{i}")
    if d is None or t is None: return None
    b = t["bao_cao_bo_tri"]; k = int(b["cau_hinh_chon"]); Gl = d.get("G_du_bao")
    G = Gl[k] if isinstance(Gl, list) and len(Gl) > k else G_outside
    def kg(tau, lm, node=False):
        return bool(d["HD"]["max_mm"] is not None and d["HD"]["max_mm"] <= tau + 1e-12 and d["lost_vox_pt"] <= lm and d["HD"]["n_thieu_mesh"] == 0 and d.get("kha_thi"))
    md5r = None
    ck = doc(f"{base}/kq/{i}/tu_the_cac_k.json")
    if ck: md5r = sorted(set(v.get("md5_rut") for v in ck["cac_k"].values()))
    out = {"dir": f"{base}/kq/{i}", "lost": d["lost_vox_pt"], "HD": d["HD"]["max_mm"], "HDp95": d["HD"]["p95_mm"], "lost_mesh": d.get("lost_mesh_pt"),
           "topo": (d.get("topo_vox") or {}).get("n_doi_b0_hoac_b1"), "kha_thi": d.get("kha_thi"), "vp_con": d.get("diem_vi_pham_con_lai"),
           "u50": d.get("n_duoi50_vox"), "mat": d.get("n_mat_han"), "P": b["phat_cung_day_du"], "G": G, "phi": d.get("phi"), "k": k,
           "khong_got": kg(0.05, 0.01), "luoi": {f"{a}|{l}": kg(a, l) for a in (0.001, 0.005, 0.05) for l in (0.0, 0.01, 0.1)},
           "khong_khac_nut": d.get("khong_khac_nut"), "dgp": b["danh_gia_phat"], "md5_rut": md5r,
           "t_dat": b.get("giay_dat"), "t_xep": (b.get("u5") or {}).get("giay_du_bao"), "t_chieu": t.get("giay_chieu"), "t_tong": t.get("giay_tong")}
    if T: out["r"] = b["danh_gia_phat"] / T
    return out
def m_n14(d, T=None):
    t = tt(d)
    if t is None: return None
    bo = ("luoi_noi_chat", "nhan"); h = {k: max(v) for k, v in t["ban_u5b"]["hd_truoc_sau"].items() if not k.startswith("_") and v and k not in bo}
    vol = {k: v for k, v in t["the_tich_truoc_sau"].items() if k not in bo}; b = t["bao_cao_bo_tri"]; k = int(b["cau_hinh_chon"]); c = ch(t)
    out = {"dir": d, "lost": 100 * sum(max(a - c_, 0) for a, c_ in vol.values()) / sum(a for a, c_ in vol.values()), "HD": max(h.values()),
           "HDp95": float(np.percentile(list(h.values()), 95)), "u50": len(t.get("con_lai_duoi_50pt") or []), "mat": len(t.get("mat_bo_phan") or []),
           "phi": (t.get("ti_le_chiem") or {}).get("chiem"), "P": b["phat_cung_day_du"], "G": c[k].get("G_du_bao") if c else None, "dgp": b["danh_gia_phat"],
           "t_dat": b.get("giay_dat"), "t_xep": (b.get("u5") or {}).get("giay_du_bao"), "t_chieu": t.get("giay_chieu"), "t_tong": t.get("giay_tong")}
    if T: out["r"] = b["danh_gia_phat"] / T
    return out
def m_tv(d, T=None):
    t = tt(d); n = doc(f"{d}/n2.json")
    if t is None or n is None: return None
    b = t["bao_cao_bo_tri"]; kt = b.get("ktt") or {}; c0 = (ast.literal_eval(kt["cau_hinh"]) if isinstance(kt.get("cau_hinh"), str) else kt.get("cau_hinh")) or []
    out = {"dir": d, "HD": INF if n["mat"] > 0 else n["hd_max_tat_ca"], "HD_huu_han": n["hd_max_tat_ca"], "HDp95": n["hd_p95_ran"], "lost": n["pt_mat_ran"],
           "mat": n["mat"], "u50": n["duoi50"], "kha_thi": t.get("kha_thi"), "probe_kha_thi": (c0[0].get("kha_thi") if c0 else None),
           "P": b["phat_cung_day_du"], "dgp": b["danh_gia_phat"], "phi": (t.get("ti_le_chiem") or {}).get("chiem"),
           "t_dat": b.get("giay_dat"), "t_xep": (b.get("u5") or {}).get("giay_du_bao"), "t_chieu": t.get("giay_chieu"), "t_tong": t.get("giay_tong")}
    if T: out["r"] = b["danh_gia_phat"] / T
    return out
def G_s6(a, sc, s, k):
    g = doc(f"{O}/kq/s6g_{a}_{sc}_{s}_k{k}/thong_tin_dubao.json"); return g["ket_qua"]["goc"]["G"] if g else None

S_K08, S_ED, S5, N14C, TVS = hp.S_K08, hp.S_ED, hp.S_5, list(hp.N14C), list(hp.TVS)
def K08(a, s):
    T = hp.T_cell("k08", s)
    if a == "HP": d = f"{L0}/kq/k08_lai_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_hp_{s}')}"; ten = f"ref_k08_lai_{s}" if s <= 6515 else chon(f"k08_hp_{s}")
    elif a == "HP0": d = f"{L00}/kq/k08_l0_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_hp0_{s}')}"; ten = f"ref_k08_l0_{s}" if s <= 6515 else chon(f"k08_hp0_{s}")
    elif a == "SA":
        if s in (6514, 6515): ten = chon(f"k08_sa_{s}r"); d = f"{O}/kq/{ten}"
        else: d = f"{L0}/kq/k08_sa_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_sa_{s}')}"; ten = f"ref_k08_sa_{s}" if s <= 6515 else chon(f"k08_sa_{s}")
    else:
        ten = {"P4": "u5_r_P4_k08", "P8": "u5_r_P8_k08", "PA": "u5_r_U5b_k08", "PA8": "u5_r_U5b8_k08"}[a] + f"_{s}"; d = f"{TG}/kq/{ten}"
    new = ten.startswith("ref_") or not ten.startswith("u5_")
    dl = doclap(ten, INDEP_RAW_NEW if new else DL_RAW_OLD, INDEP_SB_NEW if new else DL_SB_OLD)
    Gn = None
    if a in ("SA", "P4"):
        t = tt(d); Gn = G_s6(a.lower(), "k08", s, int(t["bao_cao_bo_tri"]["cau_hinh_chon"])) if t else None
    return m_cell(d, dl, Gn, T)
def K10(a, s):
    T = hp.T_cell("k10", s)
    if a in ("HP", "HP0", "SA"): ten = chon(f"k10_{a.lower()}_{s}"); d = f"{O}/kq/{ten}"; dl = doclap(ten, INDEP_RAW_NEW, INDEP_SB_NEW)
    else: ten = f"bs_k10_{ {'P4': 'P4', 'P8': 'P8', 'PA': 'U5b'}[a] }_{s}"; d = f"{TG}/bs1208/kq/{ten}"; dl = doclap(ten, DL_RAW_OLD, DL_SB_OLD)
    return m_cell(d, dl, None, T)
def D5(a, s):
    T = hp.T_cell("d5", s)
    if a == "HP": ten = chon(f"d5_hp_{s}"); d = f"{O}/kq/{ten}"; dl = doclap(ten, INDEP_RAW_NEW, INDEP_SB_NEW)
    else: ten = f"u5_r_{ {'P4': 'P4', 'P8': 'P8', 'PA': 'U5b'}[a] }_D5_{s}"; d = f"{TG}/kq/{ten}"; dl = doclap(ten, DL_RAW_OLD, DL_SB_OLD)
    return m_cell(d, dl, None, T)
def ED(a, s):
    T = hp.T_ed(s)
    if a == "HP": base, i = (L0, f"e7_lai_l1_{s}") if s <= 8105 else (O, "ed_hp_8106")
    elif a == "HP0": base, i = (L00, f"e7_l0_{s}") if s <= 8105 else (O, "ed_hp0_8106")
    else: base, i = E, {"SA": f"e7_ed_sa_{s}", "P4": f"e7_ed_p4_{s}", "P8": f"e7_ed_p8_{s}", "PA": f"e7_edl01_u5_{s}", "PA_l1": f"e7_ed_u5_{s}"}[a]
    Gn = None
    if a in ("SA", "P4"):
        t = tt(f"{base}/kq/{i}"); Gn = G_s6(a.lower(), "ed", s, int(t["bao_cao_bo_tri"]["cau_hinh_chon"])) if t else None
    return m_ed(base, i, Gn, T)
def N14(a, c):
    T = hp.n14_T(c)
    if a in ("HP", "HP0"): d = f"{O}/kq/{chon(f'n14_{a.lower()}_{c}')}"
    else: d = {"SA": f"{TG}/bs1208/kq/bs_e6sa_{c}_6541", "PLACE": f"{TG}/kq/u5_n14d5_d5_{c}_td_6541", "PA": f"{TG}/kq/u5_n14d5_d5_{c}_U5b_6541", "TL": f"{TG}/kq/u5_n14d5_d5_{c}_nn1x_6541"}[a]
    return m_n14(d, T)
def TV(a, s):
    T = hp.tv_T(s)
    if a in ("HP", "HP0"): d = f"{O}/kq/{chon(f'tv_{a.lower()}_{s}')}"
    else: d = f"{TG}/kq/u5_tv_c_real_{ {'PA': 'u5ktt', 'PLACE': 'td', 'SA': 'un1x', 'TL': 'nn1x'}[a] }_{s}"
    return m_tv(d, T)
CANH = {"K08": (K08, ["HP", "HP0", "SA", "P4", "P8", "PA", "PA8"], S_K08), "Ed": (ED, ["HP", "HP0", "SA", "P4", "P8", "PA", "PA_l1"], S_ED),
        "K10": (K10, ["HP", "HP0", "SA", "P4", "P8", "PA"], S5), "D5": (D5, ["HP", "P4", "P8", "PA"], S5),
        "N14": (N14, ["HP", "HP0", "SA", "PLACE", "PA", "TL"], N14C), "TV": (TV, ["HP", "HP0", "PA", "PLACE", "SA", "TL"], TVS)}
MS = {"K08": ["lost", "HD", "HDp95", "HD_ER", "u50", "mat", "P", "G", "R_tho", "R_sb", "Gc", "vp_con", "phi", "t_dat", "t_chieu", "t_tong", "r"],
      "K10": ["lost", "HD", "HDp95", "HD_ER", "u50", "mat", "P", "G", "R_tho", "R_sb", "Gc", "vp_con", "phi", "t_dat", "t_chieu", "t_tong", "r"],
      "D5": ["lost", "HD", "HDp95", "HD_ER", "u50", "mat", "P", "G", "R_tho", "R_sb", "Gc", "vp_con", "phi", "t_dat", "t_chieu", "t_tong", "r"],
      "Ed": ["lost", "HD", "HDp95", "lost_mesh", "topo", "u50", "mat", "P", "G", "vp_con", "phi", "t_dat", "t_chieu", "t_tong", "r"],
      "N14": ["lost", "HD", "HDp95", "u50", "mat", "P", "G", "phi", "t_dat", "t_chieu", "t_tong", "r"],
      "TV": ["HD", "lost", "HDp95", "mat", "u50", "P", "t_dat", "t_chieu", "t_tong", "r"]}
CMP_MEASURES = ["lost", "HD", "HDp95", "u50", "mat", "P", "G", "R_tho", "R_sb", "lost_mesh", "topo", "vp_con"]
KQ = {"trang_thai": "CHUA ra soat cheo", "lambda": LAM, "G1": doc(f"{O}/dau/G1.json")}
for c, (f, arms, seeds) in CANH.items():
    D = {a: [f(a, s) for s in seeds] for a in arms}
    thieu = {a: [s for s, x in zip(seeds, D[a]) if x is None] for a in arms}
    if any(thieu.values()): GHI.append(f"{c}: thieu {thieu}")
    cmp_ = {a: {m: so(D["HP"], D[a], m) for m in CMP_MEASURES if m in MS[c]} for a in arms if a != "HP"}
    KQ[c] = {"seed": seeds, "theo_seed": D, "thieu": thieu, "so_sanh": cmp_,
             "tv": {a: {m: tv([x.get(m) for x in D[a] if x]) for m in MS[c]} for a in arms}}

g1 = KQ["G1"]["bang"]
def _chk(ten, a, b):
    if any(abs(x - y) > 1e-12 * max(abs(x), 1) for x, y in zip(a, b)): GHI.append(f"LECH G1 {ten}")
_chk("K08 HP lost", g1["K08 HP vs PA lost(%V)"]["HP"], [x["lost"] for x in KQ["K08"]["theo_seed"]["HP"]])
_chk("K08 PA lost", g1["K08 HP vs PA lost(%V)"]["doi"], [x["lost"] for x in KQ["K08"]["theo_seed"]["PA"]])
_chk("Ed SA HD", g1["Ed HP vs SA HD max (mm)"]["doi"], [x["HD"] for x in KQ["Ed"]["theo_seed"]["SA"]])
_chk("Ed HP lost", g1["Ed HP vs SA lost_vox_pt"]["HP"], [x["lost"] for x in KQ["Ed"]["theo_seed"]["HP"]])

KT = doc(f"{O}/dau/KT.json"); KT1 = doc(f"{O}/dau/KT_ED1.json")
S3 = {"K08": {}, "Ed": {}, "KT": KT, "KT_ED1": KT1}
for s in hp.S3K:
    S3["K08"][s] = {"HP": K08("HP", s), "PA-K8 (=PA8)": K08("PA8", s), "P-K10": m_cell(f"{O}/kq/s3_p_k08_K10_{s}", None, None, hp.T_cell("k08", s)), "SA": K08("SA", s), "PA": K08("PA", s), "P4": K08("P4", s)}
for s in hp.S3E:
    S3["Ed"][s] = {"HP": ED("HP", s), "PA-K9": m_ed(O, f"s3_pa_ed_K9_{s}", None, hp.T_ed(s)), "P-K12": m_ed(O, f"s3_p_ed_K12_{s}", None, hp.T_ed(s)), "SA": ED("SA", s), "PA": ED("PA", s), "P4": ED("P4", s)}
KQ["S3"] = S3

SL = {"K08": {}, "Ed": {}}
for s in hp.S3K:
    SL["K08"][s] = {"0": K08("HP0", s), "0.1": m_cell(f"{O}/kq/lam_k08_l01_{s}", None, None, hp.T_cell("k08", s)), "0.3": m_cell(f"{O}/kq/lam_k08_l03_{s}", None, None, hp.T_cell("k08", s)), "1": K08("HP", s)}
for s in hp.S3E:
    SL["Ed"][s] = {"0": ED("HP0", s), "0.1": m_ed(L0, f"e7_lai_l01_{s}", None, hp.T_ed(s)), "0.3": m_ed(O, f"lam_ed_l03_{s}", None, hp.T_ed(s)), "1": ED("HP", s)}
lt = {}
for l in ("0.1", "0.3"):
    lt[l] = {c: sum(1 for s in SL[c] if (SL[c][s][l]["lost"] < SL[c][s]["1"]["lost"]) and not hoa(SL[c][s][l]["lost"], SL[c][s]["1"]["lost"])) for c in ("K08", "Ed")}
SL["luat_tinh_lai"] = {"thang_vs_l1": lt, "Ed": 0.1 if any(lt[l]["K08"] == 3 and lt[l]["Ed"] == 3 for l in lt) else 1.0, "khop_LAMBDA_HP": lt == LAM["thang_vs_l1"]}
KQ["S_lambda"] = SL

S5D = {"K08": {}, "Ed": {}}
for s in hp.S3K:
    S5D["K08"][s] = {"0 (PA)": K08("PA", s), "0.25": m_cell(f"{O}/kq/{chon(f's5_f025_k08_{s}')}", None, None, hp.T_cell("k08", s)), "0.5 (HP)": K08("HP", s),
                     "0.75": m_cell(f"{O}/kq/{chon(f's5_f075_k08_{s}')}", None, None, hp.T_cell("k08", s)), "1 (SA)": K08("SA", s)}
for s in hp.S3E:
    S5D["Ed"][s] = {"0 (PA λ0,1)": ED("PA", s), "0 (PA λ1)": ED("PA_l1", s), "0.25": m_ed(O, chon(f"s5_f025_ed_{s}"), None, hp.T_ed(s)), "0.5 (HP)": ED("HP", s),
                    "0.75": m_ed(O, chon(f"s5_f075_ed_{s}"), None, hp.T_ed(s)), "1 (SA)": ED("SA", s)}
KQ["S5"] = S5D

def cp(k, n):
    lo = 0.0 if k == 0 else _beta.ppf(0.025, k, n - k + 1); hi = 1.0 if k == n else _beta.ppf(0.975, k + 1, n - k); return [float(lo), float(hi)]
def mcnemar(a, b):
    n10 = sum(1 for x, y in zip(a, b) if x and not y); n01 = sum(1 for x, y in zip(a, b) if y and not x); n = n10 + n01
    p = 1.0 if n == 0 else min(1.0, 2 * binom.cdf(min(n10, n01), n, 0.5)); return {"HP_hon": n10, "doi_hon": n01, "p": float(p)}
S7 = {"bang": {}, "N_sao": {}, "mcnemar": {}, "luoi": {}, "md5_rut": {}}
ARM7 = ["HP", "SA", "P4", "PA"]
for N in (30, 45, 60):
    S7["bang"][N] = {}
    for a in ARM7:
        L = []
        for s in range(8101, 8106):
            if N == 60: L.append(ED(a, s))
            else:
                i = f"s7_{a.lower()}_N{N}_{s}"; i = i + "_r2" if hp.xong(i + "_r2") else i
                L.append(m_ed(O, i, None, (doc(f"{O}/dau/VONG_S7.json")[str(N)]["T"])))
        kg = [x["khong_got"] if x else None for x in L]; k = sum(1 for x in kg if x); n = sum(1 for x in kg if x is not None)
        S7["bang"][N][a] = {"khong_got": kg, "k": k, "n": n, "ci": cp(k, n), "lost": [x["lost"] if x else None for x in L], "HD": [x["HD"] if x else None for x in L],
                            "kha_thi": [x["kha_thi"] if x else None for x in L], "r": [x.get("r") if x else None for x in L], "dir": [x["dir"] if x else None for x in L],
                            "luoi": {g: sum(1 for x in L if x and x["luoi"][g]) for g in (L[0]["luoi"] if L[0] else {})}, "md5_rut": [x["md5_rut"] if x else None for x in L]}
    for a in ARM7:
        if a != "HP": S7["mcnemar"].setdefault(N, {})[a] = mcnemar(S7["bang"][N]["HP"]["khong_got"], S7["bang"][N][a]["khong_got"])
    S7["md5_rut"][N] = all(len({json.dumps(S7["bang"][N][a]["md5_rut"][j]) for a in ARM7}) == 1 for j in range(5))
for a in ARM7:
    ns = None
    for N in (30, 45, 60):
        if S7["bang"][N][a]["k"] >= 4: ns = N
        else: break
    S7["N_sao"][a] = ns if ns else "<30"
KQ["S7"] = S7

S6C = doc(f"{O}/dau/S6_CHON.json"); S6 = {"doi": [], "chon": S6C}
for key, v in S6C.items():
    a, sc, s = key.split("_"); s = int(s)
    if v["k_goc"] == v["k_doi_xung"]: continue
    i = f"s6p_{a}_{sc}_{s}_k{v['k_doi_xung']}"
    if sc == "k08": goc = K08(a.upper(), s); moi = m_cell(f"{O}/kq/{i}")
    else: goc = ED(a.upper(), s); moi = m_ed(O, i)
    S6["doi"].append({"nhanh": a.upper(), "canh": sc, "seed": s, "k_goc": v["k_goc"], "k_dx": v["k_doi_xung"], "goc": {m: goc.get(m) for m in ("lost", "HD", "P", "G")} if goc else None,
                      "dx": {m: moi.get(m) for m in ("lost", "HD", "P")} if moi else None, "id": i})
def thay(c, a, s, m):
    for r in S6["doi"]:
        if r["canh"] == c.lower() and r["nhanh"] == a and r["seed"] == s and r["dx"]: return r["dx"][m]
    x = KQ[c]["theo_seed"][a][(S_K08 if c == "K08" else S_ED).index(s)]; return x[m]
S6["so_sanh_dx"] = {}
for c in ("K08", "Ed"):
    ss = S_K08 if c == "K08" else S_ED
    for a in ("SA", "P4", "PA"):
        for m in ("lost", "HD"):
            A = [{"v": thay(c, "HP", s, m)} for s in ss]; B = [{"v": thay(c, a, s, m)} for s in ss]
            S6["so_sanh_dx"][f"{c}|{a}|{m}"] = so(A, B, "v")
KQ["S6"] = S6

S4 = []
REF = {"x_hp_k08_6511": f"{L0}/kq/k08_lai_6511", "x_hp0_k08_6511": f"{L00}/kq/k08_l0_6511", "x_sa_k08_6511": f"{L0}/kq/k08_sa_6511",
       "x_p4_k08_6511": f"{TG}/kq/u5_r_P4_k08_6511", "x_p8_k08_6511": f"{TG}/kq/u5_r_P8_k08_6511", "x_pa_k08_6511": f"{TG}/kq/u5_r_U5b_k08_6511", "x_pa8_k08_6511": f"{TG}/kq/u5_r_U5b8_k08_6511",
       "x_hp_ed_8101": f"{L0}/kq/e7_lai_l1_8101", "x_hp0_ed_8101": f"{L00}/kq/e7_l0_8101", "x_sa_ed_8101": f"{E}/kq/e7_ed_sa_8101", "x_p4_ed_8101": f"{E}/kq/e7_ed_p4_8101",
       "x_p8_ed_8101": f"{E}/kq/e7_ed_p8_8101", "x_pa_ed_8101": f"{E}/kq/e7_edl01_u5_8101",
       "k10_hp_6511": None, "k10_hp0_6511": None, "k10_sa_6511": None, "x_p4_k10_6511": f"{TG}/bs1208/kq/bs_k10_P4_6511", "x_p8_k10_6511": f"{TG}/bs1208/kq/bs_k10_P8_6511", "x_pa_k10_6511": f"{TG}/bs1208/kq/bs_k10_U5b_6511",
       "d5_hp_6511": None, "x_p4_d5_6511": f"{TG}/kq/u5_r_P4_D5_6511", "x_p8_d5_6511": f"{TG}/kq/u5_r_P8_D5_6511", "x_pa_d5_6511": f"{TG}/kq/u5_r_U5b_D5_6511",
       "n14_hp_593409": None, "n14_hp0_593409": None, "x_e6sa_n14_593409": f"{TG}/bs1208/kq/bs_e6sa_593409_6541", "x_td_n14_593409": f"{TG}/kq/u5_n14d5_d5_593409_td_6541", "x_u5b_n14_593409": f"{TG}/kq/u5_n14d5_d5_593409_U5b_6541",
       "tv_hp_7311": None, "tv_hp0_7311": None, "x_u5ktt_tv_7311": f"{TG}/kq/u5_tv_c_real_u5ktt_7311", "x_td_tv_7311": f"{TG}/kq/u5_tv_c_real_td_7311", "x_un1x_tv_7311": f"{TG}/kq/u5_tv_c_real_un1x_7311", "x_nn1x_tv_7311": f"{TG}/kq/u5_tv_c_real_nn1x_7311",
       "t1_hp_ed_8101": None, "t1_hp_ed_8102": None, "t1_hp_ed_8103": None}
pz = lambda d_: {n: (v_.get("khuon"), v_.get("t"), v_.get("s"), v_.get("R")) for n, v_ in d_["tu_the"].items()}
for i, ref in REF.items():
    t = tt(f"{O}/kq/{i}") or doc(f"{O}/kq/{i}/thong_tin_dat.json")
    if t is None: S4.append({"id": i, "thieu": True}); continue
    b = t["bao_cao_bo_tri"]; u = b.get("u5") or {}; kt = b.get("ktt") or {}
    c0 = (ast.literal_eval(kt["cau_hinh"]) if isinstance(kt.get("cau_hinh"), str) else kt.get("cau_hinh")) or []
    row = {"id": i, "t_dat": b.get("giay_dat"), "t_xep": u.get("giay_du_bao"), "t_probe": sum(x.get("giay_do") or 0 for x in c0) if c0 else None,
           "t_chieu": t.get("giay_chieu"), "t_tong": t.get("giay_tong"), "dgp": b.get("danh_gia_phat"), "sach": os.path.exists(f"{O}/dau/sach_{i}"), "ref": ref}
    if ref:
        r = tt(ref)
        if r is None: row["tai_lap"] = "thieu ref"
        else:
            ok_pose = pz(r) == pz(t) if "tu_the" in t else None
            row["tai_lap"] = {"pose_trung": ok_pose, "k_trung": r["bao_cao_bo_tri"]["cau_hinh_chon"] == b["cau_hinh_chon"], "dgp_trung": r["bao_cao_bo_tri"]["danh_gia_phat"] == b["danh_gia_phat"],
                              "t_tong_ref_hang_chung": r.get("giay_tong")}
    S4.append(row)
KQ["S4t"] = S4

RG = {}
for c in ("K08", "K10", "D5", "N14", "TV", "Ed"):
    for a, L in KQ[c]["theo_seed"].items():
        for x in L:
            if x and x.get("r") is not None and "/hp/kq/" in x["dir"]: RG[x["dir"].split("/")[-1]] = x["r"]
KQ["r_moi"] = RG

def hoi_tu(d):
    t = tt(d)
    if t is None: return None
    h = t["bao_cao_bo_tri"].get("hoi_tu")
    if not h: return None
    return {"T": h["T"], "ghi": h["ghi"], "K": t.get("K"), "dir": d}
HT = {"K08": {"HP": [f"{O}/kq/glog_hp_k08_6511", f"{O}/kq/{chon('k08_hp_6516')}"], "HP0": [f"{O}/kq/{chon('k08_hp0_6516')}"],
              "SA": [f"{O}/kq/{chon('k08_sa_6514r')}", f"{O}/kq/{chon('k08_sa_6515r')}", f"{O}/kq/{chon('k08_sa_6516')}"], "PA": [f"{O}/kq/glog_pa_k08_6511"],
              "P-K10 (S3)": [f"{O}/kq/s3_p_k08_K10_{s}" for s in hp.S3K],
              "HP λ0,1": [f"{O}/kq/lam_k08_l01_{s}" for s in hp.S3K], "HP λ0,3": [f"{O}/kq/lam_k08_l03_{s}" for s in hp.S3K],
              "HP f¼": [f"{O}/kq/{chon(f's5_f025_k08_{s}')}" for s in hp.S3K], "HP f¾": [f"{O}/kq/{chon(f's5_f075_k08_{s}')}" for s in hp.S3K]},
      "Ed60": {"HP": [f"{O}/kq/ed_hp_8106"], "HP0": [f"{O}/kq/ed_hp0_8106"], "HP λ0,1": [f"{O}/kq/glog_hp_8101"], "PA": [f"{O}/kq/glog_pa_8101"],
               "PA-K9 (S3)": [f"{O}/kq/s3_pa_ed_K9_{s}" for s in hp.S3E], "P-K12 (S3)": [f"{O}/kq/s3_p_ed_K12_{s}" for s in hp.S3E],
               "HP λ0,3": [f"{O}/kq/lam_ed_l03_{s}" for s in hp.S3E], "HP f¼": [f"{O}/kq/{chon(f's5_f025_ed_{s}')}" for s in hp.S3E], "HP f¾": [f"{O}/kq/{chon(f's5_f075_ed_{s}')}" for s in hp.S3E]}}
for N in (30, 45):
    HT[f"Ed{N}"] = {a.upper(): [f"{O}/kq/" + (lambda i: i + "_r2" if hp.xong(i + "_r2") else i)(f"s7_{a}_N{N}_{s}") for s in range(8101, 8106)] for a in ("hp", "sa", "p4", "pa")}
CONV_DATA = {sc: {a: [x for x in (hoi_tu(d) for d in L) if x] for a, L in v.items()} for sc, v in HT.items()}
hp.ghi_json(f"{OUT}/HOI_TU.json", CONV_DATA)
KQ["ghi_chu"] = GHI
hp.ghi_json(f"{OUT}/KETQUA_HP.json", KQ)
print("XONG", GHI)
