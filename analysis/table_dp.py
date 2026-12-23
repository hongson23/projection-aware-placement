"""bang_dp.py (13/12/2026) — DP baseline table (GhiTruoc_DoiChung_ViPhanPhepChieu_20261213.md §5–§6). Read-only; writes bs1208/dp/BANG_DP.json + .md.
Measures as in hp.py/bang_hp.py: HD max = max over parts of max(hd_truoc_sau) (µm); %V lost = 100·Σ max(V_before − V_after, 0)/Σ V_before; P = phat_cung_day_du;
Ĝ = G_du_bao of the selected restart (closed form, du_bao_gc, all U5 methods); dgp = danh_gia_phat; time = giay_dat (DP: also the time excluding diagnostics)."""
import json, os, statistics as st
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; O = f"{TG}/bs1208/dp"; HPO = f"{TG}/bs1208/hp"; L0 = f"{TG}/bs1208/e7/lai"
SEEDS = [6511, 6512, 6513]
def doc(p):
    try: return json.load(open(p))
    except Exception: return None
def _pa(s):
    return f"{O}/kq/gm0_pa_{s}" if os.path.exists(f"{O}/dau/GMA0_{s}_TRUOT") else f"{TG}/kq/u5_r_U5b_k08_{s}"
SOURCES = {"P4": lambda s: f"{TG}/kq/u5_r_P4_k08_{s}", "PA": _pa, "PA-gm0": lambda s: f"{O}/kq/gm0_pa_{s}", "PA8": lambda s: f"{TG}/kq/u5_r_U5b8_k08_{s}",
         "HP": lambda s: f"{L0}/kq/k08_lai_{s}", "PA-DP10": lambda s: f"{O}/kq/pa_dp10_{s}", "PA-DP3": lambda s: f"{O}/kq/pa_dp3_{s}", "HP-DP": lambda s: f"{O}/kq/hp_dp_{s}"}
S2 = (doc(f"{HPO}/dau/KT.json") or {}).get("t", {})
def do(t):
    hd = {k: max(v) for k, v in t["ban_u5b"]["hd_truoc_sau"].items() if not k.startswith("_") and v}
    vol = t["the_tich_truoc_sau"]; b = t["bao_cao_bo_tri"]; k = b["cau_hinh_chon"]
    G = None
    for c in (b.get("u5") or {}).get("cau_hinh", []):
        if int(c["k"]) == int(k): G = c["G_du_bao"]
    dp = b.get("u5_dp") or {}; gcd = dp.get("giay_chan_doan", 0.0)
    r = {"HD": max(hd.values()), "lost": 100 * sum(max(a - c, 0) for a, c in vol.values()) / sum(a for a, c in vol.values()), "P": b["phat_cung_day_du"], "G": G,
         "dgp": b["danh_gia_phat"], "giay_dat": b["giay_dat"], "giay_dat_tru_chan_doan": round(b["giay_dat"] - gcd, 3), "giay_tong": t.get("giay_tong"), "k": k,
         "u50": len(t.get("con_lai_duoi_50pt") or []), "mat": len(t.get("mat_bo_phan") or []), "gb": t.get("bo_nho_gb")}
    if dp:
        diag = {int(c["k"]): c for c in dp.get("chan_doan_k", [])}.get(int(k))
        if diag:
            Tk = f"T{dp['T']}"
            r["chan_doan_k_chon"] = {"ti_le_nhieu_hang_chu": diag[Tk]["tk"]["ti_le_nhieu_hang_chu"], "ti_le_cat_Kp_hd": diag[Tk]["tk"].get("ti_le_cat_Kp_hd"),
                                     "G_nho_M_cf": diag["cf"]["G_nho_M"], f"G_nho_M_{Tk}": diag[Tk]["G_nho_M"], "G_nho_M_T200": diag["T200"]["G_nho_M"],
                                     "lech_D_vs_cf": diag[Tk]["lech_vs_cf"], "lech_D_vs_T200": diag[Tk]["lech_vs_T200"], "vi_pham_max": diag[Tk]["tk"].get("vi_pham_max")}
    if b.get("lai"): r["P_sa"] = [g["P_sa"] for g in b["lai"]["ghi"]]
    return r
B = {}
for a, f in SOURCES.items():
    for s in SEEDS:
        t = doc(f"{f(s)}/thong_tin.json")
        if t is not None: B.setdefault(a, {})[s] = do(t)
def so(a, b, m):
    ss = [s for s in SEEDS if s in B.get(a, {}) and s in B.get(b, {})]
    if not ss: return None
    x = [B[a][s][m] for s in ss]; y = [B[b][s][m] for s in ss]
    if any(v is None for v in x + y): return None
    w = sum(1 for p, q in zip(x, y) if p < q - 1e-9 * max(abs(p), abs(q))); l = sum(1 for p, q in zip(x, y) if p > q + 1e-9 * max(abs(p), abs(q)))
    rr = [p / q for p, q in zip(x, y) if q]
    return {"seed": ss, "thang": w, "thua": l, "hoa": len(ss) - w - l, "ti_so_trung_vi": st.median(rr) if rr else None, "a": x, "b": y}
def nhan(c_hd, c_v):
    if c_hd is None or c_v is None or len(c_hd["seed"]) < 3: return "CHUA_DU"
    if c_hd["thang"] == 3 and c_v["thang"] == 3: return "DP_TOT_HON"
    if c_hd["thua"] == 3 and c_v["thua"] == 3: return "DP_KEM_HON"
    if all(0.8 <= c_["ti_so_trung_vi"] <= 1.25 for c_ in (c_hd, c_v)): return "TUONG_DUONG"
    return "TRON_LAN"
SS = {}
for a, b in (("PA-DP10", "PA"), ("PA-DP3", "PA"), ("HP-DP", "HP"), ("PA-DP10", "PA8"), ("PA-DP10", "PA-DP3"), ("PA-DP10", "PA-gm0"), ("PA-DP3", "PA-gm0")):
    c = {m: so(a, b, m) for m in ("HD", "lost", "P", "G", "giay_dat")}
    c["nhan"] = nhan(c.get("HD"), c.get("lost")) if b in ("PA", "HP") else "mo_ta"
    SS[f"{a} vs {b}"] = c

G0 = doc(f"{O}/kq/gm0_pa_6511/thong_tin.json"); TIMES = {}
if G0: TIMES["gm0_pa_6511_giay_dat"] = G0["bao_cao_bo_tri"]["giay_dat"]
for a, ref in (("PA-DP10", "t_pa_k08_"), ("PA-DP3", "t_pa_k08_"), ("HP-DP", "t_hp_k08_")):
    TIMES[a] = {s: {"giay_dat": B[a][s]["giay_dat"], "tru_chan_doan": B[a][s]["giay_dat_tru_chan_doan"], "S2_doc_quyen_tham_chieu": S2.get(f"{ref}{s}"),
                   "ti_le_vs_S2": (B[a][s]["giay_dat_tru_chan_doan"] / S2[f"{ref}{s}"]) if S2.get(f"{ref}{s}") else None} for s in SEEDS if s in B.get(a, {})}

GSA = {s: (B["HP-DP"][s].get("P_sa") == B["HP"][s].get("P_sa")) for s in SEEDS if s in B.get("HP-DP", {}) and s in B.get("HP", {})}
PRED = {s: (doc(f"{O}/kq/db_pa_{s}/thong_tin_dubao.json") or {}).get("ket_qua", {}).get("dp") for s in SEEDS}
TMPL_SPECS = doc(f"{O}/kq/gdp1_6511/kiem_dp.json"); TH = doc(f"{O}/dau/T_HP.json")
GM = {s: (open(f"{O}/dau/{f}").read().strip() if os.path.exists(f"{O}/dau/{f}") else None) for s in SEEDS for f in [("GMA0_OK" if s == 6511 else f"GMA0_{s}_OK")]}
GT = {s: os.path.exists(f"{O}/dau/" + ("GMA0_TRUOT" if s == 6511 else f"GMA0_{s}_TRUOT")) for s in SEEDS}
KQ = {"G_ma0": {"dat": GM, "truot": GT}, "bang": B, "so_sanh": SS, "thoi_gian": TIMES, "G_SA_HP_DP": GSA, "chan_doan_cau_hinh_PA": PRED, "T_HP": TH,
      "G_dp1": None if TMPL_SPECS is None else {"dat": TMPL_SPECS["dat_G_dp1"], "goi0": {k: v for k, v in TMPL_SPECS["goi"][0].items() if k != "chan_doan"}}, "ghi_chu": "n = 3 seed (pilot) — chỉ mô tả; CHUA ra soat"}
json.dump(KQ, open(f"{O}/BANG_DP.json", "w"), ensure_ascii=False, indent=1)
with open(f"{O}/BANG_DP.md", "w") as f:
    f.write("# Bảng đối chứng DP (K08, seed 6511–6513) — CHƯA rà soát\n\n| nhánh | seed | HD max | %V mất | P | Ĝ | dgp | giay_dat | k |\n|---|---|---|---|---|---|---|---|---|\n")
    for a in SOURCES:
        for s in SEEDS:
            r = B.get(a, {}).get(s)
            if r: f.write(f"| {a} | {s} | {r['HD']:.4f} | {r['lost']:.4f} | {r['P']:.4g} | {('%.4g' % r['G']) if r['G'] is not None else '—'} | {r['dgp']} | {r['giay_dat']:.0f} | {r['k']} |\n")
    f.write("\n")
    for k, c in SS.items():
        f.write(f"- **{k}**: nhãn {c.get('nhan')}; " + "; ".join(f"{m} {c[m]['thang']}/{c[m]['thua']}/{c[m]['hoa']} (tỉ số trung vị {c[m]['ti_so_trung_vi']:.3f})" for m in ("HD", "lost", "P", "giay_dat") if c.get(m)) + "\n")
print("ghi", f"{O}/BANG_DP.json")
