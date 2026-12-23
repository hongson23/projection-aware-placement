"""bang_a2x.py [kho] (17/12/2026) — A2 TABLE (relocation ∝ current hard penalty) on ALL scenes, with the same measures/rules/S1/S2 as bang_hpr_dd.py (PhuLuc3 pre-registered, DayDu).
The main method of this table = A2 (K08/Ed/N14: hpr/dd/kq/a2_*; other scenes: hpr/a2x/kq/a2_*); HP-R is a comparison row (wins/losses of A2 vs HP-R reported separately). READ-ONLY; CPU.
Origin: bang_hpr_dd.py (e7cc80f2), only the main method, family validity and output file names changed.
Measures (frozen): functions of hp/ketqua/ma/ketqua_haipha.py (b1b240bd) — cell (K08, K10, D5, K09, N1): m_cell (%V lost in voxels incl. ER; HD max over all parts);
n14 (N14, Allen15): m_n14 (ER and nucleus excluded); ed (Ed, VM): m_ed (lost_vox_pt, HD.max_mm of do_e7); tv: m_tv (n2.json). N1 baselines (D4A2, D5 seed 6201–6210):
u5v2/doc_lap/<id>.json — %V = 100·V_mat_ti_le_tat_ca, HD = hd_ts_tat_ca.max (= N1 table measure; identical to m_cell on u5_c_U5b, checked in kiem_doi_chung_dd.py).
Per-unit comparison: win/loss/tie; %V: tie ⇔ hoa() (1e-9 relative) OR |Δ| ≤ 0,01 (measure units; "tie at the floor"); HD: tie ⇔ hoa(). HP-R failed/missing ⇒ loss;
baseline missing ⇒ pair dropped (n reported). "HP-R beats b in scene c" ⇔ number of %V wins > ½ the number of pairs. A scene PASSES (S1) ⇔ HP-R beats EVERY EXTERNAL baseline present in that scene
(SA, rejection, CX, Packmol, cellPACK) AND the scene's builder family is valid (gate + smoke test). S1 TRUE ⇔ number of PASSING scenes > ½ the number of scenes (11 scenes).
S2 (reported alongside, not decisive): as S1 but with PLACE/P4 added to the baseline set. Ablation table (descriptive only): HP, HP0, PA (refinement alone), A2.
No hypothesis test. Status: NOT cross-reviewed."""
import json, os, sys, math, statistics as stt, hashlib
sys.path.insert(0, os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep/bo_dung_chung/tang_dg/bs1208/hpr/dd/ma"))
import dd_chung as C
R = C.R; KH = f"{C.OH}/ketqua/ma/ketqua_haipha.py"; src = open(KH).read(); assert hashlib.md5(src.encode()).hexdigest().startswith("b1b240bd")
ns = {"__name__": "kh", "__file__": KH}; _a = sys.argv; exec(compile(src.split("\nMS = {")[0], KH, "exec"), ns); sys.argv = _a; os.chdir(R)
m_cell, m_ed, m_n14, m_tv, hoa = ns["m_cell"], ns["m_ed"], ns["m_n14"], ns["m_tv"], ns["hoa"]
F = {k: ns[k] for k in ("K08", "K10", "D5", "ED", "N14", "TV")}
O, OR, TG, BS8, E, PF, VM, TB, U5V2 = C.O, C.OR, C.TG, C.BS8, C.E, C.PF, C.VM, C.TB, C.U5V2; doc = C.doc
REPO_MODE = len(sys.argv) > 1 and sys.argv[1] == "kho"; FLOOR = 0.01; INF = float("inf")
def safe(f, *a):
    try: return f(*a)
    except Exception: return None
def T(sc, u): return safe(C.T_PA, sc, u)
def ma(sc, base, i, u):
    k = C.CANH[sc][1]
    if k in ("cell", "n1"): return safe(m_cell, f"{base}/kq/{i}", None, None, T(sc, u))
    if k in ("ed", "vm"): return safe(m_ed, base, i, None, T(sc, u))
    if k == "n14": return safe(m_n14, f"{base}/kq/{i}", T(sc, u))
    if k == "tv": return safe(m_tv, f"{base}/kq/{i}", T(sc, u))
def n1(i, sc, u):
    d = doc(f"{U5V2}/doc_lap/{i}.json")
    if d is None or d.get("V_mat_ti_le_tat_ca") is None: return None
    out = {"dir": i, "lost": 100 * d["V_mat_ti_le_tat_ca"], "HD": (d.get("hd_ts_tat_ca") or {}).get("max")}
    g = C.dgp(f"{TG}/kq/{i}"); t_ = T(sc, u)
    if g and t_: out["dgp"] = g; out["r"] = g / t_
    return out
def hpr(sc, u):
    if (sc, u) in C.PROBE: base = OR; i = C.chon_o(OR, f"hr_{C.SC_H[sc]}_{u}")
    else: base = O; i = C.chon(f"hr_{sc.lower()}_{u}")
    m = ma(sc, base, i, u)
    if m:
        t = doc(f"{base}/kq/{i}/thong_tin.json"); un = t["bao_cao_bo_tri"].get("u_nhiet") or []
        m["id"] = i; m["reloc_nhan"] = sum(x["nho"].get("reloc_nhan") or 0 for x in un); m["reloc_de_xuat"] = sum(x["nho"].get("reloc_de_xuat") or 0 for x in un)
    return m
OX = f"{OR}/a2x"
def a2(sc, u):
    base = O if sc in ("K08", "Ed", "N14") else OX; i = C.chon_o(base, f"a2_{sc.lower()}_{u}"); m = ma(sc, base, i, u)
    if m: m["id"] = i
    return m
NGOAI = {
    "K08": {"SA": lambda u: safe(F["K08"], "SA", u), **{v: (lambda u, v=v: ma("K08", TG, f"u5_x_{v}_k08_{u}", u)) for v in ("CXe", "CX2e", "CX2b")}},
    "Ed": {"SA": lambda u: safe(F["ED"], "SA", u), "TL": lambda u: ma("Ed", E, f"e7_ed_rs_{u}", u)},
    "K10": {"SA": lambda u: safe(F["K10"], "SA", u)},
    "D5": {"SA": lambda u: ma("D5", O, C.chon(f"sa_d5_{u}"), u)},
    "N14": {"SA": lambda u: safe(F["N14"], "SA", u), "TL_e6nn": lambda u: ma("N14", BS8, f"bs_e6nn_{u}_6541", u), "TL_e6nl": lambda u: ma("N14", BS8, f"bs_e6nl_{u}_6541", u)},
    "TV": {"SA": lambda u: safe(F["TV"], "SA", u), "TL": lambda u: safe(F["TV"], "TL", u)},
    "VM": {"SA": lambda u: ma("VM", VM, C.chon_o(VM, f"vm_sa_{u}"), u)},
    "K09": {"SA": lambda u: ma("K09", O, C.chon(f"sa_k09_{u}"), u)},
    "Allen15": {"SA": lambda u: ma("Allen15", PF, C.chon_o(PF, f"sa_{u}"), u)},
    **{f"{o}_N1": {"SA": (lambda u, o=o: n1(f"e3b_B_{o}_un1x_{u}", f"{o}_N1", u)), "TL": (lambda u, o=o: n1(f"e3b_B_{o}_nn1x_{u}", f"{o}_N1", u)),
                   "cellPACK": (lambda u, o=o: n1(f"{o}_cpchinh_{u}", f"{o}_N1", u)), "Packmol": (lambda u, o=o: n1(f"{o}_pkchinh_{u}", f"{o}_N1", u))} for o in ("D4A2", "D5")}}
PLACE = {"K08": lambda u: safe(F["K08"], "P4", u), "Ed": lambda u: safe(F["ED"], "P4", u), "K10": lambda u: safe(F["K10"], "P4", u), "D5": lambda u: safe(F["D5"], "P4", u),
         "N14": lambda u: safe(F["N14"], "PLACE", u), "TV": lambda u: safe(F["TV"], "PLACE", u), "VM": lambda u: ma("VM", VM, f"vm_p4_{u}", u),
         "K09": lambda u: ma("K09", O, f"p4_k09_{u}", u), "Allen15": lambda u: ma("Allen15", PF, f"td_{u}", u),
         "D4A2_N1": lambda u: n1(f"e3b_B_D4A2_td_{u}", "D4A2_N1", u), "D5_N1": lambda u: n1(f"e3b_B_D5_td_{u}", "D5_N1", u)}
ABL = {"HP": {"K08": lambda u: safe(F["K08"], "HP", u), "Ed": lambda u: safe(F["ED"], "HP", u), "K10": lambda u: safe(F["K10"], "HP", u), "D5": lambda u: safe(F["D5"], "HP", u),
              "N14": lambda u: safe(F["N14"], "HP", u), "TV": lambda u: safe(F["TV"], "HP", u), "VM": lambda u: ma("VM", VM, C.chon_o(VM, f"vm_hp_{u}"), u),
              "K09": lambda u: ma("K09", TB, C.chon_o(TB, f"hp_{u}"), u), "Allen15": lambda u: ma("Allen15", PF, C.chon_o(PF, f"hp_{u}"), u)},
       "HP0": {"K08": lambda u: safe(F["K08"], "HP0", u), "Ed": lambda u: safe(F["ED"], "HP0", u), "K10": lambda u: safe(F["K10"], "HP0", u), "N14": lambda u: safe(F["N14"], "HP0", u),
               "TV": lambda u: safe(F["TV"], "HP0", u), "VM": lambda u: ma("VM", VM, f"vm_hp0_{u}", u)},
       "PA": {"K08": lambda u: safe(F["K08"], "PA", u), "Ed": lambda u: safe(F["ED"], "PA", u), "K10": lambda u: safe(F["K10"], "PA", u), "D5": lambda u: safe(F["D5"], "PA", u),
              "N14": lambda u: safe(F["N14"], "PA", u), "TV": lambda u: safe(F["TV"], "PA", u), "VM": lambda u: ma("VM", VM, f"vm_pa_{u}", u),
              "K09": lambda u: ma("K09", TB, f"pa_{u}", u), "Allen15": lambda u: ma("Allen15", PF, f"pa_{u}", u),
              "D4A2_N1": lambda u: ma("D4A2_N1", TG, f"u5_c_U5b_D4A2_{u}", u), "D5_N1": lambda u: ma("D5_N1", TG, f"u5_c_U5b_D5_{u}", u)},
       "PA_l1": {"Ed": lambda u: safe(F["ED"], "PA_l1", u)},
       "HP-R": {sc: (lambda u, sc=sc: hpr(sc, u)) for sc in C.CANH}}
def result1(a, b, m):
    if b is None or b.get(m) is None: return None
    if a is None or a.get(m) is None: return "L"
    x, y = a[m], b[m]
    if x == y or hoa(x, y) or (m == "lost" and math.isfinite(x) and math.isfinite(y) and abs(x - y) <= FLOOR): return "H"
    return "T" if x < y else "L"
def tong(A, B, m):
    k = [result1(a, b, m) for a, b in zip(A, B)]; p = [x for x in k if x]
    return {"T": p.count("T"), "L": p.count("L"), "H": p.count("H"), "n": len(p), "theo_don_vi": k, "hon": len(p) > 0 and p.count("T") > len(p) / 2}
def tv(L, m):
    v = [x[m] for x in L if x and x.get(m) is not None]; return stt.median(v) if v else None
def valid_dr(sc):
    h = C.ho(sc); has_marker_dd = lambda x: os.path.exists(f"{O}/dau/{x}"); has_marker_r = lambda x: os.path.exists(f"{OR}/dau/{x}")
    probe_ok = all(has_marker_r(f"GATE_{g}_OK") for g in ("gid_k08_6511", "gid_ed_8101", "gid_n14_593409")) and has_marker_r("KHOI_OK")
    if h in ("e7", "n14"): return probe_ok and not has_marker_dd(f"DUNG_SMOKE_{h}")
    g_ok = all(has_marker_dd(f"GATE_{g}_OK") for g, (_, _, hh) in C.GATE_DD.items() if hh == h)
    return probe_ok and g_ok and has_marker_dd(f"KHOI_{h}_OK") and not has_marker_dd(f"DUNG_GATE_{h}") and not has_marker_dd(f"DUNG_SMOKE_{h}")
def valid(sc):
    dd_ = lambda x: os.path.exists(f"{O}/dau/{x}"); ax = lambda x: os.path.exists(f"{OX}/dau/{x}")
    e7ok = dd_("GATE_ga2_k08_6511_OK") and dd_("GATE_ga2_ed_8101_OK") and not dd_("DUNG_GATE_a2e7")
    if sc in ("K08", "Ed"): h = e7ok and dd_("KHOI_a2e7_OK")
    elif sc == "N14": h = dd_("GATE_ga2_n14_593409_OK") and dd_("KHOI_a2n14_OK")
    else:
        hx = {"TV": "a2tv", "Allen15": "a2n14k", "VM": "a2vm"}.get(sc, "a2e7x"); g = {"a2tv": "ga2_tv_7311", "a2n14k": "ga2_allen15_303700", "a2vm": "ga2_vm_8401"}.get(hx)
        h = (e7ok if hx == "a2e7x" else ax(f"GATE_{g}_OK")) and ax(f"KHOI_{hx}_OK") and not ax(f"DUNG_GATE_{hx}") and not ax(f"DUNG_SMOKE_{hx}")
    return bool(h and valid_dr(sc))
KQ = {"trang_thai": "CHUA ra soat cheo", "kho": REPO_MODE, "canh": {}, "phuong_phap_chinh": "A2"}
MD = ["# A2 (dời chỗ ∝ phạt cứng hiện hành) trên mọi cảnh — bảng tự sinh (CHƯA rà soát chéo)", "", "Thước, luật: GhiTruoc_HP_R_DayDu_20261216.md §5–§6 + PhuLuc3 (cùng S1/S2, nhánh chính = A2; hàng abl:HP-R = so A2 với HP-R). Không kiểm định.", ""]
dat = {}; passed2 = {}
for sc, (US, kind, tap) in C.CANH.items():
    D = {"HP-R": [a2(sc, u) for u in US]}
    for b, f in NGOAI[sc].items(): D[b] = [f(u) for u in US]
    if sc in PLACE: D["PLACE/P4"] = [PLACE[sc](u) for u in US]
    for a, mp in ABL.items():
        if sc in mp: D[f"abl:{a}"] = [mp[sc](u) for u in US]
    so = {b: {m: tong(D["HP-R"], D[b], m) for m in ("lost", "HD")} for b in D if b != "HP-R"}
    co = [b for b in NGOAI[sc] if so[b]["lost"]["n"] > 0]; hl = valid(sc)
    dat[sc] = bool(hl and co and all(so[b]["lost"]["hon"] for b in co))
    co2 = co + (["PLACE/P4"] if "PLACE/P4" in so and so["PLACE/P4"]["lost"]["n"] > 0 else [])
    passed2[sc] = bool(hl and co2 and all(so[b]["lost"]["hon"] for b in co2))
    r_b = {b: tv(D[b], "r") for b in D}
    KQ["canh"][sc] = {"tap": tap, "don_vi": US, "hop_le_ho": hl, "doi_chung_ngoai_co": co, "DAT_S1": dat[sc], "DAT_S2": passed2[sc], "so": so,
                      "trung_vi": {b: {"lost": tv(D[b], "lost"), "HD": tv(D[b], "HD"), "r": r_b[b]} for b in D},
                      "thieu": {b: [u for u, x in zip(US, D[b]) if x is None] for b in D}, "theo_don_vi": D}
    MD += [f"## {sc} ({tap}; n = {len(US)}; họ hợp lệ: {hl}; ĐẠT S1: {dat[sc]}; ĐẠT S2: {passed2[sc]})", "",
           "| nhánh | trung vị %V | trung vị HD | trung vị r | thiếu | A2 vs: %V T/L/H (n) | HD T/L/H (n) |", "|---|---|---|---|---|---|---|"]
    f_ = lambda x: "—" if x is None else (f"{x:.4g}" if isinstance(x, float) else str(x))
    for b in D:
        t = KQ["canh"][sc]["trung_vi"][b]; s_ = so.get(b)
        c1 = "" if b == "HP-R" else f"{s_['lost']['T']}/{s_['lost']['L']}/{s_['lost']['H']} ({s_['lost']['n']})"
        c2 = "" if b == "HP-R" else f"{s_['HD']['T']}/{s_['HD']['L']}/{s_['HD']['H']} ({s_['HD']['n']})"
        MD.append(f"| {b} | {f_(t['lost'])} | {f_(t['HD'])} | {f_(t['r'])} | {len(KQ['canh'][sc]['thieu'][b])} | {c1} | {c2} |")
    MD += ["", "| đơn vị | " + " | ".join(D) + " |", "|---|" + "---|" * len(D)]
    for j, u in enumerate(US): MD.append(f"| {u} | " + " | ".join(f_((D[b][j] or {}).get("lost")) + " / " + f_((D[b][j] or {}).get("HD")) for b in D) + " |")
    MD.append("")
nc = len(C.CANH); n1_ = sum(dat.values()); n2_ = sum(passed2.values())
KQ["S1"] = {"canh_dat": [c for c in dat if dat[c]], "so_canh_dat": n1_, "so_canh": nc, "DUNG": n1_ > nc / 2,
            "phat_bieu": "A2 better than every available external baseline on %V lost in the majority of seeds in most scenes (S1 applied to A2)"}
KQ["S2_kem_PLACE"] = {"canh_dat": [c for c in passed2 if passed2[c]], "so_canh_dat": n2_, "DUNG": n2_ > nc / 2}
for tap in ("dev", "giu", "n1"):
    cs = [c for c in C.CANH if C.CANH[c][2] == tap]; KQ[f"S1_tap_{tap}"] = {"canh": cs, "dat": [c for c in cs if dat[c]]}
MD += ["## Phát biểu thành công (ghi trước §6; tự tính, CHƯA rà)", "", "```", json.dumps({k: KQ[k] for k in KQ if k.startswith("S")}, ensure_ascii=False, indent=1), "```"]
MD = [x.replace("| HP-R |", "| A2 (chính) |") for x in MD]
os.makedirs(f"{OX}/bang", exist_ok=True); sfx = "_KHO" if REPO_MODE else ""
open(f"{OX}/bang/BANG_A2X{sfx}.md", "w").write("\n".join(MD) + "\n")
json.dump(KQ, open(f"{OX}/bang/KQ_A2X{sfx}.json", "w"), ensure_ascii=False, indent=1, default=str)
print("XONG", f"BANG_A2X{sfx}.md", "S1", KQ["S1"]["so_canh_dat"], "/", nc, KQ["S1"]["DUNG"])
