"""bang_hp2.py probe|day_du (13/12/2026) — HP2 table per the pre-registration GhiTruoc_HP_DatLai_20261213.md. READ-ONLY; CPU.
Measures: the EXACT measurement functions of hp/ketqua/ma/ketqua_haipha.py (md5 b1b240bd; the part before 'MS = {' is exec'd, including m_cell/m_ed/m_n14/m_tv and the
scene functions K08/ED/K10/D5/N14/TV for all old methods) ⇒ HP2 is measured exactly as the FINAL main table. N14 rules = rulesB of ra_soat_dot2/e6a/e6a_rs.py (md5 ccdcb8d9:
failing fact-rule cases from kiem3.json.gz, excluding 4.5b/4.6b/4.8b, all 4.3b, 1.2a, 1.5; + penalty for lost parts), raw and with mesh repair.
probe: per-seed table (n = 2 per scene; NO hypothesis test, decision rule NOT applied). day_du: all tables + decision rule (§5 pre-registered).
Output: hp2/bang/BANG_PROBE.md | BANG_HP2.md + KQ_HP2_<che_do>.json (all per-seed numbers with paths). Status: NOT cross-reviewed."""
import json, os, sys, math, gzip, glob, hashlib, statistics as stt
import numpy as np
MODE = sys.argv[1] if len(sys.argv) > 1 else "probe"
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
KH = "bo_dung_chung/tang_dg/bs1208/hp/ketqua/ma/ketqua_haipha.py"; src = open(KH).read(); assert hashlib.md5(src.encode()).hexdigest().startswith("b1b240bd")
ns = {"__name__": "kh", "__file__": KH}; _a = sys.argv; exec(compile(src.split("\nMS = {")[0], KH, "exec"), ns); sys.argv = _a
hp, doc, m_cell, m_ed, m_n14, m_tv, so, hoa, tvf, doclap = ns["hp"], ns["doc"], ns["m_cell"], ns["m_ed"], ns["m_n14"], ns["m_tv"], ns["so"], ns["hoa"], ns["tv"], ns["doclap"]
O2 = "bo_dung_chung/tang_dg/bs1208/hp2"; TG = hp.TG; BS = f"{TG}/bs1208"; CR = f"{R}/bo_kiem_v3/cham_ra"
X = json.load(open(f"{O2}/ma/kich_ban.json"))
SEED = {k: v for k, v in X["SEED"].items()}; PROBE = [tuple(p) for p in X["PROBE"]]; CO_L0 = set(X["CO_L0"])
def xong(i): return os.path.exists(f"{O2}/xong/{i}")
def chon(i): return i + "_r2" if xong(i + "_r2") else i
def idh(sc, s, l0=False): return chon(f"{'h20' if l0 else 'h2'}_{sc}_{s}")

assert hashlib.md5(open(f"{BS}/ra_soat_dot2/e6a/e6a_rs.py", "rb").read()).hexdigest().startswith("ccdcb8d9")
SOFT_IDS = {"4.5b", "4.6b", "4.8b"}; LM = {"ti_the": 5, "lysosome": 4}
def luat_n14(dl, d):
    if not dl or not dl.get("mu"): return None
    f = glob.glob(f"{CR}/*_mu_sau__{dl['mu']}/kiem3.json.gz")
    if len(f) != 1: return None
    k3 = json.load(gzip.open(f[0])); n = 0
    def flat(b):
        out = []
        for x in (b if isinstance(b, list) else [b]): out += flat(x) if isinstance(x, list) else [x]
        return out
    for L in k3["luat_su_that"]:
        if L["id"] in SOFT_IDS or L["id"] == "4.3b" or L["id"] in ("1.2a", "1.5"): continue
        n += sum(1 for ca in (L.get("ca") or []) if ca.get("dat_su_that") is False)
    return n + sum(LM.get(k.rstrip("0123456789").rstrip("_"), 3) for k in (k3.get("bo_phan_mat") or []))

import csv
PLANT_SRC = f"{TG}/u5tv/phan_tich_tv_u5.py"; assert hashlib.md5(open(PLANT_SRC, "rb").read()).hexdigest().startswith("304bf2f0")
try:
    _ns = {"__name__": "tv", "__file__": PLANT_SRC}; _a = sys.argv; sys.argv = [_a[0]]; exec(compile(open(PLANT_SRC).read().split("\nXAU = {")[0], PLANT_SRC, "exec"), _ns); sys.argv = _a; os.chdir(R)
    PLANT_ONE = _ns["mot"]
except Exception as e: PLANT_ONE = None; print("warning: could not load phan_tich_tv_u5", repr(e))
def tv_luat(nhom, i, sb):
    kh = doc(f"{O2}/cham_bs{nhom}{'s' if sb else ''}/khoa/KHOA_MU.json"); out = {k: None for k in ("Gc_h", "tl_2.7b", "tl_2.7f", "tl_M.d", "that_truot")}
    if not kh: return out
    mu = [m for m, v in kh["id"].items() if v["ban"] == "sau" and os.path.basename(v["nguon"].rstrip("/")) == i]
    f = glob.glob(f"{CR}/*_mu_sau__{mu[0]}/kiem3.csv") if mu else []
    if len(f) != 1: return out
    rs = list(csv.DictReader(open(f[0], encoding="utf-8"))); H = 0.05; SOFT_IDS_T = ("2.7b", "2.7f", "M.d"); SEPARATE = ("2.7c", "2.3a")
    Di = [(x["phan_quyet"], x["trang_thai"]) for x in rs if x["luat"] == "D_i"]; D = [float(v) for p, v in Di if v not in ("KHONG_CO_MESH", "", None)]
    lost_K = sum(1 for p, v in Di if v == "KHONG_CO_MESH"); out["Gc_h"] = math.inf if lost_K else sum(max(x - H, 0) for x in D)
    st_ = [x for x in rs if x["loai_luat"] == "su_that_v1.2" and x["phan_quyet"] == "su_that"]
    for m in SOFT_IDS_T:
        x = [y for y in st_ if y["luat"] == m]; out[f"tl_{m}"] = (int(x[0]["so_ca_truot"]) / max(int(x[0]["so_ca"]), 1)) if x else None
    out["that_truot"] = sum(int(y["so_ca_truot"]) for y in st_ if y["luat"] not in SOFT_IDS_T + SEPARATE); return out

INDEP_NEW = ([f"{O2}/doc_lap"], [f"{O2}/doc_lap_sb"])
def hp2_meas(sc, s, l0):
    i = idh(sc, s, l0); d = f"{O2}/kq/{i}"
    if not os.path.exists(f"{d}/thong_tin.json"): return None
    if sc in ("k08", "k10", "d5"): T = hp.T_cell(sc, s); m = m_cell(d, doclap(i, *INDEP_NEW), None, T)
    elif sc == "ed": m = m_ed(O2, i, None, hp.T_ed(s))
    elif sc == "n14": m = m_n14(d, hp.n14_T(s))
    else:
        m = m_tv(d, hp.tv_T(s))
        if m: m.update(tv_luat("tv2", i, False)); m.update({f"{k}_sb": v for k, v in tv_luat("tv2", i, True).items()})
    if m is None: return None
    b = doc(f"{d}/thong_tin.json")["bao_cao_bo_tri"]; L = (b.get("lai") or {}).get("dat_lai_hp2") or []
    m.update({"id": i, "dat_lai": b.get("dat_lai"), "dat_lai_k": [x["dat_lai"] for x in L], "xau_vong": [x["xau"] for x in L], "dung_som": any(x["dung_som"] for x in L)})
    if sc == "n14":
        r, sb = doclap(i, *INDEP_NEW); m.update({"Gc": (r or {}).get("Gc_K"), "Gc_sb": (sb or {}).get("Gc_K"), "luat": luat_n14(r, d), "luat_sb": luat_n14(sb, d)})
    return m
def old_meas(sc, a, s):
    f = {"k08": ns["K08"], "ed": ns["ED"], "k10": ns["K10"], "d5": ns["D5"], "n14": ns["N14"], "tv": ns["TV"]}[sc]
    try: m = f(a, s)
    except Exception as e: return None
    if m and sc == "n14":
        if a in ("HP", "HP0"): ten = f"ref_{os.path.basename(m['dir'])}"; r, sb = doclap(ten, *INDEP_NEW)
        else: ten = os.path.basename(m["dir"]); r, sb = doclap(ten, ns["DL_RAW_OLD"], ns["DL_SB_OLD"])
        m.update({"Gc": (r or {}).get("Gc_K"), "Gc_sb": (sb or {}).get("Gc_K"), "luat": luat_n14(r, m["dir"]), "luat_sb": luat_n14(sb, m["dir"])})
    if m:
        t_ = doc(f"{m['dir']}/thong_tin.json"); m["dat_lai"] = (t_ or {}).get("bao_cao_bo_tri", {}).get("dat_lai")
    if m and sc == "tv":
        if a in ("HP", "HP0"):
            ten = f"ref_{os.path.basename(m['dir'])}"; m.update({f"{k}": v for k, v in tv_luat("butv", ten, False).items()}); m.update({f"{k}_sb": v for k, v in tv_luat("butv", ten, True).items()})
        else:
            r_ = PLANT_ONE(os.path.basename(m["dir"])) if PLANT_ONE else {}
            m.update({k: r_.get(k) for k in ("Gc_h", "tl_2.7b", "tl_2.7f", "tl_M.d", "that_truot")})
    return m
ARMS = {"k08": ["HP", "HP0", "SA", "P4", "P8", "PA", "PA8"], "ed": ["HP", "HP0", "SA", "P4", "P8", "PA"], "k10": ["HP", "HP0", "SA", "P4", "P8", "PA"],
        "d5": ["HP", "P4", "P8", "PA"], "n14": ["HP", "HP0", "SA", "PLACE", "PA", "TL"], "tv": ["HP", "HP0", "PA", "PLACE", "SA", "TL"]}
NAMES = {"k08": "K08", "ed": "Ed", "k10": "K10", "d5": "D5", "n14": "N14", "tv": "TV-real"}
def f_(x, n=4):
    if x is None: return "—"
    if isinstance(x, bool): return str(x)
    if isinstance(x, float): return "inf" if math.isinf(x) else (f"{x:.{n}g}")
    return str(x)
KQ = {"che_do": MODE, "trang_thai": "CHUA ra soat cheo", "canh": {}}
MD = [f"# Bảng HP2 ({MODE}) — CHƯA rà soát chéo", "", f"Nguồn: {O2}/kq, hp2/doc_lap(_sb), hp2/do; nhánh cũ đọc bằng hàm cảnh của ketqua_haipha.py (b1b240bd).", ""]
canh = [c for c in SEED] if MODE == "day_du" else ["n14", "k08", "ed"]
for sc in canh:
    seeds = SEED[sc] if MODE == "day_du" else [s for c, s in PROBE if c == sc]
    D = {"HP2": [hp2_meas(sc, s, False) for s in seeds]}
    if sc in CO_L0 and MODE == "day_du": D["HP2-λ0"] = [hp2_meas(sc, s, True) for s in seeds]
    for a in ARMS[sc]: D[a] = [old_meas(sc, a, s) for s in seeds]
    KQ["canh"][sc] = {"seed": seeds, "D": D}
    ms = ["lost", "HD", "HDp95", "u50", "mat", "P", "G", "dgp", "r"] + (["R_tho", "R_sb", "Gc", "Gc_sb"] if sc in ("k08", "k10", "d5") else []) + (["Gc", "Gc_sb", "luat", "luat_sb"] if sc == "n14" else []) + (["khong_got"] if sc == "ed" else []) + (["Gc_h", "tl_2.7b", "tl_2.7f", "tl_M.d", "that_truot", "Gc_h_sb"] if sc == "tv" else [])
    MD += [f"## {NAMES[sc]} (n = {len(seeds)}; ★ = %V mất / lost_vox_pt, HD max)", ""]
    MD += ["| seed | nhánh | " + " | ".join(ms) + " | dat_lai | dat_lai theo restart | dừng sớm |", "|" + "---|" * (len(ms) + 5)]
    for j, s in enumerate(seeds):
        for a, L in D.items():
            m = L[j]
            if m is None: MD.append(f"| {s} | {a} | " + " | ".join("—" for _ in ms) + " | — | — | — |"); continue
            MD.append(f"| {s} | {a} | " + " | ".join(f_(m.get(k)) for k in ms) + f" | {f_(m.get('dat_lai'))} | {f_(m.get('dat_lai_k'))} | {f_(m.get('dung_som'))} |")
    MD.append("")

    MD += ["| so sánh (★) | %V mất: thắng/thua/hoà [p] | HD max: thắng/thua/hoà [p] |", "|---|---|---|"]
    def rows(A, B, ten):
        r1, r2 = so(A, B, "lost"), so(A, B, "HD")
        def t(r): return "—" if not r else f"{r['w']}/{r['l']}/{r['h']}" + (f" [p={r['p']:.4g}]" if MODE == "day_du" else "")
        MD.append(f"| {ten} | {t(r1)} | {t(r2)} |"); return r1, r2
    KQ["canh"][sc]["so"] = {}
    for a in [x for x in D if x != "HP2"]: KQ["canh"][sc]["so"][f"HP2|{a}"] = rows(D["HP2"], D[a], f"HP2 vs {a}")
    for a in [x for x in ARMS[sc] if x != "HP"]: KQ["canh"][sc]["so"][f"HP|{a}"] = rows(D["HP"], D[a], f"HP (cũ) vs {a}")
    MD.append("")

def tile(a, b):
    if a is None or b is None: return math.inf
    if a == 0 and b == 0: return 1.0
    if b == 0: return math.inf
    return a / b
if MODE == "day_du":
    decision_rules = {}
    Dn = KQ["canh"]["n14"]["D"]; w = sum(1 for x, y in zip(Dn["HP2"], Dn["HP"]) if x and y and not hoa(x["lost"], y["lost"]) and x["lost"] < y["lost"])
    decision_rules["a_N14_HP2_thang_HP_lost"] = {"thang": w, "n": len(Dn["HP2"]), "dat": w >= 4}
    for sc, doi, can in (("k08", "PA", 5), ("ed", "SA", 5), ("k10", "PA", 4)):
        Dd = KQ["canh"][sc]["D"]; tl = {}
        for m in ("lost", "HD"):
            rr = [tile(x[m] if x else None, y[m] if y else None) for x, y in zip(Dd["HP2"], Dd["HP"])]; tl[m] = {"ti_so": rr, "trung_vi": stt.median(rr)}
        w2 = sum(1 for x, y in zip(Dd["HP2"], Dd[doi]) if x and y and not hoa(x["lost"], y["lost"]) and x["lost"] < y["lost"])
        decision_rules[f"b_{sc}"] = {"ti_so_HP2_HP": tl, "thang_vs_" + doi: w2, "can": can, "dat": tl["lost"]["trung_vi"] <= 1.10 and tl["HD"]["trung_vi"] <= 1.10 and w2 >= can}
    decision_rules["HP2_LA_CHINH"] = bool(decision_rules["a_N14_HP2_thang_HP_lost"]["dat"] and all(decision_rules[f"b_{sc}"]["dat"] for sc in ("k08", "ed", "k10")))
    KQ["luat_quyet_dinh"] = decision_rules
    MD += ["## Luật quyết định (ghi trước §5; tự tính, CHƯA rà)", "", "```", json.dumps(decision_rules, ensure_ascii=False, indent=1, default=str), "```", ""]
MD += ["Ghi chú: hỏng hai lần ⇒ ô trống và tính là thua cho HP2 trong luật quyết định (tỉ số = inf). Probe: không kiểm định, không áp luật quyết định (ghi trước §6)."]
ten = "BANG_PROBE.md" if MODE == "probe" else "BANG_HP2.md"
open(f"{O2}/bang/{ten}", "w").write("\n".join(MD) + "\n")
json.dump(KQ, open(f"{O2}/bang/KQ_HP2_{MODE}.json", "w"), ensure_ascii=False, indent=1, default=str)
print("XONG", ten)
