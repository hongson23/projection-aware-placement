"""hieu_chinh_a2.py (19/12/2026) — calibration of D̂ against HD measured on A2 runs (protocol E2(a)): K08 (6511–6516), D5 (6511–6515), TV-real (7311–7315).
READ-ONLY; CPU. NOT YET cross-reviewed. Statistics functions `sp` and `thongke` taken VERBATIM from bs1208/ra_soat_0812/rs_e2a.py (calibration code already reviewed for PA/P4,
[RS-SB] §1b/§1d; text cut from 'def sp(' to 'G = collections', exec) ⇒ same definition of ρ, ρ by m_active (m = 1, 2, ≥ 3), exceeding D̂ + h, …
Data: bosung1219/e2/kq/e2a2_*/thong_tin_dubao.json (D̂ at M = 4096 fixed surface samples, `ket_qua.M4096.bo_phan` — no ER, as in E2(a));
part HD = max(ban_u5b.hd_truoc_sau[q]) of the source A2 run (as in rs_e2a); TV: HD from n2.json added for parts missing the key (HDfull, as in rs_e2a).
Gates (reported alongside): cong.* of each E2 run (recomputed D̂ matches the D̂ recorded by the A2 run). Output: bosung1219/e2/HIEU_CHINH_A2.json."""
import json, glob, os, hashlib, collections
import numpy as np
from scipy.stats import spearmanr, kendalltau
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
O = "bo_dung_chung/tang_dg"; E = f"{O}/bs1208/bosung1219/e2"; SRC = f"{O}/bs1208/ra_soat_0812/rs_e2a.py"
s = open(SRC).read(); md5 = hashlib.md5(s.encode()).hexdigest()
ns = {"np": np, "spearmanr": spearmanr, "kendalltau": kendalltau, "collections": collections}
exec(compile(s[s.index("def sp("):s.index("G = collections.defaultdict")], SRC, "exec"), ns); thongke = ns["thongke"]
out = {"trang_thai": "CHUA ra soat cheo", "ma_thong_ke": SRC, "md5_rs_e2a": md5}; rows = []; kiem = collections.Counter(); cong = {}
for f in sorted(glob.glob(f"{E}/kq/e2a2_*/thong_tin_dubao.json")):
    id_ = os.path.basename(os.path.dirname(f)); d = json.load(open(f)); p = id_.split("_"); grp = {"k08": "k08", "d5": "D5", "tv": "TV"}[p[1]]; sd = int(p[2])
    src_p = d["tu_the_tu"]; raw = open(src_p, "rb").read(); src = json.loads(raw)
    kiem["md5_ok"] += hashlib.md5(raw).hexdigest() == d["md5_tu_the_tu"]; kiem["seed_ok"] += (src["seed"] == sd == d["seed"])
    kiem["knap_ok"] += int(d["k_nap"]) == int(src["bao_cao_bo_tri"]["cau_hinh_chon"])
    hd_src = (src.get("ban_u5b") or {}).get("hd_truoc_sau") or {}
    kiem["M4096"] += (d["ket_qua"]["M4096"]["M_nho"] == 4096 and d["ket_qua"]["M4096"]["M_lon"] == 4096)
    bp = d["ket_qua"]["M4096"]["bo_phan"]; kiem["ER_in_bp"] += ("luoi_noi_chat" in bp)
    cong[id_] = {k: v for k, v in d["cong"].items() if not isinstance(v, dict)}
    n2 = json.load(open(os.path.join(os.path.dirname(src_p), "n2.json")))["bo_phan"] if grp == "TV" else None
    for q, (Dh, ma, lt) in bp.items():
        if q == "luoi_noi_chat": continue
        v = hd_src.get(q); HD = max(v) if v else None; HDn2 = None
        if n2 is not None and q in n2 and n2[q]["hd"] is not None: HDn2 = max(n2[q]["hd"])
        rows.append(dict(g=grp, m="A2", s=sd, q=q, loai=d["loai"].get(q), D=Dh, ma=ma, lt=lt, HD=HD, HDn2=HDn2, h=d["h1"]))
out["kiem"] = dict(kiem); out["kiem"]["n_luot"] = len(cong)
out["cong"] = cong; out["cong_tom_tat"] = {k: sum(1 for c in cong.values() if c.get(k) is True) for k in ("D_goc_trung_du_bao_gc", "G_goc_trung_du_bao_gc", "G_trung_log", "D_tat_ca_trung_log", "top8_trung_log", "V_vanh_trung_log")}
out["cong_tom_tat"]["lech_P_tuong_doi_max"] = max(c["lech_P_tuong_doi"] for c in cong.values())
G = collections.defaultdict(list)
for r in rows: G[r["g"]].append(r)
out["chinh"] = {f"{g}|A2": thongke(v, "HD") for g, v in sorted(G.items())}
if "TV" in G:
    for r in G["TV"]: r["HDfull"] = r["HD"] if r["HD"] is not None else r["HDn2"]
    out["TV_day_du|A2"] = thongke(G["TV"], "HDfull")
    miss = [r for r in G["TV"] if r["HD"] is None]
    out["TV_thieu_khoa|A2"] = {"n": len(miss), "HDn2_0": sum(r["HDn2"] == 0 for r in miss), "HDn2_None": sum(r["HDn2"] is None for r in miss),
                               "D0": sum(r["D"] == 0 for r in miss), "m0": sum(r["ma"] == 0 for r in miss)}

try: out["doi_chieu_PA_P4"] = {k: {x: v.get(x) for x in ("n", "rho", "rho_m2", "n_m2", "rho_m3", "n_m3", "n_vuot", "pt_vuot", "pt_D0", "rho_theo_seed")} for k, v in json.load(open(f"{O}/bs1208/ra_soat_0812/rs_e2a.json"))["chinh"].items()}
except Exception as e: out["doi_chieu_PA_P4"] = repr(e)
json.dump(out, open(f"{E}/HIEU_CHINH_A2.json", "w"), indent=1, ensure_ascii=False, default=str)
print(json.dumps({k: out[k] for k in ("kiem", "cong_tom_tat")}, ensure_ascii=False, default=str))
for k, v in out["chinh"].items(): print(k, {x: v[x] for x in ("n", "rho", "rho_m1", "n_m1", "rho_m2", "n_m2", "rho_m3", "n_m3", "n_m0", "n_vuot", "pt_vuot", "pt_D0", "pt_H0", "pt_H_lt_h", "rho_theo_seed", "HD_q", "D_q", "rho_D_gt0", "rho_m0_excl")})
if "TV_day_du|A2" in out: v = out["TV_day_du|A2"]; print("TV_day_du", {x: v[x] for x in ("n", "rho", "rho_m2", "rho_m3", "n_vuot", "pt_vuot", "pt_D0", "rho_theo_seed")}, out["TV_thieu_khoa|A2"])
