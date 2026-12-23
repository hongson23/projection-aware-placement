"""phan_tich_dot2.py (09/12/2026) — condensed Batch 2 table. NOT YET cross-reviewed when printed (every number must pass an independent review round before use).
E6a (bs1208/phan_tich/Dot2_E6a.{json,md}): measures = the ORIGINAL function mot() of n14d5/phan_tich_n14d5.py (md5 6ca9fae7, assert) — new runs read
  bs1208/doc_lap/<id>.json + bs1208/kq/<id>/thong_tin.json (only the module's two path variables DL, T are changed when called), old runs read as in the N14D5 table.
  Arms: U5b, td (PLACE), nn1x, unc8 (old, 1× by time) and nnEQ (bs_e6nn_*), nlEQ (bs_e6nl_*), saEQ (bs_e6sa_*) (same number of penalty evaluations as U5b).
  Two versions: without mesh repair (old doc_lap / bs1208/doc_lap) and WITH mesh repair (bs1208/doc_lap_sb for EVERY arm, cham_sb_n14.sh).
  Reports: median [Q1; Q3] over 15 pairs; counts of A better/tie/worse per pair and per cell (median over seeds), tie ⇔ |difference| ≤ TOL of phan_tich_n14d5;
  failed runs or missing numbers ⇒ LOSS for that arm in the pair (N14D5 rule). Also the ratio danh_gia_phat / U5b per run (dot2/cong/<id>.json).
E6b (bs1208/phan_tich/Dot2_E6b.{json,md}): (i) Packmol CPU: convergence, best f, round reached, remaining sphere overlap, core-seconds — nloop 2000 versus nloop 500
  (tom_tat.json); (ii) after import + scoring: measures of the N1 table = the ORIGINAL mot() of u5v2/n1/phan_tich_n1.py (md5 69037361, assert; adds arm PK2 = bs_pk2k_D5_<s>,
  read from bs1208 by changing the module's DL/O when called), without repair (doc_lap) and with repair (doc_lap_sb; old: u5v2/doc_lap_sb); pairs by seed PK2 − {U5b, P4, PK},
  tie ⇔ |difference| ≤ 1e-9 as in phan_tich_n1. Gates N0/C0 printed alongside."""
import os, sys, json, hashlib, importlib.util
import numpy as np
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); B = R + "/bo_dung_chung"; T = B + "/tang_dg"; BS = T + "/bs1208"; D2 = BS + "/dot2"
W2 = R + "/ngoai_packmol/e6b_0912"; OUT = BS + "/phan_tich"; os.makedirs(OUT, exist_ok=True)
def load(ten, p, m5):
    assert hashlib.md5(open(p, "rb").read()).hexdigest().startswith(m5), p
    sys.path.insert(0, os.path.dirname(p)); sp = importlib.util.spec_from_file_location(ten, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
def jl(p):
    try: return json.load(open(p))
    except (OSError, ValueError): return None
def tk(v):
    v = [float(a) for a in v if a is not None and a == a]
    if not v: return None
    q = np.quantile(v, [0.25, 0.5, 0.75]); return {"tv": float(q[1]), "q1": float(q[0]), "q3": float(q[2]), "n": len(v)}
def f_(s, n=None):
    if s is None: return "–"
    g = lambda a: f"{a:.3g}" if abs(a) < 1000 else f"{a:.0f}"
    return f"{g(s['tv'])} [{g(s['q1'])}; {g(s['q3'])}]" + ("" if n is None or s["n"] == n else f" (n={s['n']})")
def dem(a, b, tol):
    t = h = k = 0
    for x, y in zip(a, b):
        if x is None and y is None: h += 1
        elif x is None: k += 1
        elif y is None: t += 1
        elif abs(x - y) <= tol: h += 1
        elif x < y: t += 1
        else: k += 1
    return t, h, k

def e6a():
    P = load("phan_tich_n14d5", B + "/n14d5/phan_tich_n14d5.py", "6ca9fae7")
    ARMS = {"U5b": lambda c, s: (f"u5_n14d5_d5_{c}_U5b_{s}", 0), "td": lambda c, s: (f"u5_n14d5_d5_{c}_td_{s}", 0),
          "nn1x": lambda c, s: (f"u5_n14d5_d5_{c}_nn1x_{s}", 0), "unc8": lambda c, s: (f"u5_n14d5_d5_{c}_unc8_{s}", 0),
          "nnEQ": lambda c, s: (f"bs_e6nn_{c}_{s}", 1), "nlEQ": lambda c, s: (f"bs_e6nl_{c}_{s}", 1), "saEQ": lambda c, s: (f"bs_e6sa_{c}_{s}", 1)}
    NEW = ("nnEQ", "nlEQ", "saEQ")
    CAP = [("U5b", "nnEQ"), ("U5b", "nlEQ"), ("U5b", "saEQ"), ("td", "nnEQ"), ("td", "nlEQ"), ("td", "saEQ"), ("nnEQ", "nn1x"), ("nlEQ", "nn1x"), ("nlEQ", "nnEQ"), ("saEQ", "unc8")]
    CS = [(c, s) for c in P.CELL for s in P.SEED]; TH = P.CHINH + ["danh_gia_phat", "giay_dat", "kha_thi"]
    NS = {}
    for i, (c, s) in enumerate(CS):
        for nh in NEW:
            g = jl(f"{D2}/cong/{ARMS[nh](c, s)[0]}.json"); NS[ARMS[nh](c, s)[0]] = None if g is None else {"ti_le": g.get("ti_le"), "dat": g.get("dat"), "loi": g.get("loi")}
    md = ["# Đợt 2 rút gọn — E6a: thử–loại và SA với SỐ LẦN TÍNH PHẠT bằng PA-PLACE, khối N14 D5 (5 tế bào × seed 6541–6543)\n\n",
          "**CHƯA rà soát chéo.** Thước, TOL và luật lượt hỏng = `phan_tich_n14d5.py`. nn1x/unc8 = lượt cũ (0,21× / 0,39–0,72× theo giờ); "
          "nnEQ = thử–loại K tăng (27–31, so_lo 3); nlEQ = thử–loại K 6, so_lo tăng (≈ 14–16); saEQ = SA số vòng × f. PA-PLACE chỉ được viết "
          "'thắng cùng ngân sách' khi thắng CẢ nnEQ lẫn nlEQ.\n"]
    out = {"ngan_sach": NS, "ban": {}}
    for ban, data_old, data_new in (("khong_sua", P.DL, BS + "/doc_lap"), ("co_sua", BS + "/doc_lap_sb", BS + "/doc_lap_sb")):
        def mot(nh, c, s):
            i, moi = ARMS[nh](c, s); dl, t = P.DL, P.T
            if moi:
                if not os.path.exists(f"{BS}/xong/{i}"): return None
                P.DL, P.T = data_new, BS
            else: P.DL = data_old
            try: return P.mot(i)
            finally: P.DL, P.T = dl, t
        X = {nh: [mot(nh, c, s) for c, s in CS] for nh in ARMS}
        KQ = {"tk": {nh: {m: tk([x.get(m) if x else None for x in X[nh]]) for m in TH} for nh in ARMS}, "cap": {}}
        for a, b in CAP:
            for m in P.CHINH:
                va = [x.get(m) if x else None for x in X[a]]; vb = [x.get(m) if x else None for x in X[b]]
                med = lambda v, c: (lambda w: float(np.median(w)) if len(w) == 3 else None)([v[j] for j, (cc, _) in enumerate(CS) if cc == c and v[j] is not None])
                KQ["cap"][f"{a}-{b}:{m}"] = {"cap": dem(va, vb, P.TOL[m]), "te_bao": dem([med(va, c) for c in P.CELL], [med(vb, c) for c in P.CELL], P.TOL[m])}
        out["ban"][ban] = {"X": X, **KQ}
        md.append(f"\n## Bản {ban.replace('_', ' ')} mesh" + (" (bo_kiem_v3 + sua_mesh_dn be64c32d; mọi nhánh chấm lại ở bs1208/doc_lap_sb)" if ban == "co_sua" else " (= bảng N14D5 cũ)") + "\n\n")
        md.append("| nhánh | " + " | ".join(TH) + " |\n|" + "---|" * (len(TH) + 1) + "\n")
        for nh in ARMS: md.append(f"| {nh} | " + " | ".join(f_(KQ['tk'][nh][m], 15) for m in TH) + " |\n")
        md.append("\n| cặp A − B (cặp \\| tế bào) | " + " | ".join(P.CHINH) + " |\n|" + "---|" * (len(P.CHINH) + 1) + "\n")
        for a, b in CAP: md.append(f"| {a} − {b} | " + " | ".join("{}/{}/{} \\| {}/{}/{}".format(*KQ['cap'][f'{a}-{b}:{m}']['cap'], *KQ['cap'][f'{a}-{b}:{m}']['te_bao']) for m in P.CHINH) + " |\n")
    for nh, lo, hi in (("nnEQ", 0.95, 1.10), ("nlEQ", 0.0, 1.10), ("saEQ", 0.95, 1.10)):
        k = "bs_e6" + {"nnEQ": "nn", "nlEQ": "nl", "saEQ": "sa"}[nh]; tl = {i: v["ti_le"] for i, v in NS.items() if i.startswith(k) and v and v["ti_le"] is not None}
        md.append(f"\nTỉ lệ số lần tính phạt / U5b, {nh}: n={len(tl)}, min {min(tl.values()) if tl else '–'}, max {max(tl.values()) if tl else '–'}; "
                  f"ngoài [{lo}; {hi}]: {[i for i, v in tl.items() if not lo <= v <= hi]}" + ("; < 0,95 (dừng sớm, phải khai): " + str([i for i, v in tl.items() if v < 0.95]) if nh == "nlEQ" else "") + "\n")
    json.dump(out, open(f"{OUT}/Dot2_E6a.json", "w"), ensure_ascii=False, indent=1, default=float); open(f"{OUT}/Dot2_E6a.md", "w").write("".join(md))

def e6b():
    N = load("phan_tich_n1", T + "/u5v2/n1/phan_tich_n1.py", "69037361")
    N.NHANH["PK2"] = ("Packmol nloop 2000", lambda o, s: f"bs_pk2k_{o}_{s}")
    md = ["# Đợt 2 rút gọn — E6b: Packmol ở D5, nloop 2000 (4× mặc định), 10 cấu hình đã giữ của bảng N1\n\n**CHƯA rà soát chéo.**\n\n",
          "Cổng: " + "; ".join(f"{g}: {(jl(f'{D2}/cong/{g}.json') or {}).get('dat')}" for g in ("N0", "C0")) + f"; P0: {os.path.exists(W2 + '/PK_P0_DAT')}\n\n",
          "| seed | k | hội tụ (500 → 2000) | f tốt nhất (500 → 2000) | vòng đạt f tốt nhất | chồng cầu max µm (500 → 2000) | cặp chồng > 0,01 µm | lõi-giây 2000 | giây 500 (cũ) | f 500 vòng đầu trùng |\n|---|---|---|---|---|---|---|---|---|---|\n"]
    CPU = {}
    for s in N.SEED:
        c = [x for x in json.load(open(f"{D2}/pk2k_cau_hinh.json")) if x["seed"] == s][0]; t = jl(f"{W2}/thu/D5_{s}_k{c['k']}_nl2000/tom_tat.json"); CPU[s] = t
        if t is None: md.append(f"| {s} | {c['k']} | (chưa có) |||||||| \n"); continue
        lg = t["loi_giay"] or {}
        md.append(f"| {s} | {c['k']} | {t['cu']['hoi_tu']} → {t['moi']['hoi_tu']} | {t['cu']['f_tot_nhat_log']:.4g} → {t['moi']['f_tot_nhat_log']:.4g} | "
                  f"{t['moi']['vong_dat_f_tot_nhat']} | {t['cu_chong_cau_max_um']:.3f} → {t['chong_cau_max_um']:.3f} | {t['cu_so_cap_cau_chong_tren_0.01um']} → "
                  f"{t['so_cap_cau_chong_tren_0.01um']} | {lg.get('loi_giay')} | {t['cu']['giay_tuong']} | {t['f_trung_cac_vong_dau']['trung']} |\n")
    KQ = {"cpu": CPU, "ban": {}}
    for ban, data_new, data_old in (("khong_sua", BS + "/doc_lap", T + "/u5v2/doc_lap"), ("co_sua", BS + "/doc_lap_sb", T + "/u5v2/doc_lap_sb")):
        def mot(nh, s):
            dl, o = N.DL, N.O
            if nh == "PK2":
                if not os.path.exists(f"{BS}/xong/bs_pk2k_D5_{s}"): return None
                N.DL, N.O = data_new, BS
            else: N.DL = data_old
            try: return N.mot(nh, "D5", s)
            finally: N.DL, N.O = dl, o
        X = {nh: [mot(nh, s) for s in N.SEED] for nh in ("U5b", "P4", "PK", "PK2")}
        TH = ["HD_max", "HD_p95", "Vmat_pt", "Vmat_tru_ER_pt", "n_mat", "n_bep", "Gc_K", "V_test_tru_43b"]
        kb = {"tk": {nh: {m: tk([x.get(m) if x else None for x in X[nh]]) for m in TH} for nh in X}, "cap": {}}
        for a, b in (("PK2", "U5b"), ("PK2", "P4"), ("PK2", "PK")):
            for m in TH: kb["cap"][f"{a}-{b}:{m}"] = dem([x.get(m) if x else None for x in X[a]], [x.get(m) if x else None for x in X[b]], 1e-9)
        KQ["ban"][ban] = {"X": X, **kb}
        md.append(f"\n## Sau nhập + chấm, bản {ban.replace('_', ' ')}\n\n| nhánh | " + " | ".join(TH) + " |\n|" + "---|" * (len(TH) + 1) + "\n")
        for nh in X: md.append(f"| {N.NHANH[nh][0]} | " + " | ".join(f_(kb['tk'][nh][m], 10) for m in TH) + " |\n")
        md.append("\n| cặp (A tốt/hoà/kém) | " + " | ".join(TH) + " |\n|" + "---|" * (len(TH) + 1) + "\n")
        for a, b in (("PK2", "U5b"), ("PK2", "P4"), ("PK2", "PK")): md.append(f"| {a} − {b} | " + " | ".join("{}/{}/{}".format(*kb['cap'][f'{a}-{b}:{m}']) for m in TH) + " |\n")
    json.dump(KQ, open(f"{OUT}/Dot2_E6b.json", "w"), ensure_ascii=False, indent=1, default=float); open(f"{OUT}/Dot2_E6b.md", "w").write("".join(md))

if __name__ == "__main__":
    for f in (e6a, e6b):
        try: f(); print("XONG", f.__name__)
        except Exception as e: print("LOI", f.__name__, repr(e))
