"""dung_sai_cong.py (08/12/2026, code review round 4) — SHARED tolerances for kiem_cong.py (g4, g6, g6tv) and phan_tich_e2a.cong_qua.
Bit-identical gates (g1–g5): tu_the exactly equal, same selected restart and danh_gia_phat; P: |ΔP| ≤ TOL_P_BIT·|P|.
Rounded-pose loading gate (t 7, R 9 digits): |ΔP| ≤ TOL_P_NAP·|P_luu| + SAN_P_NAP; D̂, Ĝ, top-8 values, D_tat_ca: |Δ| ≤ TOL_D_UM (µm);
top-8 names and order exactly equal; D_goc ≡ du_bao_gc, G_goc ≡ du_bao_gc, V_vanh: exactly equal (compared within the same run)."""
import json
TOL_P_BIT = 1e-12; TOL_P_LOAD = 1e-5; FLOOR_P_LOAD = 1e-9; TOL_D_UM = 1e-5
def p_bit(a, b): return abs(a - b) <= TOL_P_BIT * abs(b)
def p_load(P_dung, P_luu): return abs(P_dung - P_luu) <= TOL_P_LOAD * abs(P_luu) + FLOOR_P_LOAD
def gate_load_pose(d):
    """d = contents of thong_tin_dubao.json. Returns (qua: bool, chi_tiet: dict). Recomputed from raw values: ket_qua.goc.D (= du_bao_gc, bit-identical
    per D_goc_trung_du_bao_gc) against log u5.cau_hinh[k_nap] of the source run (tu_the_tu)."""
    cg = d["cong"]; ct = {}
    ct["D_goc_trung_du_bao_gc"] = bool(cg.get("D_goc_trung_du_bao_gc")); ct["G_goc_trung_du_bao_gc"] = bool(cg.get("G_goc_trung_du_bao_gc"))
    ct["V_vanh_trung_log"] = bool(cg.get("V_vanh_trung_log", False)); ct["co_log_u5"] = bool(cg.get("co_log_u5"))
    ct["P_nap"] = p_load(cg["P_dung"], cg["P_luu"]); ct["thong_tin_dP"] = cg["P_dung"] - cg["P_luu"]
    ghi = None
    for c in ((json.load(open(d["tu_the_tu"])).get("bao_cao_bo_tri") or {}).get("u5") or {}).get("cau_hinh", []):
        if int(c["k"]) == int(d["k_nap"]): ghi = c
    if ghi is None: ct["co_log_u5"] = False; return False, ct
    D = d["ket_qua"]["goc"]["D"]; G = d["ket_qua"]["goc"]["G"]
    ct["thong_tin_dG"] = G - ghi["G_du_bao"]; ct["G_log"] = abs(ct["thong_tin_dG"]) <= TOL_D_UM
    top = sorted(D.items(), key=lambda x: -x[1])[:8]; tl = [list(x) for x in ghi["top"]]
    ct["top8_ten_trung"] = [k for k, _ in top] == [k for k, _ in tl]
    dt = max([abs(a[1] - b[1]) for a, b in zip(top, tl)] or [0.0]); ct["thong_tin_d_top8"] = dt; ct["top8_gia_tri"] = ct["top8_ten_trung"] and dt <= TOL_D_UM
    if "D_tat_ca" in ghi:
        L = ghi["D_tat_ca"]; ks = set(L) | set(D); into = max([abs(float(D.get(k, 0.0)) - float(L.get(k, 0.0))) for k in ks] or [0.0])
        ct["thong_tin_d_D_tat_ca"] = into; ct["thong_tin_so_khoa"] = [len(L), len(D)]; ct["D_tat_ca_log"] = into <= TOL_D_UM
    qua = all(v for k, v in ct.items() if not k.startswith("thong_tin") and isinstance(v, bool))
    return qua, ct
