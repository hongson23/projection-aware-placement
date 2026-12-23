"""
kiem3.py — INDEPENDENT CHECKER version 3: evaluates against the FACT rule set v1.2 (frozen 11/11/2026) with TWO verdicts.

  * su_that : measured value vs the FACT RANGE extracted from the text (so_trong_van_ban) of rule v1.2; for group B (the rule text says explicitly
              "≤ parameter X") parameter X is used to quantify the fact predicate.
  * tham_so : measured value vs the DRAWN/CHOSEN VALUE in tham_so_quy_uoc_v1_2 (group A of DoiChieu: drawn counts, drawn ranges, conventional gaps).
  * Each old convention rule (v4.1 / v1.4) that is no longer a rule → "kiem_tham_so" (tham_so verdict only), thresholds read from the parameter file.
  * Parts of the rule text that cannot be measured on the mesh → KHONG_KIEM_DUOC (whole rule) or MOT_PHAN (one clause); NEVER counted as PASS.

Independent: reads only phat_bieu / so_trong_van_ban / khong_the_hien_co_chu_dich (+ id, lop, luat_cung, nhan) of the rules and the parameter file
(luat_v12.py); does not read the `may` field, the code or the builder spec. Geometry: kiem2.py / kiem_thucvat.py (v2, which passed the GPU = CPU
equivalence gate), with the conventional thresholds now read from the parameter file.

Usage:  python check_v3.py <thu_muc> [--vat dong_vat|thuc_vat] [--lop KHTN6|Sinh10]
Writes: <thu_muc>/kiem3.json, <thu_muc>/kiem3.csv (one row per cell × rule × verdict).
"""
import os, sys, json, csv, time, argparse, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rules_v12 as LV
import check_v2 as K
import check_plant as T

EPS = float(LV.P("chung.eps_giao_um3"))
CONTACT_MAX = float(LV.P("chung.tiep_xuc_toi_da_um"))
DS = float(LV.P("chung.dung_sai_khoang"))
DAT, TRUOT, UNCHECKABLE, PARTIAL, NOT_APPLICABLE, NO_PARAM = "DAT", "TRUOT", "KHONG_KIEM_DUOC", "MOT_PHAN", "KHONG_AP_DUNG", "KHONG_CO_THAM_SO"

def trong(x, lo, hi, tol=0.0):
    return x is not None and not (isinstance(x, float) and np.isnan(x)) and lo * (1 - tol) - 1e-12 <= x <= hi * (1 + tol) + 1e-12

def ca(bo_phan, gia_tri, *, st=None, ts=None):
    """st = (dat, nguong_chu) for the fact verdict; ts = (dat, nguong_chu, [parameter ids]) for the parameter verdict."""
    d = {"bo_phan": bo_phan, "gia_tri": gia_tri}
    if st is not None:
        d["dat_su_that"] = bool(st[0]); d["nguong_su_that"] = st[1]
    if ts is not None:
        d["dat_tham_so"] = bool(ts[0]); d["nguong_tham_so"] = ts[1]; d["tham_so"] = list(ts[2])
    return d

def tong(cas, khoa, no_measure=None, has_measure=True):
    """khong_do: describes the part of the rule text that CANNOT be measured (→ MOT_PHAN if the rest passes; KKD if nothing measurable remains)."""
    xs = [c for c in cas if ("dat_" + khoa) in c]
    if any(not c["dat_" + khoa] for c in xs):
        return TRUOT
    if not xs or not has_measure:
        return UNCHECKABLE if (khoa == "su_that" or no_measure) else NO_PARAM
    return PARTIAL if no_measure else DAT

class RuleSet:
    def __init__(self, vat, lop):
        self.vat = vat; self.lop = lop; self.out = []

    def them(self, rid, cas, *, no_measure_fact=None, no_measure_param=None, uncheckable_fact=None, cach_hieu="", nhom="", ghi=""):
        L = LV.luat(self.vat, rid)
        st = UNCHECKABLE if uncheckable_fact else tong(cas, "su_that", no_measure_fact)
        ts = tong(cas, "tham_so", no_measure_param)
        r = {"id": rid, "phat_bieu": L["phat_bieu"], "so_trong_van_ban": L["so_trong_van_ban"],
             "khong_the_hien_co_chu_dich": L["khong_the_hien_co_chu_dich"], "lop": L["lop"], "luat_cung": L["luat_cung"],
             "nhom_doi_chieu": nhom, "cach_hieu": cach_hieu, "ghi": ghi,
             "phan_khong_do_duoc_su_that": uncheckable_fact or no_measure_fact, "phan_khong_do_duoc_tham_so": no_measure_param,
             "trang_thai_su_that": st, "trang_thai_tham_so": ts, "so_ca": len(cas), "ca": cas}
        if self.lop not in (L["lop"] or []):
            r["neu_ap_dung"] = {"su_that": st, "tham_so": ts}
            r["trang_thai_su_that"] = r["trang_thai_tham_so"] = NOT_APPLICABLE
        self.out.append(r)
        return r

def dien_tich_cham(A, LB, tol):
    d = np.sqrt(LB.kc2_diem(A.luoi.V))
    ok = (d[A.luoi.F] <= tol).all(1)
    V = A.luoi.V; F = A.luoi.F[ok]
    if len(F) == 0:
        return 0.0
    return float(0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1).sum())

def surf_gap(A, B):
    """EXACT surface A – surface B distance: U0 = min two-sided vertex→triangle distance is an attained upper bound;
    kc_mat_mat with radius R = U0(1+1e-9) gives the exact value (≤ U0) without enumerating distant pairs."""
    U0 = min(float(np.sqrt(B.luoi.kc2_diem(A.luoi.V)).min()), float(np.sqrt(A.luoi.kc2_diem(B.luoi.V)).min()))
    if U0 <= 0:
        return 0.0
    d, cx = K.kc_mat_mat(A.luoi, B.luoi, U0 * (1 + 1e-9) + 1e-9)
    return float(min(d, U0))

def surely_disjoint(SA, SB):
    """True ⇔ it is PROVEN that the two solids (surfaces SA, SB) are disjoint ⇒ intersection volume = 0, exactly what the boolean would return:
    (i) every vertex of the mesh with fewer vertices is farther from the other surface than its longest edge ⇒ the surfaces do not touch;
    (ii) one vertex on each side lies outside the other solid (winding number < 0,5, away from the surface) ⇒ neither solid contains the other.
    Not provable → False (the full boolean is then computed)."""
    X, Y = (SA, SB) if len(SA.V) <= len(SB.V) else (SB, SA)
    U = float(np.sqrt(Y.kc2_diem(X.V)).min())
    if not (U > X.Lmax > 0):
        return False
    return bool(Y.winding(X.V[:1])[0] < 0.5 and X.winding(Y.V[:1])[0] < 0.5)

def penetration_depth(SA, SB, k=8, border=0.05):
    """Largest PENETRATION DEPTH (µm) of the intersection of two solids with surfaces SA, SB (kiem2.Luoi): dense sampling of (k+1)(k+2)/2 barycentric
    points on EVERY triangle of each surface inside the common box (+le), keeping points inside the other solid (winding number > 0,5),
    depth = distance to the other surface; max over both directions. (Review 12/11: not measured at vertices — vertices are blind to chord wedges.)"""
    lo = np.maximum(SA.lo, SB.lo) - border; hi = np.minimum(SA.hi, SB.hi) + border
    if np.any(hi < lo):
        return 0.0
    u, v = np.meshgrid(np.arange(k + 1), np.arange(k + 1), indexing="ij"); m = (u + v) <= k
    b = np.stack([u[m], v[m]], 1) / k; w = np.stack([1 - b.sum(1), b[:, 0], b[:, 1]], 1)
    best = 0.0
    for X, Y in ((SA, SB), (SB, SA)):
        C = X.V[X.F].mean(1); R = np.linalg.norm(X.V[X.F] - C[:, None], axis=2).max(1)
        sel = np.where(np.all((C + R[:, None] >= lo) & (C - R[:, None] <= hi), 1))[0]
        for i in range(0, len(sel), 20000):
            P = np.einsum("bj,fjd->fbd", w, X.V[X.F[sel[i:i + 20000]]]).reshape(-1, 3)
            kk = Y.winding(P) > 0.5
            if kk.any():
                best = max(best, float(np.sqrt(Y.kc2_diem(P[kk])).max()))
    return best

def nucleus_not_genus0(C):
    """Pre-registration v12.1 §9: returns a reason (string) if the NUCLEUS SOLID (kiem2 khoi_dac_nhan) is not an exact genus-0 case,
    None if genus 0. 'Genus 0' ⇔ solid built from an outer surface of genus 0 (cach = mat_ngoai_giong0_chinh_xac). Outer surface genus ≥ 1
    (solid = voxel morphological closing, or = the material itself with a tunnel) or a build error → not genus 0."""
    nhan = C.get("nhan")
    if nhan is None:
        return None
    K.solidify(nhan)
    dc = nhan.solid_method or {}
    g = dc.get("giong_mat_ngoai")
    if dc.get("cach") == "mat_ngoai_giong0_chinh_xac" and g == 0:
        return None
    try:
        gd = int(nhan.solid_man.genus()) if nhan.solid_man is not None else None
    except Exception:
        gd = None
    return "khoi dac nhan khong genus 0 (cach = %s, giong mat ngoai = %s, giong khoi dac dung = %s)" % (dc.get("cach"), g, gd)

THR_MC0 = "độ sâu xuyên ≤ chung.tiep_xuc_toi_da_um = %g µm (PI duyệt 12/11/2026; khe ≥ 0, được chạm)" % CONTACT_MAX

ANCESTORS_ANIMAL = {("nhan_con", "nhan"), ("trung_tu", "trung_the"), ("tui_golgi", "golgi"), ("mao", "ti_the"),
              ("lo_nhan", "nhan"), ("mang_nhan", "nhan")}

def _replace_convention(vat):
    """old convention-rule id → the parameter ids that replace it (field thay_luat_quy_uoc of the parameter file)."""
    m = collections.defaultdict(list)
    for p in LV._PARAMS_RAW["tham_so"]:
        for x in (p.get("thay_luat_quy_uoc") or []):
            v, _, rid = str(x).partition(":")
            if v == vat:
                m[rid.split(" ")[0].strip()].append(p["id"])
    return m

def check_params_old(RESULTS_old, vat, skip_ids):
    """Old convention rule (no longer a fact rule) → PARAMETER check (verdict tham_so; cases as in v2,
    thresholds read from the parameter file)."""
    thay = _replace_convention(vat); out = []
    for r in RESULTS_old:
        if r["id"] in skip_ids:
            continue
        cas = r.get("ca_tat_ca", r["ca_truot"] + r["ca_dat_mau"])
        out.append({"id": r["id"], "phat_bieu_cu": r["phat_bieu"], "tham_so": thay.get(r["id"], []),
                    "trang_thai_tham_so": r["trang_thai"], "neu_ap_dung": r.get("neu_ap_dung"), "so_ca": len(cas),
                    "ca": [dict(c, dat_tham_so=bool(c.get("dat", True)), nguong_tham_so=c.get("nguong")) for c in cas],
                    "cach_hieu": r.get("cach_hieu"), "ly_do": r.get("ly_do")})
    return out

def _old(RESULTS_old):
    return {r["id"]: r for r in RESULTS_old}

def _cases(r):
    return r.get("ca_tat_ca", r["ca_truot"] + r["ca_dat_mau"]) if r else []

def eval_animal(C, lop):
    tb, mang, nhan = C["tb"], C["mang"], C["nhan"]; cu = _old(C["KQ"]); B = RuleSet("dv", lop); P = LV.P
    by_type = tb.theo_loai

    n_m, s_m = LV.COUNT("dv", "1.1", "màng"); n_n, s_n = LV.COUNT("dv", "1.1", "nhân")
    cs = [ca("mang", len(by_type.get("mang", [])) - 0 if not tb.missing_by_type.get("mang") else "MAT", st=(len(by_type.get("mang", [])) == n_m and not tb.missing_by_type.get("mang"), s_m)),
          ca("nhan", len(by_type.get("nhan", [])), st=(len(by_type.get("nhan", [])) == n_n and not tb.missing_by_type.get("nhan"), s_n))]
    for c in _cases(cu.get("1.1"))[2:]:
        cs.append(ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])))
    B.them("1.1", cs, cach_hieu="Đếm màng = 1, nhân = 1 (so_trong_van_ban); chất tế bào = khối màng − khối nhân > ε; nhân trong màng.")

    cs = []
    if mang is not None:
        e = mang.kich_thuoc(); lo, s_lo = LV.LOWER_BOUND("dv", "1.2a", "đường kính"); pid, hi, s_hi = LV.STRING_PARAMS("dv", "1.2a", "cận trên")
        cs.append(ca(mang.ten, {"kich_thuoc_obb_um": [round(x, 3) for x in e], "the_tich_um3": round(mang.the_tich, 2)},
                     st=(min(e) >= lo * (1 - DS) and mang.the_tich > 0, "khối 3 chiều, mọi cạnh OBB " + s_lo),
                     ts=(max(e) <= hi * (1 + DS), "mọi cạnh OBB ≤ %g µm" % hi, [pid])))
    else:
        cs.append(ca("mang", "khong co", st=(False, "phai co mang")))
    B.them("1.2a", cs, nhom="B", cach_hieu="Đường kính = ba cạnh hộp bao định hướng; sự thật: ≥ 10 µm (lời); cận trên 30 µm là THAM SỐ chọn (phán quyết tham_so).")

    cs = [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(cu.get("1.3")) if "thong tin" not in str(c.get("nguong"))]
    for c in _cases(cu.get("1.3")):
        if "thong tin" in str(c.get("nguong")) and isinstance(c.get("gia_tri"), (int, float)):
            lt = tuple(P("dv.lech_tam"))
            cs.append(ca(c["bo_phan"], c["gia_tri"], ts=(trong(c["gia_tri"], *lt), "lệch tâm / bán kính trong %s" % (lt,), ["dv.lech_tam"])))
    B.them("1.3", cs, cach_hieu="1 nhân, khối đặc liền, trong tế bào (sự thật); lệch tâm chỉ là tham số vẽ dv.lech_tam.")

    B.them("1.4a", [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(cu.get("1.4a"))], cach_hieu="Khối nhân − khối màng ≤ ε.")

    cs = []; r0, r1, s_r = LV.RANGE("dv", "1.5", "tỉ số"); w0, w1, s_w = LV.RANGE("dv", "1.5", "rộng")
    dn = tuple(P("dv.dai_nhan"))
    for c in _cases(cu.get("1.5")):
        g = c["gia_tri"]
        if isinstance(g, (int, float)):
            cs.append(ca(c["bo_phan"], g, st=(trong(g, r0, r1, DS), s_r)))
        elif isinstance(g, list):
            cs.append(ca(c["bo_phan"], g, st=(all(trong(x, w0, w1, DS) for x in g), s_w + " (mọi cạnh OBB)"),
                         ts=(trong(g[0] / 2, *dn), "nửa trục dài (cạnh OBB lớn / 2) trong %s µm" % (dn,), ["dv.dai_nhan"])))
        else:
            cs.append(ca(c["bo_phan"], g, st=(c["dat"], c["nguong"])))
    B.them("1.5", cs, cach_hieu="(i) tỉ số đường kính cầu tương đương khối đặc nhân / khối tế bào; (ii) mọi cạnh OBB nhân. Tham số: nửa trục dài dv.dai_nhan.")

    nc = by_type.get("nhan_con", []); n0, n1, s_c = LV.RANGE("dv", "4.2a", "nhân con", 0); k0, k1, s_k = LV.RANGE("dv", "4.2a", "rộng")
    n_nucleolus = tuple(P("dv.so_nhan_con")); nucleolus_len = tuple(P("dv.dai_nhan_con"))
    cs = [ca("nhan_con", len(nc), st=(trong(len(nc), n0, n1) and not tb.missing_by_type.get("nhan_con"), s_c),
             ts=(trong(len(nc), *n_nucleolus), "số vẽ %s" % (n_nucleolus,), ["dv.so_nhan_con"]))]
    for b in nc:
        e = b.kich_thuoc()
        cs.append(ca(b.ten, [round(x, 3) for x in e], st=(all(trong(x, k0, k1, DS) for x in e), s_k + " (mọi cạnh OBB)"),
                     ts=(trong(e[0] / 2, *nucleolus_len), "bán kính (cạnh OBB lớn / 2) trong %s" % (nucleolus_len,), ["dv.dai_nhan_con"])))
        r = K.chua(b, nhan, 0.0) if nhan is not None else {"trong": False, "ngoai_um3": None}
        cs.append(ca(b.ten, "ngoai khoi nhan %s µm³" % r["ngoai_um3"], st=(r["trong"], "nằm trong khối đặc nhân")))
    B.them("4.2a", cs, no_measure_fact="'không có màng bao' — chi tiết bên trong, không có trên mesh bao", nhom="A",
           cach_hieu="Sự thật: số 1–5, mỗi cái rộng 0,5–5 µm, trong nhân. Tham số: số vẽ dv.so_nhan_con, bán kính vẽ dv.dai_nhan_con.")

    B.them("4.3a", [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(cu.get("4.3a"))], cach_hieu="Ti thể ⊂ khối màng, không giao khối đặc nhân.")

    t0, t1, s_t = LV.RANGE("dv", "4.3b", "tiết diện"); dt = tuple(P("dv.dai_ti_the")); tl = tuple(P("dv.ti_le_rong_dai_ti_the"))
    cs = []
    for c in _cases(cu.get("4.3b")):
        g = c["gia_tri"]
        if not isinstance(g, dict):
            cs.append(ca(c["bo_phan"], g, st=(c["dat"], c["nguong"]))); continue
        w, sw, dai = g["rong_day_cuc_bo"], g["sai_so_day"], g["dai"]
        ok = trong(w, t0, t1, DS) or (w < t0 and w + sw >= t0)
        cs.append(ca(c["bo_phan"], {"tiet_dien_um": w, "sai_so": sw, "dai_um": dai},
                     st=(ok, s_t + " (độ dày cục bộ = 2 × bán kính cầu nội tiếp lớn nhất; sai số đo nghiêng về ĐẠT)"),
                     ts=(trong(dai / 2, *dt) and trong(w / dai if dai else float('nan'), *tl),
                         "nửa dài %s µm và rộng/dài %s" % (dt, tl), ["dv.dai_ti_the", "dv.ti_le_rong_dai_ti_the", "kiem.dv.NG_CONG_43B"])))
    B.them("4.3b", cs, nhom="A", cach_hieu="Tiết diện = độ dày cục bộ ∈ 0,2–1 µm (sự thật v1.2). Dài/tỉ lệ rộng–dài là tham số vẽ.")

    er = by_type.get("luoi_noi_chat", []); pid, tx, s_tx = LV.STRING_PARAMS("dv", "4.4a", "ER")
    cs = [ca("luoi_noi_chat", t, st=(False, "phai co")) for t in tb.missing_by_type.get("luoi_noi_chat", [])]
    if not er:
        cs.append(ca("luoi_noi_chat", "khong co", st=(False, "phai co")))
    for b in er:
        if nhan is None:
            cs.append(ca(b.ten, "khong co nhan", st=(False, s_tx))); continue
        d = float(K.kc_mat_mat(b.luoi, nhan.luoi, 1.0)[0]); S = dien_tich_cham(b, nhan.luoi, tx)
        cs.append(ca(b.ten, {"khe_um": round(d, 6), "dien_tich_cham_um2": round(S, 5)}, st=(d <= tx and S > 0, s_tx)))
    B.them("4.4a", cs, nhom="B", no_measure_fact="ER hạt/trơn, ribosome, 'trải khắp chất tế bào' (khong_the_hien_co_chu_dich)",
           cach_hieu="ER chạm mặt ngoài nhân: khe chính xác ≤ chung.tiep_xuc_toi_da_um và diện tích mặt ER có cả 3 đỉnh cách nhân ≤ ngưỡng > 0.")

    go = by_type.get("golgi", []); g0, g1, s_g = LV.RANGE("dv", "4.5a", "túi"); r0_, r1_, s_rg = LV.RANGE("dv", "4.5a", "rộng")
    n_golgi_sacs = tuple(P("dv.so_tui_golgi_ve")); cs = []; uncheckable = None
    for b in go:
        if b.so_khoi >= 2:
            cs.append(ca(b.ten, b.so_khoi, st=(trong(b.so_khoi, g0, g1), s_g), ts=(trong(b.so_khoi, *n_golgi_sacs), "số túi vẽ %s" % (n_golgi_sacs,), ["dv.so_tui_golgi_ve"])))
            for k, c in enumerate([c for c in b.comps if c.volume > 0]):
                e = np.sort(c.bounding_box_oriented.primitive.extents)[::-1]
                cs.append(ca("%s#%d" % (b.ten, k), round(float(e[0]), 3), st=(trong(float(e[0]), r0_, r1_, DS), s_rg + " (cạnh OBB lớn)")))
        else:
            uncheckable = "%s là MỘT khối liền: không đếm/đo được túi" % b.ten
    if not go:
        cs.append(ca("golgi", "khong co", st=(False, "phai co")))
    B.them("4.5a", cs, uncheckable_fact=uncheckable if (uncheckable and not cs) else None, no_measure_fact=uncheckable if (uncheckable and cs) else None,
           cach_hieu="Golgi có túi là khối rời: đếm túi 4–11, rộng mỗi túi 0,7–1,1 µm; một khối liền → KHÔNG KIỂM ĐƯỢC.")

    tt = by_type.get("trung_the", []); cs = []
    for b in go:
        if nhan is None or mang is None: break
        dn_, dm_ = surf_gap(b, nhan), surf_gap(b, mang)
        cs.append(ca(b.ten, {"khe_nhan_um": round(dn_, 4), "khe_mang_um": round(dm_, 4)}, st=(dn_ < dm_, LV._rule_snippet("dv", "4.5b", "khe"))))
        for c in tt:
            cc = np.array(c.tm.center_mass)
            try:
                from scipy.spatial import ConvexHull, Delaunay
                inh = bool(Delaunay(b.luoi.V[ConvexHull(b.luoi.V).vertices]).find_simplex(cc[None])[0] >= 0)
            except Exception:
                inh = False
            val = surf_gap(b, c); g_ = float(P("dv.gan_tt_golgi"))
            cs.append(ca([b.ten, c.ten], {"tam_trung_the_trong_bao_loi": inh, "khe_golgi_trung_the_um": round(val, 4)},
                         st=(inh, LV._rule_snippet("dv", "4.5b", "tâm")), ts=(val <= g_, "khe Golgi–trung thể ≤ %g µm" % g_, ["dv.gan_tt_golgi"])))
    if not go or not tt:
        cs.append(ca("golgi/trung_the", "thieu", st=(False, "phai co Golgi va trung the")))
    B.them("4.5b", cs, cach_hieu="Vị từ tương đối của lời luật (khe chính xác mặt–mặt). Tham số: ngưỡng tuyệt đối dv.gan_tt_golgi của bộ dựng (cách hiểu của bộ kiểm: khe Golgi–trung thể).")
    cs = []
    for b in tt:
        if nhan is None or mang is None: break
        dn_, dm_ = surf_gap(b, nhan), surf_gap(b, mang); g_ = float(P("dv.gan_tt_nhan"))
        cs.append(ca(b.ten, {"khe_nhan_um": round(dn_, 4), "khe_mang_um": round(dm_, 4)}, st=(dn_ < dm_, LV._rule_snippet("dv", "4.8b", "khe")),
                     ts=(dn_ <= g_, "khe trung thể–nhân ≤ %g µm" % g_, ["dv.gan_tt_nhan"])))
    if not tt:
        cs.append(ca("trung_the", "khong co", st=(False, "phai co")))
    B.them("4.8b", cs, cach_hieu="Khe chính xác trung thể–nhân < trung thể–màng. Tham số: dv.gan_tt_nhan.")

    why = by_type.get("lysosome", []); l0, l1, s_l = LV.RANGE("dv", "4.6a", "đường kính"); dl = tuple(P("dv.dai_lysosome"))
    cs = [ca(t, "MAT", st=(False, "phai ton tai")) for t in tb.missing_by_type.get("lysosome", [])]
    for b in why:
        e = b.kich_thuoc()
        cs.append(ca(b.ten, [round(x, 3) for x in e], st=(all(trong(x, l0, l1, DS) for x in e), s_l + " (mọi cạnh OBB)"),
                     ts=(trong(e[0] / 2, *dl), "bán kính vẽ (cạnh OBB lớn / 2) %s" % (dl,), ["dv.dai_lysosome"])))
    B.them("4.6a", cs, nhom="", cach_hieu="Đường kính = cạnh OBB. Tham số: bán kính vẽ dv.dai_lysosome.")

    cs = [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(cu.get("4.6b"))]
    if why and nhan is not None:
        dn_ = [surf_gap(b, nhan) for b in why]; g_ = float(P("dv.gan_lyso_nhan"))
        cs.append(ca("lysosome", round(float(np.median(dn_)), 4), ts=(float(np.median(dn_)) <= g_, "trung vị khe lysosome–nhân ≤ %g µm" % g_, ["dv.gan_lyso_nhan"])))
    B.them("4.6b", cs, cach_hieu="u = d(nhân)/(d(nhân)+d(màng)) tại tâm lysosome; trung vị u < 0,5 và có u ≥ 0,5 (lời luật v1.2). Tham số: dv.gan_lyso_nhan (cách hiểu: trung vị khe tới nhân).")

    n_centrioles, s_n_centriole = LV.COUNT("dv", "4.8a", "trung tử"); a0, a1, s_a = LV.RANGE("dv", "4.8a", "dài"); b0, b1, s_b = LV.RANGE("dv", "4.8a", "rộng")
    goc = float(P("dv.goc_vuong_toi_thieu")); centrosome_len = tuple(P("dv.dai_trung_the")); cs = []; uncheckable = None
    for b in tt:
        e_ = b.kich_thuoc()
        if b.so_khoi == 1:
            uncheckable = "%s: 1 khối (mặt bao gộp) — không có hai trung tử để đo" % b.ten
            cs.append(ca(b.ten, round(e_[0] / 2, 3), ts=(trong(e_[0] / 2, *centrosome_len), "bán kính vẽ %s" % (centrosome_len,), ["dv.dai_trung_the"])))
        elif b.so_khoi != n_centrioles:
            cs.append(ca(b.ten, b.so_khoi, st=(False, s_n_centriole)))
        else:
            ax = []
            for k, c in enumerate([c for c in b.comps if c.volume > 0]):
                e = np.sort(c.bounding_box_oriented.primitive.extents)[::-1]
                cs.append(ca("%s#%d" % (b.ten, k), [round(float(x), 3) for x in e], st=(trong(e[0], a0, a1, DS) and trong(e[1], b0, b1, DS) and trong(e[2], b0, b1, DS), s_a + "; " + s_b)))
                v = c.vertices - c.vertices.mean(0); w, U = np.linalg.eigh(np.cov(v.T)); ax.append(U[:, -1])
            g = float(np.degrees(np.arccos(abs(np.clip(ax[0] @ ax[1], -1, 1)))))
            cs.append(ca(b.ten, round(g, 1), st=(g >= goc, "vuông góc: góc hai trục ≥ dv.goc_vuong_toi_thieu = %g°" % goc)))
    if not tt:
        cs.append(ca("trung_the", "khong co", st=(False, "phai co")))
    fact_cases = [c for c in cs if "dat_su_that" in c]
    B.them("4.8a", cs, uncheckable_fact=uncheckable if not fact_cases else None, no_measure_fact=uncheckable if fact_cases else None, nhom="B",
           cach_hieu="2 khối trung tử: dài/rộng theo OBB, góc hai trục ≥ tham số (lượng hoá 'vuông góc'); 1 khối → KHÔNG KIỂM ĐƯỢC (chỉ còn tham số bán kính vẽ).")

    B.them("M.a", [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(cu.get("M.a"))], cach_hieu="Mọi bộ phận − khối màng ≤ ε.")

    r = cu.get("M.d")
    B.them("M.d", [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(r)],
           uncheckable_fact=(r.get("ly_do") or "nhan dac") if r["trang_thai"] == "KHONG_KIEM_DUOC" else None,
           no_measure_fact="khoang 20–50 nm: lời luật ghi 'chỉ ghi, không kiểm trên mô hình'",
           cach_hieu="Chỉ kiểm được khi nhân là vỏ có khoang: có lỗ (giống ≥ 1) và hai lớp theo tia (kiem.dv.MD_*).")

    mao = by_type.get("mao", []); ti = by_type.get("ti_the", [])
    if mao:
        cs = [ca(b.ten, sum(1 for m_ in mao if np.all(m_.lo >= b.lo - 1e-6) and np.all(m_.hi <= b.hi + 1e-6)), st=None) for b in ti]
        for c_ in cs:
            c_["dat_su_that"] = c_["gia_tri"] >= LV.LOWER_BOUND("dv", "M.e", "mào")[0]; c_["nguong_su_that"] = LV._rule_snippet("dv", "M.e", "mào")
        B.them("M.e", cs, cach_hieu="Đếm bộ phận 'mao' nằm trong hộp từng ti thể.")
    else:
        B.them("M.e", [], uncheckable_fact="mesh ti thể là mặt bao; không có bộ phận mào", cach_hieu="Không có bộ phận mào → KHÔNG KIỂM ĐƯỢC.")

    nuc_not_genus0 = nucleus_not_genus0(C)
    orgs = [b for b in tb.bp.values() if b.loai != "mang"]; cs = []; n_checked = 0; uncheckable_nucleus = []
    for i in range(len(orgs)):
        for j in range(i + 1, len(orgs)):
            A_, B_ = orgs[i], orgs[j]
            if A_.loai == B_.loai or (A_.loai, B_.loai) in ANCESTORS_ANIMAL or (B_.loai, A_.loai) in ANCESTORS_ANIMAL:
                continue
            if K.box_gap(A_, B_) > 0:
                continue
            n_checked += 1
            if nuc_not_genus0 and "nhan" in (A_.loai, B_.loai):
                uncheckable_nucleus.append([A_.ten, B_.ten])
                cs.append({"bo_phan": [A_.ten, B_.ten], "gia_tri": {"trang_thai": UNCHECKABLE, "ly_do": nuc_not_genus0}})
                continue
            K.block_of(A_); K.block_of(B_)
            if surely_disjoint(K.containment_surf(A_), K.containment_surf(B_)):
                cs.append(ca([A_.ten, B_.ten], {"do_sau_um": 0.0, "giao_um3": 0.0}, st=(True, THR_MC0))); continue
            g, pp = K.intersection_volume(A_, B_)
            pen_depth = penetration_depth(K.containment_surf(A_), K.containment_surf(B_)) if g > 0 else 0.0
            cs.append(ca([A_.ten, B_.ten], {"do_sau_um": round(pen_depth, 6), "giao_um3": round(g, 8)}, st=(pen_depth <= CONTACT_MAX, THR_MC0)))
    cs.append(ca("*", n_checked, st=(True, "so cap khac loai hop cham da xet (thong tin)")))
    r_ = B.them("M.c₀", cs, no_measure_fact=("%d cặp có nhân KHÔNG KIỂM ĐƯỢC: %s" % (len(uncheckable_nucleus), nuc_not_genus0)) if uncheckable_nucleus else None,
                cach_hieu="Mọi cặp bộ phận khác loại có hộp bao chạm nhau (kể cả ER–nhân trước đây miễn khe): độ sâu xuyên của phần giao (bool > 0 thì lấy mẫu dày; nhân dùng khối đặc) ≤ chung.tiep_xuc_toi_da_um. Cặp hộp rời: không thể giao. Khối đặc nhân không genus 0 → mọi cặp có nhân KHÔNG KIỂM ĐƯỢC (đăng ký trước v12.1 §9).",
                ghi="so cap hop cham da xet: %d; cap co nhan khong kiem duoc: %d" % (n_checked, len(uncheckable_nucleus)))
    r_["khong_kiem_duoc_nhan"] = {"so_cap": len(uncheckable_nucleus), "ly_do": nuc_not_genus0, "cap": uncheckable_nucleus}
    C["_mc0_kkd_nhan"] = r_["khong_kiem_duoc_nhan"]

    same_type_gap = dict(P("chung.khe_cung_loai")["dv"]); cs = []
    r = cu.get("M.h")
    for c in _cases(r):
        cs.append(ca(c["bo_phan"], c["gia_tri"], st=(False, c["nguong"])))
    for lo_, ds_ in by_type.items():
        if lo_ == "mang": continue
        for i in range(len(ds_)):
            for j in range(i + 1, len(ds_)):
                a_, b_ = ds_[i], ds_[j]; cmpt = float(same_type_gap.get(lo_, 0.0))
                if cmpt <= 0 or K.box_gap(a_, b_) >= cmpt:
                    continue
                k = C["cap"].get((a_.ten, b_.ten)) or C["cap"].get((b_.ten, a_.ten)) or K.khe(a_, b_, cmpt)
                cs.append(ca([a_.ten, b_.ten], k["kc_um"], ts=(k["kc_um"] >= cmpt and k.get("giao_um3", 0) <= EPS, "khe cùng loại ≥ %g µm" % cmpt, ["chung.khe_cung_loai"])))
    cs.append(ca("*", r.get("so_cap_cung_loai_da_xet") if r else None, st=(True, "so cap cung loai hop cham da xet (thong tin)")))
    B.them("M.h", cs, cach_hieu="Mọi cặp cùng loại có hộp chạm: giao chính xác ≤ ε (chạm được). Tham số: khe cùng loại chung.khe_cung_loai (ti thể 0,3).")
    return B.out

def eval_plant(C, lop):
    tb = C["tb"]; cu = _old(C["KQ"]); B = RuleSet("tv", lop); P = LV.P; tl = tb.tl
    mang, vach, kb, nhan = C["mang"], C["vach"], C["kb"], C["nhan"]; IN_man, IN_L, V_in = C["IN_man"], C["IN_L"], C["V_in"]
    def sdf_at(rid, khoa="su_that"):
        return [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) if khoa == "su_that" else
                ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"], [])) for c in _cases(cu.get(rid))]

    cs = []
    for lo_, khoa in (("vach", "thành"), ("mang", "màng")):
        n, s = LV.COUNT("tv", "2.1", khoa); cs.append(ca(lo_, len(tl.get(lo_, [])), st=(len(tl.get(lo_, [])) == n, s)))
    for lo_, khoa in (("nhan", "nhân"), ("khong_bao", "không bào"), ("luc_lap", "lục lạp")):
        n, s = LV.LOWER_BOUND("tv", "2.1", khoa); cs.append(ca(lo_, len(tl.get(lo_, [])), st=(len(tl.get(lo_, [])) >= n, s)))
    cs.append(ca("nhan", len(tl.get("nhan", [])), ts=(len(tl.get("nhan", [])) == int(P("tv.so_nhan")), "số nhân vẽ = %s" % P("tv.so_nhan"), ["tv.so_nhan"])))
    cs += [ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])) for c in _cases(cu.get("2.1")) if c["nguong"] != ">= 1"]
    B.them("2.1", cs, cach_hieu="Đếm theo so_trong_van_ban (1 thành, 1 màng, ≥ 1 nhân/không bào/lục lạp) + màng trong thành, chất tế bào > 0, nhân/không bào/lục lạp trong màng. Tham số: tv.so_nhan.")

    v0, v1, s_v = LV.RANGE("tv", "2.2a", "thể tích"); cs = []
    if IN_man is not None:
        cs.append(ca("mang", {"V_trong_mang_pL": round(V_in / 1000.0, 3)}, st=(trong(V_in / 1000.0, v0, v1, DS), s_v)))
    else:
        cs.append(ca("mang", "khong co mat trong mang", st=(False, s_v)))
    for c in _cases(cu.get("2.2a")):
        if "thong tin" in str(c["nguong"]): continue
        cs.append(ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"] + " (cạnh OBB thành)", ["tv.kich_thuoc_vach", "kiem.tv.TV_TOL_HOP"])))
    B.them("2.2a", cs, nhom="A", cach_hieu="Sự thật: thể tích khối phía TRONG mặt trong của màng ∈ 60–100 pL (PI 11/11). Tham số: hộp ngoài của thành = tv.kich_thuoc_vach ± TV_TOL_HOP.")

    B.them("2.3a", sdf_at("2.3a"), cach_hieu="Màng trong khối thành, không giao vật liệu thành; thành là vỏ kín.")

    n, s = LV.COUNT("tv", "2.4a", "không bào"); KB = tl.get("khong_bao", [])
    cs = [ca("khong_bao", len(KB), st=(len(KB) == n and not tb.missing_per_type.get("khong_bao"), s))] + [ca(b.ten, b.so_khoi, st=(b.so_khoi == 1, "một khối")) for b in KB]
    B.them("2.4a", cs, no_measure_fact="'có màng riêng bao quanh' — không có bộ phận màng không bào", cach_hieu="Đúng 1 không bào, 1 khối.")

    B.them("2.4b", sdf_at("2.4b"), cach_hieu="V(không bào) / V(trong màng) ∈ 0,68–0,85 (dải đọc từ lời luật v1.2).")

    pid, g_, s_g = LV.STRING_PARAMS("tv", "2.6b", "khe"); gap_nuc_mem = tuple(P("tv.khe_nhan_mang")); cs = []
    for c in _cases(cu.get("2.6b")):
        near_max = c["gia_tri"]
        if not isinstance(near_max, dict): cs.append(ca(c["bo_phan"], near_max, st=(False, c["nguong"]))); continue
        d = near_max.get("khe_mang_um")
        cs.append(ca(c["bo_phan"], near_max, st=(d is not None and d <= g_ + 1e-9 and near_max.get("khong_trong_khong_bao"), s_g + "; không giao không bào"),
                     ts=(d is not None and trong(d, *gap_nuc_mem), "khe nhân–màng trong %s (khe quy ước)" % (gap_nuc_mem,), ["tv.khe_nhan_mang"])))
    B.them("2.6b", cs, nhom="A", cach_hieu="Sự thật: nhân sát màng (khe ≤ tv.gan_nhan_mang_toi_da, lời luật nêu tham số), không ở trong không bào. Tham số: dải khe quy ước tv.khe_nhan_mang.")

    pid, gl, s_gl = LV.STRING_PARAMS("tv", "2.7b", "khe"); pid2, smr, s_smr = LV.STRING_PARAMS("tv", "2.7b", "mặt"); gap_chl_mem = tuple(P("tv.khe_luc_lap_mang")); cs = []
    for c in _cases(cu.get("2.7b")):
        near_max = c["gia_tri"]
        if isinstance(near_max, dict) and "so_mat" in near_max:
            cs.append(ca(c["bo_phan"], near_max, st=(near_max["so_mat"] >= smr, s_smr))); continue
        if not isinstance(near_max, (int, float)): cs.append(ca(c["bo_phan"], near_max, st=(False, c["nguong"]))); continue
        cs.append(ca(c["bo_phan"], near_max, st=(near_max <= gl + 1e-9, s_gl), ts=(trong(near_max, *gap_chl_mem), "khe lục lạp–màng trong %s (khe quy ước)" % (gap_chl_mem,), ["tv.khe_luc_lap_mang"])))
    B.them("2.7b", cs, nhom="A", cach_hieu="Sự thật: mỗi lục lạp khe tới mặt trong màng ≤ tv.gan_luc_lap_mang_toi_da; rải trên ≥ tv.so_mat_rai mặt hộp. Tham số: dải khe quy ước.")

    B.them("2.7c", sdf_at("2.7c"), cach_hieu="Khối lồi, đĩa tròn, hồ sơ thấu kính (kiem.tv.TV_NG_LOI, TV_NEP_SAU, TV_NG_TRON_DIA, TV_THAU_KINH).")

    d0, d1, s_d = LV.RANGE("tv", "2.7d", "đường kính"); t0, t1, s_t = LV.RANGE("tv", "2.7d", "dày"); cs = []
    for c in _cases(cu.get("2.7d")):
        e = c["gia_tri"]
        if not isinstance(e, list): cs.append(ca(c["bo_phan"], e, st=(False, c["nguong"]))); continue
        cs.append(ca(c["bo_phan"], e, st=(trong(e[0], d0, d1, DS) and trong(e[1], d0, d1, DS) and trong(e[2], t0, t1, DS), s_d + "; " + s_t),
                     ts=(c["dat"], c["nguong"], ["tv.kich_thuoc_luc_lap_ve"])))
    B.them("2.7d", cs, nhom="A", cach_hieu="Hai cạnh OBB lớn = đường kính, cạnh nhỏ = dày. Sự thật 4–10 × 1,11–2,5; tham số vẽ 5–7 × 2–2,5.")

    B.them("M.d", sdf_at("M.d"), nhom="B", cach_hieu="Ti thể, Golgi, peroxisome cách mặt trong màng hoặc nhân ≤ tv.gan_mang_hoac_nhan (lời luật nêu tham số).")

    cs = sdf_at("M.h")
    nh_ = collections.defaultdict(list)
    for b in tb.bp.values():
        if b.loai not in ("vach", "mang", "ribosome"): nh_[b.loai].append(b)
    cs.append(ca("*", sum(len(T.candidate_pairs(xs, xs, 1e-9, same=True)) for xs in nh_.values()), st=(True, "so cap cung loai hop cham da xet (thong tin)")))
    for c in _cases(cu.get("K.1")):
        bp = c["bo_phan"]
        if isinstance(bp, list) and len(bp) == 2 and bp[0] in tb.bp and bp[1] in tb.bp and tb.bp[bp[0]].loai == tb.bp[bp[1]].loai:
            cs.append(ca(bp, c["gia_tri"], ts=(c["dat"], c["nguong"], ["chung.khe_cung_loai", "tv.khe_trong_luc_lap"])))
    B.them("M.h", cs, cach_hieu="Mọi cặp cùng loại: giao ≤ ε (chạm được). Tham số: khe cùng loại (chung.khe_cung_loai).")

    HALF_EXTENTS = tl.get("nhan_con", []); n_, s_ = LV.LOWER_BOUND("tv", "5.1a", "nhân con")
    cs = [ca("nhan_con", len(HALF_EXTENTS), st=(len(HALF_EXTENTS) >= n_, s_))]
    for c in _cases(cu.get("5.1a")):
        if c["bo_phan"] == "nhan_con": cs.append(ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"], ["tv.so_nhan_con"])))
        else: cs.append(ca(c["bo_phan"], c["gia_tri"], st=(c["dat"], c["nguong"])))
    cs += [ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"], ["tv.duong_kinh_nhan_con"])) for c in _cases(cu.get("5.1b"))]
    B.them("5.1a", cs, nhom="A", no_measure_fact="'không có màng bao' không phân biệt được trên mesh",
           cach_hieu="Sự thật: ≥ 1 nhân con, mỗi cái trong nhân. Tham số: số vẽ tv.so_nhan_con, đường kính vẽ tv.duong_kinh_nhan_con.")

    B.ref_5_2 = None
    B.them("5.2a", sdf_at("5.2a"), no_measure_fact="khoang 20–50 nm: lời luật ghi 'chỉ ghi, không kiểm trên mô hình'",
           cach_hieu="Theo 400 tia: hai lớp (kiem.tv.TV_MD_TIA), có khoang, có lỗ nhân, màng ngoài chạm ER.")

    n_, s_ = LV.LOWER_BOUND("tv", "5.3e", "mào"); cs = []
    for c in _cases(cu.get("5.3e")):
        if isinstance(c["gia_tri"], int) and "mao" in str(c["nguong"]) and str(c["bo_phan"]) in tb.bp and tb.bp[str(c["bo_phan"])].loai == "ti_the":
            cs.append(ca(c["bo_phan"], c["gia_tri"], st=(c["gia_tri"] >= n_, s_), ts=(c["dat"], c["nguong"], ["tv.mao_ve"])))
        else:
            cs.append(ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"], ["tv.mao_ve"])))
    if not tl.get("ti_the"):
        cs.append(ca("ti_the", 0, st=(True, "khong co ti the (thong tin)")))
    B.them("5.3e", cs, nhom="A", uncheckable_fact=None if any("dat_su_that" in c and c["bo_phan"] != "ti_the" for c in cs) or not tl.get("ti_the") else "khong co bo phan mao",
           cach_hieu="Sự thật: ≥ 1 mào mỗi ti thể. Tham số: số mào/dày vẽ tv.mao_ve.")

    ER = tl.get("luoi_noi_chat", []); pid, tx, s_tx = LV.STRING_PARAMS("tv", "5.4a", "ER"); vung = float(P("tv.vung_noi_er_mang_nhan"))
    mn = C.get("mn"); VN = C.get("VN"); mat = VN.LO if VN is not None and VN.LO is not None else (nhan.luoi if nhan is not None else None)
    cs = [ca(t, "MAT", st=(False, "phai ton tai")) for t in tb.missing_per_type.get("luoi_noi_chat", [])]
    if not ER: cs.append(ca("luoi_noi_chat", "khong co", st=(False, "phai co")))
    for e_ in ER:
        S = dien_tich_cham(e_, mat, tx) if mat is not None else 0.0
        cs.append(ca(e_.ten, {"dien_tich_cham_um2": round(S, 4), "mat": "mang_nhan (mat ngoai)" if (VN is not None and VN.LO is not None) else "nhan"},
                     st=(S > 0, s_tx), ts=(S >= vung, "diện tích nối ≥ %g µm²" % vung, ["tv.vung_noi_er_mang_nhan"])))
    B.them("5.4a", cs, nhom="A", no_measure_fact="ER hạt/trơn không phân biệt được trên một vùng ER",
           cach_hieu="ER chạm mặt ngoài màng nhân (hoặc mặt nhân nếu không có bộ phận màng nhân): diện tích mặt ER cách ≤ chung.tiep_xuc_toi_da_um > 0. Tham số: ≥ tv.vung_noi_er_mang_nhan.")

    GO = tl.get("golgi", []); n_, s_n = LV.LOWER_BOUND("tv", "5.6a", "thể Golgi"); s_k = LV._rule_snippet("tv", "5.6a", "khe")
    kg = float(P("tv.khe_golgi_golgi")); cs = [ca("golgi", len(GO), st=(len(GO) >= n_, s_n))]
    for a, b in T.candidate_pairs(GO, GO, kg, same=True):
        d, g, cx = T.khe(a, b, kg)
        cs.append(ca([a.ten, b.ten], round(d, 4), st=(d > CONTACT_MAX and g <= EPS, s_k + " (chạm ⇔ khe ≤ chung.tiep_xuc_toi_da_um)"), ts=(d >= kg - 1e-9, "khe ≥ %g µm" % kg, ["tv.khe_golgi_golgi"])))
    for c in _cases(cu.get("5.6a")):
        if c["bo_phan"] == "golgi" and "khe" not in str(c["nguong"]) and "nhieu" not in str(c["nguong"]):
            cs.append(ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"] + " (định nghĩa bộ kiểm cho 'rải khắp / không gom')", ["kiem.tv.TV_GOLGI_GAN_NHAN"])))
    B.them("5.6a", cs, nhom="A", no_measure_fact="'rải khắp chất tế bào; không gom thành dải' — lời luật không cho số; bộ kiểm chỉ báo ở phán quyết tham số",
           cach_hieu="Sự thật: ≥ 2 thể Golgi, không cặp nào chạm. Tham số: khe ≥ tv.khe_golgi_golgi; định nghĩa 'không gom' của bộ kiểm.")

    p0, p1, s_p = LV.RANGE("tv", "5.7a", "đường"); cs = []
    for c in _cases(cu.get("5.7a")):
        e = c["gia_tri"]
        if not isinstance(e, list): cs.append(ca(c["bo_phan"], e, st=(False, c["nguong"]))); continue
        cs.append(ca(c["bo_phan"], e, st=(all(trong(x, p0, p1, DS) for x in e), s_p + " (mọi cạnh OBB)"), ts=(c["dat"], c["nguong"], ["tv.duong_kinh_peroxisome_ve", "kiem.tv.TV_NG_CAU"])))
    B.them("5.7a", cs, nhom="A", no_measure_fact="'một màng' không kiểm được trên mesh bao", cach_hieu="Sự thật: mọi cạnh OBB 0,1–1 µm ('cầu hoặc bầu dục' → không đòi độ tròn). Tham số: dải vẽ + độ tròn TV_NG_CAU.")

    B.them("5.9", sdf_at("5.9"), cach_hieu="Không có bộ phận loại trung_the.")

    CHLORO = tl.get("luc_lap", []); n_, s_n = LV.COUNT("tv", "10.1a", "màng trong"); cs = []
    for l_ in CHLORO:
        mt = tb.children_of_type(l_, "mang_trong_lap")
        cs.append(ca(l_.ten, len(mt), st=(len(mt) == n_, s_n)))
        for m_ in mt:
            ok, hv = T.trong._goc(m_, l_.man, l_.luoi) if hasattr(T.trong, "_goc") else T.trong(m_, l_.man, l_.luoi)
            cs.append(ca([m_.ten, l_.ten], round(hv, 6), st=(ok, "màng trong nằm trong lục lạp (chứa, t = 0)")))
    for c in _cases(cu.get("10.1a")):
        if isinstance(c["gia_tri"], list):
            cs.append(ca(c["bo_phan"], c["gia_tri"], ts=(c["dat"], c["nguong"], ["tv.khe_mang_trong_lap", "kiem.tv.TV_TOL_KHE_LAP"])))
    B.them("10.1a", cs, nhom="A", no_measure_fact="DNA và ribosome chất nền không vẽ", cach_hieu="Sự thật: đúng 1 màng trong mỗi lục lạp, nằm trong. Tham số: khe hai màng vẽ.")

    n_, s_n = LV.LOWER_BOUND("tv", "10.2a", "granum"); cs = []
    for c in _cases(cu.get("10.2a")):
        bp = c["bo_phan"]
        if bp in tb.bp and tb.bp[bp].loai == "luc_lap" and isinstance(c["gia_tri"], int):
            cs.append(ca(bp, c["gia_tri"], st=(c["gia_tri"] >= n_, s_n), ts=(c["dat"], c["nguong"], ["tv.so_granum"])))
        else:
            cs.append(ca(bp, c["gia_tri"], st=(c["dat"], c["nguong"] + " (kiem.tv.TV_PHANG/TV_GOC_THANG/TV_LECH_CHONG)")))
    B.them("10.2a", cs, nhom="A", cach_hieu="Sự thật: ≥ 1 granum mỗi lục lạp, mỗi granum là chồng thylakoid dẹt. Tham số: số grana vẽ tv.so_granum.")

    B.them("10.3a", sdf_at("10.3a"), cach_hieu="Đồ thị granum–tấm nối liền một thành phần mỗi lục lạp.")
    B.them("M.a", sdf_at("M.a"), cach_hieu="Mọi bộ phận trên cùng trong khối trong màng; con trong cha.")
    B.them("2.7f", sdf_at("2.7f"), nhom="B", cach_hieu="Trục ngắn PCA lệch pháp tuyến màng ≤ tv.lech_huong_luc_lap (lời luật nêu tham số).")

    e0, e1, s_e = LV.RANGE("tv", "2.6e", "%", 1)
    cs = [ca(c["bo_phan"], c["gia_tri"], st=(trong(c["gia_tri"], e0, e1, DS) if isinstance(c["gia_tri"], (int, float)) else False, s_e)) for c in _cases(cu.get("2.6e"))]
    B.ref_26f = None
    B.them("2.6e", cs, cach_hieu="V(nhân) / V(trong màng).")

    g0, g1, s_g = LV.RANGE("tv", "10.2b", "đường")
    B.them("10.2b", [ca(c["bo_phan"], c["gia_tri"], st=(all(trong(x, g0, g1, DS) for x in c["gia_tri"]) if isinstance(c["gia_tri"], list) else False, s_g + " (hai cạnh OBB lớn)")) for c in _cases(cu.get("10.2b"))],
           cach_hieu="Hai cạnh OBB lớn của granum.")
    h0, h1, s_h = LV.RANGE("tv", "10.2c", "thylakoid")
    B.them("10.2c", [ca(c["bo_phan"], c["gia_tri"], st=(trong(c["gia_tri"], h0, h1) if isinstance(c["gia_tri"], (int, float)) else False, s_h), ts=(c["dat"], c["nguong"], ["tv.so_thylakoid_ve"])) for c in _cases(cu.get("10.2c"))],
           nhom="A", cach_hieu="Số thylakoid con mỗi granum. Tham số: số vẽ tv.so_thylakoid_ve.")

    cs = []
    for c in _cases(cu.get("10.3b")):
        S = c.get("S_cham", c["gia_tri"] if isinstance(c["gia_tri"], (int, float)) else 0.0)
        cs.append(ca(c["bo_phan"], c["gia_tri"], st=(S > 0, LV._rule_snippet("tv", "10.3b", "granum")), ts=(c["dat"], c["nguong"], ["tv.vung_noi_tam_granum"])))
    B.them("10.3b", cs, nhom="A", cach_hieu="Mỗi granum có tấm nối chạm (≤ chung.tiep_xuc_toi_da_um), diện tích > 0. Tham số: ≥ tv.vung_noi_tam_granum.")

    bs = [b for b in tb.bp.values() if b.loai not in ("vach", "mang")]; cs = []; n_checked = 0
    def is_ancestor(a, b):
        if a.ten in tb.is_ancestor(b.ten) or b.ten in tb.is_ancestor(a.ten):
            return True

        for x, y in ((a, b), (b, a)):
            if x.loai == "mang_trong_lap" and y.loai in ("granum", "thylakoid", "tam_noi") and set(tb.is_ancestor(x.ten)) & set(tb.is_ancestor(y.ten)):
                return True
        return False
    for a, b in T.candidate_pairs(bs, bs, 1e-9, same=True):
        if a.loai == b.loai or is_ancestor(a, b):
            continue
        n_checked += 1
        if surely_disjoint(a.luoi, b.luoi):
            cs.append(ca([a.ten, b.ten], {"do_sau_um": 0.0, "giao_um3": 0.0}, st=(True, THR_MC0))); continue
        g = T.giao(a, b)
        pen_depth = penetration_depth(a.luoi, b.luoi) if g > 0 else 0.0
        cs.append(ca([a.ten, b.ten], {"do_sau_um": round(pen_depth, 6), "giao_um3": round(g, 8)}, st=(pen_depth <= CONTACT_MAX, THR_MC0)))
    cs.append(ca("*", n_checked, st=(True, "so cap khac loai hop cham da xet (thong tin)")))
    B.them("M.c₀", cs, cach_hieu="Mọi cặp bộ phận khác loại có hộp chạm (kể cả ER–nhân, ER–màng nhân, ribosome–ER, tấm nối–granum… trước đây miễn khe): độ sâu xuyên (lấy mẫu dày khi bool > 0) ≤ chung.tiep_xuc_toi_da_um. Trừ thành, màng và cặp tổ tiên–con cháu ('*').")
    return B.out

def _flatten(RESULTS3, PARAM_CHECKS, cu=None):
    """Flat form for the fault injector: id '<rule>@su_that' / '<rule>@tham_so'; each case has 'dat', 'nguong'."""
    out = []
    for r in RESULTS3:
        for khoa in ("su_that", "tham_so"):
            xs = [dict(bo_phan=c["bo_phan"], gia_tri=c["gia_tri"], dat=c["dat_" + khoa], nguong=c["nguong_" + khoa]) for c in r["ca"] if ("dat_" + khoa) in c]
            out.append({"id": r["id"] + "@" + khoa, "trang_thai": r["trang_thai_" + khoa], "luat_cung": r["luat_cung"],
                        "loai_truot": (cu or {}).get(r["id"], {}).get("loai_truot"),
                        "ca_truot": [c for c in xs if not c["dat"]], "ca_dat_mau": [c for c in xs if c["dat"]][:30]})
    for r in PARAM_CHECKS:
        xs = [dict(bo_phan=c.get("bo_phan"), gia_tri=c.get("gia_tri"), dat=c["dat_tham_so"], nguong=c["nguong_tham_so"]) for c in r["ca"]]
        out.append({"id": r["id"] + "@tham_so", "trang_thai": r["trang_thai_tham_so"], "luat_cung": False, "loai_truot": (cu or {}).get(r["id"], {}).get("loai_truot"),
                    "ca_truot": [c for c in xs if not c["dat"]], "ca_dat_mau": [c for c in xs if c["dat"]][:30]})
    return out

def kiem3(thu_muc, vat="dong_vat", lop=None, quiet=False):
    t0 = time.time()
    if vat == "dong_vat":
        cu = K.kiem(thu_muc, lop, os.path.join(HERE, "rules_v41.json"), quiet=True)
        C = K._CONTEXT; lop = cu["lop"]; v = "dv"
        RESULTS3 = eval_animal(C, lop)
    else:
        cu = T.check_plant(thu_muc, lop, os.path.join(HERE, "rules_plant_v14_text.json"), quiet=True)
        C = T._CONTEXT; lop = cu["lop"]; v = "tv"
        RESULTS3 = eval_plant(C, lop)
    fact_ids = {l["id"] for l in LV.RULES[v]["luat"]}
    assert {r["id"] for r in RESULTS3} == fact_ids, ({r["id"] for r in RESULTS3} ^ fact_ids)
    bo = set(fact_ids) | {"4.5d", "M.h"}
    PARAM_CHECKS = check_params_old(C["KQ"], v, bo)
    for r in PARAM_CHECKS:
        if r["neu_ap_dung"] is None and r["trang_thai_tham_so"] == "KHONG_AP_DUNG":
            pass
    dem = {k: dict(collections.Counter(r["trang_thai_" + k] for r in RESULTS3)) for k in ("su_that", "tham_so")}
    out = {"te_bao": os.path.basename(os.path.normpath(thu_muc)), "vat": vat, "lop": lop, "phien_ban_luat": LV.VERSION,
           "so_luat_su_that": len(RESULTS3), "dem_su_that": dem["su_that"], "dem_tham_so": dem["tham_so"],
           "truot_su_that": [r["id"] for r in RESULTS3 if r["trang_thai_su_that"] == TRUOT],
           "truot_tham_so": [r["id"] for r in RESULTS3 if r["trang_thai_tham_so"] == TRUOT],
           "kiem_tham_so_cu_truot": [r["id"] for r in PARAM_CHECKS if r["trang_thai_tham_so"] == TRUOT],
           "loi_luoi": cu.get("loi_luoi"), "bo_phan_mat": cu.get("bo_phan_mat"),
           "thoi_gian_s": round(time.time() - t0, 1), "luat_su_that": RESULTS3, "kiem_tham_so": PARAM_CHECKS, "luat": _flatten(RESULTS3, PARAM_CHECKS, _old(C["KQ"]))}
    for k_ in ("chong_lan_cung_loai", "khoi_dac_nhan", "nghi_sai_loai"):
        if k_ in cu: out[k_] = cu[k_]
    out["M.c0_khong_kiem_duoc_nhan"] = C.get("_mc0_kkd_nhan") or {"so_cap": 0, "ly_do": None, "cap": []}
    json.dump(out, open(os.path.join(thu_muc, "kiem3.json"), "w"), ensure_ascii=False, indent=1, default=K._json_default)
    with open(os.path.join(thu_muc, "kiem3.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["te_bao", "vat", "lop", "luat", "loai_luat", "phan_quyet", "trang_thai", "so_ca", "so_ca_truot", "bo_phan_truot", "tham_so"])
        for r in RESULTS3:
            for k in ("su_that", "tham_so"):
                tr = [c for c in r["ca"] if c.get("dat_" + k) is False]
                params_ = sorted({p for c in r["ca"] for p in c.get("tham_so", [])}) if k == "tham_so" else []
                w.writerow([out["te_bao"], vat, lop, r["id"], "su_that_v1.2", k, r["trang_thai_" + k], sum(1 for c in r["ca"] if ("dat_" + k) in c), len(tr),
                            ";".join(json.dumps(c["bo_phan"], ensure_ascii=False) for c in tr[:50]), ";".join(params_)])
        kk = out["M.c0_khong_kiem_duoc_nhan"]
        w.writerow([out["te_bao"], vat, lop, "M.c₀", "dem_kkd_nhan", "su_that", UNCHECKABLE if kk["so_cap"] else "", kk["so_cap"], 0,
                    ";".join(json.dumps(c, ensure_ascii=False) for c in kk["cap"][:50]), kk["ly_do"] or ""])
        for r in PARAM_CHECKS:
            tr = [c for c in r["ca"] if not c["dat_tham_so"]]
            w.writerow([out["te_bao"], vat, lop, r["id"], "quy_uoc_cu", "tham_so", r["trang_thai_tham_so"], r["so_ca"], len(tr),
                        ";".join(json.dumps(c.get("bo_phan"), ensure_ascii=False) for c in tr[:50]), ";".join(r["tham_so"])])
    if not quiet:
        print("== %s (%s, lop %s) %.1f s  su_that %s  tham_so %s" % (out["te_bao"], vat, lop, out["thoi_gian_s"], dem["su_that"], dem["tham_so"]))
        print("   truot su_that:", out["truot_su_that"], " truot tham_so:", out["truot_tham_so"], " old parameter checks failing:", out["kiem_tham_so_cu_truot"])
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("thu_muc"); ap.add_argument("--vat", default="dong_vat", choices=["dong_vat", "thuc_vat"]); ap.add_argument("--lop", default=None)
    a = ap.parse_args()
    kiem3(a.thu_muc, a.vat, a.lop)
