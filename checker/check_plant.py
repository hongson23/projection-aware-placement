"""
kiem_thucvat.py — INDEPENDENT CHECKER for the PLANT CELL model (rules v1.4, 59 rules).

Relies only on the RULE TEXT (teacher document v1.4 + the fields id/lop/phat_bieu/nhan/luat_cung/
pham_vi/so_that/thuc_te_cho_giao_vien and nguong_tu_dat of the JSON file; the machine fields are NOT used).
Reuses the exact geometry of kiem2.py (manifold3d booleans, exact surface–surface distance).

Run:  python check_v2.py <thu_muc> --vat thuc_vat [--lop KHTN6|Sinh10]
Input format: see dung_tv_thu.py (loai.json has "lop", "loai", "cha", "bo_phan_du_kien").
"""
import os, json, time, collections
import numpy as np
import trimesh
import igl
from scipy.spatial import cKDTree
import check_v2
from check_v2 import (Part, Luoi, kc_mat_mat, make_manifold, ket_qua, tong_hop, in_range, EPS_VOL, _json_default)

HERE = os.path.dirname(os.path.abspath(__file__))

TV_TIEP_XUC = 0.01
TV_TOL_HOP = 0.02
TV_TOL_THE_TICH_HOP = 0.10
TV_HOP_BO = (0.97, 0.9995)
TV_TOL_KHE_LAP = 0.01
TV_NG_CAU = 0.9
TV_NG_LOI = 0.98
TV_NEP_SAU = 0.02
TV_THAU_KINH = (0.48, 0.60)
TV_NG_TRON_DIA = 0.9
TV_SO_MAT_RAI = 5
TV_KB_THIEU_TOI_DA = 1.0
TV_KB_DELTA = 0.05
TV_KB_BUOC = 0.2
TV_TOL_ER = 0.05
TV_GOLGI_GAN_NHAN = 2.0
TV_GOLGI_TI_LE_GAN = 0.5
TV_GOLGI_SO_VUNG = 3
TV_SAI_LOAI_DU = 0.3
TV_PHANG = 0.5
TV_GOC_THANG = 10.0
TV_KE_NHAU = 3
TV_LECH_CHONG = 0.05
TV_MD_TIA = 0.5

import rules_v12 as _RULES
_P = _RULES.P
for _k in ("TV_TOL_HOP", "TV_TOL_THE_TICH_HOP", "TV_TOL_KHE_LAP", "TV_NG_CAU", "TV_NG_LOI", "TV_NEP_SAU", "TV_NG_TRON_DIA",
           "TV_KB_THIEU_TOI_DA", "TV_TOL_ER", "TV_GOLGI_GAN_NHAN", "TV_PHANG", "TV_GOC_THANG", "TV_KE_NHAU", "TV_LECH_CHONG", "TV_MD_TIA"):
    globals()[_k] = _P("kiem.tv." + _k)
TV_HOP_BO = tuple(_P("kiem.tv.TV_HOP_BO")); TV_THAU_KINH = tuple(_P("kiem.tv.TV_THAU_KINH"))
TV_SO_MAT_RAI = int(_P("tv.so_mat_rai"))
TV_TIEP_XUC = float(_P("chung.tiep_xuc_toi_da_um"))
GAP_DISJOINT = float(_P("chung.khe_roi")); GAP_INSIDE_CHLORO = float(_P("tv.khe_trong_luc_lap"))
SAME_TYPE_GAP_PLANT = dict(_P("chung.khe_cung_loai")["tv"])
EXEMPT_K1 = {frozenset(x) for x in _P("tv.mien_khe_chung")}
WALL_SIZE = _P("tv.kich_thuoc_vach"); WALL_THICKNESS = tuple(_P("tv.day_vach")); MEMBRANE_THICKNESS = tuple(_P("tv.day_mang"))
GAP_MEMBRANE_WALL = float(_P("tv.khe_mang_vach")); CYTOPLASM_LAYER = float(_P("tv.lop_chat_te_bao"))
VACUOLE_METHOD = _P("tv.cach_dung_khong_bao")
GAP_NUCLEUS_MEMBRANE = tuple(_P("tv.khe_nhan_mang")); NUCLEUS_DIAM = tuple(_P("tv.duong_kinh_nhan"))
GAP_CHLORO_MEMBRANE = tuple(_P("tv.khe_luc_lap_mang")); CHLORO_SIZE_MODEL = _P("tv.kich_thuoc_luc_lap_ve"); N_CHLOROPLAST = tuple(_P("tv.so_luc_lap"))
CHLORO_ORIENT_DEV = float(_P("tv.lech_huong_luc_lap")); MITO_LAYER6 = tuple(_P("tv.ti_the_lop6")["so_luong"])
NEAR_MEMBRANE_NUCLEUS = float(_P("tv.gan_mang_hoac_nhan"))
N_NUCLEOLUS = tuple(_P("tv.so_nhan_con")); NUCLEOLUS_DIAM = tuple(_P("tv.duong_kinh_nhan_con"))
NUCLEAR_PORE_MODEL = _P("tv.lo_nhan_ve"); NUCLEAR_ENVELOPE_MODEL = _P("tv.mang_nhan_ve"); MITO_SIZE_MODEL = _P("tv.kich_thuoc_ti_the_ve"); N_MITO = tuple(_P("tv.so_ti_the"))
CRISTAE_MODEL = _P("tv.mao_ve"); REGION_ER = float(_P("tv.vung_noi_er_mang_nhan")); ER_DRAW = _P("tv.luoi_noi_chat_ve"); RB_VE = _P("tv.ribosome_ve")
GAP_GOLGI = float(_P("tv.khe_golgi_golgi")); N_GOLGI = tuple(_P("tv.so_golgi")); GOLGI_VE = _P("tv.golgi_ve")
PEROX_DIAM_DRAW = tuple(_P("tv.duong_kinh_peroxisome_ve")); N_PEROXISOME = tuple(_P("tv.so_peroxisome")); NEAR_PEROX_CHLORO = float(_P("tv.gan_peroxisome_luc_lap"))
GAP_INNER_MEM_CHLORO = float(_P("tv.khe_mang_trong_lap")); N_GRANUM = tuple(_P("tv.so_granum")); N_THYL_MODEL = tuple(_P("tv.so_thylakoid_ve"))
THYL_VE = _P("tv.thylakoid_ve"); SHEET_JOIN_REGION = float(_P("tv.vung_noi_tam_granum")); N_LINK_SHEETS_MAX = int(_P("tv.so_tam_noi")["toi_da"])
CONNECTED_EXEMPT_PLANT = set(_P("tv.lien_khoi_mien"))
PENDING_REVIEW_PLANT = {k: v for k, v in globals().items() if k.startswith("TV_")}

PARENT_TYPE = {"mang_nhan": "nhan", "lo_nhan": "mang_nhan", "nhan_con": "nhan", "mang_trong_lap": "luc_lap",
            "granum": "luc_lap", "tam_noi": "luc_lap", "thylakoid": "granum", "mao": "ti_the", "tui_golgi": "golgi"}
ON_SURFACE = ["nhan", "luc_lap", "ti_the", "golgi", "peroxisome", "luoi_noi_chat", "ribosome", "khong_bao"]
MULTI_COMPONENT = {"ribosome", "luoi_noi_chat", "golgi"}
GRADE10_TYPES = {"mang_nhan", "lo_nhan", "nhan_con", "mang_trong_lap", "granum", "thylakoid", "tam_noi", "mao",
              "golgi", "tui_golgi", "peroxisome", "luoi_noi_chat", "ribosome"}

def _flip_man(c):
    c2 = c.copy(); c2.invert(); m, _ = make_manifold(c2.vertices, c2.faces); return m, Luoi(c2.vertices, c2.faces)

class Shell:
    """Shell (wall, membrane, nuclear envelope): outer surface O (largest positive volume) and inner surface I (largest negative)."""
    def __init__(self, bp):
        pos = [c for c in bp.comps if c.volume > 0]; neg = [c for c in bp.comps if c.volume < 0]
        self.O = max(pos, key=lambda c: c.volume) if pos else None
        self.I = min(neg, key=lambda c: c.volume) if neg else None
        self.fill, _ = make_manifold(self.O.vertices, self.O.faces) if self.O is not None else (None, None)
        self.LO = Luoi(self.O.vertices, self.O.faces) if self.O is not None else None
        if self.I is not None:
            self.trong, self.LI = _flip_man(self.I)
        else:
            self.trong, self.LI = None, None

    def thickness(self):
        if self.LO is None or self.LI is None:
            return None, None

        dmin = min(float(np.sqrt(self.LO.kc2_diem(self.LI.V)).min()), float(np.sqrt(self.LI.kc2_diem(self.LO.V)).min()))
        dmax = max(float(np.sqrt(self.LO.kc2_diem(self.LI.V)).max()), float(np.sqrt(self.LI.kc2_diem(self.LO.V)).max()))
        return dmin, dmax

def giao(A, B):
    if A.man is not None and B.man is not None:
        return float((A.man ^ B.man).volume())
    return check_v2.du_phong_the_tich(A, B, "giao")

def box_gap(A, B):
    return check_v2.box_gap(A, B)

def kc(A, B, R):
    """Exact surface–surface distance (< R) between two DISJOINT parts: manifold3d min_gap (BVH, exact;
    cross-checked = kc_mat_mat on 1 114 pairs); falls back to kc_mat_mat when manifold is unavailable."""
    if A.man is not None and B.man is not None:

        P, L_ = (A.luoi.V, B.luoi) if len(A.luoi.V) <= len(B.luoi.V) else (B.luoi.V, A.luoi)
        U = float(np.sqrt(L_.kc2_diem(P)).min())
        s_ = min(float(R), U * (1 + 1e-9) + 1e-9)
        d = float(A.man.min_gap(B.man, s_))
        if d >= s_:
            d = min(float(R), U)
        return d, d < R
    if max(A.luoi.Lmax, B.luoi.Lmax) > 1.0:

        d = min(float(np.sqrt(B.luoi.kc2_diem(A.luoi.V)).min()), float(np.sqrt(A.luoi.kc2_diem(B.luoi.V)).min()))
        return (d if d < R else R), d < R
    d, cx = kc_mat_mat(A.luoi, B.luoi, R)
    return (d if cx else R), cx

def khe(A, B, R):
    """(exact gap if < R, intersection µm³, exact?). Overlap → gap 0."""
    if box_gap(A, B) >= R:
        return R, 0.0, False
    g = giao(A, B)
    if g > EPS_VOL:
        return 0.0, g, True
    d, cx = kc(A, B, R)
    return d, g, cx

def trong(A, Cman, CL):
    """A inside solid Cman (surface CL): bool + vertex test on contact."""
    if A.man is not None and Cman is not None:
        hv = float((A.man - Cman).volume())
    else:
        w = CL.winding(A.luoi.V); hv = float((w < 0.5).mean()) * 1.0
    if hv > EPS_VOL:
        return False, hv

    w = CL.winding(A.luoi.V); into = np.sqrt(CL.kc2_diem(A.luoi.V))
    if ((w < 0.5) & (into > 1e-9)).any():
        return False, hv
    gan = (CL.V >= A.lo - 1e-6).all(1) & (CL.V <= A.hi + 1e-6).all(1)
    if gan.any():
        P = CL.V[gan]; wa = A.luoi.winding(P); da = np.sqrt(A.luoi.kc2_diem(P))
        if ((wa > 0.5) & (da > 1e-9)).any():
            return False, hv
    return True, hv

def dien_tich_cham(A, LB, tol=TV_TIEP_XUC):
    """Area of faces of A whose 3 vertices are all within tol of surface B (µm²)."""
    d = np.sqrt(LB.kc2_diem(A.luoi.V))
    ok = (d[A.luoi.F] <= tol).all(1)
    V = A.luoi.V; F = A.luoi.F[ok]
    if len(F) == 0:
        return 0.0
    return float(0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1).sum())

def measure_concavity(bp):
    """Deepest concavity: largest distance from mesh vertices to the surface of their convex hull (convex ⇒ ≈ 0)."""
    h = bp.tm.convex_hull
    return float(np.sqrt(Luoi(h.vertices, h.faces).kc2_diem(bp.luoi.V)).max())

def pca_axes(V):
    c = V.mean(0); w, U = np.linalg.eigh(np.cov((V - c).T)); return c, U

def candidate_pairs(As, Bs, R, same=False):
    """Pairs (a, b) with bounding-box distance < R (filtered with a KD-tree of box centers)."""
    if not As or not Bs:
        return []
    ca = np.array([(a.lo + a.hi) / 2 for a in As]); ra = np.array([np.linalg.norm(a.hi - a.lo) / 2 for a in As])
    cb = np.array([(b.lo + b.hi) / 2 for b in Bs]); rb = np.array([np.linalg.norm(b.hi - b.lo) / 2 for b in Bs])
    t = cKDTree(cb); out = []
    for i, a in enumerate(As):
        for j in t.query_ball_point(ca[i], r=ra[i] + rb.max() + R):
            b = Bs[j]
            if b is a or (same and id(b) <= id(a)):
                continue
            if box_gap(a, b) < R:
                out.append((a, b))
    return out

SIZE_RANGE_BY_TYPE = {
    "nhan": ((5.2, 7), (5.2, 7), (5.2, 7)), "nhan_con": ((1, 2), (1, 2), (1, 2)),
    "luc_lap": ((5, 7), (5, 7), (2, 2.5)), "mang_trong_lap": ((4.8, 7), (4.8, 7), (1.8, 2.5)),
    "granum": ((0.3, 0.6), (0.3, 0.6), (0.14, 0.62)), "thylakoid": ((0.3, 0.6), (0.3, 0.6), (0.04, 0.06)),
    "ti_the": ((1, 2), (0.5, 1), (0.5, 1)), "mao": (None, None, (0.03, 0.05)),
    "golgi": ((0.5, 1), (0.5, 1), (0.18, 0.56)), "tui_golgi": ((0.5, 1), (0.5, 1), (0.03, 0.06)),
    "peroxisome": ((0.5, 1), (0.5, 1), (0.5, 1)), "lo_nhan": ((0.2, 0.3), None, None),
    "tam_noi": (None, None, (0.0, 0.1)),
}
DEPS_T2 = {"5.1a": ["nhan_con"], "5.1b": ["nhan_con"], "5.2a": ["mang_nhan", "lo_nhan"], "5.2b": ["lo_nhan"],
                "5.2c": ["mang_nhan"], "5.3e": ["mao"], "5.6c": ["tui_golgi"], "10.1a": ["mang_trong_lap"],
                "10.1b": ["mang_trong_lap"], "10.2a": ["granum", "thylakoid"], "10.2b": ["granum"],
                "10.2c": ["thylakoid"], "10.2d": ["thylakoid"], "10.3a": ["tam_noi"], "10.3b": ["tam_noi"],
                "10.3c": ["tam_noi"], "10.5": ["tam_noi"]}

def fits_type(e, lo_):
    d = SIZE_RANGE_BY_TYPE.get(lo_)
    if d is None: return None
    m = TV_SAI_LOAI_DU
    return all(r is None or (r[0] / (1 + m) <= x <= r[1] * (1 + m)) for x, r in zip(e, d))

def check_type(tb):
    """Each part must have a shape/size consistent with its declared type (bounds ± TV_SAI_LOAI_DU). Otherwise → 'nghi_sai_loai',
    together with the other types whose size it matches. Types without a range yet (vach, mang, khong_bao, ER, ribosome…) are only checked
    against the 'must not exist' types (lysosome, trung_the, cau_sinh_chat, khung_xuong) by suggesting a matching type."""
    out = []
    for b in tb.bp.values():
        if b.loai in ("vach", "mang", "khong_bao", "luoi_noi_chat", "ribosome", "mang_nhan"):
            continue
        e = b.kich_thuoc()
        ok = fits_type(e, b.loai)
        khop = [lo_ for lo_ in SIZE_RANGE_BY_TYPE if lo_ != b.loai and fits_type(e, lo_)]
        if ok is False or (ok is None and khop):
            out.append({"bo_phan": b.ten, "loai_khai": b.loai, "kich_thuoc": [round(x, 3) for x in e], "khop_loai": khop})
    return out

class PlantCell:
    def __init__(self, thu_muc):
        L = json.load(open(os.path.join(thu_muc, "loai.json")))
        z = np.load(os.path.join(thu_muc, "mesh.npz"))
        self.declared_grade = L.get("lop")
        self.loai = dict(L.get("loai", {})); self.expected = dict(L.get("bo_phan_du_kien", self.loai))
        self.cha = dict(L.get("cha", {}))
        ten = sorted(set(k.rsplit("__", 1)[0] for k in z.files))
        self.bp = {}
        for t in ten:
            lo = self.loai.get(t) or self.expected.get(t) or "khong_ro"
            nhieu = lo in ("ribosome",)
            self.bp[t] = Part(t, lo, z[t + "__v"], z[t + "__f"], check_nested=not nhieu, check_self_intersect=not nhieu)
        self.mat = sorted(set(self.expected) - set(self.bp))
        self.tl = collections.defaultdict(list)
        for b in self.bp.values():
            self.tl[b.loai].append(b)
        self.missing_per_type = collections.defaultdict(list)
        for t in self.mat:
            self.missing_per_type[self.expected[t]].append(t)

        self.parent_inferred = {}
        for b in self.bp.values():
            if b.loai in PARENT_TYPE and b.ten not in self.cha:
                cand = [p for p in self.tl.get(PARENT_TYPE[b.loai], []) if np.all(p.lo <= b.hi) and np.all(b.lo <= p.hi)]
                c = b.luoi.V.mean(0)[None]
                cand = [p for p in cand if p.luoi.winding(c)[0] > 0.5]
                if cand:
                    self.cha[b.ten] = min(cand, key=lambda p: p.the_tich).ten; self.parent_inferred[b.ten] = self.cha[b.ten]
        self.con = collections.defaultdict(list)
        for c_, p_ in self.cha.items():
            if c_ in self.bp:
                self.con[p_].append(self.bp[c_])

    def mot(self, lo):
        x = self.tl.get(lo, []); return x[0] if x else None

    def children_of_type(self, p, lo):
        return [c for c in self.con.get(p.ten, []) if c.loai == lo]

    def is_ancestor(self, ten):
        out = []
        while ten in self.cha:
            ten = self.cha[ten]; out.append(ten)
        return out

def cases_missing(tb, loai):
    return [{"bo_phan": t, "dat": False, "gia_tri": "MAT (co trong bo_phan_du_kien, khong co trong mesh.npz)", "nguong": "phai ton tai"}
            for t in tb.missing_per_type.get(loai, [])]

def surfaces_multi(tb, ptypes):
    out = []
    for l in ptypes: out += cases_missing(tb, l)
    return out

def check_plant(thu_muc, lop=None, rules_path=None, quiet=False):
    t0 = time.time()
    RULEBOOK = json.load(open(rules_path or os.path.join(HERE, "rules_plant_v14_text.json")))
    luat = {l["id"]: l for l in RULEBOOK["luat"]}
    tb = PlantCell(thu_muc)
    if lop is None:
        lop = tb.declared_grade or ("Sinh10" if any(b.loai in GRADE10_TYPES for b in tb.bp.values()) else "KHTN6")
    vach = tb.mot("vach"); mang = tb.mot("mang"); kb = tb.mot("khong_bao"); nhan = tb.mot("nhan")
    VV = Shell(vach) if vach else None; VM = Shell(mang) if mang else None
    IN_man = VM.trong if VM else None; IN_L = VM.LI if VM else None
    V_in = float(IN_man.volume()) if IN_man is not None else float('nan')
    mn = tb.mot("mang_nhan"); VN = Shell(mn) if mn else None
    CHLORO = tb.tl.get("luc_lap", []); POSES = tb.tl.get("ti_the", []); GO = tb.tl.get("golgi", []); PE = tb.tl.get("peroxisome", [])
    ER = tb.tl.get("luoi_noi_chat", []); RB = tb.tl.get("ribosome", [])
    tren = [b for b in tb.bp.values() if b.loai in ON_SURFACE]
    KQ = []
    def L_(i): return luat[i]
    _dbg = os.environ.get("KTV_DEBUG")
    def _t(n):
        if _dbg:
            import resource, sys
            print("[%.1fs %.1fGB] %s" % (time.time() - t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, n), file=sys.stderr, flush=True)
    def add(i, st, ch, ca, **kw):
        KQ.append(ket_qua(L_(i), st, ch, ca, **kw))

    _t("bat dau")

    khe_mang = {}
    for b in tren + tb.tl.get("vach", []):
        if mang is None or b is mang: continue
        if b.loai == "vach": continue
        d, g, cx = khe(b, mang, 50.0)
        khe_mang[b.ten] = (d, g)

    _t('2.1')
    ca = []
    for lo_ in ("vach", "mang", "khong_bao", "nhan", "luc_lap"):
        ca.append({"bo_phan": lo_, "dat": bool(tb.tl.get(lo_)), "gia_tri": len(tb.tl.get(lo_, [])), "nguong": ">= 1"})
    if vach and mang and VV.fill is not None and IN_man is not None:
        ok, hv = trong(mang, VV.fill, VV.LO); ca.append({"bo_phan": "mang", "dat": ok, "gia_tri": round(hv, 6), "nguong": "mang trong khoi thanh (thanh o ngoai cung)"})
        if kb and nhan:
            v_cyto = float((IN_man - kb.man - nhan.man).volume()) if kb.man is not None and nhan.man is not None else float('nan')
            ca.append({"bo_phan": "chat_te_bao", "dat": v_cyto > EPS_VOL, "gia_tri": round(v_cyto, 2), "nguong": "the tich (trong mang − khong bao − nhan) > 0"})
        for b in (kb, nhan) + tuple(CHLORO):
            if b is None: continue
            ok, _ = trong(b, IN_man, IN_L)
            if not ok: ca.append({"bo_phan": b.ten, "dat": False, "gia_tri": "ngoai mang", "nguong": "ben trong mang"})
    add("2.1", tong_hop(ca, False), "Có thành, màng, chất tế bào (thể tích trong màng trừ không bào, nhân > 0), nhân, không bào trung tâm, lục lạp; màng nằm trong khối thành; nhân, không bào, lục lạp nằm trong màng.", ca)

    _t('2.2a / 2.2b')
    ca = []; ca2 = []
    if vach and VV.fill is not None:
        e = sorted(trimesh.Trimesh(VV.O.vertices, VV.O.faces).bounding_box_oriented.primitive.extents)[::-1]
        for k, (x, m) in enumerate(zip(e, (WALL_SIZE["dai"], WALL_SIZE["rong"], WALL_SIZE["cao"]))):
            ca.append({"bo_phan": "vach", "dat": abs(x - m) <= TV_TOL_HOP * m, "gia_tri": round(float(x), 3), "nguong": "%g µm ± %g%%" % (m, 100 * TV_TOL_HOP)})
        v = float(VV.fill.volume())
        ca.append({"bo_phan": "vach", "dat": True, "gia_tri": round(v, 0), "nguong": "thong tin: the tich khoi thanh (v1.2 khong co tham so the tich ngoai; 2.2a su that kiem the tich TRONG mang)"})
        r = v / float(np.prod(e)); hull = float(trimesh.Trimesh(VV.O.vertices, VV.O.faces).convex_hull.volume)
        ca2.append({"bo_phan": "vach", "dat": in_range(r, *TV_HOP_BO) and v / hull >= 0.999, "gia_tri": {"V_tren_hop": round(r, 4), "V_tren_bao_loi": round(v / hull, 4)}, "nguong": "hop bo goc: V/hop trong %s, loi" % (TV_HOP_BO,)})
    else:
        ca.append({"bo_phan": "vach", "dat": False, "gia_tri": "khong co", "nguong": ""}); ca2 = list(ca)
    add("2.2a", tong_hop(ca, False), "Kích thước ngoài của thành (hộp bao định hướng) 60 × 30 × 30 µm (± TV_TOL_HOP) và thể tích khối thành khoảng 54 pL (± TV_TOL_THE_TICH_HOP).", ca)
    add("2.2b", tong_hop(ca2, False), "Hộp chữ nhật bo góc: khối thành lồi, thể tích / thể tích hộp bao trong TV_HOP_BO (nhỏ hơn 1 vì bo góc, gần 1 vì là hộp).", ca2)

    _t('2.3a / 2.3b / 2.3c / 2.3d')
    ca = []
    if vach and mang and VV.fill is not None:
        ok, hv = trong(mang, VV.fill, VV.LO)
        g = giao(mang, vach)
        ca.append({"bo_phan": "mang", "dat": ok and g <= EPS_VOL, "gia_tri": {"ngoai_thanh_um3": round(hv, 6), "giao_vat_lieu_thanh_um3": round(g, 6)}, "nguong": "mang ben trong thanh, khong giao vat lieu thanh"})
        ca.append({"bo_phan": "vach", "dat": VV.I is not None and vach.so_khoi == 1, "gia_tri": vach.so_khoi, "nguong": "thanh la mot vo kin bao quanh toan bo"})
    else:
        ca.append({"bo_phan": "vach/mang", "dat": False, "gia_tri": "thieu", "nguong": ""})
    add("2.3a", tong_hop(ca, False), "Màng nằm trong khối bao bởi mặt ngoài thành, không giao vật liệu thành; thành là một vỏ kín (có mặt trong) bao toàn bộ.", ca)
    def in_shell_band(V_, b, lo_, hi_, rid, name_):
        ca = surfaces_multi(tb, [b.loai if b else name_])
        if b is None or V_ is None:
            ca.append({"bo_phan": name_, "dat": False, "gia_tri": "khong co", "nguong": ""}); return ca
        dmin, dmax = V_.thickness()
        ca.append({"bo_phan": b.ten, "dat": dmin is not None and dmin >= lo_ - 1e-6 and dmax <= hi_ + 1e-6, "gia_tri": {"day_min": round(dmin, 4) if dmin is not None else None, "day_max": round(dmax, 4) if dmax is not None else None}, "nguong": "[%g, %g] µm" % (lo_, hi_)})
        return ca
    ca = in_shell_band(VV, vach, WALL_THICKNESS[0], WALL_THICKNESS[1], "2.3b", "vach")
    add("2.3b", tong_hop(ca, False), "Bề dày thành = khoảng cách giữa mặt trong và mặt ngoài: nhỏ nhất chính xác (mặt–mặt), lớn nhất theo đỉnh (hai chiều); cả hai trong [1; 1,5] µm.", ca)
    ca = []
    if vach and mang and VM.LO is not None and VV.LI is not None:
        d = np.sqrt(VV.LI.kc2_diem(VM.LO.V)); f = float((d <= GAP_MEMBRANE_WALL + TV_TIEP_XUC).mean())
        ca.append({"bo_phan": "mang", "dat": f >= 1.0 and giao(mang, vach) <= EPS_VOL, "gia_tri": {"ti_le_dinh_ap_sat": round(f, 4), "khe_max_um": round(float(d.max()), 4)}, "nguong": "moi dinh mat ngoai mang cach mat trong thanh <= %g µm, khong giao" % TV_TIEP_XUC})
    else:
        ca.append({"bo_phan": "mang", "dat": False, "gia_tri": "thieu", "nguong": ""})
    add("2.3c", tong_hop(ca, False), "Áp sát, không khe: mọi đỉnh mặt ngoài màng cách mặt trong thành ≤ TV_TIEP_XUC, và màng không giao thành.", ca)
    ca = in_shell_band(VM, mang, MEMBRANE_THICKNESS[0], MEMBRANE_THICKNESS[1], "2.3d", "mang")
    add("2.3d", tong_hop(ca, False), "Bề dày lớp màng (mặt ngoài–mặt trong) trong [0,15; 0,25] µm.", ca)

    _t('2.4a / 2.4b / 2.4c / 2.5b')
    KB = tb.tl.get("khong_bao", [])
    ca = surfaces_multi(tb, ["khong_bao"]) + [{"bo_phan": "khong_bao", "dat": len(KB) == 1, "gia_tri": len(KB), "nguong": "dung 1"}]
    for b in KB:
        ca.append({"bo_phan": b.ten, "dat": b.so_khoi == 1, "gia_tri": b.so_khoi, "nguong": "mot khoi"})
    add("2.4a", tong_hop(ca, True), "Đúng một không bào, một khối. 'Có màng riêng bao quanh' (màng không bào) không kiểm được nếu mô hình không có bộ phận màng không bào.", ca, ly_do="Không có loại bộ phận 'màng không bào' trong định dạng; không kiểm được lớp màng riêng.")
    ca = surfaces_multi(tb, ["khong_bao"])
    if kb and IN_man is not None:
        r = float(kb.man.volume()) / V_in if kb.man is not None else float('nan')
        _a, _b, _ = _RULES.RANGE("tv", "2.4b", "68", 1)
        ca.append({"bo_phan": kb.ten, "dat": in_range(r, _a, _b), "gia_tri": round(r, 4), "nguong": "[%g; %g] (luat su that 2.4b v1.2)" % (_a, _b), "them": {"V_trong_mang_um3": round(V_in, 1)}})
    else:
        ca.append({"bo_phan": "khong_bao", "dat": False, "gia_tri": "thieu", "nguong": ""})
    add("2.4b", tong_hop(ca, False), "Thể tích không bào / thể tích khối phía trong mặt trong của màng ∈ [0,70; 0,85].", ca)
    ca5 = surfaces_multi(tb, ["khong_bao"])
    if kb and IN_man is not None:
        ok, hv = trong(kb, IN_man, IN_L)
        d = kc(kb, mang, CYTOPLASM_LAYER)
        ca5.append({"bo_phan": kb.ten, "dat": ok and (not d[1] or d[0] >= CYTOPLASM_LAYER - 1e-6), "gia_tri": round(d[0], 5) if d[1] else ">=%g" % CYTOPLASM_LAYER, "nguong": ">= %g µm toi mat trong mang (tv.lop_chat_te_bao), khong bao ben trong mang" % CYTOPLASM_LAYER})
    add("2.5b", tong_hop(ca5, False), "Không bào nằm trong màng và khoảng cách chính xác từ mặt không bào tới mặt trong màng ≥ 1 µm.", ca5)
    ca = surfaces_multi(tb, ["khong_bao"])
    if kb and IN_man is not None:
        ca.append({"bo_phan": kb.ten, "dat": kb.so_khoi == 1, "gia_tri": kb.so_khoi, "nguong": "lien khoi"})
        ca += [dict(c) for c in KQ[-1]["ca_truot"]] if KQ[-1]["ca_truot"] else []
        for b in tren:
            if b is kb: continue
            d, g, cx = khe(kb, b, VACUOLE_METHOD["cach_bo_phan_um"])
            if d < VACUOLE_METHOD["cach_bo_phan_um"] - 1e-6:
                ca.append({"bo_phan": [kb.ten, b.ten], "dat": False, "gia_tri": round(d, 4), "giao_um3": round(g, 6), "nguong": ">= %g µm toi moi bo phan (tv.cach_dung_khong_bao)" % VACUOLE_METHOD["cach_bo_phan_um"]})

        h = TV_KB_BUOC; lo_, hi_ = mang.lo, mang.hi
        xs = [np.arange(lo_[i] + h / 2, hi_[i], h) for i in range(3)]
        G = np.stack(np.meshgrid(*xs, indexing='ij'), -1).reshape(-1, 3)
        G = G[IN_L.winding(G) > 0.5]
        G = G[np.sqrt(IN_L.kc2_diem(G)) > VACUOLE_METHOD["cach_mang_um"] + TV_KB_DELTA]
        khac = [b for b in tb.bp.values() if b.loai not in ("vach", "mang", "khong_bao")]
        if khac:
            Vs = np.concatenate([b.luoi.V for b in khac]); off = np.cumsum([0] + [len(b.luoi.V) for b in khac])[:-1]
            Fs = np.concatenate([b.luoi.F + o for b, o in zip(khac, off)])
            U = Luoi(Vs, Fs)
            G = G[(np.sqrt(U.kc2_diem(G)) > VACUOLE_METHOD["cach_bo_phan_um"] + TV_KB_DELTA) & (U.winding(G) < 0.5)]
        thieu = float((kb.luoi.winding(G) <= 0.5).sum()) * h ** 3 if len(G) else 0.0
        ca.append({"bo_phan": kb.ten, "dat": thieu <= TV_KB_THIEU_TOI_DA, "gia_tri": round(thieu, 3), "nguong": "the tich cho trong hop le ngoai khong bao <= %g µm³ (luoi %g µm, bien %g)" % (TV_KB_THIEU_TOI_DA, h, TV_KB_DELTA), "so_diem": int(len(G))})
        r = float(kb.man.volume()) / V_in if kb.man is not None else float('nan')
        _a, _b, _ = _RULES.RANGE("tv", "2.4b", "68", 1)
        ca.append({"bo_phan": kb.ten, "dat": in_range(r, _a, _b), "gia_tri": round(r, 4), "nguong": "[%g; %g] (luat su that 2.4b v1.2)" % (_a, _b)})
    add("2.4c", tong_hop(ca, False), "Không bào là phần còn lại: (i) liền một khối; (ii) cách màng ≥ 1 µm (như 2.5b); (iii) cách mọi bộ phận ≥ 0,3 µm; (iv) TỐI ĐA: thể tích các điểm lưới nằm trong màng, cách màng > 1 + δ, cách mọi bộ phận > 0,3 + δ mà KHÔNG thuộc không bào ≤ TV_KB_THIEU_TOI_DA; (v) tỉ lệ thể tích 70–85 %.", ca)

    _t('2.6a / 2.6b / 2.6e / 2.6f')
    ARMS = tb.tl.get("nhan", [])
    ca = surfaces_multi(tb, ["nhan"]) + [{"bo_phan": "nhan", "dat": len(ARMS) == 1, "gia_tri": len(ARMS), "nguong": "dung 1"}]
    add("2.6a", tong_hop(ca, False), "Đúng một bộ phận nhân.", ca)
    ca = surfaces_multi(tb, ["nhan"])
    for b in ARMS:
        d, g = khe_mang.get(b.ten, (None, None))
        ok_vacuole = (kb is None) or giao(b, kb) <= EPS_VOL
        lost_ = None
        if IN_L is not None:
            _, fi, _ = IN_L.aabb().squared_distance(IN_L.V, IN_L.F, b.luoi.V.mean(0)[None])
            nrm = trimesh.Trimesh(IN_L.V, IN_L.F, process=False).face_normals[fi[0]]
            k = int(np.argmax(np.abs(nrm))); lost_ = ("-" if nrm[k] > 0 else "+") + "xyz"[k]
        ca.append({"bo_phan": b.ten, "dat": d is not None and in_range(d, *GAP_NUCLEUS_MEMBRANE) and ok_vacuole, "gia_tri": {"khe_mang_um": round(d, 4) if d is not None else None, "mat_gan_nhat": lost_, "khong_trong_khong_bao": ok_vacuole}, "nguong": "khe toi mang %s µm (tv.khe_nhan_mang); khong giao khong bao ('thuong o mat day' chi ghi)" % (GAP_NUCLEUS_MEMBRANE,)})
    add("2.6b", tong_hop(ca, False), "Nhân sát màng: khe nhân–mặt trong màng ∈ [0,3; 0,5] µm (số Phụ lục 1b); không giao không bào (không bào lõm quanh nhân). 'Thường ở mặt đáy' chỉ ghi mặt gần nhất.", ca)
    ca = surfaces_multi(tb, ["nhan"])
    for b in ARMS:
        r = b.the_tich / V_in
        ca.append({"bo_phan": b.ten, "dat": in_range(r, 0.0016, 0.023), "gia_tri": round(r, 5), "nguong": "[0,0016; 0,023]"})
    add("2.6e", tong_hop(ca, False), "Thể tích nhân / thể tích phía trong màng ∈ [0,16 %; 2,3 %].", ca)
    ca = surfaces_multi(tb, ["nhan"])
    for b in ARMS:
        e = b.kich_thuoc()
        ca.append({"bo_phan": b.ten, "dat": all(in_range(x, *NUCLEUS_DIAM) for x in e) and e[2] / e[0] >= TV_NG_CAU, "gia_tri": [round(x, 3) for x in e], "nguong": "moi canh %s µm (tv.duong_kinh_nhan), canh nho/lon >= %g (hinh cau)" % (NUCLEUS_DIAM, TV_NG_CAU)})
    add("2.6f", tong_hop(ca, False), "Hình cầu (cạnh nhỏ/lớn của OBB ≥ TV_NG_CAU) đường kính (mọi cạnh OBB) ∈ [5,2; 7] µm.", ca)

    _t('2.7b / 2.7c / 2.7d / 2.7e / 2.7f')
    ca = surfaces_multi(tb, ["luc_lap"]); touched_faces = set()
    for b in CHLORO:
        d, g = khe_mang.get(b.ten, (None, None))
        _, fi, _ = IN_L.aabb().squared_distance(IN_L.V, IN_L.F, b.luoi.V.mean(0)[None])
        nrm = trimesh.Trimesh(IN_L.V, IN_L.F, process=False).face_normals[fi[0]]; k = int(np.argmax(np.abs(nrm))); touched_faces.add((k, nrm[k] > 0))
        ca.append({"bo_phan": b.ten, "dat": d is not None and in_range(d, *GAP_CHLORO_MEMBRANE), "gia_tri": round(d, 4) if d is not None else None, "nguong": "khe toi mang %s µm (tv.khe_luc_lap_mang)" % (GAP_CHLORO_MEMBRANE,)})
    phu = sum(np.pi * (b.kich_thuoc()[0] / 2) * (b.kich_thuoc()[1] / 2) for b in CHLORO) / max(1e-9, float(trimesh.Trimesh(IN_L.V, IN_L.F, process=False).area))
    ca.append({"bo_phan": "luc_lap", "dat": len(touched_faces) >= TV_SO_MAT_RAI, "gia_tri": {"so_mat": len(touched_faces), "thong_tin_ti_le_phu_mat_trong": round(phu, 3)}, "nguong": "rai tren >= %d / 6 mat hop (ti le phu chi la thong tin; luat ghi mo hinh phu 9–28 %%)" % TV_SO_MAT_RAI})
    add("2.7b", tong_hop(ca, False), "Mỗi lục lạp sát màng: khe tới mặt trong màng ∈ [0,3; 0,5] µm (Phụ lục 1b); 'rải trên mặt trong' = có lục lạp trên ≥ TV_SO_MAT_RAI trong 6 mặt hộp (tỉ lệ phủ mặt trong ghi thông tin); 'mặt dẹt hướng ra màng' kiểm ở 2.7f.", ca)
    ca = surfaces_multi(tb, ["luc_lap"]); ca_d = surfaces_multi(tb, ["luc_lap"])
    for b in CHLORO:
        e = b.kich_thuoc(); hull = float(b.tm.convex_hull.volume)
        prof = b.the_tich / (np.pi * (e[0] / 2) * (e[1] / 2) * e[2])
        concavity = measure_concavity(b)
        ca.append({"bo_phan": b.ten, "dat": b.the_tich / hull >= TV_NG_LOI and concavity <= TV_NEP_SAU and e[1] / e[0] >= TV_NG_TRON_DIA and in_range(prof, *TV_THAU_KINH),
                   "gia_tri": {"loi": round(b.the_tich / hull, 4), "lom_sau_um": round(concavity, 4), "tron": round(e[1] / e[0], 3), "V_tren_dia_tru": round(prof, 3)}, "nguong": "loi >= %g va lom <= %g µm, e2/e1 >= %g, V/(pi a b t) trong %s" % (TV_NG_LOI, TV_NEP_SAU, TV_NG_TRON_DIA, TV_THAU_KINH)})
        ca_d.append({"bo_phan": b.ten, "dat": in_range(e[0], *CHLORO_SIZE_MODEL["duong_kinh"]) and in_range(e[1], *CHLORO_SIZE_MODEL["duong_kinh"]) and in_range(e[2], *CHLORO_SIZE_MODEL["day"]), "gia_tri": [round(x, 3) for x in e], "nguong": "duong kinh %s, day %s µm (tv.kich_thuoc_luc_lap_ve)" % (CHLORO_SIZE_MODEL["duong_kinh"], CHLORO_SIZE_MODEL["day"])})
    add("2.7c", tong_hop(ca, False), "Thấu kính hai mặt lồi: khối lồi (V/bao lồi ≥ TV_NG_LOI và độ lõm ≤ TV_NEP_SAU), đĩa tròn (e2/e1 ≥ TV_NG_TRON_DIA) và hồ sơ thấu kính V/(π·(e1/2)(e2/2)·e3) ∈ TV_THAU_KINH (thấu kính ≈ 0,5; elip 0,667; đĩa trụ 1).", ca)
    add("2.7d", tong_hop(ca_d, False), "Hai cạnh lớn OBB (đường kính) ∈ [5; 7] µm, cạnh nhỏ (bề dày) ∈ [2; 2,5] µm.", ca_d)
    ca = surfaces_multi(tb, []) + [{"bo_phan": "luc_lap", "dat": in_range(len(CHLORO), *N_CHLOROPLAST), "gia_tri": len(CHLORO), "nguong": "%s (tv.so_luc_lap)" % (N_CHLOROPLAST,)}]
    add("2.7e", tong_hop(ca, False), "Số lục lạp có mặt ∈ [30; 50].", ca)
    ca = surfaces_multi(tb, ["luc_lap"])
    for b in CHLORO:
        _, U = pca_axes(b.luoi.V); ax = U[:, 0]
        _, fi, _ = IN_L.aabb().squared_distance(IN_L.V, IN_L.F, b.luoi.V.mean(0)[None])
        nrm = trimesh.Trimesh(IN_L.V, IN_L.F, process=False).face_normals[fi[0]]
        g = float(np.degrees(np.arccos(min(1.0, abs(float(ax @ nrm))))))
        ca.append({"bo_phan": b.ten, "dat": g <= CHLORO_ORIENT_DEV, "gia_tri": round(g, 2), "nguong": "lech truc ngan / phap tuyen mang <= %g° (tv.lech_huong_luc_lap)" % CHLORO_ORIENT_DEV})
    add("2.7f", tong_hop(ca, False), "Trục ngắn nhất (PCA) của lục lạp lệch pháp tuyến mặt màng gần nhất ≤ 30° (Phụ lục 1b). Luật mềm.", ca)

    _t('2.8 / 2.9 (lớp 6)')
    ca = [{"bo_phan": "ti_the", "dat": len(POSES) == 0 or in_range(len(POSES), *MITO_LAYER6), "gia_tri": len(POSES), "nguong": "0 (tat) hoac %s (tv.ti_the_lop6)" % (MITO_LAYER6,)}]
    add("2.8", tong_hop(ca, False), "Lớp 6: ti thể tắt (0) hoặc 5–10.", ca)
    ca = []
    for lo_ in ("mang_trong_lap", "granum", "thylakoid", "tam_noi", "luoi_noi_chat", "golgi", "tui_golgi", "peroxisome", "ribosome"):
        ca.append({"bo_phan": lo_, "dat": len(tb.tl.get(lo_, [])) == 0, "gia_tri": len(tb.tl.get(lo_, [])), "nguong": "0 o lop 6"})
    add("2.9", tong_hop(ca, True), "Lớp 6: lục lạp không có cấu tạo bên trong (không màng trong, granum, thylakoid, tấm nối); không có lưới nội chất, Golgi, peroxisome (và ribosome). 'Màu xanh đặc' không kiểm được (không có dữ liệu màu).", ca, ly_do="Màu không có trong mesh.")

    _t('K.1')

    ca = []; EXEMPT = set(EXEMPT_K1) | {frozenset(["ribosome", "nhan"])}
    def _pen_small_orig(a, b): return SAME_TYPE_GAP_PLANT.get(a.loai, GAP_DISJOINT) if a.loai == b.loai else GAP_DISJOINT
    for b in tren:
        if b.loai in ("khong_bao",): continue
        d, g = khe_mang.get(b.ten, (None, None))
        if d is not None:
            ca.append({"bo_phan": [b.ten, "mang"], "dat": d >= GAP_DISJOINT - 1e-9 and g <= EPS_VOL, "gia_tri": round(d, 4), "nguong": ">= %g µm toi mang" % GAP_DISJOINT})
    for a, b in candidate_pairs(tren, tren, GAP_DISJOINT, same=True):
        if frozenset([a.loai, b.loai]) in EXEMPT or a.loai == b.loai == "ribosome":
            continue
        thr_ = _pen_small_orig(a, b)
        d, g, cx = khe(a, b, max(thr_, 1e-6))
        ca.append({"bo_phan": [a.ten, b.ten], "dat": d >= thr_ - 1e-9 and g <= EPS_VOL, "gia_tri": round(d, 4), "giao_um3": round(g, 6), "nguong": ">= %g µm" % thr_})
    for n_ in ARMS:
        ncs = tb.children_of_type(n_, "nhan_con"); env = tb.children_of_type(n_, "mang_nhan")
        for c in ncs:
            for e_ in env:
                d, g, cx = khe(c, e_, GAP_DISJOINT)
                ca.append({"bo_phan": [c.ten, e_.ten], "dat": d >= GAP_DISJOINT - 1e-9, "gia_tri": round(d, 4), "nguong": ">= %g µm (nhan con – mang nhan)" % GAP_DISJOINT})
        _n = SAME_TYPE_GAP_PLANT.get("nhan_con", GAP_DISJOINT)
        for a, b in candidate_pairs(ncs, ncs, max(_n, 1e-9), same=True):
            d, g, cx = khe(a, b, max(_n, 1e-6))
            ca.append({"bo_phan": [a.ten, b.ten], "dat": d >= _n - 1e-9 and g <= EPS_VOL, "gia_tri": round(d, 4), "nguong": ">= %g µm" % _n})
    for l_ in CHLORO:
        gr = tb.children_of_type(l_, "granum"); tn = tb.children_of_type(l_, "tam_noi"); mt = tb.children_of_type(l_, "mang_trong_lap")
        for a, b in candidate_pairs(gr, gr, SAME_TYPE_GAP_PLANT.get("granum", GAP_INSIDE_CHLORO), same=True) + candidate_pairs(tn, tn, SAME_TYPE_GAP_PLANT.get("tam_noi", GAP_INSIDE_CHLORO), same=True):
            thr_ = SAME_TYPE_GAP_PLANT.get(a.loai, GAP_INSIDE_CHLORO)
            d, g, cx = khe(a, b, thr_)
            ca.append({"bo_phan": [a.ten, b.ten], "dat": d >= thr_ - 1e-9, "gia_tri": round(d, 4), "nguong": ">= %g µm (trong luc lap)" % thr_})
        for m_ in mt:
            Vm = Shell(m_)
            for x in gr + tn:
                ok, _ = trong(x, m_.man, m_.luoi)
                d = float(np.sqrt(m_.luoi.kc2_diem(x.luoi.V)).min()); cx = d < GAP_INSIDE_CHLORO
                ca.append({"bo_phan": [x.ten, m_.ten], "dat": ok and (not cx or d >= GAP_INSIDE_CHLORO - 1e-9), "gia_tri": round(d, 4) if cx else ">=%g" % GAP_INSIDE_CHLORO, "nguong": ">= %g µm toi mang trong, ben trong (tv.khe_trong_luc_lap)" % GAP_INSIDE_CHLORO})
    add("K.1", tong_hop(ca, False),
        "Khe ≥ 0,3 µm: mọi bộ phận trên cùng (nhân, lục lạp, ti thể, Golgi, peroxisome, lưới nội chất, ribosome, không bào) với mặt trong màng và với nhau (kể cả cùng loại); nhân con với màng nhân và với nhau. Trong lục lạp: granum–granum, tấm nối–tấm nối, granum/tấm nối với màng trong ≥ 0,1 µm. MIỄN (theo lời luật): lưới nội chất–nhân (nối liền màng nhân), ribosome–lưới nội chất, ribosome–nhân (bám màng ngoài nhân), tấm nối–granum. Không xét cặp tổ tiên–con cháu và bên trong một granum/một chồng Golgi/một ti thể (khe riêng ở 10.2d, 5.6c).",
        ca, bat_dong="Không bào–màng theo 2.5b (≥ 1 µm, chặt hơn).")

    _t('M.a')
    ca = []
    for ptype_ in sorted(set(tb.expected.values()) - {"vach", "mang"}):
        ca += cases_missing(tb, ptype_)
    for b in tb.bp.values():
        if b.loai in ("vach", "mang") or IN_man is None: continue
        if b.loai in ("thylakoid", "lo_nhan", "mao", "tui_golgi", "tam_noi", "granum", "mang_trong_lap", "nhan_con", "mang_nhan"):
            continue
        ok, hv = trong(b, IN_man, IN_L)
        ca.append({"bo_phan": b.ten, "dat": ok, "gia_tri": round(hv, 6), "nguong": "ben trong mat trong mang"})
    shell_cache = {}
    for c_, p_ in tb.cha.items():
        if c_ in tb.bp and p_ in tb.bp:
            C, Pp = tb.bp[c_], tb.bp[p_]
            if Pp.loai == "mang_nhan" and p_ in tb.cha and tb.cha[p_] in tb.bp:
                p_ = tb.cha[p_]; Pp = tb.bp[p_]
            if p_ not in shell_cache: shell_cache[p_] = Shell(Pp)
            Vp = shell_cache[p_]; M_ = Vp.fill if Vp.fill is not None else Pp.man; Lp = Vp.LO if Vp.LO is not None else Pp.luoi
            ok, hv = trong(C, M_, Lp)
            if not ok:
                ca.append({"bo_phan": [c_, p_], "dat": False, "gia_tri": round(hv, 6), "nguong": "con nam trong cha"})
    add("M.a", tong_hop(ca, False), "Mọi bộ phận trên cùng nằm trong khối phía trong màng; mọi bộ phận con nằm trong khối (bao ngoài) của cha. Bộ phận bị mất = trượt.", ca)

    _t('M.d')
    ca = surfaces_multi(tb, ["ti_the", "golgi", "peroxisome"])
    for b in POSES + GO + PE:
        dm = khe_mang.get(b.ten, (99, 0))[0]
        dn = min([khe(b, n_, NEAR_MEMBRANE_NUCLEUS + 1e-6)[0] for n_ in ARMS] or [99])
        ca.append({"bo_phan": b.ten, "dat": min(dm, dn) <= NEAR_MEMBRANE_NUCLEUS + 1e-9, "gia_tri": {"khe_mang": round(dm, 4), "khe_nhan": round(dn, 4)}, "nguong": "cach mang hoac nhan <= %g µm (tv.gan_mang_hoac_nhan)" % NEAR_MEMBRANE_NUCLEUS})
    add("M.d", tong_hop(ca, False), "Ti thể, Golgi, peroxisome cách mặt trong màng hoặc nhân ≤ 1 µm (Phụ lục 1b).", ca)

    _t('M.e / M.g / M.h')
    ca = []; cag = []
    for ptype_ in sorted(set(tb.expected.values()) - CONNECTED_EXEMPT_PLANT):
        ca += cases_missing(tb, ptype_)
    for b in tb.bp.values():
        if b.loai in CONNECTED_EXEMPT_PLANT: continue
        ca.append({"bo_phan": b.ten, "dat": b.so_khoi == 1 and not b.loi_chan, "gia_tri": b.so_khoi if not b.loi_chan else {"so_khoi": b.so_khoi, "loi_chan": b.loi_chan}, "nguong": "mot khoi lien hop le"})
    add("M.e", tong_hop(ca, False), "Mỗi bộ phận (trừ Golgi, lưới nội chất, ribosome) là đúng một khối đặc hợp lệ (vỏ có khoang tính là 1).", ca)
    for b in tb.bp.values():
        if b.loai == "khong_ro":
            cag.append({"bo_phan": b.ten, "dat": False, "gia_tri": "loai khong ro", "nguong": "moi vat co loai"})
        if b.loai not in ("ribosome", "luoi_noi_chat") and b.so_khoi > 1:
            cag.append({"bo_phan": b.ten, "dat": False, "gia_tri": b.so_khoi, "nguong": "mot vat = mot bao quan (khong gop nhieu ban sao vao mot vat)"})
    cag.append({"bo_phan": "*", "dat": True, "gia_tri": len(tb.bp), "nguong": "so vat rieng"})
    r = ket_qua(L_("M.g"), tong_hop(cag, False), "Mỗi bào quan là một vật riêng trong mesh.npz (một khoá riêng, có loại); không vật nào gộp nhiều bản sao (> 1 khối), trừ ribosome (tập chấm) và lưới nội chất (vùng). Báo riêng: không tính vào lỗi sinh học.", cag)
    r["kiem_rieng_day_hoc"] = True; KQ.append(r)
    ca = []; nhom = collections.defaultdict(list)
    for b in tb.bp.values():
        if b.loai not in ("vach", "mang"): nhom[b.loai].append(b)
    for lo_, xs in nhom.items():
        if lo_ == "ribosome": continue
        for a, b in candidate_pairs(xs, xs, 1e-9, same=True):
            g = giao(a, b)
            if g > EPS_VOL:
                ca.append({"bo_phan": [a.ten, b.ten], "dat": False, "gia_tri": round(g, 7), "nguong": "giao <= %g µm³" % EPS_VOL})
    add("M.h", tong_hop(ca, False), "Mọi cặp cùng loại (mọi loại, kể cả thylakoid trong một granum, túi trong một chồng): thể tích giao chính xác ≤ EPS_VOL; chạm được phép.", ca)

    _t('5.1a / 5.1b / 5.2a / 5.2b / 5.2c')
    HALF_EXTENTS = tb.tl.get("nhan_con", [])
    ca = surfaces_multi(tb, ["nhan_con"]) + [{"bo_phan": "nhan_con", "dat": in_range(len(HALF_EXTENTS), *N_NUCLEOLUS), "gia_tri": len(HALF_EXTENTS), "nguong": "%s (tv.so_nhan_con)" % (N_NUCLEOLUS,)}]
    for c in HALF_EXTENTS:
        p = tb.bp.get(tb.cha.get(c.ten, ""), None)
        ok = p is not None and p.loai == "nhan" and trong(c, p.man, p.luoi)[0]
        ca.append({"bo_phan": c.ten, "dat": ok, "gia_tri": "trong nhan" if ok else "ngoai nhan / khong cha", "nguong": "nam trong nhan"})
    add("5.1a", tong_hop(ca, True), "1–2 nhân con, mỗi cái nằm trong nhân. 'Không có màng bao' không kiểm được từ mesh.", ca, ly_do="Không phân biệt được có/không màng bao nhân con.")
    ca = surfaces_multi(tb, ["nhan_con"])
    for c in HALF_EXTENTS:
        e = c.kich_thuoc(); ca.append({"bo_phan": c.ten, "dat": all(in_range(x, *NUCLEOLUS_DIAM) for x in e), "gia_tri": [round(x, 3) for x in e], "nguong": "%s µm (tv.duong_kinh_nhan_con)" % (NUCLEOLUS_DIAM,)})
    add("5.1b", tong_hop(ca, False), "Mọi cạnh OBB của nhân con ∈ [1; 2] µm.", ca)
    tia = None
    if mn is not None and ARMS:
        c0 = ARMS[0].luoi.V.mean(0); dirs = check_v2._fibo(400)
        hits = mn.luoi.aabb().intersect_ray(mn.luoi.V, mn.luoi.F, np.repeat(c0[None], len(dirs), 0), dirs)
        tia = []

        pore_dirs = []
        for p in tb.tl.get("lo_nhan", []):
            v = p.luoi.V.mean(0) - c0; R_ = np.linalg.norm(v); w = np.ptp(p.luoi.V, 0).max() / 2
            pore_dirs.append((v / R_, (w + 0.1) / R_))
        for d_, h_ in zip(dirs, hits):
            if any(np.arccos(np.clip(d_ @ u, -1, 1)) < a for u, a in pore_dirs):
                continue
            ts = sorted(set(round(x[1], 7) for x in h_))
            tia.append(ts)
    ca = surfaces_multi(tb, ["mang_nhan", "lo_nhan"])
    LO = tb.tl.get("lo_nhan", [])
    if tia is not None:
        quads = [t for t in tia if len(t) == 4]
        f = len(quads) / max(1, len(tia))
        ca.append({"bo_phan": mn.ten, "dat": f >= TV_MD_TIA, "gia_tri": round(f, 3), "nguong": ">= %g tia thay hai lop (4 mat)" % TV_MD_TIA})
        kh = [t[2] - t[1] for t in quads]
        ca.append({"bo_phan": mn.ten, "dat": bool(kh) and min(kh) > 1e-4, "gia_tri": round(min(kh), 4) if kh else None, "nguong": "co khoang giua hai lop (> 0)"})
        g = int(round((2 - max(mn.comps, key=lambda c: c.volume).euler_number) / 2))
        ca.append({"bo_phan": mn.ten, "dat": g >= 1 and len(LO) >= 1, "gia_tri": {"giong": g, "so_lo_nhan": len(LO)}, "nguong": "co lo nhan"})
        er_ok = any(dien_tich_cham(e_, VN.LO) > 0 for e_ in ER) if VN is not None else False
        ca.append({"bo_phan": mn.ten, "dat": er_ok, "gia_tri": er_ok, "nguong": "mang ngoai noi lien luoi noi chat (cham)"})
    else:
        ca.append({"bo_phan": "mang_nhan", "dat": False, "gia_tri": "khong co", "nguong": "phai co"})
    add("5.2a", tong_hop(ca, False), "Màng nhân: theo 400 tia từ tâm nhân, ≥ TV_MD_TIA tia gặp đúng 4 mặt (hai lớp) và có khoang > 0 giữa hai lớp; có lỗ (giống ≥ 1 và có bộ phận lỗ nhân); màng ngoài chạm lưới nội chất. Số thật 20–50 nm chỉ là thông tin (mô hình vẽ theo 5.2c).", ca)
    ca = surfaces_multi(tb, ["lo_nhan"]) + [{"bo_phan": "lo_nhan", "dat": in_range(len(LO), *NUCLEAR_PORE_MODEL["so"]), "gia_tri": len(LO), "nguong": "%s (tv.lo_nhan_ve)" % (NUCLEAR_PORE_MODEL["so"],)}]
    if ARMS:
        c0 = ARMS[0].luoi.V.mean(0)
        for p in LO:
            pc = p.luoi.V.mean(0); rr = (pc - c0) / np.linalg.norm(pc - c0)
            a1 = np.cross(rr, [1, 0, 0] if abs(rr[0]) < 0.9 else [0, 1, 0]); a1 /= np.linalg.norm(a1); a2 = np.cross(rr, a1)
            w1 = np.ptp(p.luoi.V @ a1); w2 = np.ptp(p.luoi.V @ a2)
            ok = in_range(w1, *NUCLEAR_PORE_MODEL["duong_kinh"]) and in_range(w2, *NUCLEAR_PORE_MODEL["duong_kinh"]) and (mn is None or giao(p, mn) <= EPS_VOL)
            ca.append({"bo_phan": p.ten, "dat": ok, "gia_tri": [round(w1, 3), round(w2, 3)], "nguong": "rong [0,2; 0,3] µm (vuong goc huong ban kinh), nam trong lo (khong giao mang nhan)"})
    add("5.2b", tong_hop(ca, False), "30–50 lỗ nhân; bề rộng mỗi lỗ (đo vuông góc hướng bán kính) ∈ [0,2; 0,3] µm; lỗ không giao vật liệu màng nhân.", ca)
    ca = surfaces_multi(tb, ["mang_nhan"])
    if tia is not None:
        quads = [t for t in tia if len(t) == 4]
        if quads:
            tong = [t[3] - t[0] for t in quads]; l1 = [t[1] - t[0] for t in quads]; l2 = [t[3] - t[2] for t in quads]; kh = [t[2] - t[1] for t in quads]
            ca.append({"bo_phan": mn.ten, "dat": min(tong) >= NUCLEAR_ENVELOPE_MODEL["day"][0] - 1e-4 and max(tong) <= NUCLEAR_ENVELOPE_MODEL["day"][1] + 1e-4, "gia_tri": [round(min(tong), 4), round(max(tong), 4)], "nguong": "day [0,15; 0,2]"})
            ok = all(abs(x - NUCLEAR_ENVELOPE_MODEL["day_lop"]) <= TV_TOL_KHE_LAP for x in l1 + l2)
            ca.append({"bo_phan": mn.ten, "dat": ok, "gia_tri": [round(min(l1 + l2), 4), round(max(l1 + l2), 4)], "nguong": "moi lop 0,05 ± %g" % TV_TOL_KHE_LAP})
            ca.append({"bo_phan": mn.ten, "dat": min(kh) >= NUCLEAR_ENVELOPE_MODEL["khoang"][0] - 1e-4 and max(kh) <= NUCLEAR_ENVELOPE_MODEL["khoang"][1] + 1e-4, "gia_tri": [round(min(kh), 4), round(max(kh), 4)], "nguong": "khoang [0,05; 0,1]"})
        else:
            ca.append({"bo_phan": mn.ten, "dat": False, "gia_tri": "khong tia nao thay 2 lop", "nguong": ""})
    else:
        ca.append({"bo_phan": "mang_nhan", "dat": False, "gia_tri": "khong co", "nguong": ""})
    add("5.2c", tong_hop(ca, False), "Theo tia (không qua lỗ): tổng bề dày màng nhân ∈ [0,15; 0,2] µm, mỗi lớp 0,05 ± TV_TOL_KHE_LAP µm, khoang ∈ [0,05; 0,1] µm.", ca)

    _t('5.3b / 5.3c / 5.3e')
    ca = surfaces_multi(tb, ["ti_the"])
    for b in POSES:
        e = b.kich_thuoc(); w, sw = b.thickness(); Lg, _ = check_v2.dai_truc_giua(b)
        dai = Lg if (Lg is not None and Lg > e[0] * (1 + check_v2.NG_CONG_43B)) else e[0]
        _r0, _r1 = MITO_SIZE_MODEL["rong"]
        ok = in_range(dai, *MITO_SIZE_MODEL["dai"]) and (in_range(w, _r0, _r1) or (w < _r0 and w + sw >= _r0))
        ca.append({"bo_phan": b.ten, "dat": ok, "gia_tri": {"dai": round(dai, 4), "rong_day_cuc_bo": round(w, 4), "sai_so": round(sw, 4), "dat_trong_sai_so": bool(ok and w < 0.5)}, "nguong": "dai [1;2], rong (duong kinh mat cat = do day cuc bo) [0,5;1]"})
    add("5.3b", tong_hop(ca, False), "Như 4.3b tế bào động vật (PI đã quyết): dài = OBB hoặc trục giữa nếu cong; rộng = độ dày cục bộ (2 × bán kính nội tiếp), sai số đo nghiêng về ĐẠT.", ca)
    ca = [{"bo_phan": "ti_the", "dat": in_range(len(POSES), *N_MITO), "gia_tri": len(POSES), "nguong": "%s (tv.so_ti_the)" % (N_MITO,)}]
    add("5.3c", tong_hop(ca, False), "Số ti thể có mặt ∈ [10; 20] (lớp 10).", ca)
    ca = surfaces_multi(tb, ["mao"])
    for b in POSES:
        ms = tb.children_of_type(b, "mao")
        ca.append({"bo_phan": b.ten, "dat": in_range(len(ms), *CRISTAE_MODEL["so"]), "gia_tri": len(ms), "nguong": "%s mao (tv.mao_ve)" % (CRISTAE_MODEL["so"],)})
        for m_ in ms:
            e = m_.kich_thuoc()
            ca.append({"bo_phan": m_.ten, "dat": in_range(e[2], *CRISTAE_MODEL["day"]) and trong(m_, b.man, b.luoi)[0], "gia_tri": round(e[2], 4), "nguong": "day [0,03; 0,05], ben trong ti the"})
    add("5.3e", tong_hop(ca, False), "Mỗi ti thể có 4–8 mào (bộ phận con 'mao'), mỗi mào dày (cạnh OBB nhỏ nhất) ∈ [0,03; 0,05] µm và nằm trong ti thể.", ca)

    _t('5.4a / 5.4b / 5.5')
    ca = surfaces_multi(tb, ["luoi_noi_chat"])
    for e_ in ER:
        S = dien_tich_cham(e_, VN.LO) if VN is not None else 0.0
        ca.append({"bo_phan": e_.ten, "dat": S >= REGION_ER, "gia_tri": round(S, 3), "nguong": "vung noi voi mang ngoai nhan >= %g µm² (tv.vung_noi_er_mang_nhan)" % REGION_ER})
    if not ER: ca.append({"bo_phan": "luoi_noi_chat", "dat": False, "gia_tri": "khong co", "nguong": "phai co"})
    add("5.4a", tong_hop(ca, True), "Lưới nội chất chạm mặt ngoài màng nhân (diện tích mặt ER cách ≤ TV_TIEP_XUC) ≥ 1 µm². Hạt/trơn (có ribosome hay không) không phân biệt được trên một vùng ER.", ca, ly_do="Không phân biệt ER hạt và ER trơn trong một bộ phận.")
    ca = surfaces_multi(tb, ["luoi_noi_chat"])
    for e_ in ER:
        ca.append({"bo_phan": e_.ten, "dat": e_.so_khoi == 1, "gia_tri": e_.so_khoi, "nguong": "lien khoi"})
        if not ARMS or IN_L is None: continue
        nh_ = ARMS[0]; c0 = nh_.luoi.V.mean(0); dirs = check_v2._fibo(300)
        hn = nh_.luoi.aabb().intersect_ray(nh_.luoi.V, nh_.luoi.F, np.repeat(c0[None], len(dirs), 0), dirs)
        he = e_.luoi.aabb().intersect_ray(e_.luoi.V, e_.luoi.F, np.repeat(c0[None], len(dirs), 0), dirs)
        khac = [b for b in tren if b.loai not in ("nhan", "luoi_noi_chat", "khong_bao", "ribosome")]
        def is_blocked(p):
            if np.sqrt(IN_L.kc2_diem(p[None]))[0] <= ER_DRAW["cach_mang_um"] + TV_TOL_ER: return True
            return any(np.sqrt(b.luoi.kc2_diem(p[None]))[0] <= ER_DRAW["cach_bo_phan_um"] + TV_TOL_ER for b in khac if np.all(p >= b.lo - 0.5) and np.all(p <= b.hi + 0.5))
        sai = collections.Counter(); day = []
        for d, h1, h2 in zip(dirs, hn, he):
            if not h1: continue
            tn = max(x[1] for x in h1)
            t_exits = sorted(x[1] for x in h2 if x[1] >= tn - TV_TIEP_XUC)
            if t_exits and abs(t_exits[0] - tn) <= TV_TIEP_XUC:
                t_exit = t_exits[1] if len(t_exits) > 1 else t_exits[0]
                th = t_exit - tn; day.append(th)
                p = c0 + d * t_exit
                if th > ER_DRAW["day_quanh_nhan_um"][1] + TV_TOL_ER:
                    q = c0 + d * (tn + ER_DRAW["day_quanh_nhan_um"][1] + TV_TOL_ER)
                    if np.sqrt(e_.luoi.kc2_diem(q[None]))[0] > 0.1 + TV_TOL_ER: sai["vanh_day_qua_1um"] += 1
                elif th < ER_DRAW["day_quanh_nhan_um"][0] - TV_TOL_ER and not is_blocked(p):
                    sai["vanh_mong_khong_ly_do"] += 1
            else:
                if not is_blocked(c0 + d * (tn + 0.02)): sai["thieu_vanh"] += 1
        ca.append({"bo_phan": e_.ten, "dat": sum(sai.values()) == 0, "gia_tri": {"loi_tia": dict(sai), "day_vanh_min_max": [round(min(day), 3), round(max(day), 3)] if day else None}, "nguong": "vanh [0,5;1] µm quanh nhan (mong/thieu chi khi bi cat boi vung 0,3 µm quanh mang/bao quan), dung sai %g" % TV_TOL_ER})

        dn = np.sqrt(nh_.luoi.kc2_diem(e_.luoi.V)); idx = np.nonzero(dn > ER_DRAW["day_quanh_nhan_um"][1] + TV_TOL_ER)[0]
        if len(idx):
            idx = idx[:: max(1, len(idx) // 1500)]
            nr = trimesh.Trimesh(e_.luoi.V, e_.luoi.F, process=False).vertex_normals[idx]
            O = e_.luoi.V[idx] - nr * 1e-5
            _, info_, _ = e_.luoi.aabb().intersect_ray_first(e_.luoi.V, e_.luoi.F, O, -nr)
            cond = info_[np.isfinite(info_)]
            dm = np.sqrt(IN_L.kc2_diem(e_.luoi.V[idx]))
            med = float(np.median(cond)) if len(cond) else float('nan')
            ca.append({"bo_phan": e_.ten, "dat": bool(len(cond)) and cond.min() >= ER_DRAW["ong_duong_kinh_um"][0] - TV_TOL_ER / 5 and med <= ER_DRAW["ong_duong_kinh_um"][1] + TV_TOL_ER / 5,
                       "gia_tri": {"duong_kinh_ong_min_trungvi": [round(float(cond.min()), 4), round(med, 4)] if len(cond) else None}, "nguong": "ong duong kinh [0,1; 0,2] µm: min va trung vi cua tia phap tuyen vao trong (tia o dau ong/cho noi dai hon nen dung trung vi)"})
            ca.append({"bo_phan": e_.ten, "dat": dm.min() >= ER_DRAW["ong_do_sau_um"][0] - 1e-6 and dm.max() <= ER_DRAW["ong_do_sau_um"][1] + ER_DRAW["ong_duong_kinh_um"][1] / 2, "gia_tri": [round(float(dm.min()), 4), round(float(dm.max()), 4)], "nguong": "mat ong cach mang [0,3; 0,7] (truc ong o do sau 0,3–0,6)"})
    add("5.4b", tong_hop(ca, False), "Lưới nội chất liền khối; theo 300 tia từ tâm nhân: vành dày [0,5; 1] µm áp nhân (mỏng/thiếu chỉ được khi bị cắt bởi vùng 0,3 µm quanh màng hay bào quan khác; phần dài quá 1 µm chỉ được nếu là ống); phần cách nhân > 1 µm là ống đường kính [0,1; 0,2] µm, trục ở độ sâu 0,3–0,6 µm.", ca)
    if not RB:
        add("5.5", "KHONG_AP_DUNG", "Tuỳ chọn giáo viên bật/tắt: mô hình không có ribosome → coi là TẮT.", [], ly_do="Không có bộ phận ribosome (tuỳ chọn tắt).")
    else:
        ca = []
        for r_ in RB:
            comps = r_.comps
            ca.append({"bo_phan": r_.ten, "dat": in_range(len(comps), *RB_VE["so_cham"]), "gia_tri": len(comps), "nguong": "3 000–5 000 cham (Phu luc 1b)"})
            Ls = [VN.LO] if VN is not None else []
            Ls += [e_.luoi for e_ in ER]
            xa = 0; wrong_size = 0
            for c in comps:
                ext = np.ptp(c.vertices, 0)
                if not (RB_VE["duong_kinh_um"][0] - 1e-3 <= ext.max() <= RB_VE["duong_kinh_um"][1] + 1e-3): wrong_size += 1
                cc = c.vertices.mean(0)[None]; rr = ext.max() / 2
                dmin = min(float(np.sqrt(L.kc2_diem(cc))[0]) for L in Ls) if Ls else 9
                if dmin > rr + TV_TIEP_XUC: xa += 1
            ca.append({"bo_phan": r_.ten, "dat": wrong_size == 0, "gia_tri": wrong_size, "nguong": "so cham sai co (rong [0,03; 0,04])"})
            ca.append({"bo_phan": r_.ten, "dat": xa == 0, "gia_tri": xa, "nguong": "so cham khong bam ER / mang ngoai nhan"})
        add("5.5", tong_hop(ca, False), "Nếu bật: 3 000–5 000 chấm rộng 0,03–0,04 µm (Phụ lục 1b), mỗi chấm chạm (≤ TV_TIEP_XUC) lưới nội chất hoặc mặt ngoài màng nhân.", ca)

    _t('5.6a / 5.6b / 5.6c')
    ca = surfaces_multi(tb, ["golgi"])
    for a, b in candidate_pairs(GO, GO, GAP_GOLGI, same=True):
        d, g, cx = khe(a, b, GAP_GOLGI)
        ca.append({"bo_phan": [a.ten, b.ten], "dat": d >= GAP_GOLGI - 1e-9, "gia_tri": round(d, 4), "nguong": ">= %g µm (tv.khe_golgi_golgi)" % GAP_GOLGI})
    if GO and ARMS:
        dn = [khe(g_, ARMS[0], 50.0)[0] for g_ in GO]
        f_near = float(np.mean([d <= TV_GOLGI_GAN_NHAN for d in dn]))
        ca.append({"bo_phan": "golgi", "dat": f_near <= TV_GOLGI_TI_LE_GAN, "gia_tri": round(f_near, 3), "nguong": "khong gom canh nhan: ti le the Golgi cach nhan <= %g µm phai <= %g" % (TV_GOLGI_GAN_NHAN, TV_GOLGI_TI_LE_GAN)})
        c_cell = (mang.lo + mang.hi) / 2 if mang else np.zeros(3)
        vung = set(tuple((g_.luoi.V.mean(0) > c_cell).astype(int)) for g_ in GO)
        ca.append({"bo_phan": "golgi", "dat": len(vung) >= TV_GOLGI_SO_VUNG, "gia_tri": len(vung), "nguong": "rai khap: co mat o >= %d / 8 phan tam te bao" % TV_GOLGI_SO_VUNG})
    ca.append({"bo_phan": "golgi", "dat": len(GO) >= 2, "gia_tri": len(GO), "nguong": "nhieu the roi"})
    add("5.6a", tong_hop(ca, False), "Nhiều thể Golgi rời nhau, cách nhau ≥ 2 µm (Phụ lục 1b); 'không gom cạnh nhân' = tỉ lệ thể Golgi cách nhân ≤ TV_GOLGI_GAN_NHAN không quá TV_GOLGI_TI_LE_GAN; 'rải khắp chất tế bào' = có mặt ở ≥ TV_GOLGI_SO_VUNG trong 8 phần tám của tế bào.", ca)
    ca = [{"bo_phan": "golgi", "dat": in_range(len(GO), *N_GOLGI), "gia_tri": len(GO), "nguong": "%s (tv.so_golgi)" % (N_GOLGI,)}]
    add("5.6b", tong_hop(ca, False), "Số thể Golgi ∈ [5; 10].", ca)
    ca = surfaces_multi(tb, ["tui_golgi"])
    for g_ in GO:
        tu = tb.children_of_type(g_, "tui_golgi"); e = g_.kich_thuoc()
        ca.append({"bo_phan": g_.ten, "dat": in_range(len(tu), *GOLGI_VE["so_tui"]), "gia_tri": len(tu), "nguong": "%s tui (tv.golgi_ve)" % (GOLGI_VE["so_tui"],)})
        ca.append({"bo_phan": g_.ten, "dat": in_range(e[0], *GOLGI_VE["rong"]) and in_range(e[1], *GOLGI_VE["rong"]) and in_range(e[2], *GOLGI_VE["day_chong"]), "gia_tri": [round(x, 3) for x in e], "nguong": "rong [0,5;1], cao chong [0,18; 0,56]"})
        if tu:
            _, U = pca_axes(np.concatenate([t.luoi.V for t in tu])); ax = U[:, 0]
            tu = sorted(tu, key=lambda t: float(t.luoi.V.mean(0) @ ax))
            for t in tu:
                ca.append({"bo_phan": t.ten, "dat": in_range(t.kich_thuoc()[2], *GOLGI_VE["day_tui"]), "gia_tri": round(t.kich_thuoc()[2], 4), "nguong": "tui day [0,03; 0,06]"})
            for a, b in zip(tu[:-1], tu[1:]):
                d, cx = kc(a, b, 1.0)
                ca.append({"bo_phan": [a.ten, b.ten], "dat": in_range(d, GOLGI_VE["khe_tui"][0] - 1e-6, GOLGI_VE["khe_tui"][1] + 1e-6), "gia_tri": round(d, 4), "nguong": "khe giua tui %s (tv.golgi_ve)" % (GOLGI_VE["khe_tui"],)})
    add("5.6c", tong_hop(ca, False), "Mỗi thể Golgi: 4–6 túi con; bao chồng rộng (hai cạnh lớn) ∈ [0,5; 1], cao (cạnh nhỏ) ∈ [0,18; 0,56] µm; mỗi túi dày ∈ [0,03; 0,06]; khe chính xác giữa hai túi liên tiếp (theo trục chồng) ∈ [0,02; 0,04] µm.", ca)

    _t('5.7a / 5.7c / 5.7d')
    ca = surfaces_multi(tb, ["peroxisome"])
    for b in PE:
        e = b.kich_thuoc(); ca.append({"bo_phan": b.ten, "dat": all(in_range(x, *PEROX_DIAM_DRAW) for x in e) and e[2] / e[0] >= TV_NG_CAU, "gia_tri": [round(x, 3) for x in e], "nguong": "%s µm (tv.duong_kinh_peroxisome_ve), tron (>= %g)" % (PEROX_DIAM_DRAW, TV_NG_CAU)})
    add("5.7a", tong_hop(ca, False), "Mọi cạnh OBB ∈ [0,5; 1] µm và tròn (cạnh nhỏ/lớn ≥ TV_NG_CAU).", ca)
    add("5.7c", tong_hop([{"bo_phan": "peroxisome", "dat": in_range(len(PE), *N_PEROXISOME), "gia_tri": len(PE), "nguong": "20–40"}], False), "Số peroxisome ∈ [20; 40].", [{"bo_phan": "peroxisome", "dat": in_range(len(PE), *N_PEROXISOME), "gia_tri": len(PE), "nguong": "20–40"}])
    ca = surfaces_multi(tb, ["peroxisome"])
    for b in PE:
        dl = min([khe(b, l_, NEAR_PEROX_CHLORO + 1e-6)[0] for l_ in CHLORO] or [99])
        ca.append({"bo_phan": b.ten, "dat": dl <= NEAR_PEROX_CHLORO + 1e-9, "gia_tri": round(dl, 4), "nguong": "cach luc lap gan nhat <= %g µm (tv.gan_peroxisome_luc_lap)" % NEAR_PEROX_CHLORO})
    add("5.7d", tong_hop(ca, False), "Mỗi peroxisome cách lục lạp gần nhất ≤ 1 µm (Phụ lục 1b). Luật mềm.", ca)

    _t('5.8–5.11')
    for rid, lo_ in (("5.8", "lysosome"), ("5.9", "trung_the"), ("5.10", "cau_sinh_chat"), ("5.11", "khung_xuong")):
        ca = [{"bo_phan": lo_, "dat": len(tb.tl.get(lo_, [])) == 0, "gia_tri": len(tb.tl.get(lo_, [])), "nguong": "0"}]
        add(rid, tong_hop(ca, False), "Không có bộ phận loại '%s'." % lo_, ca)

    _t('10.x')
    ca1 = surfaces_multi(tb, ["mang_trong_lap"]); cb1 = []; c2a = surfaces_multi(tb, ["granum", "thylakoid"]); c2b = []; c2c = []; c2d = []
    c3a = []; c3b = []; c3c = []; c5 = []
    for l_ in CHLORO:
        mt = tb.children_of_type(l_, "mang_trong_lap")
        ca1.append({"bo_phan": l_.ten, "dat": len(mt) == 1, "gia_tri": len(mt), "nguong": "1 mang trong"})
        for m_ in mt:
            ok, _ = trong(m_, l_.man, l_.luoi)
            dmin, cx = kc_mat_mat(m_.luoi, l_.luoi, 1.0)
            dmax = float(np.sqrt(l_.luoi.kc2_diem(m_.luoi.V)).max())
            ca1.append({"bo_phan": m_.ten, "dat": ok and abs(dmin - GAP_INNER_MEM_CHLORO) <= TV_TOL_KHE_LAP and abs(dmax - GAP_INNER_MEM_CHLORO) <= TV_TOL_KHE_LAP, "gia_tri": [round(dmin, 4), round(dmax, 4)], "nguong": "khe hai mang 0,05 ± %g (Phu luc 1b), ben trong" % TV_TOL_KHE_LAP})
            hull = float(m_.tm.convex_hull.volume); concavity = measure_concavity(m_)
            cb1.append({"bo_phan": m_.ten, "dat": m_.the_tich / hull >= TV_NG_LOI and concavity <= TV_NEP_SAU, "gia_tri": {"V_tren_bao_loi": round(m_.the_tich / hull, 4), "lom_sau_um": round(concavity, 4)}, "nguong": "khong gap nep: V/bao loi >= %g va do lom <= %g µm" % (TV_NG_LOI, TV_NEP_SAU)})
        gr = tb.children_of_type(l_, "granum"); tn = tb.children_of_type(l_, "tam_noi")
        c2a.append({"bo_phan": l_.ten, "dat": in_range(len(gr), *N_GRANUM), "gia_tri": len(gr), "nguong": "%s grana (tv.so_granum)" % (N_GRANUM,)})
        for g_ in gr:
            th = tb.children_of_type(g_, "thylakoid"); e = g_.kich_thuoc()
            c2b.append({"bo_phan": g_.ten, "dat": in_range(e[0], 0.3, 0.6) and in_range(e[1], 0.3, 0.6), "gia_tri": [round(e[0], 3), round(e[1], 3)], "nguong": "duong kinh [0,3; 0,6]"})
            c2c.append({"bo_phan": g_.ten, "dat": in_range(len(th), *N_THYL_MODEL), "gia_tri": len(th), "nguong": "%s thylakoid (tv.so_thylakoid_ve)" % (N_THYL_MODEL,)})
            c2d.append({"bo_phan": g_.ten, "dat": in_range(e[2], *THYL_VE["granum_cao"]), "gia_tri": round(e[2], 4), "nguong": "cao granum %s (tv.thylakoid_ve)" % (THYL_VE["granum_cao"],)})
            if th:
                V = np.concatenate([t.luoi.V for t in th]); cg, U = pca_axes(V); ax = U[:, 0]
                if np.ptp(V @ ax) < np.ptp(V @ U[:, 2]) * 0.2:
                    pass
                th = sorted(th, key=lambda t: float(t.luoi.V.mean(0) @ ax))
                ok_flat = True; lech = 0.0; goc = 0.0
                for t in th:
                    e_t = t.kich_thuoc(); _, Ut = pca_axes(t.luoi.V)
                    ok_flat &= e_t[2] / e_t[1] <= TV_PHANG
                    goc = max(goc, float(np.degrees(np.arccos(min(1.0, abs(float(Ut[:, 0] @ ax)))))))
                    cc = t.luoi.V.mean(0) - cg; lech = max(lech, float(np.linalg.norm(cc - (cc @ ax) * ax)))
                    c2d.append({"bo_phan": t.ten, "dat": in_range(e_t[2], *THYL_VE["day"]), "gia_tri": round(e_t[2], 4), "nguong": "thylakoid day %s (tv.thylakoid_ve)" % (THYL_VE["day"],)})
                c2a.append({"bo_phan": g_.ten, "dat": ok_flat and goc <= TV_GOC_THANG and lech <= TV_LECH_CHONG, "gia_tri": {"det": ok_flat, "goc_truc_max": round(goc, 2), "lech_tam_max": round(lech, 4)}, "nguong": "chong thylakoid det, song song, dong truc"})
                for a, b in zip(th[:-1], th[1:]):
                    d, cx = kc(a, b, 1.0)
                    c2d.append({"bo_phan": [a.ten, b.ten], "dat": in_range(d, THYL_VE["khe"][0] - 1e-6, THYL_VE["khe"][1] + 1e-6), "gia_tri": round(d, 4), "nguong": "khe thylakoid %s (tv.thylakoid_ve)" % (THYL_VE["khe"],)})

        cham = {}
        for t in tn:
            ds = []
            for g_ in gr:
                if box_gap(t, g_) > TV_TIEP_XUC: continue
                S = dien_tich_cham(t, g_.luoi)
                if S > 0: ds.append((g_, S))
            cham[t.ten] = ds
        c5.append({"bo_phan": l_.ten, "dat": in_range(len(tn), max(0, len(gr) - 1), N_LINK_SHEETS_MAX) and len(tn) >= len(gr) - 1, "gia_tri": {"tam_noi": len(tn), "granum": len(gr)}, "nguong": "[so granum − 1; 40]"})

        par = {g_.ten: g_.ten for g_ in gr}
        def f_(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for t in tn:
            ds = cham[t.ten]
            for (ga, _), (gb, _) in zip(ds[:-1], ds[1:]):
                par[f_(ga.ten)] = f_(gb.ten)
            if not ds:
                c3a.append({"bo_phan": t.ten, "dat": False, "gia_tri": "khong cham granum nao", "nguong": "tam noi cham granum"})
        n_components = len(set(f_(g_.ten) for g_ in gr)) if gr else 0
        c3a.append({"bo_phan": l_.ten, "dat": n_components <= 1, "gia_tri": n_components, "nguong": "he thylakoid lien 1 khoi (so thanh phan do thi granum–tam noi)"})
        for g_ in gr:
            Smax = max([S for t in tn for (gg, S) in cham[t.ten] if gg is g_] or [0.0])
            c3b.append({"bo_phan": g_.ten, "dat": Smax >= SHEET_JOIN_REGION, "gia_tri": round(Smax, 5), "nguong": "co tam noi cham, vung noi >= %g µm² (tv.vung_noi_tam_granum)" % SHEET_JOIN_REGION, "S_cham": Smax})
        cent = {g_.ten: g_.luoi.V.mean(0) for g_ in gr}
        for t in tn:
            ds = cham[t.ten]
            if len(ds) != 2:
                c3c.append({"bo_phan": t.ten, "dat": False, "gia_tri": len(ds), "nguong": "noi dung 2 granum"}); continue
            (ga, _), (gb, _) = ds; seg = cent[gb.ten] - cent[ga.ten]; seg /= np.linalg.norm(seg)
            e_t = t.kich_thuoc(); _, Ut = pca_axes(t.luoi.V)
            goc = float(np.degrees(np.arccos(min(1.0, abs(float(Ut[:, 2] @ seg))))))
            gan = sorted(gr, key=lambda g_: np.linalg.norm(cent[g_.ten] - cent[ga.ten]))[1:1 + TV_KE_NHAU]
            adjacent = gb in gan
            c3c.append({"bo_phan": t.ten, "dat": e_t[2] / e_t[1] <= TV_PHANG and goc <= TV_GOC_THANG and adjacent, "gia_tri": {"phang": round(e_t[2] / e_t[1], 3), "goc": round(goc, 2), "ke_nhau": adjacent}, "nguong": "phang, thang (goc <= %g°), noi hai granum ke nhau (trong %d gan nhat)" % (TV_GOC_THANG, TV_KE_NHAU)})
    add("10.1a", tong_hop(ca1, True), "Mỗi lục lạp có đúng một màng trong (bộ phận con) nằm trong, khe hai màng 0,05 ± TV_TOL_KHE_LAP µm (min chính xác, max theo đỉnh). DNA và ribosome chất nền không vẽ → không kiểm được.", ca1, ly_do="DNA/ribosome chất nền chưa vẽ (lời luật).")
    add("10.1b", tong_hop(cb1, False), "Màng trong không gấp nếp: khối màng trong lồi — V / bao lồi ≥ TV_NG_LOI VÀ độ lõm sâu nhất (đỉnh → mặt bao lồi) ≤ TV_NEP_SAU.", cb1)
    add("10.2a", tong_hop(c2a, False), "10–20 grana mỗi lục lạp; mỗi granum là chồng thylakoid dẹt (cạnh nhỏ/giữa ≤ TV_PHANG), song song (≤ TV_GOC_THANG°) và đồng trục (lệch tâm ≤ TV_LECH_CHONG).", c2a)
    add("10.3a", tong_hop(c3a, False), "Trong mỗi lục lạp, đồ thị granum–tấm nối (cạnh = tấm nối chạm hai granum) liền một thành phần; mọi tấm nối chạm ít nhất một granum.", c3a)
    add("10.3c", tong_hop(c3c, False), "Mỗi tấm nối chạm đúng 2 granum, phẳng (cạnh nhỏ/giữa ≤ TV_PHANG), trục dài lệch đoạn nối hai tâm ≤ TV_GOC_THANG°, granum kia trong TV_KE_NHAU granum gần nhất.", c3c)
    add("10.2b", tong_hop(c2b, False), "Đường kính granum (hai cạnh lớn OBB) ∈ [0,3; 0,6] µm.", c2b)
    add("10.2c", tong_hop(c2c, False), "Mỗi granum có 3–8 thylakoid con.", c2c)
    add("10.2d", tong_hop(c2d, False), "Thylakoid dày ∈ [0,04; 0,06], khe chính xác giữa hai thylakoid liên tiếp ∈ [0,01; 0,02], granum cao (cạnh nhỏ OBB) ∈ [0,14; 0,62] µm.", c2d)
    add("10.5", tong_hop(c5, False), "Số tấm nối mỗi lục lạp ∈ [số granum − 1; 40].", c5)
    add("10.3b", tong_hop(c3b, False), "Mỗi granum có ít nhất một tấm nối chạm vào, diện tích chạm ≥ 0,005 µm² (Phụ lục 1b).", c3b)

    _t("nghi_sai_loai")
    suspect = check_type(tb)

    thu_tu = [l["id"] for l in RULEBOOK["luat"]]
    by = {r["id"]: r for r in KQ}
    assert set(by) == set(thu_tu), (set(thu_tu) - set(by), set(by) - set(thu_tu))
    KQ = [by[i] for i in thu_tu]
    for r in KQ:
        if lop not in (luat[r["id"]].get("lop") or []):
            r["neu_ap_dung"] = r["trang_thai"]; r["trang_thai"] = "KHONG_AP_DUNG"
            r["ly_do"] = "Luật dành cho %s; mô hình lớp %s. " % ("/".join(luat[r["id"]]["lop"]), lop) + (r.get("ly_do") or "")
        lost_ = [c for c in r["ca_truot"] if str(c.get("gia_tri", "")).startswith("MAT")]
        r["so_ca_truot_mat"] = len(lost_); r["so_ca_truot_hinh"] = r["so_ca_truot"] - len(lost_)

        missing_ = [lo_ for lo_ in DEPS_T2.get(r["id"], []) if not tb.tl.get(lo_)]
        r["thieu_bo_phan_tang2"] = missing_
        if r["trang_thai"] == "TRUOT":
            r["loai_truot"] = ("THIEU_BO_PHAN_TANG2" if missing_ else ("HINH_HOC" if r["so_ca_truot_hinh"] > 0 else "CHI_DO_MAT_BO_PHAN"))
    dem = collections.Counter(r["trang_thai"] for r in KQ)
    bio_failed = [r["id"] for r in KQ if r["trang_thai"] == "TRUOT" and not r.get("kiem_rieng_day_hoc")]
    truot_tach = dict(collections.Counter(r.get("loai_truot") for r in KQ if r["trang_thai"] == "TRUOT"))
    out = {"te_bao": os.path.basename(os.path.normpath(thu_muc)), "vat": "thuc_vat", "lop": lop, "so_luat": len(KQ),
           "dem_trang_thai": dict(dem), "truot_sinh_hoc": bio_failed, "truot_tach": truot_tach,
           "nghi_sai_loai": {"ghi": "khong tinh vao 59 luat; bo phan co hinh/co ngoai dai cua loai khai bao", "so": len(suspect), "ds": suspect},
           "truot_day_hoc_bao_rieng": [r["id"] for r in KQ if r["trang_thai"] == "TRUOT" and r.get("kiem_rieng_day_hoc")],
           "bo_phan_mat": tb.mat, "so_bo_phan": len(tb.bp), "cha_suy_ra": tb.parent_inferred,
           "loi_luoi": {b.ten: {"da_xu_ly": b.loi, "CHAN": b.loi_chan} for b in tb.bp.values() if b.loi or b.loi_chan},
           "tham_so_cho_duyet": PENDING_REVIEW_PLANT, "thoi_gian_s": round(time.time() - t0, 1), "luat": KQ}
    global _CONTEXT
    _CONTEXT = dict(locals())
    json.dump(out, open(os.path.join(thu_muc, "kiem2.json"), "w"), ensure_ascii=False, indent=1, default=_json_default)
    if not quiet:
        print("== %s (plant, grade %s, %d parts, %d missing) %.1f s" % (out["te_bao"], lop, len(tb.bp), len(tb.mat), out["thoi_gian_s"]))
        print("   dem:", out["dem_trang_thai"], "/ %d" % len(KQ), " biology failures:", bio_failed, " teaching:", out["truot_day_hoc_bao_rieng"], " tach:", truot_tach)
        print("   nghi_sai_loai: %d" % len(suspect), suspect[:3])
        for r in KQ:
            if r["trang_thai"] == "TRUOT":
                c = r["ca_truot"][0]; print("   %-6s TRUOT %d ca; vd %s: %s (%s)" % (r["id"], r["so_ca_truot"], c.get("bo_phan"), str(c.get("gia_tri"))[:90], c.get("nguong")))
    return out

if os.environ.get("KIEM_TANG_TOC", "1") != "0":
    import sys as _sys, check_speedup as _speedup
    _speedup.install_plant(_sys.modules[__name__])
