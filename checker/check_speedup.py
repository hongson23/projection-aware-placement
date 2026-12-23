"""
tang_toc.py — SPEEDS UP the independent checker (kiem2.py / kiem_thucvat.py) WITHOUT changing semantics.

Installed by one line at the end of kiem2.py / kiem_thucvat.py (disabled with KIEM_TANG_TOC=0 → original code untouched).
Every change is the SAME computation; only the search strategy changes:

 1) Luoi.__init__: np.unique(E, axis=0) (slow) → np.unique on the 1-D key a·n + b. Same edge set,
    same lexicographic order (a < n, b < n) → array E identical element by element.

 2) kc_mat_mat, edge–edge step: the original enumerates every edge pair whose midpoints are < lim + (Lmax_A + Lmax_B)/2 apart
    with a KD-tree (billions of pairs when two large surfaces are parallel ~lim apart) and then computes segment–segment distances.
    The original result depends only on pairs with distance d < lim (pairs with d ≥ lim cannot change the returned value:
    lim = min(U, R); if lim = U then best ≤ U; if lim = R < U then best ≥ R ⇒ (R, False) is returned either way),
    and every pair with d < lim is in the original filtered set (the original filter is conservative). New version: on the GPU (float64), filter pairs
    by block bounding boxes (Morton-sorted) → per-edge midpoint lower bound → fp64 segment–segment distance;
    keep pairs with d_gpu < lim + 1e-7 and RECOMPUTE them with kiem2.kc_doan_doan itself (numpy, CPU) ⇒ the returned value
    is identical to the original. Without a GPU → runs the original code.

 3) Incremental writes + resume: each finished rule is written to <thu_muc>/kiem2_dang_chay.json; expensive computations
    (gap, distance, intersection, containment, surface–surface distance, boolean/fallback volume) are cached in
    <thu_muc>/kiem2_bo_dem.pkl with key = hash of mesh content + parameters; a rerun after an interruption reads from the cache
    (the same values already computed). The cache is invalidated when the code, mesh.npz or loai.json changes.
"""
import os, sys, json, time, pickle, hashlib, functools
import numpy as np

VERSION = "tang_toc_v2"
_JSON_DEFAULT = str
_GPU = None
_STATS = {"canh_canh_gpu": 0, "canh_canh_cpu": 0, "cap_tinh_lai": 0, "dem_trung": 0, "dem_ghi": 0,
             "t_canh_canh_gpu_s": 0.0}

def _gpu():
    global _GPU
    if _GPU is None:
        if os.environ.get("KIEM_GPU", "1") == "0":
            _GPU = False
        else:
            try:
                import torch
                _GPU = torch.device("cuda") if torch.cuda.is_available() else False
            except Exception:
                _GPU = False
    return _GPU

def _mesh_init_fast(self, V, F):
    self.V = np.ascontiguousarray(V, dtype=np.float64)
    self.F = np.ascontiguousarray(F, dtype=np.int64)
    E = np.vstack([self.F[:, [0, 1]], self.F[:, [1, 2]], self.F[:, [2, 0]]])
    E.sort(axis=1)
    if len(E):
        n = int(E.max()) + 1
        u = np.unique(E[:, 0] * n + E[:, 1])
        self.E = np.stack([u // n, u % n], 1).astype(E.dtype, copy=False)
    else:
        self.E = np.unique(E, axis=0)
    L = np.linalg.norm(self.V[self.E[:, 0]] - self.V[self.E[:, 1]], axis=1)
    self.Lmax = float(L.max()) if len(L) else 0.0
    self.lo = self.V.min(0); self.hi = self.V.max(0)
    self._aabb = None; self._kdt = None; self._kde = None

def _winding_fast(self, P):
    """= igl.fast_winding_number(V, F, P), but builds the BVH tree ONCE per mesh (igl.FastWindingNumberBVH,
    accuracy_scale = 2 as by default). Verified: BIT-IDENTICAL to the original call on a real vacuole
    (500 000 points, including points near the surface). Avoids rebuilding the tree (and nested thread oversubscription) on every call."""
    import igl
    P = np.ascontiguousarray(P, dtype=np.float64)
    B = getattr(self, "_fwn", None)
    if B is None:
        try:
            B = igl.FastWindingNumberBVH(); B.init(self.V, self.F); self._fwn = B
        except Exception:
            self._fwn = False; B = False
    if B is False or len(P) == 0:
        return igl.fast_winding_number(self.V, self.F, P)
    return B.winding_number(P, 2.0)

def _morton(P, lo, hi):
    import torch
    q = ((P - lo) / torch.clamp(hi - lo, min=1e-12) * 1023).clamp(0, 1023).to(torch.int64)
    def split(x):
        x = (x | (x << 16)) & 0x030000FF
        x = (x | (x << 8)) & 0x0300F00F
        x = (x | (x << 4)) & 0x030C30C3
        x = (x | (x << 2)) & 0x09249249
        return x
    return split(q[:, 0]) | (split(q[:, 1]) << 1) | (split(q[:, 2]) << 2)

def _seg_seg_t(P1, Q1, P2, Q2):
    """Torch (fp64) version of kiem2.kc_doan_doan — same formula, used only to select candidates."""
    import torch
    d1 = Q1 - P1; d2 = Q2 - P2; r = P1 - P2
    a = (d1 * d1).sum(-1); e = (d2 * d2).sum(-1); f = (d2 * r).sum(-1); c = (d1 * r).sum(-1); b = (d1 * d2).sum(-1)
    tiny = 1e-20
    one = torch.ones_like(a)
    a_ = torch.where(a > tiny, a, one); e_ = torch.where(e > tiny, e, one)
    den = a * e - b * b
    s = torch.where(den > tiny, torch.clamp((b * f - c * e) / torch.where(den > tiny, den, one), 0, 1), torch.zeros_like(a))
    t = (b * s + f) / e_
    s = torch.where(t < 0, torch.clamp(-c / a_, 0, 1), torch.where(t > 1, torch.clamp((b - c) / a_, 0, 1), s))
    t = torch.clamp(t, 0, 1)
    s = torch.where(a > tiny, s, torch.zeros_like(s))
    t = torch.where(e > tiny, t, torch.clamp(f / e_, 0, 1) * 0.0)
    t = torch.where((a <= tiny) & (e > tiny), torch.clamp(f / e_, 0, 1), t)
    C1 = P1 + d1 * s[..., None]; C2 = P2 + d2 * t[..., None]
    return torch.linalg.norm(C1 - C2, dim=-1)

def _candidate_pairs_gpu(VA, eA, ENVS, eB, lim, dev, S=64, CT=128, CP=2048):
    """Returns (ia, jb): indices (into eA, eB) of the edge pairs whose segment–segment distance (fp64 GPU) ≤ min_gpu + 1e-7
    and ≤ lim + 1e-7. CONSERVATIVE two-level filtering, both levels LOWER BOUNDS of the segment–segment distance:
      (1) groups of 64 consecutive edges along the Morton curve → group bounding box; group pairs with box distance > threshold are discarded;
      (2) within a group pair: |m_a − m_b| − l_a/2 − l_b/2 (m midpoint, l length) > threshold is discarded.
    Both filter levels are computed in fp32 on centered coordinates (rounding error ≤ ~1e-5 µm) with margin M32 = 1e-4 µm ⇒ no pair
    with distance < threshold is wrongly discarded. Remaining pairs: fp64 segment–segment distance (same formula as kc_doan_doan)."""
    import torch
    m = 1e-7; M32 = 1e-4; _t0 = time.time()
    MEASURE = os.environ.get("KIEM_DO_GPU") == "1"
    A0 = torch.as_tensor(VA[eA[:, 0]], device=dev); A1 = torch.as_tensor(VA[eA[:, 1]], device=dev)
    B0 = torch.as_tensor(ENVS[eB[:, 0]], device=dev); B1 = torch.as_tensor(ENVS[eB[:, 1]], device=dev)
    mA = 0.5 * (A0 + A1); mB = 0.5 * (B0 + B1)
    lo = torch.minimum(mA.min(0).values, mB.min(0).values); hi = torch.maximum(mA.max(0).values, mB.max(0).values)
    c0 = 0.5 * (lo + hi)
    oA = torch.argsort(_morton(mA, lo, hi)); oB = torch.argsort(_morton(mB, lo, hi))
    A0, A1, mA = A0[oA], A1[oA], mA[oA]
    B0, B1, mB = B0[oB], B1[oB], mB[oB]
    def nhom(X0, X1, M):
        n = X0.shape[0]; k = (n + S - 1) // S; pad = k * S - n
        l = (0.5 * torch.linalg.norm(X1 - X0, dim=1)).float()
        Ml = (M - c0).float()
        blo = (torch.minimum(X0, X1) - c0).float(); bhi = (torch.maximum(X0, X1) - c0).float()
        if pad:
            Ml = torch.cat([Ml, Ml[-1:].expand(pad, 3)]); l = torch.cat([l, torch.full((pad,), -float("inf"), device=dev)])
            blo = torch.cat([blo, blo[-1:].expand(pad, 3)]); bhi = torch.cat([bhi, bhi[-1:].expand(pad, 3)])
        return Ml.view(k, S, 3), l.view(k, S), blo.view(k, S, 3).min(1).values, bhi.view(k, S, 3).max(1).values
    MA, LA, tlo, thi = nhom(A0, A1, mA); MB, LB, blo, bhi = nhom(B0, B1, mB)
    nA = A0.shape[0]; nB = B0.shape[0]
    if MEASURE: torch.cuda.synchronize(); _STATS["do_t_chuan_bi"] = _STATS.get("do_t_chuan_bi", 0) + time.time() - _t0
    cur = float(lim)
    out_i = []; out_j = []; out_d = []
    for t0 in range(0, MA.shape[0], CT):
        if MEASURE: torch.cuda.synchronize(); _a = time.time()
        g = torch.clamp(torch.maximum(blo[None] - thi[t0:t0 + CT, None], tlo[t0:t0 + CT, None] - bhi[None]), min=0)
        ti, bj = torch.nonzero(torch.linalg.norm(g, dim=2) <= cur + M32, as_tuple=True)
        del g
        ti = ti + t0
        if MEASURE: torch.cuda.synchronize(); _STATS["do_t_hop"] = _STATS.get("do_t_hop", 0) + time.time() - _a; _STATS["do_n_cap_nhom"] = _STATS.get("do_n_cap_nhom", 0) + ti.numel()
        for p0 in range(0, ti.numel(), CP):
            if MEASURE: torch.cuda.synchronize(); _a = time.time()
            tt = ti[p0:p0 + CP]; bb = bj[p0:p0 + CP]
            dm = torch.linalg.norm(MA[tt][:, :, None, :] - MB[bb][:, None, :, :], dim=-1)
            ok = (dm - LA[tt][:, :, None] - LB[bb][:, None, :]) <= cur + M32
            del dm
            p, i, j = torch.nonzero(ok, as_tuple=True)
            del ok
            gi = tt[p] * S + i; gj = bb[p] * S + j
            if MEASURE: torch.cuda.synchronize(); _STATS["do_t_loc"] = _STATS.get("do_t_loc", 0) + time.time() - _a; _STATS["do_n_pass"] = _STATS.get("do_n_pass", 0) + gi.numel(); _a = time.time()
            for v in range(0, gi.numel(), 4_000_000):
                i_ = gi[v:v + 4_000_000]; j_ = gj[v:v + 4_000_000]
                d = _seg_seg_t(A0[i_], A1[i_], B0[j_], B1[j_])
                sel = d <= cur + m
                if sel.any():
                    ds = d[sel]
                    out_i.append(oA[i_[sel]]); out_j.append(oB[j_[sel]]); out_d.append(ds)
                    cur = min(cur, float(ds.min()))
            if MEASURE: torch.cuda.synchronize(); _STATS["do_t_seg"] = _STATS.get("do_t_seg", 0) + time.time() - _a
    if not out_i:
        z = np.zeros(0, np.int64); return z, z
    I = torch.cat(out_i); J = torch.cat(out_j); D = torch.cat(out_d)
    k = D <= cur + m
    return I[k].cpu().numpy(), J[k].cpu().numpy()

def _make_dist_surf_surf(K):
    goc = K.kc_mat_mat
    cKDTree = K.cKDTree

    def kc_mat_mat(A, B, R):
        dev = _gpu()
        if not dev:
            _STATS["canh_canh_cpu"] += 1
            return goc(A, B, R)

        gA = np.linalg.norm(np.maximum(0.0, np.maximum(B.lo - A.V, A.V - B.hi)), axis=1)
        can = gA < R + A.Lmax / 2 + 1e-9
        dA = np.full(len(A.V), np.inf)
        if can.any():
            dA[can] = np.sqrt(B.kc2_diem(A.V[can]))
        U = float(dA.min())

        rr = R + A.Lmax + B.Lmax
        idxB = A.kdt().query_ball_point(B.V, r=rr, return_length=True) if len(B.V) < len(A.V) else None
        if idxB is not None:
            candB = np.nonzero(idxB > 0)[0]
        else:
            lst = B.kdt().query_ball_point(A.V, r=rr)
            candB = np.unique(np.concatenate([np.asarray(x, dtype=np.int64) for x in lst])) if len(lst) else np.zeros(0, np.int64)
        dB = np.full(len(B.V), np.inf)
        if len(candB):
            dB[candB] = np.sqrt(A.kc2_diem(B.V[candB]))
            U = min(U, float(dB[candB].min()))
        lim = min(U, R)
        eA = A.E[np.minimum(dA[A.E[:, 0]], dA[A.E[:, 1]]) < lim + A.Lmax / 2 + 1e-12]
        eB = B.E[np.minimum(dB[B.E[:, 0]], dB[B.E[:, 1]]) < lim + B.Lmax / 2 + 1e-12]
        best = U

        if len(eA) and len(eB) and lim > 0:
            t0 = time.time()
            ia, jb = _candidate_pairs_gpu(A.V, eA, B.V, eB, lim, dev)
            _STATS["canh_canh_gpu"] += 1; _STATS["t_canh_canh_gpu_s"] += time.time() - t0
            if len(ia):
                _STATS["cap_tinh_lai"] += int(len(ia))
                a_ = eA[ia]; b_ = eB[jb]
                into = K.dist_seg_seg(A.V[a_[:, 0]], A.V[a_[:, 1]], B.V[b_[:, 0]], B.V[b_[:, 1]])
                best = min(best, float(into.min()))
        if best < R:
            return best, True
        return R, False

    kc_mat_mat.__doc__ = (goc.__doc__ or "") + "\n[tang_toc] buoc canh–canh tren GPU, tinh lai ung vien bang kc_doan_doan goc."
    kc_mat_mat._goc = goc
    return kc_mat_mat

class _Cache:
    def __init__(self):
        self.tep = None; self.d = {}; self.fo = None; self.dau = None

    def mo(self, thu_muc, dau):
        self.rows()
        self.tep = os.path.join(thu_muc, "kiem2_bo_dem.pkl"); self.d = {}; self.dau = dau
        valid = False
        if os.path.exists(self.tep):
            try:
                with open(self.tep, "rb") as f:
                    if pickle.load(f) == dau:
                        valid = True
                        while True:
                            try:
                                k, v = pickle.load(f); self.d[k] = v
                            except Exception:
                                break
            except Exception:
                valid = False
        if valid:

            tam = self.tep + ".tam"
            with open(tam, "wb") as f:
                pickle.dump(dau, f)
                for k, v in self.d.items(): pickle.dump((k, v), f)
            os.replace(tam, self.tep)
            self.fo = open(self.tep, "ab")
        else:
            self.d = {}; self.fo = open(self.tep, "wb"); pickle.dump(dau, self.fo); self.fo.flush()
        return len(self.d)

    def ghi(self, k, v):
        self.d[k] = v
        if self.fo is not None:
            pickle.dump((k, v), self.fo); self.fo.flush(); _STATS["dem_ghi"] += 1

    def rows(self):
        if self.fo is not None:
            self.fo.close()
        self.fo = None; self.tep = None; self.d = {}

COUNTERS = _Cache()

def _hash_mesh(L):
    h = getattr(L, "_bam", None)
    if h is None:
        b = hashlib.blake2b(digest_size=16)
        b.update(np.ascontiguousarray(L.V).tobytes()); b.update(np.ascontiguousarray(L.F).tobytes())
        h = b.hexdigest(); L._bam = h
    return h

def _part_key(b):
    if b is None:
        return None
    if hasattr(b, "luoi") and hasattr(b, "ten"):
        return ("bp", b.ten, b.loai, _hash_mesh(b.luoi), b.man is None)
    if hasattr(b, "V") and hasattr(b, "F"):
        return ("luoi", _hash_mesh(b))
    if b.__class__.__name__ == "Manifold":
        return ("man", float(b.volume()), int(b.num_tri()), int(b.num_vert()))
    return ("x", repr(b))

def _memo(ten, fn, threshold_s=0.2):
    @functools.wraps(fn)
    def g(*a, **kw):
        if COUNTERS.fo is None:
            return fn(*a, **kw)
        try:
            k = (ten,) + tuple(_part_key(x) if not isinstance(x, (int, float, str)) else x for x in a) + tuple(sorted(kw.items()))
        except Exception:
            return fn(*a, **kw)
        if k in COUNTERS.d:
            _STATS["dem_trung"] += 1
            return COUNTERS.d[k]
        t0 = time.time(); v = fn(*a, **kw)
        if time.time() - t0 >= threshold_s:
            try:
                pickle.dumps(v); COUNTERS.ghi(k, v)
            except Exception:
                pass
        return v
    g._goc = fn
    return g

class _Running:
    def __init__(self):
        self.tep = None; self.ds = []; self.t0 = None

    def mo(self, thu_muc, n_counts):
        self.tep = os.path.join(thu_muc, "kiem2_dang_chay.json"); self.ds = []; self.t0 = time.time()
        self.n_counts = n_counts; self._write(False)

    def them(self, r):
        if self.tep is None:
            return
        x = dict(r); x["_t_s"] = round(time.time() - self.t0, 2)
        self.ds.append(x); self._write(False)

    def _write(self, xong):
        if self.tep is None:
            return
        tam = self.tep + ".tam"
        with open(tam, "w") as f:
            json.dump({"xong": xong, "ghi": "ket qua TUNG LUAT theo thu tu chay, TRUOC hau xu ly lop (KHONG_AP_DUNG) — ban cuoi o kiem2.json",
                       "so_ban_ghi_dem_nap_lai": self.n_counts, "thong_ke_tang_toc": dict(_STATS), "luat": self.ds},
                      f, ensure_ascii=False, indent=1, default=_JSON_DEFAULT)
        os.replace(tam, self.tep)

    def rows(self, xong=True):
        self._write(xong); self.tep = None

RUNNING = _Running()

def _fingerprint(thu_muc):
    b = hashlib.blake2b(digest_size=16)
    for f in ("check_v2.py", "check_plant.py", "check_speedup.py"):
        p = os.path.join(os.path.dirname(os.path.abspath(__file__)), f)
        if os.path.exists(p):
            b.update(open(p, "rb").read())
    for f in ("mesh.npz", "loai.json"):
        p = os.path.join(thu_muc, f)
        if os.path.exists(p):
            st = os.stat(p); b.update(("%s|%d|%d" % (f, st.st_size, st.st_mtime_ns)).encode())
    b.update(VERSION.encode()); b.update(os.environ.get("KIEM_GPU", "1").encode())
    return b.hexdigest()

def _wrap_check(fn):
    @functools.wraps(fn)
    def g(thu_muc, *a, **kw):
        n = COUNTERS.mo(thu_muc, _fingerprint(thu_muc))
        RUNNING.mo(thu_muc, n)
        try:
            out = fn(thu_muc, *a, **kw)
            RUNNING.rows(True)
            return out
        finally:
            COUNTERS.rows()
    g._goc = fn
    return g

def _wrap_results(fn):
    @functools.wraps(fn)
    def g(*a, **kw):
        r = fn(*a, **kw)
        try:
            RUNNING.them(r)
        except Exception:
            pass
        return r
    g._goc = fn
    return g

def _wrap_volume(K, kieu):
    """the_tich_giao / the_tich_hieu: keep the side effect (khoi_cua → lam_day) EXACTLY, then memoize the boolean operation."""
    def f(A, B):
        ma, mb = K.block_of(A), K.block_of(B)
        if ma is not None and mb is not None:
            k = ("bool_" + kieu, _part_key(A), _part_key(B))
            if COUNTERS.fo is not None and k in COUNTERS.d:
                _STATS["dem_trung"] += 1; v = COUNTERS.d[k]
            else:
                t0 = time.time(); v = float((ma ^ mb).volume()) if kieu == "giao" else float((ma - mb).volume())
                if COUNTERS.fo is not None and time.time() - t0 >= 0.2: COUNTERS.ghi(k, v)
            return v, "bool_chinh_xac"
        return K.du_phong_the_tich(A, B, kieu), "du_phong_mau_diem"
    return f

def _wrap_fallback(K):
    goc = K.du_phong_the_tich
    nho = _memo("du_phong_the_tich", goc)
    def f(A, B, kieu, h=0.02):
        lo, hi = A.lo.copy(), A.hi.copy()
        if kieu == "giao":
            lo = np.maximum(lo, B.lo); hi = np.minimum(hi, B.hi)
            if np.any(hi <= lo): return 0.0
        K.containment_surf(A); K.containment_surf(B)
        return nho(A, B, kieu, h)
    f._goc = goc
    return f

def install(K):
    """K = module kiem2 (or __main__ when kiem2.py is run directly)."""
    if getattr(K, "_tang_toc_da_cai", False):
        return
    global _JSON_DEFAULT
    _JSON_DEFAULT = K._json_default
    K.Luoi.__init__ = _mesh_init_fast
    if os.environ.get("KIEM_FWN_CACHE", "1") != "0":
        K.Luoi.winding = _winding_fast
    K.kc_mat_mat = _memo("kc_mat_mat", _make_dist_surf_surf(K))
    K.du_phong_the_tich = _wrap_fallback(K)
    K.intersection_volume = _wrap_volume(K, "giao")
    K.volume_diff = _wrap_volume(K, "hieu")
    K.ket_qua = _wrap_results(K.ket_qua)
    K.kiem = _wrap_check(K.kiem)
    K._tang_toc_da_cai = True

def install_plant(T):
    """T = module kiem_thucvat. Only PURE functions are cached (no side effects on parts)."""
    if getattr(T, "_tang_toc_da_cai", False):
        return
    import check_v2 as K
    T.kc_mat_mat = K.kc_mat_mat; T.ket_qua = K.ket_qua; T.Luoi = K.Luoi
    orig_intersect = T.giao
    def giao(A, B):
        if A.man is not None and B.man is not None:
            k = ("tv_giao", _part_key(A), _part_key(B))
            if COUNTERS.fo is not None and k in COUNTERS.d:
                _STATS["dem_trung"] += 1; return COUNTERS.d[k]
            t0 = time.time(); v = float((A.man ^ B.man).volume())
            if COUNTERS.fo is not None and time.time() - t0 >= 0.2: COUNTERS.ghi(k, v)
            return v
        return K.du_phong_the_tich(A, B, "giao")
    giao._goc = orig_intersect
    T.giao = giao
    for ten in ("kc", "trong", "dien_tich_cham"):
        setattr(T, ten, _memo("tv_" + ten, getattr(T, ten)))
    T.check_plant = _wrap_check(T.check_plant)
    T._tang_toc_da_cai = True
