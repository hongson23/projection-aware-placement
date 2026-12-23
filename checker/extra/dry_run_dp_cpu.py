"""kiem_dp_cpu.py (13/12/2026) — dry run on CPU (no GPU) for the builder botri_chung_v122u5g_dp.py.
Extracts via AST exactly the builder's functions (closed-form phat_nho_u5, the whole DP block and helpers), runs them on a mock scene made of spheres
(analytic SDF, same nh/BoPhan/phi_khung interface as the builder), and checks:
  C1  independent DP (--u5_dp_indep) = closed-form phat_nho_u5: value and gradient (t, r) per part, from the same random state.
  C2  vectorized local system = rebuilt point by point with an independent Python loop (neighbor set, row set, residuals, weights), for both the small-part
      systems and the systems on large-part samples; μ after T rounds = scalar Hildreth run sequentially in the same layer order.
  C3  one active row at a point ⇒ the per-row part of the DP (T = 1, 3, 10) = a·r (closed form) up to machine precision.
  C4  convergence: T = 3000 satisfies KKT (feasibility, μ ≥ 0, complementarity) on the scene's real systems; error of T = 3, 10 relative to the converged solution.
  C5  gradcheck (float64) of _phat_nho_dp with T = 3 w.r.t. small-part positions (small scene).
  C6  CPU forward+backward time for a K08-size system (B = 800·96, nv = 10) with T = 3, 10 — estimate only; GPU time is measured at gate G-dp1.
  C7  argument checks: invalid flag combinations must be rejected before touching the GPU.
Usage: CUDA_VISIBLE_DEVICES= python dry_run_dp_cpu.py <builder_dp.py> [<python for C7>] → prints JSON results, exit code 0 if all checks pass."""
import ast, json, math, os, subprocess, sys, time, types
import torch
torch.set_num_threads(int(os.environ.get("SO_LUONG", "4")))
F64 = torch.float64; DEV = "cpu"
SOURCES = sys.argv[1]; SRC = open(SOURCES, encoding="utf-8").read()
NAMES = ["relu2", "cong", "cong_b", "rot6", "phi_khung", "khe_nn", "_w", "_w_t", "_vol_b", "_a", "_b", "_er", "_hg", "_hge", "_hgv", "_tau_nho",
       "_cam_chia", "_cam_chiaU", "_aU", "_bU", "_erU", "_lc", "_lp", "_xmax", "_xs_xc", "phat_nho_u5",
       "_dp_to_mau", "_dp_hildreth", "_dp_giai_he", "_dp_bang", "_dp_hang_nho", "_dp_tk", "_dp_khe", "_dp_lon", "_phat_nho_dp", "_dp_G"]
tree = ast.parse(SRC); FN = {}
for nd in ast.walk(tree):
    if isinstance(nd, ast.FunctionDef) and nd.name in NAMES and nd.name not in FN: FN[nd.name] = ast.get_source_segment(SRC, nd)
thieu = [t for t in NAMES if t not in FN]; assert not thieu, thieu
KQ = {"nguon": SOURCES, "md5": __import__("hashlib").md5(open(SOURCES, "rb").read()).hexdigest(), "kiem": {}}

def build_scene(n=60, seed=0, Kp=6, M=24, exempt_lid1=True, T=10):
    """mock scene: n small spherical parts (2 types), spherical membrane R_c, nucleus + 'ER' (forbidden region = min), 2 large partner parts; returns a namespace with the loaded functions."""
    g = torch.Generator().manual_seed(seed); ns = {"torch": torch, "math": math, "time": time, "json": json, "sys": sys, "F64": F64, "DEV": DEV}
    N_SURF = 400; N_INTERIOR_BATCH = 6; NTR = 8
    u = torch.randn(N_SURF, 3, generator=g, dtype=F64); MATS = (u / u.norm(dim=1, keepdim=True))[None]
    v = torch.randn(NTR, 3, generator=g, dtype=F64); TRONGS = (0.5 * v / v.norm(dim=1, keepdim=True))[None]
    DEL = 0.3; DEL_M = 0.36; Rc = 4.0
    SH = {"M_nho": M, "mau_so_trong_lo": N_INTERIOR_BATCH, "du_cap_toi_uu": 0.5, "hat_day_du": 0, "the_tich_san": 1e-3, "trong_so_mu_mau": 3, "mau_toi_thieu": 16}
    ARG = types.SimpleNamespace(u5_lambda=1.0, u5_er=True, u5_tam=True, u5_kappa=0.0, u5_kappa_mong=None, u5_kappa_er=None, u5_a1=False, u5_a_nua=False,
                                u5_wv=False, trong_so=1, u5_rowtype=None, u5_maxpen=False, u5_rank_a1=False)
    def eval_at(loc, tid): return torch.linalg.norm(loc, dim=-1) - 1.0
    KHUON = {"cau": {"the_tich": 4.0 / 3.0 * math.pi}}
    ns.update(SH=SH, ARG=ARG, NM=N_SURF, NTR=NTR, MATS=MATS, TRONGS=TRONGS, DEL=DEL, DEL_M=DEL_M, VO_TEN="mang", T_NHO=0.1, eval_at=eval_at, KHUON=KHUON,
              VOLK=torch.tensor([4.0 / 3.0 * math.pi], dtype=F64), SAU=torch.zeros(1, 3, dtype=F64), RTR=torch.ones(1, dtype=F64), h1=0.15,
              S_NN=0.2, S_MAT=torch.tensor([[0.05, 0.2], [0.2, 0.0]], dtype=F64), S_NL=0.2, S_CN=0.25, S_RL=0.2, RL={"nhan", "trung_the", "golgi"},
              RNL={"doi_tac": ["trung_the", "golgi"]}, CAM_NHO="luoi_noi_chat", VANH={"luoi_noi_chat": {"ten": "luoi_noi_chat", "quanh": "nhan"}},
              CHUA={"ti_the": {"b": "mang", "t": 0.1}, "lysosome": {"b": "mang", "t": 0.1}, "trung_the": {"b": "mang", "t": 0.1}, "golgi": {"b": "mang", "t": 0.12}, "nhan": {"b": "mang", "t": 0.3}},
              CAMR={"trung_the": [{"vung": "luoi_noi_chat", "s": 0.2}], "golgi": [{"vung": "luoi_noi_chat", "s": 0.15}]},
              S_LOC=0.2, _A1G={"v": False}, _A1U=False, _RT=None, MAXPEN=False, KER=0.0, NEG_DP=-1e30, BIG_DP=1e30, _DP_CACHE={},
              DPS={"T": T, "Kp": Kp, "doc_lap": False, "kiem_con": 0, "kiem": [], "ghi": [], "so_goi": 0, "giay_chan_doan": 0.0})
    for t_ in NAMES: exec(FN[t_], ns)
    class PartStub:
        def __init__(s, ten, loai, t, sc): s.ten, s.loai, s.khuon, s.tid = ten, loai, "cau", 0; s.t = torch.tensor(t, dtype=F64); s.r = torch.tensor([1., 0, 0, 0, 1, 0], dtype=F64); s.s = sc; s.luu = []
        def sc(s): return torch.tensor(s.s, dtype=F64)
        def R(s): return ns["rot6"](s.r[None])[0]
        def phi(s, P): S = s.sc(); return S * eval_at(((P - s.t) @ s.R()) / S, None)
        def mau(s, day_du=False):
            idx = torch.randint(0, N_SURF, (40,)); P = (torch.cat([MATS[0][idx], TRONGS[0]], 0) * s.sc()) @ s.R().T + s.t; s.luu.append(P.detach()); return P
    class SmallGroupLite:
        def __init__(s, t, r, S, lid, mien, ten): s.t, s.r, s.S, s.lid, s.mien, s.ten = t, r, S, lid, mien, ten; s.n = t.shape[0]; s.tid = torch.zeros(s.n, dtype=torch.long); s.luu = []
        def sc(s): return s.S
        def R(s): return ns["rot6"](s.r)
        def diem(s, M):
            ii = torch.randint(0, N_SURF, (s.n, M)); L = torch.cat([MATS[s.tid[:, None], ii], TRONGS[s.tid][:, :N_INTERIOR_BATCH]], 1)
            P = torch.einsum("nij,nmj->nmi", s.R(), L * s.S[:, None, None]) + s.t[:, None, :]; s.luu.append(P.detach()); return P
    nuc = PartStub("nhan", "nhan", [0.0, 0.0, 0.0], 1.4); b1 = PartStub("trung_the", "trung_the", [1.9, 0.4, 0.0], 0.8); b2 = PartStub("golgi", "golgi", [-0.6, 1.9, 0.5], 0.9)
    HT = {"nhan": nuc, "trung_the": b1, "golgi": b2}; lon = [nuc, b1, b2]
    cE = torch.tensor([0.4, -1.5, 0.2], dtype=F64)
    def phi_vo(P): return torch.linalg.norm(P, dim=-1) - Rc
    def phi_cam(P, v_): return torch.minimum(HT["nhan"].phi(P), torch.linalg.norm(P - cE, dim=-1) - 0.9)

    th = []
    while len(th) < n:
        p = (torch.rand(3, generator=g, dtype=F64) * 2 - 1) * 3.6
        if 1.5 < float(p.norm()) < 3.7: th.append(p)
    t = torch.stack(th); r6 = torch.randn(n, 6, generator=g, dtype=F64); S = 0.35 + 0.35 * torch.rand(n, generator=g, dtype=F64)
    lid = (torch.rand(n, generator=g) < 0.4).long(); mien = (lid == 1) if exempt_lid1 else torch.zeros(n, dtype=torch.bool)
    nh = SmallGroupLite(t, r6, S, lid, mien, [f"p{i}" for i in range(n)])
    def khe_nn(type_a, type_b): return ns["S_MAT"][type_a, type_b][:, None]
    def cap_nhom(nh_, slack):
        with torch.no_grad():
            d = torch.cdist(nh_.t, nh_.t); m = d < nh_.S[:, None] + nh_.S[None, :] + 0.2 + DEL + slack; m.fill_diagonal_(False)
            m &= ~(nh_.mien[:, None] & nh_.mien[None, :] & (nh_.lid[:, None] == nh_.lid[None, :])); return m.nonzero(as_tuple=True)
    ns.update(HT=HT, phi_vo=phi_vo, phi_cam=phi_cam, khe_nn=khe_nn, cap_nhom=cap_nhom, U5={"w_vanh": {"luoi_noi_chat": 1.7 ** (-1.0 / 3.0) * 0.8}})
    return ns, nh, lon

def run_fn(ns, f, seed=123):
    torch.manual_seed(seed); return f()

def c1():
    out = []
    for sd in range(3):
        ns, nh, lon = build_scene(seed=sd); cap = ns["cap_nhom"](nh, ns["SH"]["du_cap_toi_uu"])
        nh.t.requires_grad_(True); nh.r.requires_grad_(True)
        ycf = run_fn(ns, lambda: ns["phat_nho_u5"](nh, lon, ns["SH"]["M_nho"], cap)); gcf = torch.autograd.grad(ycf.sum(), [nh.t, nh.r])
        y_indep = run_fn(ns, lambda: ns["_phat_nho_dp"](nh, lon, ns["SH"]["M_nho"], cap, doc_lap=True)); g_indep = torch.autograd.grad(y_indep.sum(), [nh.t, nh.r])
        ydp = run_fn(ns, lambda: ns["_phat_nho_dp"](nh, lon, ns["SH"]["M_nho"], cap, T=10)); gdp = torch.autograd.grad(ydp.sum(), [nh.t, nh.r])
        rel = lambda a, b: float((a - b).abs().max() / b.abs().max())
        out.append({"seed": sd, "so_cap": int(cap[0].numel()), "lech_gia_tri": rel(y_indep, ycf), "lech_grad_t": rel(g_indep[0], gcf[0]), "lech_grad_r": rel(g_indep[1], gcf[1]),
                    "U_cf_tong": float(ycf.sum()), "J_T10_tren_cf": float(ydp.sum() / ycf.sum()), "lech_grad_t_T10_vs_cf": rel(gdp[0], gcf[0]),
                    "so_bp_J_khac_1e9": int(((ydp - ycf).abs() > 1e-9 * ycf.abs().max()).sum())})
    ok = all(o["lech_gia_tri"] <= 1e-12 and o["lech_grad_t"] <= 1e-10 and o["lech_grad_r"] <= 1e-10 for o in out)

    ns, nh, lon = build_scene(seed=0); cap = ns["cap_nhom"](nh, ns["SH"]["du_cap_toi_uu"]); G = {}
    with torch.no_grad():
        for ten, T_, dl in (("cf", 1, True), ("T3", 3, False), ("T10", 10, False), ("T200", 200, False)):
            kq = {}; run_fn(ns, lambda: ns["_phat_nho_dp"](nh, lon, ns["SH"]["M_nho"], cap, T=T_, doc_lap=dl, kq=kq)); g_, nt = ns["_dp_G"](kq)
            G[ten] = {"G_nho_M": g_, "n_tren_h": nt, "cat_Kp": kq["tk"].get("ti_le_cat_Kp"), "cat_Kp_hd": kq["tk"].get("ti_le_cat_Kp_hd"), "nhieu_hang": kq["tk"]["ti_le_nhieu_hang"],
                      "cat_Kp_lon": {k_: v_.get("ti_le_cat_Kp") for k_, v_ in kq["tk_lon"].items()}}
    out.append({"chan_doan_canh_gia": G})
    return ok, out

def hild_vo_huong(rows, r, iw, order, T):
    """Sequential scalar Hildreth (one point): rows [(k, l)] (l = −1 fixed), r list, iw dict variable→1/w; order: row order."""
    D = {k: 0.0 for k in iw}; mu = [0.0] * len(rows)
    for _ in range(T):
        for q in order:
            k, l = rows[q]; il = 0.0 if l < 0 else iw[l]; s = iw[k] + il; dl = 0.0 if l < 0 else D[l]
            mn = max(0.0, mu[q] + (r[q] - D[k] - dl) / s); dm = mn - mu[q]; mu[q] = mn; D[k] += dm * iw[k]
            if l >= 0: D[l] += dm * il
    return mu, D

def c2():
    ns, nh, lon = build_scene(seed=7, n=70); M = ns["SH"]["M_nho"]; cap = ns["cap_nhom"](nh, ns["SH"]["du_cap_toi_uu"]); Kp = ns["DPS"]["Kp"]
    saved_systems, saved_tables = [], []
    orig_system, orig_table = ns["_dp_giai_he"], ns["_dp_bang"]
    def system_(*a, **k): o = orig_system(*a, **k); saved_systems.append((a, k, o)); return o
    def bang_(*a, **k): o = orig_table(*a, **k); saved_tables.append(o); return o
    ns["_dp_giai_he"] = system_; ns["_dp_bang"] = bang_
    with torch.no_grad(): run_fn(ns, lambda: ns["_phat_nho_dp"](nh, lon, M, cap, T=10))
    ns["_dp_giai_he"], ns["_dp_bang"] = orig_system, orig_table
    P = nh.luu[-1]; n = nh.n; S = nh.S; t = nh.t; lid = nh.lid.tolist(); mien = nh.mien.tolist(); SM = ns["S_MAT"]; DEL, DEL_M = ns["DEL"], ns["DEL_M"]
    nuc, b1, b2 = lon; BDN = [b1, b2]; wv = ns["U5"]["w_vanh"]["luoi_noi_chat"]
    def w_(vol): return max(vol, 1e-3) ** (-1.0 / 3.0)
    def psi_part(i, x): return float((x - t[i]).norm() - S[i])
    def psi_large(b, x): return float((x - b.t).norm() - b.s)
    def phiM(x): return float(x.norm() - 4.0)
    def cam(x): return min(psi_large(nuc, x), float((x - torch.tensor([0.4, -1.5, 0.2], dtype=F64)).norm() - 0.9))
    def vol_part(i): return 4.0 / 3.0 * math.pi * float(S[i]) ** 3
    def vol_large(b): return 4.0 / 3.0 * math.pi * b.s ** 3
    nbr = {}
    for a_, b_ in zip(cap[0].tolist(), cap[1].tolist()): nbr.setdefault(a_, []).append(b_)
    forbid_r = {"trung_the": 0.2, "golgi": 0.15}; tl = {"trung_the": 0.1, "golgi": 0.12}
    def khe(a, b): return float(SM[a, b])
    def tham_chieu(owner, x, neighbors):
        """build the system at x: chu = ('s', q) or ('b', ten); nhs = list of neighboring small parts (selected). Returns rows {(idA, idB): (r, ...)}, iw {id: 1/w}."""
        iw = {}; R = {}; in_nucleus = psi_large(nuc, x) <= cam(x)
        iw["C"] = 1.0 / (w_(vol_large(nuc)) if in_nucleus else wv)
        ids = [owner]
        if owner[0] == "s": iw[owner] = 1.0 / w_(vol_part(owner[1])); psi = {owner: 0.0}
        else: b0 = [b for b in BDN if b.ten == owner[1]][0]; iw[owner] = 1.0 / w_(vol_large(b0)); psi = {owner: 0.0}
        psi["C"] = cam(x)
        for b in BDN:
            if owner == ("b", b.ten): continue
            iw[("b", b.ten)] = 1.0 / w_(vol_large(b)); psi[("b", b.ten)] = psi_large(b, x)
        for j in neighbors: iw[("s", j)] = 1.0 / w_(vol_part(j)); psi[("s", j)] = psi_part(j, x)
        def tmem(idv): return 0.1 if idv[0] == "s" else (tl[idv[1]] if idv[0] == "b" else None)
        for idv in psi:
            tv = tmem(idv)
            if tv is not None: R[(idv, "M")] = phiM(x) + tv + DEL_M - psi[idv]
        keys = list(psi)
        for a in range(len(keys)):
            for b in range(a + 1, len(keys)):
                A, Bv = keys[a], keys[b]; c = None
                kinds = {A[0] if A != "C" else "C", Bv[0] if Bv != "C" else "C"}
                if A == "C" or Bv == "C":
                    o = Bv if A == "C" else A
                    c = 0.25 if o[0] == "s" else forbid_r.get(o[1])
                elif A[0] == "s" and Bv[0] == "s":
                    la, lb = lid[A[1]], lid[Bv[1]]
                    if not (mien[A[1]] and mien[Bv[1]] and la == lb): c = khe(la, lb)
                elif A[0] == "b" and Bv[0] == "b": c = 0.2
                else: c = 0.2
                if c is not None: R[frozenset((A, Bv))] = c + DEL - psi[A] - psi[Bv]
        return R, iw
    sai = {"lech_r_max": 0.0, "lech_mu_max": 0.0, "lech_tap_hang": 0, "lech_lang_gieng": 0, "so_diem": 0, "so_diem_lon": 0}
    single_row = []; hoi_tu = []
    def so_he(rec, mapping, owner_fn, point_idx):
        (PS, IW, VL, tm, mb, pairs, T), kw, (mu, D, rows, r) = rec[0][:7], rec[1], rec[2]
        lop = ns["_dp_to_mau"](rows, PS.shape[1]); order = [q for c_ in lop for q in c_]
        for bi in point_idx:
            owner, x, neighbors, slot_id = owner_fn(bi)
            Rref, iwref = tham_chieu(owner, x, neighbors)

            vec = {}; rows_id = []
            for q, (k, l) in enumerate(rows):
                key = (slot_id[k], "M") if l < 0 else frozenset((slot_id[k], slot_id[l])); rows_id.append(key)
                if float(r[bi, q]) > -1e29: vec[key] = float(r[bi, q])
            if set(vec) != set(Rref): sai["lech_tap_hang"] += 1; continue
            sai["lech_r_max"] = max(sai["lech_r_max"], max(abs(vec[k_] - Rref[k_]) for k_ in vec))

            idx_of = {}; rr = []; rws = []; od = []
            for q in order:
                key = rows_id[q]
                if key not in vec: continue
                ids_ = (key[0],) if (isinstance(key, tuple) and key[1] == "M") else tuple(key)
                idx_of[q] = len(rws); rws.append(ids_); rr.append(Rref[key]); od.append(len(od))
            vmap = {}; rows_s = []
            for ids_ in rws:
                ks = [vmap.setdefault(v_, len(vmap)) for v_ in ids_]; rows_s.append((ks[0], -1) if len(ks) == 1 else (ks[0], ks[1]))
            iwv = {vmap[v_]: iwref[v_] for v_ in vmap}
            mu_s, _ = hild_vo_huong(rows_s, rr, iwv, od, T)
            for q, ii in idx_of.items(): sai["lech_mu_max"] = max(sai["lech_mu_max"], abs(mu_s[ii] - float(mu[bi, q])))

            act = [ii for ii in range(len(rr)) if rr[ii] > 0]
            if len(act) == 1:
                ii = act[0]; k, l = rows_s[ii]; il = 0.0 if l < 0 else iwv[l]; a_ = iwv[k] / (iwv[k] + il)
                for T_ in (1, 3, 10):
                    m_, _ = hild_vo_huong(rows_s, rr, iwv, od, T_); single_row.append(abs(m_[ii] * iwv[k] - a_ * rr[ii]) / max(abs(a_ * rr[ii]), 1e-300))

            if len(act) >= 2 and len(hoi_tu) < 400:
                m_, Dd = hild_vo_huong(rows_s, rr, iwv, od, 3000)
                kh = max(max(rr[ii] - Dd[rows_s[ii][0]] - (0.0 if rows_s[ii][1] < 0 else Dd[rows_s[ii][1]]), 0.0) for ii in range(len(rr)))
                bu = max(m_[ii] * abs(rr[ii] - Dd[rows_s[ii][0]] - (0.0 if rows_s[ii][1] < 0 else Dd[rows_s[ii][1]])) for ii in range(len(rr)))
                e = {}
                for T_ in (3, 10):
                    mT, SPEC = hild_vo_huong(rows_s, rr, iwv, od, T_); e[f"T{T_}"] = max(abs(SPEC[k_] - Dd[k_]) for k_ in Dd)
                hoi_tu.append({"kha_thi": kh, "bu": bu, "loi_D_T3": e["T3"], "loi_D_T10": e["T10"], "D_max": max(abs(v_) for v_ in Dd.values())})

    rec0 = saved_systems[0]; vals, jj, pp, okj, nxt = saved_tables[0]; Kq = vals.shape[1]
    nb = len(BDN); sC = 1; sbs = [2, 3]; s0 = 4
    def owner_small(bi):
        q, xi = divmod(bi, M); x = P[q, xi]; neighbors_vec = [int(jj[q, tt, xi]) for tt in range(Kq) if bool(okj[q, tt, xi])]
        lst = sorted(nbr.get(q, []), key=lambda j: psi_part(j, x))[:Kp]
        if set(lst) != set(neighbors_vec): sai["lech_lang_gieng"] += 1
        slot_id = {0: ("s", q), sC: "C", sbs[0]: ("b", "trung_the"), sbs[1]: ("b", "golgi")}
        for tt in range(Kq): slot_id[s0 + tt] = ("s", int(jj[q, tt, xi])) if bool(okj[q, tt, xi]) else ("trong", tt)
        return ("s", q), x, neighbors_vec, slot_id
    gpt = torch.Generator().manual_seed(1); diem = torch.randperm(n * M, generator=gpt)[:1500].tolist(); sai["so_diem"] = len(diem)
    so_he(rec0, None, owner_small, diem)

    for kb, b in enumerate(BDN):
        rec = saved_systems[1 + kb]; PS = rec[0][0]; Y = b.luu[-1][: b.luu[-1].shape[0] - ns["NTR"]]
        def owner_large(bi, b=b, Y=Y, PS=PS):
            x = Y[bi]; ps_all = [(psi_part(i, x), i) for i in range(n)]; neighbors = [i for _, i in sorted(ps_all)[:Kp]]
            slot_id = {0: ("b", b.ten), 1: "C"}; oth = [bb for bb in BDN if bb is not b]
            for k2, bb in enumerate(oth): slot_id[2 + k2] = ("b", bb.ten)
            s0b = 2 + len(oth)

            for tt in range(PS.shape[1] - s0b):
                pv = float(PS[bi, s0b + tt]); cand = min(range(n), key=lambda i: abs(psi_part(i, x) - pv)); slot_id[s0b + tt] = ("s", cand)
            return ("b", b.ten), x, neighbors, slot_id
        so_he(rec, None, owner_large, list(range(PS.shape[0]))); sai["so_diem_lon"] += PS.shape[0]

    mu0, D0, rows0, r0 = rec0[2]; tk = ns["_dp_tk"](r0, D0, rows0, mu0, rec0[0][1])
    c3 = {"so_diem_mot_hang_x3T": len(single_row), "lech_max": max(single_row) if single_row else None}
    c4 = {"so_he": len(hoi_tu), "kha_thi_max": max(h["kha_thi"] for h in hoi_tu), "bu_max": max(h["bu"] for h in hoi_tu),
          "loi_D_T3_tren_Dmax_p50": float(torch.tensor([h["loi_D_T3"] / max(h["D_max"], 1e-12) for h in hoi_tu]).median()),
          "loi_D_T10_tren_Dmax_p50": float(torch.tensor([h["loi_D_T10"] / max(h["D_max"], 1e-12) for h in hoi_tu]).median()),
          "loi_D_T3_tren_Dmax_max": max(h["loi_D_T3"] / max(h["D_max"], 1e-12) for h in hoi_tu), "loi_D_T10_tren_Dmax_max": max(h["loi_D_T10"] / max(h["D_max"], 1e-12) for h in hoi_tu)} if hoi_tu else {}
    ok2 = sai["lech_tap_hang"] == 0 and sai["lech_lang_gieng"] == 0 and sai["lech_r_max"] <= 1e-12 and sai["lech_mu_max"] <= 1e-10
    ok3 = bool(single_row) and max(single_row) <= 1e-12
    ok4 = bool(hoi_tu) and c4["kha_thi_max"] <= 1e-8 and c4["bu_max"] <= 1e-8
    return (ok2, {**sai, "Kq": Kq, "R_he_nho": len(rows0), "nv_he_nho": rec0[0][0].shape[1], "tk_he_nho": tk}), (ok3, c3), (ok4, c4)

def c5():
    ns, nh, lon = build_scene(seed=3, n=10, M=5, Kp=3, T=3); cap = ns["cap_nhom"](nh, ns["SH"]["du_cap_toi_uu"]); t0 = nh.t.clone()
    def f(tt):
        nh.t = tt; torch.manual_seed(5); return ns["_phat_nho_dp"](nh, lon, 5, cap, T=3).sum().reshape(1)
    x = t0.clone().requires_grad_(True)
    try: ok = torch.autograd.gradcheck(f, (x,), eps=1e-6, atol=1e-5, rtol=1e-4, nondet_tol=0.0); msg = "ok"
    except Exception as e: ok = False; msg = str(e)[:400]
    return ok, {"so_cap": int(cap[0].numel()), "thong_bao": msg}

def c6():
    ns, _, _ = build_scene(seed=0); B = 800 * 96; nv = 10; g = torch.Generator().manual_seed(0)
    psi = (0.25 + 0.15 * torch.randn(B, nv, generator=g, dtype=F64)); psi[:, 0] = 0.0
    iw = 0.3 + torch.rand(B, nv, generator=g, dtype=F64); valid = torch.ones(B, nv, dtype=torch.bool)
    tm = [0.1, None, 0.1, 0.1] + [0.1] * 6; mb = {0.1: 0.05 * torch.randn(B, generator=g, dtype=F64) - 0.15}
    lj = torch.randint(0, 2, (B, 6), generator=g); mj = torch.zeros(B, 6, dtype=torch.bool)
    pairs = [(0, 1, 0.25, None), (0, 2, 0.2, None), (0, 3, 0.2, None), (1, 2, 0.2, None), (1, 3, 0.15, None), (2, 3, 0.2, None)]
    pairs += ns["_dp_hang_nho"](4, 6, 1, [2, 3], torch.zeros(B, dtype=torch.long), lj, mj, ns["_dp_khe"], 0.25, 0.2)
    out = {"B": B, "nv": nv}
    for T in (3, 10):
        p = psi.clone().requires_grad_(True); t0 = time.time()
        mu, D, rows, r = ns["_dp_giai_he"](p, iw, valid, tm, mb, pairs, T, False); (mu * iw[:, :1]).max(1).values.sum().backward()
        out[f"giay_T{T}"] = round(time.time() - t0, 3); out["R"] = len(rows); out["so_lop"] = len(ns["_dp_to_mau"](rows, nv)); out["ti_le_hang_hd"] = float((r > 0).float().mean())
    return True, out

def c7(py):
    bad = [["--u5_dp"], ["--u5", "--u5_dp", "--u5_maxpen"], ["--u5", "--u5_dp", "--u5_a1"], ["--u5_dp_kiem", "3"], ["--u5", "--u5_dp", "--u5_dp_T", "0"],
           ["--u5", "--u5_dp", "--u5_dp_kiem", "3", "--cach", "u_nhiet", "--lai_buoc", "10", "--un_vong_lon", "1", "--un_vong_nho", "1"]]
    out = []
    for a in bad:
        p = subprocess.run([py, SOURCES] + a, capture_output=True, text=True, env={**os.environ, "CUDA_VISIBLE_DEVICES": ""}, timeout=300)
        out.append({"co": " ".join(a), "ma": p.returncode, "loi": (p.stderr.strip().splitlines() or [""])[-1][:160]})
    return all(o["ma"] == 2 and "error" in o["loi"] for o in out), out

if __name__ == "__main__":
    t0 = time.time()
    ok1, r1 = c1(); KQ["kiem"]["C1_doc_lap_bang_dang_dong"] = {"dat": ok1, "ct": r1}
    (ok2, r2), (ok3, r3), (ok4, r4) = c2()
    KQ["kiem"]["C2_he_vec_to_bang_tung_diem"] = {"dat": ok2, "ct": r2}; KQ["kiem"]["C3_mot_hang_bang_a_r"] = {"dat": ok3, "ct": r3}; KQ["kiem"]["C4_hoi_tu_KKT"] = {"dat": ok4, "ct": r4}
    ok5, r5 = c5(); KQ["kiem"]["C5_gradcheck_T3"] = {"dat": ok5, "ct": r5}
    ok6, r6 = c6(); KQ["kiem"]["C6_gio_cpu"] = {"dat": ok6, "ct": r6}
    if len(sys.argv) > 2: ok7, r7 = c7(sys.argv[2]); KQ["kiem"]["C7_doi_so"] = {"dat": ok7, "ct": r7}
    KQ["dat_tat_ca"] = all(v["dat"] for v in KQ["kiem"].values()); KQ["giay"] = round(time.time() - t0, 1)
    print(json.dumps(KQ, ensure_ascii=False, indent=1)); sys.exit(0 if KQ["dat_tat_ca"] else 1)
