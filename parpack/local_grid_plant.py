import scipy.sparse as _sp
from scipy.sparse.csgraph import connected_components as _cc
from scipy.spatial import cKDTree
TG = {"bo_tri": round(time.time() - t00, 1)}; _t_prev = [time.time()]
def tag(ten):
    t_ = time.time(); TG[ten] = round(TG.get(ten, 0.0) + t_ - _t_prev[0], 1); _t_prev[0] = t_
t_base = time.time(); h = h1; BETA = bu; LV = SH["loc_cap_h"]
PROJ_DISJOINT = REL["roi_chieu"]; S_C = PROJ_DISJOINT["s"]; PAIR_EXEMPT = {frozenset(p) for p in PROJ_DISJOINT["mien_cap"]}; SAME_EXEMPT_PROJ = set(PROJ_DISJOINT["mien_cung_loai"])
SAME_TYPE_GAP_C = PROJ_DISJOINT.get("khe_cung_loai", {}); PAIR_GAP_C = {frozenset((a_, b_)): s_ for a_, b_, s_ in PROJ_DISJOINT.get("khe_cap", [])}
def proj_gap(la, lb):
    if la != lb and frozenset((la, lb)) in PAIR_EXEMPT: return None
    if la == lb and la in SAME_EXEMPT_PROJ: return None
    if frozenset((la, lb)) in PAIR_GAP_C: return PAIR_GAP_C[frozenset((la, lb))]
    if la == lb and la in SAME_TYPE_GAP_C: return SAME_TYPE_GAP_C[la]
    return S_C
DEP_REGIONS = SPEC.get("vung_phu_thuoc")
if DEP_REGIONS is None:
    DEP_REGIONS = [{"ten": v["ten"], "quanh": v["quanh"], "day": v["day"], "trong": v["trong"], "khuyet": v.get("khuyet"), "cach_vo": CHUA[v["ten"]]["t"],
            "tru": "*", "cach_bo_phan": S_C, "mien_cach": [v["quanh"]], "nguon": v.get("nguon", "")} for v in VANH.values()]
REGION_BY_HOST = {v["quanh"]: v for v in DEP_REGIONS if v.get("quanh")}
BV = SH["beta_V"]

DS = []
with torch.no_grad():
    for b in lon: DS.append(dict(ten=b.ten, loai=b.loai, khuon=b.khuon, t=b.t.clone(), R=b.R().clone(), S=float(b.sc()), tid=b.tid))
    S_ = nh.sc(); R_ = nh.R()
    for i in range(nh.n): DS.append(dict(ten=nh.ten[i], loai=nh.loai[i], khuon=TEN_K[int(nh.tid[i])], t=nh.t[i].clone(), R=R_[i].clone(), S=float(S_[i]), tid=int(nh.tid[i])))
for d in DS:
    d["tam"] = ((DEEPEST[d["tid"]] * d["S"]) @ d["R"].T + d["t"]).cpu().numpy(); d["co"] = float(R_INNER[d["tid"]] * d["S"]); d["rb"] = float(RB[d["tid"]] * d["S"])
    d["kd"] = TMPL_SPECS.get(d["khuon"]) if TMPL_SPECS.get(d["khuon"], {}).get("hinh") in ANALYTIC_SHAPES else None
def psi_part(d, P):
    loc = ((P - d["t"]) @ d["R"]) / d["S"]
    if d["kd"] is not None: return d["S"] * sdf_shape(loc, d["kd"])
    return d["S"] * eval_at(loc, torch.full(loc.shape[:-1], d["tid"], device=DEV))
NP = len(DS); bien = [d["ten"] for d in DS]; ix = {k: i for i, k in enumerate(bien)}; loai = {d["ten"]: d["loai"] for d in DS}; DUM = NP
LCO = sorted({d["loai"] for d in DS})
Wl = {}
for la in LCO:
    ks = [proj_gap(la, lb) for lb in LCO]; Wl[la] = max([x for x in ks if x is not None] + [S_C]) + BETA + SH["dia_phuong_h"] * h
    if la in REGION_BY_HOST: v = REGION_BY_HOST[la]; Wl[la] = max(Wl[la], (max(v["day"]) if isinstance(v["day"], list) else v["day"]) + v["cach_bo_phan"] + SH["le_quanh"])

if SHELL["hinh"] == "hop_bo_tron": EXT = HALF_EXTENTS - D_SHELL + 2 * h
else: EXT = np.full(3, A)
GLO = np.floor(-EXT / h).astype(int); GHI = np.ceil(EXT / h).astype(int)
for d in DS:
    m_ = d["rb"] + Wl[d["loai"]] + float(np.linalg.norm(d["tam"] - d["t"].cpu().numpy())); c_ = d["t"].cpu().numpy()
    lo_ = np.floor((c_ - m_) / h).astype(int); hi_ = np.ceil((c_ + m_) / h).astype(int)
    if ARG.full_grid: lo_, hi_ = GLO.copy(), GHI.copy()
    d["lo"] = np.maximum(lo_, GLO); d["hi"] = np.minimum(hi_, GHI); d["shp"] = d["hi"] - d["lo"] + 1; d["n"] = int(d["shp"].prod())
FIELD_CHUNK = SH["truong_khoi"]
def box_points(d, a0, a1):
    j = torch.arange(a0, a1, device=DEV); sh = d["shp"]
    gi = torch.stack([j // (sh[1] * sh[2]), (j // sh[2]) % sh[1], j % sh[2]], 1) + T(d["lo"], torch.long)
    return gi, gi.to(F64) * h
with torch.no_grad():
    for d in DS:
        d["psi"] = torch.empty(d["n"], dtype=torch.float32, device=DEV)
        for a0 in range(0, d["n"], FIELD_CHUNK): _, X_ = box_points(d, a0, min(d["n"], a0 + FIELD_CHUNK)); d["psi"][a0:a0 + X_.shape[0]] = psi_part(d, X_).float()
        d["PHI"] = d["psi"].clone()
tag("hop_con_psi"); print("HOP_CON", NP, "diem", sum(d["n"] for d in DS), "GB", round(sum(d["n"] for d in DS) * 8 / 2 ** 30, 2), round(time.time() - t_base, 1), flush=True)
LO = np.array([d["lo"] for d in DS]); HI = np.array([d["hi"] for d in DS]); LOt = T(LO, torch.long); HIt = T(HI, torch.long)
def giao(a, b): lo_ = np.maximum(LO[a], LO[b]); hi_ = np.minimum(HI[a], HI[b]); return (lo_, hi_) if (hi_ >= lo_).all() else None
def crop(d, lo_, hi_, ten="psi"):
    a = lo_ - d["lo"]; b = hi_ - d["lo"] + 1; return d[ten].reshape(*d["shp"].tolist())[a[0]:b[0], a[1]:b[1], a[2]:b[2]]

rv, rc, rk, rval, row_center, rrb, desc = [], [], [], [], [], [], []
def add_row(a, ca, b, cb, kind, val, tm=(0, 0, 0), rb_=0.0): rv.append([a, b]); rc.append([ca, cb]); rk.append(kind); rval.append(val); row_center.append(tm); rrb.append(rb_)
def single_name(l): return instance_name(l, 0)
for k in bien:
    r = CHUA[loai[k]]
    if r["b"] == SHELL_NAME: add_row(ix[k], 1, DUM, 0, 1, r["t"] + DEL_M); desc.append(("chứa", k, SHELL_NAME, r["t"], r["nguon"]))
    else: p_ = single_name(r["b"]); add_row(ix[k], 1, ix[p_], -1, 0, r["t"] + bu); desc.append(("chứa", k, p_, r["t"], r["nguon"]))
ngoai = [k for k in bien if loai[k] in PROJ_DISJOINT["loai"] or loai[k] in SAME_TYPE_GAP_C]
ctr = {d["ten"]: d["t"].cpu().numpy() for d in DS}; rbk = {d["ten"]: d["rb"] for d in DS}; co = {d["ten"]: d["co"] for d in DS}; tam = {d["ten"]: d["tam"] for d in DS}
TR = cKDTree(np.array([ctr[k] for k in ngoai])) if ngoai else None; RBmax = max(rbk.values())
with torch.no_grad():
    for i_, a in enumerate(ngoai):
        for j_ in sorted(TR.query_ball_point(ctr[a], 2 * RBmax + max(Wl.values()) + 3.0)):
            if j_ <= i_: continue
            b = ngoai[j_]; la, lb = loai[a], loai[b]
            if la == lb and la not in PROJ_DISJOINT["loai"] and la not in SAME_TYPE_GAP_C: continue
            if (la not in PROJ_DISJOINT["loai"] or lb not in PROJ_DISJOINT["loai"]) and not (la == lb and la in SAME_TYPE_GAP_C): continue
            s = proj_gap(la, lb)
            if s is None: continue
            if np.linalg.norm(ctr[a] - ctr[b]) > rbk[a] + rbk[b] + s + bu + LV * h: continue
            gi = giao(ix[a], ix[b])
            if gi is None or float((crop(DS[ix[a]], *gi) + crop(DS[ix[b]], *gi)).min()) > s + bu + LV * h: continue
            add_row(ix[a], 1, ix[b], 1, 0, s + bu); desc.append(("rời", a, b, s, PROJ_DISJOINT.get("nguon_cung_loai", PROJ_DISJOINT["nguon"]) if la == lb else PROJ_DISJOINT["nguon"]))
gc_ = SH["giu_cho"]
for k in bien:
    rr = min(max(gc_[0] * bu / gc_[1], gc_[2] * co[k]), gc_[3] * co[k]); add_row(ix[k], -1, DUM, 0, 2, rr, tam[k], rbk[k] + gc_[4] * h); desc.append(("giữ chỗ", k, None, 0, ""))
print("SO_HANG", len(rv), "roi", sum(1 for x in desc if x[0] == "rời"), flush=True); tag("hang")
RRB = T(rrb); RV = torch.tensor(rv, device=DEV); RC = T(rc); RK = torch.tensor(rk, device=DEV); RVAL = T(rval); ROW_CENTER = T(np.array(row_center)); nr = RV.shape[0]
the_tich = {d["ten"]: float((d["psi"] < 0).sum()) * h ** 3 for d in DS}
w = torch.ones(NP + 1, dtype=F64, device=DEV)
if ARG.trong_so:
    for k in bien: w[ix[k]] = max(the_tich[k], SH["the_tich_san"]) ** (-1 / SH["trong_so_mu_mau"])
    w[:NP] = w[:NP] / w[:NP].min()

NEIGHBORS = []; ROW_IDS = []
rv_np = np.array(rv)
for p in range(NP):
    nb = np.nonzero(((LO <= HI[p]) & (HI >= LO[p])).all(1))[0]; NEIGHBORS.append(nb)
    ok = np.isin(rv_np[:, 0], nb) & (np.isin(rv_np[:, 1], nb) | (rv_np[:, 1] == DUM)); ROW_IDS.append(torch.tensor(np.nonzero(ok)[0], device=DEV))
LOCAL_H = SH["dia_phuong_h"]; TOLC = SH["tol_chieu"]; CHECK_EVERY = SH["lap_kiem"]; RM_ = SH["RMAX"]; OUTSIDE_BOX = SH["ngoai_hop"]
def gom(gi, p, ten):
    N = gi.shape[0]; U = torch.full((N, NP + 1), OUTSIDE_BOX, dtype=F64, device=DEV); U[:, DUM] = 0.0; li = {}
    for q in NEIGHBORS[p]:
        dq = DS[q]; m = ((gi >= LOt[q]) & (gi <= HIt[q])).all(1)
        if not m.any(): continue
        l3 = gi[m] - LOt[q]; sh = dq["shp"]; lf = (l3[:, 0] * sh[1] + l3[:, 1]) * sh[2] + l3[:, 2]
        U[m, q] = dq[ten][lf].double(); li[int(q)] = (m, lf)
    return U, li
def B_block(X_, hang):
    rkh = RK[hang]; B = RVAL[hang][None].expand(X_.shape[0], hang.numel()).clone(); m1 = rkh == 1
    if m1.any(): B[:, m1] = B[:, m1] + phi_vo(X_)[:, None]
    m2 = rkh == 2
    if m2.any():
        dd_ = torch.linalg.norm(X_[:, None, :] - ROW_CENTER[hang][m2][None], dim=2)
        B[:, m2] = torch.where(dd_ < RRB[hang][m2][None], -(dd_ - RVAL[hang][m2][None]), torch.full_like(dd_, -1e9))
    return B
def res_of(U, B, hang): return (U[:, RV[hang, 0]] * RC[hang, 0] + U[:, RV[hang, 1]] * RC[hang, 1]) - B
def project_points_base(Uv, Bv, sub, hang, RMAX):
    """Local Dykstra (as in botri2) for points with rows hang; returns x and var_slot."""
    Nv = sub.shape[0]; kk = int(min(RMAX, int((sub < LOCAL_H * h).sum(1).max())))
    vals, rs_ = torch.topk(-sub, kk, dim=1); hop = (-vals) < LOCAL_H * h; rs = hang[rs_]
    vid = RV[rs]; cf = RC[rs] * hop[..., None]
    flat = vid.reshape(Nv, -1); sv, perm = torch.sort(flat, 1); moi = torch.ones_like(sv, dtype=torch.bool); moi[:, 1:] = sv[:, 1:] != sv[:, :-1]
    slot_s = torch.cumsum(moi.long(), 1) - 1; slot = torch.empty_like(slot_s).scatter_(1, perm, slot_s); Ks = int(slot_s.max()) + 1
    x = torch.zeros(Nv, Ks, dtype=F64, device=DEV).scatter_(1, slot, Uv.gather(1, flat))
    ws = torch.ones(Nv, Ks, dtype=F64, device=DEV).scatter_(1, slot, w[flat]); var_slot = torch.full((Nv, Ks), DUM, device=DEV).scatter_(1, slot, flat)
    sl = slot.reshape(Nv, kk, 2); Bs = Bv.gather(1, rs_); wsr = ws.gather(1, sl.reshape(Nv, -1)).reshape(Nv, kk, 2)
    nrm = (cf ** 2 / wsr).sum(2); nrm = torch.where(nrm > 0, nrm, torch.ones_like(nrm)); step_c = cf / wsr
    Pd = torch.zeros(kk, Nv, Ks, dtype=F64, device=DEV)
    for lap in range(SH["lap_toi_da"]):
        if lap % CHECK_EVERY == CHECK_EVERY - 1:
            ay_ = (cf * x.gather(1, sl.reshape(Nv, -1)).reshape(Nv, kk, 2)).sum(2)
            if float((torch.clamp(Bs - ay_, min=0) * hop).max()) < TOLC: break
        for r in range(kk):
            y = x + Pd[r]; s_ = sl[:, r]; ay = (cf[:, r] * y.gather(1, s_)).sum(1)
            st_ = torch.clamp(Bs[:, r] - ay, min=0) / nrm[:, r] * hop[:, r]
            xn = y.scatter_add(1, s_, st_[:, None] * step_c[:, r]); Pd[r] = y - xn; x = xn
    return x, var_slot
def write_back(x, var_slot, sel, li):
    for vk in var_slot.unique().tolist():
        if vk == DUM or vk not in li: continue
        m = var_slot == vk; pi_, si_ = m.nonzero(as_tuple=True); mq, lf = li[vk]
        pos = torch.full((mq.shape[0],), -1, dtype=torch.long, device=DEV); pos[mq.nonzero().flatten()] = torch.arange(int(mq.sum()), device=DEV)
        pp = pos[sel[pi_]]; ok = pp >= 0
        if (x[pi_[~ok], si_[~ok]] != OUTSIDE_BOX).any(): raise RuntimeError("variables not covering any point had their values changed")
        DS[vk]["PHI"][lf[pp[ok]]] = x[pi_[ok], si_[ok]].float()
n_vp = 0; n_passes = [0] * len(RM_); infeasible = 0; t0 = time.time()
ROW_CHUNK_c = max(SH["KH"][0], min(SH["KH"][1], int(SH["KH"][2] / (SH["KH"][3] * max(nr, 1)))))
VIOL_NODES = []
def reset_psi(sel, li, cham):
    for q in cham:
        if q == DUM or q not in li: continue
        mq, lf = li[q]; pos = torch.full((mq.shape[0],), -1, dtype=torch.long, device=DEV); pos[mq.nonzero().flatten()] = torch.arange(int(mq.sum()), device=DEV)
        pp = pos[sel]; ok = pp >= 0; DS[q]["PHI"][lf[pp[ok]]] = DS[q]["psi"][lf[pp[ok]]]
if ARG.chieu == "cu":
    with torch.no_grad():
        for p in range(NP):
            d = DS[p]; hang = ROW_IDS[p]
            if not hang.numel(): continue
            for a0 in range(0, d["n"], ROW_CHUNK_c):
                gi, X_ = box_points(d, a0, min(d["n"], a0 + ROW_CHUNK_c))
                own = ((gi[:, None, :] >= LOt[None, :p]) & (gi[:, None, :] <= HIt[None, :p])).all(2).any(1) if p else torch.zeros(gi.shape[0], dtype=torch.bool, device=DEV)
                keep = (~own).nonzero().flatten()
                if not keep.numel(): continue
                gi, X_ = gi[keep], X_[keep]
                U, li = gom(gi, p, "psi"); B = B_block(X_, hang); res = res_of(U, B, hang); vi = (res < -TOLC).any(1)
                if not vi.any(): continue

                ub = torch.full_like(U, float("inf")); lb = torch.full_like(U, -float("inf")); rkh = RK[hang]
                for kind_, sgn in ((2, -1), (1, 1)):
                    mm = (rkh == kind_).nonzero().flatten()
                    if not mm.numel(): continue
                    vv = RV[hang[mm], 0]; Bm = B[:, mm]
                    if kind_ == 2: ub.scatter_reduce_(1, vv[None].expand(Bm.shape[0], -1), torch.where(Bm > -1e8, -Bm, torch.full_like(Bm, float("inf"))), "amin")
                    else: lb.scatter_reduce_(1, vv[None].expand(Bm.shape[0], -1), Bm, "amax")
                bad = (lb > ub + TOLC).any(1)
                m0 = ((rkh == 0) & (RC[hang, 1] > 0)).nonzero().flatten()
                if m0.numel(): bad |= ((ub[:, RV[hang[m0], 0]] + ub[:, RV[hang[m0], 1]]) < B[:, m0] - TOLC).any(1)
                infeasible += int(bad.sum())
                n_vp += int(vi.sum())
                if ARG.no_project: continue
                sel = vi.nonzero().flatten(); x, vs = project_points_base(U[sel], B[sel], res[sel], hang, RM_[0]); write_back(x, vs, sel, li); n_passes[0] += int(sel.numel())
                for luot in range(1, len(RM_)):
                    U2, li2 = gom(gi, p, "PHI"); res2 = res_of(U2, B, hang); v2 = (res2 < -TOLC).any(1)
                    if not v2.any(): break
                    sel = v2.nonzero().flatten(); x, vs = project_points_base(U2[sel], B[sel], res2[sel], hang, RM_[luot]); write_back(x, vs, sel, li2); n_passes[luot] += int(sel.numel())

else:
  with torch.no_grad():
    for p in range(NP):
        d = DS[p]; hang = ROW_IDS[p]
        if not hang.numel(): continue
        for a0 in range(0, d["n"], ROW_CHUNK_c):
            gi, X_ = box_points(d, a0, min(d["n"], a0 + ROW_CHUNK_c))
            own = ((gi[:, None, :] >= LOt[None, :p]) & (gi[:, None, :] <= HIt[None, :p])).all(2).any(1) if p else torch.zeros(gi.shape[0], dtype=torch.bool, device=DEV)
            keep = (~own).nonzero().flatten()
            if not keep.numel(): continue
            gi, X_ = gi[keep], X_[keep]
            U, li = gom(gi, p, "psi"); B = B_block(X_, hang); res = res_of(U, B, hang); vi = (res < -TOLC).any(1)
            if not vi.any(): continue
            n_vp += int(vi.sum()); vn = torch.zeros_like(vi); vn[vi] = feasible_closed(B[vi], RV[hang], RC[hang], RK[hang], NP + 1); infeasible += int(vn.sum())
            capn = torch.where(vn, torch.full_like(vn, SH["lap_toi_da"], dtype=torch.long), torch.full_like(vn, ARG.iter_kkt, dtype=torch.long)); ep = torch.zeros_like(res, dtype=torch.bool)
            if ARG.check_project: VIOL_NODES.append((p, gi[vi].cpu()))
            if ARG.no_project: continue
            cham = set()
            def _project(sel, sub_, RMAX_, name_):
                x, sl, cf, Bs, hop, wsr, nrm, step_c, var_slot = prepare_rows(U[sel], B[sel], sub_, RMAX_, hang)
                x, _, _ = dykstra_kkt(x, sl, cf, Bs, hop, wsr, nrm, step_c, ARG.iter_kkt, ARG.kkt_tol, name_, cap=capn[sel])
                reset_psi(sel, li, cham); write_back(x, var_slot, sel, li); cham.update(var_slot.unique().tolist())
            sel = vi.nonzero().flatten(); _project(sel, res[sel], RM_[0], "1"); n_passes[0] += int(sel.numel())
            for luot in range(1, len(RM_)):
                U2, _ = gom(gi, p, "PHI"); res2 = res_of(U2, B, hang); v2 = (res2 < -SH["tol_con"]).any(1)
                if not v2.any(): break
                ep |= res2 < -SH["tol_con"]; sel = v2.nonzero().flatten(); sub2 = torch.where(ep[sel], torch.full_like(res2[sel], -1e9), res[sel])
                _project(sel, sub2, RM_[luot], str(luot + 1)); n_passes[luot] += int(sel.numel())
with torch.no_grad():
    torch.cuda.synchronize(); t_chieu = time.time() - t0
    n_viol_left = 0; viol_left_max = 0.0
    for p in range(NP):
        d = DS[p]; hang = ROW_IDS[p]
        if not hang.numel(): continue
        for a0 in range(0, d["n"], ROW_CHUNK_c):
            gi, X_ = box_points(d, a0, min(d["n"], a0 + ROW_CHUNK_c))
            own = ((gi[:, None, :] >= LOt[None, :p]) & (gi[:, None, :] <= HIt[None, :p])).all(2).any(1) if p else torch.zeros(gi.shape[0], dtype=torch.bool, device=DEV)
            keep = (~own).nonzero().flatten()
            if not keep.numel(): continue
            U, _ = gom(gi[keep], p, "PHI"); rr_ = res_of(U, B_block(X_[keep], hang), hang); n_viol_left += int((rr_ < -SH["tol_con"]).any(1).sum()); viol_left_max = max(viol_left_max, float(-rr_.min()) if rr_.numel() else 0.0)
CHECK_PROJECT = None
if ARG.check_project and VIOL_NODES and not ARG.no_project:
    with torch.no_grad():
        nn_ = [g_.shape[0] for _, g_ in VIOL_NODES]; total_ = sum(nn_); gk_ = np.random.default_rng(ARG.seed); pick = set(gk_.choice(total_, min(ARG.check_project, total_), replace=False).tolist())
        dmax = 0.0; dW = 0.0; kk_max = 0; cmp_ = 0; viol_ref = 0; n_passes_prev = len(PROJ_STATS["luot"]); nk0 = PROJ_STATS["khong_hoi_tu"]; o_ = 0
        for (p, g_), n_ in zip(VIOL_NODES, nn_):
            chosen_ = [i_ - o_ for i_ in range(o_, o_ + n_) if i_ in pick]; o_ += n_
            if not chosen_: continue
            gi = g_[chosen_].to(DEV); X_ = gi.to(F64) * h; hang = ROW_IDS[p]
            U, _ = gom(gi, p, "psi"); UP, _ = gom(gi, p, "PHI"); B = B_block(X_, hang); res = res_of(U, B, hang); resP = res_of(UP, B, hang)
            okn = ~feasible_closed(B, RV[hang], RC[hang], RK[hang], NP + 1)
            if not okn.any(): continue
            U, UP, B, res, resP = U[okn], UP[okn], B[okn], res[okn], resP[okn]
            sub = torch.where(resP < -TOLC, torch.full_like(resP, -1e9), res / 5)
            x, sl, cf, Bs, hop, wsr, nrm, step_c, var_slot = prepare_rows(U, B, sub, 10 ** 6, hang); kk_max = max(kk_max, Bs.shape[1])
            x, _, _ = dykstra_kkt(x, sl, cf, Bs, hop, wsr, nrm, step_c, 20000, 1e-9, "tham_chieu")
            real = var_slot != DUM; cur = UP.gather(1, var_slot); into = (x - cur).abs() * real; dmax = max(dmax, float(into.max())); cmp_ += int(okn.sum())
            Ur = U.clone(); Ur.scatter_(1, var_slot, x); Ur[:, DUM] = 0.0; viol_ref += int((res_of(Ur, B, hang) < -SH["tol_con"]).any(1).sum())
            dW = max(dW, float(((x - cur) ** 2 * w[var_slot] * real).sum(1).sqrt().max()))
        CHECK_PROJECT = {"so_nut": cmp_, "dmax_um": dmax, "dmax_W": dW, "so_hang_toi_da": kk_max, "khong_hoi_tu_tham_chieu": PROJ_STATS["khong_hoi_tu"] - nk0, "nut_tham_chieu_vi_pham_hang_nao_do": viol_ref,
                      "ghi_chu": "dmax = max |u − u*|; u* = Dykstra trên hàng có khe ψ < 20h ∪ đang vi phạm, √(2·khe) ≤ 1e-9, kiểm với mọi hàng của hộp; PHI float32"}
        PROJ_STATS["luot"] = PROJ_STATS["luot"][:n_passes_prev]; PROJ_STATS["khong_hoi_tu"] = nk0
tag("chieu_dykstra"); print("CHIEU", n_vp, n_passes, "con", n_viol_left, "khong_kha_thi", infeasible, round(t_chieu, 1), flush=True)

def mc_box(d, ten):
    f = d[ten].reshape(*d["shp"].tolist()).cpu().numpy().astype(np.float32)
    if (f < 0).sum() < SH["vobao_o_toi_thieu"]: return None, 0
    v, fa, _, _ = marching_cubes(np.pad(f, 1, constant_values=1.0), 0.0)
    return trimesh.Trimesh((v - 1 + d["lo"]) * h, fa, process=True), int(ndi.label(f < 0)[1])
ENVS, b0, ENVS0, b0t = {}, {}, {}, {}
for d in DS: ENVS[d["ten"]], b0[d["ten"]] = mc_box(d, "PHI"); ENVS0[d["ten"]], b0t[d["ten"]] = mc_box(d, "psi")
tag("mc_bo_phan_ran")
TOUCHED = {d["ten"]: (not torch.equal(d["PHI"], d["psi"])) for d in DS}
HD_BEFORE_AFTER = None
if ARG.hd_before_after:
    _t_hd = time.time(); HD_BEFORE_AFTER = {}
    def _dist(Pt, m): return np.sqrt(np.maximum(igl.point_mesh_squared_distance(np.asarray(Pt, float), np.asarray(m.vertices, float), np.asarray(m.faces, np.int64))[0], 0))
    for k in bien:
        if ENVS.get(k) is None or ENVS0.get(k) is None: HD_BEFORE_AFTER[k] = None; continue
        if not TOUCHED[k]: continue
        HD_BEFORE_AFTER[k] = [round(float(_dist(ENVS[k].vertices, ENVS0[k]).max()), 4), round(float(_dist(ENVS0[k].vertices, ENVS[k]).max()), 4)]
    HD_BEFORE_AFTER["_giay"] = round(time.time() - _t_hd, 1)
with torch.no_grad():
    vol = {d["ten"]: (the_tich[d["ten"]], float((d["PHI"] < 0).sum()) * h ** 3) for d in DS}
    iou = {d["ten"]: float(((d["psi"] < 0) & (d["PHI"] < 0)).sum()) / max(float(((d["psi"] < 0) | (d["PHI"] < 0)).sum()), 1.0) for d in DS}
    doi = {}
    for d in DS:
        band = d["psi"].abs() < SH["doi_mat_dai"] * h
        doi[d["ten"]] = [round(float((d["PHI"][band] - d["psi"][band]).abs().mean()), 4), round(float((d["PHI"][band] - d["psi"][band]).abs().max()), 4)] if band.any() else [None, None]
if os.environ.get("LUU_PHI"):
    np.savez_compressed(f"{OUT}/phi_hop.npz", **{f"{d['ten']}__phi": d["PHI"].cpu().numpy() for d in DS}, **{f"{d['ten']}__lo": d["lo"] for d in DS},
                        **{f"{d['ten']}__shp": d["shp"] for d in DS}, **{f"{d['ten']}__psi": d["psi"].cpu().numpy() for d in DS})

t1 = time.time()
class _IglAux:
    def __init__(s):
        import fcntl, subprocess
        s.p = None; s.rpt = {"dung": False, "ly_do": "", "giay": 0.0, "so_lan": 0}; loi = os.environ.get("IGL_PHU", "")
        if loi.startswith("@"): loi = open(loi[1:]).read().strip() if os.path.exists(loi[1:]) else ""
        if not loi: s.rpt["ly_do"] = "khong_dat_IGL_PHU"; return
        tr = int(open("/proc/meminfo").read().split("MemAvailable:")[1].split()[0]) // 1048576
        if tr < int(os.environ.get("IGL_PHU_RAM_GB", "80")): s.rpt["ly_do"] = f"RAM {tr} GB"; return
        lo_ = [int(x) for x in loi.split("-")]; cs = list(range(lo_[0], lo_[-1] + 1)); nt = int(os.environ.get("IGL_PHU_LUONG", "4"))
        def _st(): return {int(l.split()[0][3:]): [int(x) for x in l.split()[1:]] for l in open("/proc/stat") if l.startswith("cpu") and l[3].isdigit()}
        a_ = _st(); time.sleep(1.0); b_ = _st()
        ban = sum(1 for c in cs if (lambda d: 1 - d[3] / max(sum(d), 1))([y - x for x, y in zip(a_[c], b_[c])]) > 0.5)
        s.rpt["loi_ban_truoc"] = ban
        if ban > len(cs) - nt: s.rpt["ly_do"] = f"lõi {loi} bận {ban}"; return
        for i_ in range(2):
            f_ = open(f"/tmp/u5tv_igl_{i_}.khoa", "w")
            try: fcntl.flock(f_, fcntl.LOCK_EX | fcntl.LOCK_NB); s.kh = f_; break
            except OSError: f_.close()
        else: s.rpt["ly_do"] = "het_cho"; return
        ev = dict(os.environ, IGL_NUM_THREADS=os.environ.get("IGL_PHU_LUONG", "4"), OMP_NUM_THREADS=os.environ.get("IGL_PHU_LUONG", "4"))
        s.p = subprocess.Popen(["taskset", "-c", loi, sys.executable, os.path.join(os.path.dirname(os.path.abspath(_f)), "igl_worker.py")],
                               stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=ev)
        s.rpt.update({"dung": True, "loi": loi, "luong": ev["IGL_NUM_THREADS"], "cho": i_})
    def sd(s, P, V, F):
        if s.p is None: return igl.signed_distance(P, V, F)[0]
        t_ = time.time(); P = np.ascontiguousarray(P, np.float64); V = np.ascontiguousarray(V, np.float64); F = np.ascontiguousarray(F, np.int64)
        s.p.stdin.write(np.array([len(P), len(V), len(F)], np.int64).tobytes() + P.tobytes() + V.tobytes() + F.tobytes()); s.p.stdin.flush()
        b_ = s.p.stdout.read(8 * len(P)); assert len(b_) == 8 * len(P), "igl_tho died"
        s.rpt["giay"] += time.time() - t_; s.rpt["so_lan"] += 1; return np.frombuffer(b_, np.float64).copy()
    def rows(s):
        if s.p is not None: s.p.stdin.close(); s.p.wait(); s.p = None; s.kh.close()
IGL_AUX = _IglAux()
def _D_mesh(d, M_, field_name):
    W_ = Wl[d["loai"]]; F_ = d[field_name]; D = torch.where(F_ <= -SH["D_trong"], torch.full_like(F_, -SH["D_trong"]), torch.full_like(F_, W_))
    m = ((d["psi"] < W_) & (F_ > -SH["D_trong"])).nonzero().flatten()
    if M_ is not None and m.numel():
        for a0 in range(0, m.numel(), 4_000_000):
            mm = m[a0:a0 + 4_000_000]; sh = d["shp"]
            gi = torch.stack([mm // (sh[1] * sh[2]), (mm // sh[2]) % sh[1], mm % sh[2]], 1) + T(d["lo"], torch.long)
            dv = IGL_AUX.sd((gi.to(F64) * h).cpu().numpy(), np.asarray(M_.vertices, float), np.asarray(M_.faces, np.int64))
            D[mm] = torch.as_tensor(np.minimum(dv, W_), dtype=torch.float32, device=DEV)
    elif M_ is None: D = torch.full_like(F_, W_)
    return D
for d in DS:
    d["D"] = _D_mesh(d, ENVS[d["ten"]], "PHI")
    if ARG.hd_region_before: d["D0"] = d["D"] if not TOUCHED[d["ten"]] else _D_mesh(d, ENVS0[d["ten"]], "psi")
    del d["psi"]
IGL_REPORT = dict(IGL_AUX.rpt); IGL_AUX.rows()
torch.cuda.empty_cache(); print("D_MESH", round(time.time() - t1, 1), flush=True); tag("thong_ke_va_D_igl")
def lookup_D(q, X_):
    d = DS[q]; u = X_ / h - T(d["lo"]); i0 = torch.floor(u).long(); f = u - i0; sh = T(d["shp"], torch.long); W_ = Wl[d["loai"]]
    ok = ((i0 >= 0) & (i0 + 1 < sh)).all(1); out = torch.full((X_.shape[0],), W_, dtype=F64, device=DEV)
    if not ok.any(): return out
    i0 = i0[ok]; f = f[ok]; Dv = d["D"]; acc = 0.0
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                ii = i0 + T([dx, dy, dz], torch.long); lf = (ii[:, 0] * sh[1] + ii[:, 1]) * sh[2] + ii[:, 2]
                wt = (f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1]) * (f[:, 2] if dz else 1 - f[:, 2])
                acc = acc + wt * Dv[lf].double()
    out[ok] = acc; return out
def lookup_D_grid(q, gi):
    d = DS[q]; l3 = gi - LOt[q]; sh = d["shp"]; ok = ((l3 >= 0) & (l3 < T(sh, torch.long))).all(1)
    out = torch.full((gi.shape[0],), Wl[d["loai"]], dtype=F64, device=DEV)
    if ok.any(): l3 = l3[ok]; out[ok] = d["D"][(l3[:, 0] * sh[1] + l3[:, 1]) * sh[2] + l3[:, 2]].double()
    return out

OT = SH["o_vung"]
def subtracted_of(v, da_dung):
    rigid = [q for q in range(NP)] if v.get("tru", "*") == "*" else [q for q in range(NP) if DS[q]["loai"] in v["tru"]]
    mien = set(v.get("mien_cach", [])); return [q for q in rigid if DS[q]["loai"] not in mien], [q for q in rigid if DS[q]["loai"] in mien], list(da_dung)
def build_tube(v, thick_q):
    """peripheral tubes: node graph on the offset surface of the shell; an edge is kept only if every sample point is ≥ r + khe + β_V from the parts; components touching the rim are kept."""
    o = v["ong_ngoai_vi"]; r_ = o["ban_kinh"]; inset = D_SHELL + o["do_sau_tam"]; bb = HALF_EXTENTS - inset; rr = FILLET_R - inset; core = bb - rr
    g = np.random.default_rng(ARG.seed * SH["hat_ong"][0] + SH["hat_ong"][1])
    ar = np.array([core[1] * core[2], core[0] * core[2], core[0] * core[1]]); Atot = 8 * ar.sum(); nc_ = int(Atot / (o["khoang_nut"] ** 2) * 4)
    ax_ = g.choice(3, size=nc_, p=ar / ar.sum()); sg = np.where(g.uniform(size=nc_) < 0.5, -1.0, 1.0); U_ = g.uniform(-1, 1, (nc_, 3)) * bb
    U_[np.arange(nc_), ax_] = sg * bb[ax_]; cc = np.clip(U_, -core, core); dv_ = U_ - cc; nn_ = np.linalg.norm(dv_, axis=1, keepdims=True)
    P0 = cc + rr * dv_ / np.maximum(nn_, 1e-12)
    keep = []; tr_ = None
    for i in range(nc_):
        if keep and np.min(np.linalg.norm(P0[keep] - P0[i], axis=1)) < o["khoang_nut"]: continue
        keep.append(i)
    Pn = P0[keep]
    def project_surface(Q):
        Qt = T(Q)
        for _ in range(2):
            Qt.requires_grad_(True); f = sdf_box(Qt, inset); gr, = torch.autograd.grad(f.sum(), Qt); Qt = (Qt - f[:, None] * gr / gr.norm(dim=1, keepdim=True).clamp_min(1e-12)).detach()
        return Qt
    subtracted_, exempt_, _ = subtracted_of(v, [])
    def is_clear(Qt):
        ok = torch.ones(Qt.shape[0], dtype=torch.bool, device=DEV)
        for q in subtracted_: ok &= lookup_D(q, Qt) >= r_ + v["cach_bo_phan"] + BV
        for q in exempt_: ok &= lookup_D(q, Qt) >= r_
        return ok
    Qn = project_surface(Pn)
    with torch.no_grad(): okn = is_clear(Qn).cpu().numpy()
    Pn = Qn.cpu().numpy()[okn]; tree = cKDTree(Pn); pairs_ = np.array(sorted(tree.query_pairs(o["canh_toi_da"])), dtype=int).reshape(-1, 2)
    ns = int(o["canh_toi_da"] / h) + 2; tt = T(np.linspace(0, 1, ns))[None, :, None]; canh = []
    for a0 in range(0, len(pairs_), 2000):
        cp = pairs_[a0:a0 + 2000]; Q = T(Pn[cp[:, 0]])[:, None] * (1 - tt) + T(Pn[cp[:, 1]])[:, None] * tt
        Qp = project_surface(Q.reshape(-1, 3).cpu().numpy())
        with torch.no_grad(): okc = is_clear(Qp).reshape(len(cp), ns).all(1).cpu().numpy()
        Qp = Qp.reshape(len(cp), ns, 3).cpu().numpy(); st = max(1, int(round(o["buoc_mau"] / (o["canh_toi_da"] / (ns - 1)))))
        for k_ in np.nonzero(okc)[0]:
            L_ = np.linalg.norm(Pn[cp[k_, 1]] - Pn[cp[k_, 0]]); m_ = max(2, int(np.ceil(L_ / o["buoc_mau"])) + 1)
            canh.append((int(cp[k_, 0]), int(cp[k_, 1]), project_surface(np.linspace(Pn[cp[k_, 0]], Pn[cp[k_, 1]], m_)).cpu().numpy(), None))

    n_ = len(Pn); A_ = _sp.coo_matrix((np.ones(len(canh)), ([c_[0] for c_ in canh], [c_[1] for c_ in canh])), shape=(n_, n_))
    ncomp, lab = _cc(A_, directed=False); qq = ix[single_name(v["quanh"])] if v.get("quanh") else None
    cham = set()
    if qq is not None:
        with torch.no_grad():
            for i, j, Q, _ in canh:
                if bool((lookup_D(qq, T(Q)) <= thick_q + r_).any()): cham.add(lab[i])
    giu = cham if cham else ({int(np.bincount(lab[[c_[0] for c_ in canh]]).argmax())} if canh else set())
    caps = []
    for i, j, Q, _ in canh:
        if lab[i] not in giu: continue
        for a_ in range(len(Q) - 1): caps.append(np.concatenate([Q[a_], Q[a_ + 1]]))
    info = {"so_nut": int(n_), "so_canh": len(canh), "so_thanh_phan": int(ncomp), "giu_thanh_phan": len(giu), "cham_vanh": bool(cham), "so_vien_nang": len(caps), "ban_kinh": r_}
    return (T(np.array(caps)) if caps else None), r_, info
def region_field(v, X_, gi, ong, r_tube, thick_q, truoc):
    """dependent-region field at points X_ (lattice points gi)."""
    f = phi_vo(X_) + v["cach_vo"]
    core = None
    if v.get("quanh"):
        qq = ix[single_name(v["quanh"])]; Dq = lookup_D_grid(qq, gi); core = torch.maximum(-Dq + v.get("trong", 0.0), Dq - thick_q)
        if v.get("khuyet"):
            c_ = DS[qq]["t"]; u_ = DS[ix[single_name(v["khuyet"]["huong_toi"])]]["t"] - c_; u_ = u_ / u_.norm().clamp_min(1e-9)
            rr_ = torch.linalg.norm(X_ - c_, dim=-1); core = torch.maximum(core, ((X_ - c_) @ u_) - v["khuyet"]["cos"] * rr_)
    if ong is not None:
        TUBE_PAD = SH["le_ong"]; lo_ = X_.min(0).values - TUBE_PAD; hi_ = X_.max(0).values + TUBE_PAD
        a_, b_ = ong[:, :3], ong[:, 3:]; mk = ((torch.minimum(a_, b_) <= hi_) & (torch.maximum(a_, b_) >= lo_)).all(1)
        if mk.any():
            a_, b_ = a_[mk], b_[mk]; dmin = torch.full((X_.shape[0],), TUBE_PAD, dtype=F64, device=DEV)
            for c0 in range(0, a_.shape[0], 64):
                aa, ab = a_[c0:c0 + 64], b_[c0:c0 + 64] - a_[c0:c0 + 64]; pa = X_[:, None, :] - aa[None]
                tt = ((pa * ab[None]).sum(-1) / (ab * ab).sum(-1).clamp_min(1e-18)[None]).clamp(0, 1)
                dmin = torch.minimum(dmin, torch.linalg.norm(pa - tt[..., None] * ab[None], dim=-1).min(1).values)
            core_ = dmin - r_tube; core = core_ if core is None else torch.minimum(core, core_)
        else: core_ = torch.full((X_.shape[0],), TUBE_PAD - r_tube, dtype=F64, device=DEV); core = core_ if core is None else torch.minimum(core, core_)
    if core is not None: f = torch.maximum(f, core)
    subtracted_, exempt_, prior = subtracted_of(v, truoc)
    gmin = gi.min(0).values; gmax = gi.max(0).values
    for q in subtracted_:
        if (LOt[q] > gmax).any() or (HIt[q] < gmin).any(): continue
        f = torch.maximum(f, v["cach_bo_phan"] + BV - lookup_D_grid(q, gi))
    for q in exempt_:
        if (LOt[q] > gmax).any() or (HIt[q] < gmin).any(): continue
        f = torch.maximum(f, -lookup_D_grid(q, gi))
    for pv in prior: f = torch.maximum(f, v["cach_bo_phan"] + BV - pv["truong"](X_, gi))
    return f
def mc_region(fn, L_lip):
    """marching cubes over OT³ cells on the domain; only cells with |f(center)| ≤ L·half diagonal + margin."""
    nt = np.ceil((GHI - GLO) / OT).astype(int); hd = math.sqrt(3) * OT * h / 2 * L_lip + SH["le_o"]
    c3 = np.stack(np.meshgrid(*[np.arange(n_) for n_ in nt], indexing="ij"), -1).reshape(-1, 3); gc_ = GLO + c3 * OT + OT // 2
    with torch.no_grad():
        fc = torch.cat([fn(T(gc_[a0:a0 + 4096]) * h, T(gc_[a0:a0 + 4096], torch.long)) for a0 in range(0, len(gc_), 4096)]).cpu().numpy()
    chon = c3[np.abs(fc) <= hd]; trong = int((fc < -hd).sum()); Vs, Fs, nv_ = [], [], 0; tag("vung_chon_o")
    ar = np.arange(OT + 1)
    for c in chon:
        g0 = GLO + c * OT; gi = torch.as_tensor(np.stack(np.meshgrid(ar, ar, ar, indexing="ij"), -1).reshape(-1, 3) + g0, device=DEV)
        with torch.no_grad(): f = fn(gi.to(F64) * h, gi).reshape(OT + 1, OT + 1, OT + 1).cpu().numpy().astype(np.float32)
        tag("vung_truong_gpu")
        if f.min() >= 0 or f.max() <= 0: continue
        v_, fa_, _, _ = marching_cubes(f, 0.0, allow_degenerate=False); Vs.append((v_ + g0) * h); Fs.append(fa_ + nv_); nv_ += len(v_); tag("vung_mc_cpu")
    if not Vs: return None, {"so_o": int(len(chon)), "o_trong": trong}
    m = trimesh.Trimesh(np.concatenate(Vs), np.concatenate(Fs), process=True)
    ps = m.split(only_watertight=False); giu = [p for p in ps if abs(p.volume) >= SH["the_tich_manh_min"]]
    m = trimesh.util.concatenate(giu) if giu else None; tag("vung_ghep_trimesh")
    return m, {"so_o": int(len(chon)), "o_trong": trong, "bo_manh_vun": len(ps) - len(giu)}
def so_khoi(m):
    if m is None: return 0
    return int(sum(p.volume > 0 for p in m.split(only_watertight=False)))
REGIONS = []; _rng_region = np.random.default_rng(ARG.seed * SH["hat_vung"][0] + SH["hat_vung"][1]); t2 = time.time()
for v in DEP_REGIONS:
    thick_q = None
    if v.get("quanh"): thick_q = float(_rng_region.uniform(*v["day"])) if isinstance(v["day"], list) else v["day"]
    tag("khac"); ong, r_tube, info = (build_tube(v, thick_q if thick_q is not None else 0.0) if v.get("ong_ngoai_vi") else (None, 0.0, None)); tag("vung_do_thi_ong")
    truoc = list(REGIONS)
    fn = (lambda X_, gi, v=v, ong=ong, r_tube=r_tube, thick_q=thick_q, truoc=truoc: region_field(v, X_, gi, ong, r_tube, thick_q, truoc))
    L_lip = 1.0 + (v["khuyet"]["cos"] if v.get("khuyet") else 0.0) + (SH["lip_vo_them"] if SHELL["hinh"] != "hop_bo_tron" else 0.0)
    m, inf2 = mc_region(fn, L_lip)
    REGIONS.append({"ten": v["ten"], "truong": fn, "mesh": m, "day_quanh": thick_q, "ong": info, "o": inf2, "v": v})
    ENVS[v["ten"]] = m; ENVS0[v["ten"]] = None; loai[v["ten"]] = v["ten"]
    print("VUNG", v["ten"], "mat", 0 if m is None else len(m.faces), inf2, info, round(time.time() - t2, 1), flush=True)
def _hd_region_before():
    _t_hd_region = time.time(); HD_REGION = {}; _TIMING0 = dict(TG)
    for d in DS: d["D"], d["D0"] = d["D0"], d["D"]
    _rng_region0 = np.random.default_rng(ARG.seed * SH["hat_vung"][0] + SH["hat_vung"][1]); REGIONS0 = []
    for v in DEP_REGIONS:
        thick_q = None
        if v.get("quanh"): thick_q = float(_rng_region0.uniform(*v["day"])) if isinstance(v["day"], list) else v["day"]
        ong, r_tube, info = (build_tube(v, thick_q if thick_q is not None else 0.0) if v.get("ong_ngoai_vi") else (None, 0.0, None))
        truoc = list(REGIONS0)
        fn = (lambda X_, gi, v=v, ong=ong, r_tube=r_tube, thick_q=thick_q, truoc=truoc: region_field(v, X_, gi, ong, r_tube, thick_q, truoc))
        L_lip = 1.0 + (v["khuyet"]["cos"] if v.get("khuyet") else 0.0) + (SH["lip_vo_them"] if SHELL["hinh"] != "hop_bo_tron" else 0.0)
        m0, _ = mc_region(fn, L_lip); REGIONS0.append({"ten": v["ten"], "truong": fn, "mesh": m0, "v": v})
    for d in DS: d["D"], d["D0"] = d["D0"], d["D"]
    for V, V0 in zip(REGIONS, REGIONS0):
        m1, m0 = V["mesh"], V0["mesh"]; e = {"the_tich_truoc": None if m0 is None else float(m0.volume), "the_tich_sau": None if m1 is None else float(m1.volume)}
        if m0 is not None and m1 is not None:
            dep_type = np.dtype((np.void, 24)); a1 = np.ascontiguousarray(m1.vertices, np.float64).view(dep_type).ravel(); a0 = np.ascontiguousarray(m0.vertices, np.float64).view(dep_type).ravel()
            k1 = ~np.isin(a1, a0); k0 = ~np.isin(a0, a1)
            def _dist_clip(Q, m):
                if not len(Q): return np.zeros(0)
                lo_ = Q.min(0) - 1.0; hi_ = Q.max(0) + 1.0; fm = ((m.vertices >= lo_) & (m.vertices <= hi_)).all(1)[m.faces].any(1)
                if not fm.any(): return np.full(len(Q), 9.0)
                return np.sqrt(np.maximum(igl.point_mesh_squared_distance(np.asarray(Q, float), np.asarray(m.vertices, float), np.asarray(m.faces[fm], np.int64))[0], 0))
            d1 = _dist_clip(np.asarray(m1.vertices)[k1], m0); d0 = _dist_clip(np.asarray(m0.vertices)[k0], m1)
            e.update({"hd": [round(float(d1.max()) if len(d1) else 0.0, 4), round(float(d0.max()) if len(d0) else 0.0, 4)], "dinh_doi": [int(k1.sum()), int(k0.sum())], "so_dinh": [len(a1), len(a0)]})
        HD_REGION[V["ten"]] = e
    HD_REGION["_giay"] = round(time.time() - _t_hd_region, 1); TG.clear(); TG.update(_TIMING0); TG["hd_vung_truoc"] = HD_REGION["_giay"]; _t_prev[0] = time.time()
    print("HD_VUNG", json.dumps(HD_REGION, ensure_ascii=False), flush=True); return HD_REGION
HD_REGION = _hd_region_before() if ARG.hd_region_before else None

def mesh_box(inset, buoc):
    b = HALF_EXTENTS - inset; rr = FILLET_R - inset; core = b - rr; V_, F_ = [], []
    for ax in range(3):
        for sg in (-1.0, 1.0):
            o1, o2 = [k for k in range(3) if k != ax]; n1 = max(2, int(2 * b[o1] / buoc) + 1); n2 = max(2, int(2 * b[o2] / buoc) + 1)
            u, w_ = np.meshgrid(np.linspace(-b[o1], b[o1], n1), np.linspace(-b[o2], b[o2], n2), indexing="ij")
            P = np.zeros((n1, n2, 3)); P[..., ax] = sg * b[ax]; P[..., o1] = u; P[..., o2] = w_; P = P.reshape(-1, 3)
            cc = np.clip(P, -core, core); dv_ = P - cc; P = cc + rr * dv_ / np.maximum(np.linalg.norm(dv_, axis=1, keepdims=True), 1e-12)
            idx = np.arange(n1 * n2).reshape(n1, n2); q = np.stack([idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]], -1).reshape(-1, 4)
            f = np.concatenate([q[:, [0, 1, 2]], q[:, [0, 2, 3]]]); f = f if (sg > 0) == (ax != 1) else f[:, ::-1]
            F_.append(f + sum(len(x) for x in V_)); V_.append(P)
    m = trimesh.Trimesh(np.concatenate(V_), np.concatenate(F_), process=True); m.merge_vertices(); trimesh.repair.fix_normals(m); return m
if SHELL["hinh"] == "hop_bo_tron":
    for lp in SHELL_LAYERS:
        mo = mesh_box(lp["ngoai"], SH["buoc_vo"]); mi = mesh_box(lp["ngoai"] + lp["day"], SH["buoc_vo"]); mi.invert()
        ENVS[lp["ten"]] = trimesh.util.concatenate([mo, mi]); ENVS0[lp["ten"]] = ENVS[lp["ten"]]
else:
    axv = np.arange(GLO[0], GHI[0] + 1) * h; Xv = torch.stack(torch.meshgrid(T(axv), T(axv), T(axv), indexing="ij"), -1)
    with torch.no_grad(): fv = phi_vo(Xv.reshape(-1, 3)).reshape(Xv.shape[:3]).cpu().numpy().astype(np.float32)
    v_, fa_, _, _ = marching_cubes(np.pad(fv, 1, constant_values=1.0), 0.0); ENVS[SHELL_NAME] = trimesh.Trimesh((v_ - 1 + GLO) * h, fa_, process=True); ENVS0[SHELL_NAME] = ENVS[SHELL_NAME]
def luu(M_, ten):
    np.savez_compressed(f"{OUT}/{ten}", **{f"{k}__v": np.asarray(M_[k].vertices, np.float32) for k in M_ if M_[k] is not None},
                        **{f"{k}__f": np.asarray(M_[k].faces, np.int32) for k in M_ if M_[k] is not None})
T2 = ({}, {}, {}, [])
if ARG.tang2:
    T2 = build_tier2([(d["ten"], d["loai"], d["khuon"], d["t"].cpu().numpy(), d["R"].cpu().numpy(), d["S"], d["tam"]) for d in DS], ENVS)
    for k_, m_ in T2[0].items(): ENVS[k_] = m_; ENVS0[k_] = m_
tag("khac"); luu(ENVS, "mesh_vo_bao.npz"); luu(ENVS0, "mesh_vo_bao_truoc.npz"); tag("luu_npz")
if ARG.keep_before: os.link(f"{OUT}/mesh_vo_bao_truoc.npz", f"{OUT}/mesh_truoc_giu.npz")

def sd(Pt, m): return igl.signed_distance(np.asarray(Pt, float), np.asarray(m.vertices, float), np.asarray(m.faces, np.int64))[0]
def dist_shell(m):
    with torch.no_grad(): return -phi_vo(T(np.asarray(m.vertices))).cpu().numpy()
def sd_clipped(Pt, m, lo_, hi_, border=1.5):
    fm = ((m.vertices >= lo_ - border) & (m.vertices <= hi_ + border)).all(1)[m.faces].any(1)
    if not fm.any(): return np.full(len(Pt), 9.0)
    d = igl.signed_distance(np.asarray(Pt, float), np.asarray(m.vertices, float), np.asarray(m.faces[fm], np.int64))[0]
    return np.where(np.abs(d) < border - 0.5, d, np.abs(d))
def dist_pair(ma, mb):
    lo_ = np.maximum(ma.bounds[0], mb.bounds[0]) - 1.0; hi_ = np.minimum(ma.bounds[1], mb.bounds[1]) + 1.0
    if (lo_ > hi_).any(): return 9.0
    va = ma.vertices[((ma.vertices >= lo_) & (ma.vertices <= hi_)).all(1)]; vb = mb.vertices[((mb.vertices >= lo_) & (mb.vertices <= hi_)).all(1)]
    x = [sd_clipped(va, mb, lo_, hi_).min()] if len(va) else []; x += [sd_clipped(vb, ma, lo_, hi_).min()] if len(vb) else []
    return float(min(x)) if x else 9.0
do = []
def log_measure(lo_, a, b, can, src, d):
    do.append({"loai": lo_, "a": a, "b": b, "can": can, "do": None if d is None else round(d, 3), "dat": d is not None and bool(d >= can - SH["tol_do"]),
               "dat_khong_chong": d is not None and bool(d >= -SH["tol_do"]), "nguon": src})
for lo_, a, b, can, src in ([] if ARG.no_self_measure else desc):
    if lo_ == "giữ chỗ": continue
    if ENVS.get(a) is None or (b != SHELL_NAME and ENVS.get(b) is None): log_measure(lo_, a, b, can, src, None); continue
    if lo_ == "chứa": d = float(dist_shell(ENVS[a]).min()) if b == SHELL_NAME else float((-sd(ENVS[a].vertices, ENVS[b])).min())
    else: d = dist_pair(ENVS[a], ENVS[b])
    log_measure(lo_, a, b, can, src, d)
tag("do_hang_ran_igl")

for V in ([] if ARG.no_self_measure else REGIONS):
    v = V["v"]; m = V["mesh"]
    log_measure("chứa", v["ten"], SHELL_NAME, v["cach_vo"], v.get("nguon", ""), None if m is None else float(dist_shell(m).min()))
    subtracted_, exempt_, prior = subtracted_of(v, [x for x in REGIONS if x is not V and REGIONS.index(x) < REGIONS.index(V)])
    for q in subtracted_:
        if ENVS[bien[q]] is None or m is None: continue
        d = dist_pair(m, ENVS[bien[q]])
        if d < v["cach_bo_phan"] + 1.0: log_measure("rời", v["ten"], bien[q], v["cach_bo_phan"], v.get("nguon", ""), d)
    for pv in prior:
        if pv["mesh"] is not None and m is not None: log_measure("rời", v["ten"], pv["ten"], v["cach_bo_phan"], v.get("nguon", ""), dist_pair(m, pv["mesh"]))
def V_box2(inset):
    a_ = HALF_EXTENTS - inset - (FILLET_R - inset); rr = FILLET_R - inset
    return 8 * a_.prod() + 8 * (a_[0] * a_[1] + a_[1] * a_[2] + a_[0] * a_[2]) * rr + 2 * math.pi * a_.sum() * rr ** 2 + 4 / 3 * math.pi * rr ** 3
V_INTERIOR = V_box2(D_SHELL) if SHELL["hinh"] == "hop_bo_tron" else None
region_measures = {}
for V in REGIONS:
    v = V["v"]; m = V["mesh"]; e = {"so_mat": 0 if m is None else int(len(m.faces)), "so_khoi": so_khoi(m), "o": V["o"], "ong": V["ong"], "day_quanh": V["day_quanh"]}
    if m is not None:
        e["the_tich"] = float(m.volume); e["kin"] = bool(m.is_watertight)
        if V_INTERIOR: e["ti_le_the_tich"] = e["the_tich"] / V_INTERIOR
        if v.get("quanh") and ENVS.get(single_name(v["quanh"])) is not None and not ARG.no_self_measure:
            mq = ENVS[single_name(v["quanh"])]; bx = ((m.vertices >= mq.bounds[0] - 0.5) & (m.vertices <= mq.bounds[1] + 0.5)).all(1)
            dv = np.full(len(m.vertices), 9.0); dv[bx] = np.abs(sd(m.vertices[bx], mq)) if bx.any() else 9.0; near_ = (dv < SH["tol_cham"])[m.faces].all(1)
            e["dien_tich_cham_um2"] = float(m.area_faces[near_].sum())
    e["lien_khoi_can"] = v.get("lien_khoi"); e["ti_le_can"] = v.get("ti_le_the_tich"); region_measures[v["ten"]] = e
tag("do_vung_igl")

soft = {}
def dist_to(a, b_list):
    out = 9e9
    for b in b_list:
        if b == SHELL_NAME: out = min(out, float(dist_shell(ENVS[a]).min())); continue
        cand = sorted([q for q in range(NP) if DS[q]["loai"] == b and bien[q] != a and ENVS[bien[q]] is not None], key=lambda q: np.linalg.norm(ctr[bien[q]] - ctr[a]))
        for q in cand[:SH["gan_so_lang_gieng"]]: out = min(out, float(sd(ENVS[a].vertices, ENVS[bien[q]]).min()))
    return out
near_checks = []
for r in ([] if ARG.no_self_measure else REL.get("gan", []) + REL.get("gan_nho", [])):
    bs = r["b"] if isinstance(r["b"], list) else [r["b"]]
    for k in bien:
        if loai[k] != r["a"] or ENVS[k] is None: continue
        cond = dist_to(k, bs); near_checks.append({"a": k, "b": bs, "toi_da": r["toi_da"], "do": round(cond, 3), "dat": bool(cond <= r["toi_da"] + SH["tol_do"]), "nguon": r.get("nguon", "")})
huong_do = []
for r in ([] if ARG.no_self_measure else REL.get("huong", [])):
    for q in range(NP):
        if DS[q]["loai"] != r["a"]: continue
        with torch.no_grad():
            cs = float((DS[q]["R"][:, 2] * shell_normal(DS[q]["t"][None])[0]).sum().abs())
        g_ = math.degrees(math.acos(min(1.0, cs))); huong_do.append({"a": bien[q], "goc_do": round(g_, 2), "dat": bool(g_ <= r["lech_toi_da_do"]), "nguon": r.get("nguon", "")})
tag("do_gan_huong")

rule_stats = {}
def gop(src, dat):
    for m_ in str(src).replace("(", " ").replace(")", " ").replace("+", " ").replace(",", " ").replace("/", " ").split():
        if any(ch.isdigit() for ch in m_) or "." in m_:
            e = rule_stats.setdefault(m_, {"dat": 0, "truot": 0}); e["dat" if dat else "truot"] += 1
for x in do: gop(x["nguon"], x["dat"])
for x in near_checks: gop(x["nguon"], x["dat"])
for x in huong_do: gop(x["nguon"], x["dat"])
for V in REGIONS:
    v = V["v"]; e = region_measures[v["ten"]]
    for key, ok in (("nguon_ti_le", e.get("ti_le_the_tich") is not None and v.get("ti_le_the_tich") and v["ti_le_the_tich"][0] <= e["ti_le_the_tich"] <= v["ti_le_the_tich"][1]),
                    ("nguon_lien_khoi", (not v.get("lien_khoi")) or e["so_khoi"] == 1),
                    ("nguon_cham", (v.get("cham_toi_thieu_um2") is None) or e.get("dien_tich_cham_um2", 0.0) >= v["cham_toi_thieu_um2"])):
        if v.get(key): gop(v[key], bool(ok))
json.dump({"seed": ARG.seed, "luat": rule_stats, "ghi_chu": "bộ dựng tự đo trên mesh; chấm cuối bằng bộ kiểm độc lập"}, open(f"{OUT}/trang_thai_luat.json", "w"), ensure_ascii=False, indent=1)
tu_the = {d["ten"]: {"khuon": d["khuon"], "t": d["t"].cpu().numpy().round(7).tolist(), "s": round(d["S"], 7), "R": d["R"].cpu().numpy().round(9).tolist()} for d in DS}
CONN_EXEMPT = set(REL.get("lien_khoi_mien", []))
kq = {"ban": "botri_chung_v123u5/cuc_bo", "ban_v123": V123, "ban_v121": V121, "ban_e3": E3_REPORT,
      "ban_u5b": {"hd_truoc_sau": HD_BEFORE_AFTER, "hd_vung_truoc": HD_REGION, "bo_phan_cham": sorted(k for k, v in TOUCHED.items() if v), "igl_phu": IGL_REPORT, "giu_truoc": ARG.keep_before, "md5_nguon": "8bd6442e"}, "dac_ta": ARG.dac_ta, "phien_ban_dac_ta": SPEC.get("phien_ban"), "seed": ARG.seed, "cach": ARG.method, "thu_vien": ARG.thu_vien, "khoi_tao": ARG.khoi_tao,
      "so_luong": {l: COUNT[l] for l in LARGE_TYPES + SMALL_TYPES}, "khong_chieu": ARG.no_project, "luoi": GRID, "luoi_day_du": ARG.full_grid,
      "trong_so": ARG.trong_so, "h1": h, "beta": BETA, "beta_V": BV, "K": ARG.K, "so_luat": len(do), "dat": sum(x["dat"] for x in do), "dat_khong_chong": sum(x["dat_khong_chong"] for x in do),
      "lop_vo": SHELL_LAYERS if SHELL["hinh"] == "hop_bo_tron" else None,
      "diem_vi_pham_ban_dau": n_vp, "diem_chieu_theo_luot": n_passes, "diem_vi_pham_con_lai": n_viol_left, "diem_khong_kha_thi_truoc_chieu": infeasible,
      "giay_bo_tri": round(t_layout, 1), "giay_chieu": round(t_chieu, 1), "giay_tong": round(time.time() - t00, 1),
      "bo_nho_gb": round(torch.cuda.max_memory_allocated() / 2 ** 30, 2), "phat_cung_truoc_chieu": penalty_before, "bao_cao_bo_tri": bao, "do": do, "gan": near_checks, "huong": huong_do,
      "vung_phu_thuoc": region_measures, "the_tich_truoc_sau": vol, "b0": b0, "doi_mat_um": doi,
      "duoi_luoi": [k for k in bien if 2 * co[k] < SH["duoi_luoi_h"] * h], "mat_bo_phan": [k for k in bien if vol[k][1] <= SH["mat_bo_phan_o"] * h ** 3],
      "con_lai_duoi_50pt": [k for k in bien if vol[k][1] < SH["con_lai_ti_le"] * vol[k][0]],
      "vo_manh": [k for k in bien if b0[k] > 1 and loai[k] not in CONN_EXEMPT], "b0_truoc": b0t, "iou_truoc_sau": iou,
      "loai": {**{k: loai[k] for k in bien}, **T2[1]}, "tu_the": tu_the, "cha": T2[2], "tang2": T2[3],
      "ban_v12": {"chieu": ARG.chieu, "bien_mang_he_so": COEF_M, "L_M": L_M, "beta": BETA, "beta_M": DEL_M, "tang2": ARG.tang2, "khong_tu_do": ARG.no_self_measure},
      "kha_thi": infeasible == 0, "thong_ke_chieu": project_summary() if ARG.chieu == "kkt" else None, "con_vp_max_um": viol_left_max, "kiem_chieu": CHECK_PROJECT, "thoi_gian_buoc_giay": TG, "quy_uoc_mesh": "lớp vỏ = hai mặt (ngoài + trong đảo chiều); vùng phụ thuộc = mesh kín"}
tag("khac"); kq["thoi_gian_buoc_giay"] = TG; json.dump(kq, open(f"{OUT}/thong_tin.json", "w"), ensure_ascii=False, indent=1); print("THOI_GIAN", TG, flush=True)
vv = {k: (round(e.get("ti_le_the_tich", -1), 3), e["so_khoi"]) for k, e in region_measures.items()}
print("V12 kha_thi", infeasible == 0, "khong_kha_thi", infeasible, "kiem_chieu", CHECK_PROJECT, "thong_ke", json.dumps(kq["thong_ke_chieu"], ensure_ascii=False), "giay_dat", bao.get("giay_dat"), flush=True)
print(f"XONG_BOTRI {ARG.method}/{ARG.khoi_tao} cuc_bo dat {kq['dat']}/{kq['so_luat']} con_vp {n_viol_left} kkt {infeasible} vung {vv} "
      f"gan {sum(x['dat'] for x in near_checks)}/{len(near_checks)} huong {sum(x['dat'] for x in huong_do)}/{len(huong_do)} t {kq['giay_bo_tri']}+{kq['giay_chieu']}s total {kq['giay_tong']} gb {kq['bo_nho_gb']}", flush=True)
