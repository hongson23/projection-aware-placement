import json, sys, os, time, math, numpy as np
import igl, trimesh
from scipy import fft as sfft
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot

ROOT = 'bo_dung_chung/tang_dg/bs1208/'
SPEC = json.load(open(os.environ.get('E7L_SPEC', 'bo_dung_chung/e7mini/dac_ta_e7l.json')))
SHELL = SPEC['vo']; HALF_EXTENTS = np.array(SHELL['nua_canh']); PENALTY_THR = SHELL['ngan_con']
T_KHE = 0.3

def sd_box(P, c, b):
    q = np.abs(P - np.asarray(c)) - np.asarray(b)
    return np.linalg.norm(np.maximum(q, 0), axis=-1) + np.minimum(q.max(-1), 0)
def sd_cylinder(P, c, r, z0, z1):
    d1 = np.linalg.norm(P[..., :2] - np.asarray(c[:2]), axis=-1) - r
    d2 = np.abs(P[..., 2] - (z0 + z1) / 2) - (z1 - z0) / 2
    return np.minimum(np.maximum(d1, d2), 0) + np.linalg.norm(np.stack([np.maximum(d1, 0), np.maximum(d2, 0)], -1), axis=-1)
def phi_vo(P):
    f = sd_box(P, [0, 0, 0], HALF_EXTENTS)
    for g in SHELL['gan']: f = np.maximum(f, -sd_box(P, g['tam'], g['nua']) - g.get('bot_khe', 0.0))
    for t in SHELL['tru']: f = np.maximum(f, -sd_cylinder(P, t['tam'], t['r'], t['z'][0], t['z'][1]))
    return f
CAV_LO = np.array([[cmpt['khoang'][i][0] for i in range(3)] for cmpt in PENALTY_THR]); CAV_HI = np.array([[cmpt['khoang'][i][1] for i in range(3)] for cmpt in PENALTY_THR])
OLO = np.array([[cmpt['ngoai'][i][0] for i in range(3)] for cmpt in PENALTY_THR]); OHI = np.array([[cmpt['ngoai'][i][1] for i in range(3)] for cmpt in PENALTY_THR])
def mien(P):
    m = np.zeros(P.shape[:-1], int)
    outside_any = np.zeros(P.shape[:-1], bool)
    for k in range(len(PENALTY_THR)):
        ink = np.all((P >= CAV_LO[k]) & (P <= CAV_HI[k]), -1); m[ink] = k + 1
        outside_any |= np.all((P >= OLO[k]) & (P <= OHI[k]), -1)
    m[outside_any & (m == 0)] = -1
    return m

H = 0.05
DL = 0.025
LAD = np.arange(-2, 25)

class Canh:
    def __init__(s, q, pad):
        if q >= 1: lo, hi = CAV_LO[q - 1], CAV_HI[q - 1]
        else: lo, hi = -HALF_EXTENTS, HALF_EXTENTS
        s.lo = lo - H; s.shape = tuple(np.ceil((hi - lo + 2 * H) / H).astype(int) + 1)
        idx = np.indices(s.shape).reshape(3, -1).T
        P = s.lo + idx * H
        ph = phi_vo(P); mm = mien(P)
        s.ph = ph.reshape(s.shape); s.ok = (mm == q).reshape(s.shape)
        s.FB = {}
        for i in LAD:
            B = ~(s.ok & (s.ph <= -T_KHE + i * DL))
            s.FB[i] = sfft.rfftn(B.astype(np.float32), workers=1)
        s.r_ball = float((-(s.ph[s.ok]) - T_KHE).max())
        s.vol_omega = float((s.ok & (s.ph <= -T_KHE)).sum() * H ** 3)

class ChiTiet:
    def __init__(s, V, F):
        s.V = V.astype(np.float64); s.F = F.astype(np.int64)
        lo, hi = s.V.min(0), s.V.max(0); s.c = (lo + hi) / 2; s.V0 = s.V - s.c
        s.rmax = float(np.linalg.norm(s.V0, axis=1).max())
        g = 0.025; s.g = g
        s.glo = s.V0.min(0) - 3 * g; n = np.ceil((s.V0.max(0) + 3 * g - s.glo) / g).astype(int) + 1
        idx = np.indices(n).reshape(3, -1).T; P = s.glo + idx * g
        S, _, _ = igl.signed_distance(P, s.V0, s.F)[:3]
        s.sdf = S.reshape(n); s.n = n
        s.r_in = float(-s.sdf.min())
        s.vol = float(trimesh.Trimesh(s.V, s.F, process=False).volume)

        s.pts = np.concatenate([s.V0, s.V0[s.F].mean(1), P[S < 0]])
    def sdf_at(s, Q):
        ii = (Q - s.glo) / s.g
        return map_coordinates(s.sdf, ii.T, order=1, mode='constant', cval=1e3)
    def rotated_grid(s, R, cong):
        m = int(math.ceil((s.rmax + H) / H)); ax = np.arange(-m, m + 1) * H
        Q = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1).reshape(-1, 3)
        d = s.sdf_at(Q @ R)
        return d.reshape(2 * m + 1, 2 * m + 1, 2 * m + 1), m

def vua(ct, cn, R, cong):
    d, m = ct.rotated_grid(R, 0)
    P = d <= cong
    nz = np.nonzero(P)
    if nz[0].size == 0: return None, None
    s0 = np.array([a.min() for a in nz]); s1 = np.array([a.max() for a in nz]) + 1
    P = P[s0[0]:s1[0], s0[1]:s1[1], s0[2]:s1[2]].astype(np.float32)
    nv = [cn.shape[i] - P.shape[i] + 1 for i in range(3)]
    if min(nv) <= 0: return None, None
    FP = np.conj(sfft.rfftn(P, s=cn.shape, workers=1))
    def feasible(i):
        c = sfft.irfftn(cn.FB[i] * FP, s=cn.shape, workers=1)[:nv[0], :nv[1], :nv[2]]
        j = np.unravel_index(np.argmin(c), c.shape); return c[j] < 0.5, j
    lo, hi = 0, len(LAD) - 1
    if not feasible(LAD[hi])[0]: return None, None
    while lo < hi:
        mid = (lo + hi) // 2
        if feasible(LAD[mid])[0]: hi = mid
        else: lo = mid + 1
    ok, j = feasible(LAD[lo])
    t = cn.lo + (np.array(j) + m - s0) * H
    return int(LAD[lo]), t

def penetration(ct, q, R, t):
    X = ct.pts @ R.T + t
    pen = (phi_vo(X) + T_KHE).max() * 10
    sai = int((mien(X) != q).sum())
    return float(pen), sai

def refine(ct, q, R, t):
    Xs = ct.pts[::max(1, len(ct.pts) // 6000)]
    def f(x):
        RR = Rot.from_rotvec(x[:3]).as_matrix() @ R; X = Xs @ RR.T + t + x[3:]
        v = phi_vo(X) + T_KHE; mm = mien(X)
        v = np.where(mm == q, v, np.maximum(v, 0.05))
        return np.log(np.exp(200 * v).sum()) / 200
    r = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 1500, 'xatol': 1e-4, 'fatol': 1e-6})
    RR = Rot.from_rotvec(r.x[:3]).as_matrix() @ R; tt = t + r.x[3:]
    return RR, tt

def phu(nrot, seed=0):
    Rs = Rot.random(nrot, random_state=seed)
    pr = Rot.random(20000, random_state=seed + 99).as_quat(); qq = Rs.as_quat()
    th = []
    for a in range(0, len(pr), 2000):
        d = np.abs(pr[a:a + 2000] @ qq.T).max(1); th.append(2 * np.arccos(np.clip(d, -1, 1)))
    th = np.concatenate(th)
    return Rs.as_matrix(), float(th.max()), float(np.percentile(th, 99))

NPROC = int(os.environ.get('NPROC', '6')); NTOP = int(os.environ.get('NTOP', '24'))
G_CT = G_CN = None
def _run_chunk(a):
    Rs, idx = a; out = []
    for ir in idx:
        i_in, _ = vua(G_CT, G_CN, Rs[ir], 0.0)
        out.append(1e9 if i_in is None else i_in)
    return out

def danh_gia(ct, cn, q, Rs, thmax, th99, ntop):
    cong = H * math.sqrt(3) / 2
    globals()['G_CT'] = ct; globals()['G_CN'] = cn
    import multiprocessing as mp
    chunks = np.array_split(np.arange(len(Rs)), NPROC * 4)
    with mp.get_context('fork').Pool(NPROC) as pool:
        parts = pool.map(_run_chunk, [(Rs, c) for c in chunks])
    lst_in = np.array([x for p in parts for x in p]); best_in = lst_in.min()
    top = np.argsort(lst_in, kind='stable')[:ntop]
    cand = []
    for ir in top:
        i_d, t = vua(ct, cn, Rs[ir], cong)
        if t is None: continue
        pen0, wrong0 = penetration(ct, q, Rs[ir], t)
        RR, tt = refine(ct, q, Rs[ir], t)
        pen1, wrong1 = penetration(ct, q, RR, tt)
        cand.append(dict(ir=int(ir), i_in=int(lst_in[ir]), i_dil=i_d, pen_luoi=pen0, sai_luoi=wrong0, pen_tc=pen1, sai_tc=wrong1, R=RR.tolist(), t=tt.tolist()))
    ub = min([c['pen_tc'] for c in cand if c['sai_tc'] == 0] + [c['pen_luoi'] for c in cand if c['sai_luoi'] == 0] + [1e9])
    return dict(nrot=len(Rs), theta_phu_max_rad=thmax, theta_phu_p99_rad=th99, d_in_min_mm=float(best_in * DL * 10),
                ti_le_xoay_d_le_0=float((lst_in <= 0).mean()), pen_tot_nhat_mm=ub,
                lb_mm_thmax=float(((best_in - 1) * DL - cong - ct.rmax * thmax) * 10),
                lb_mm_th99=float(((best_in - 1) * DL - cong - ct.rmax * th99) * 10),
                lb_mm_neu_xoay_du=float(((best_in - 1) * DL - cong) * 10), ung_vien=sorted(cand, key=lambda c: c['pen_tc'])[:5])

if __name__ == '__main__':
    viec = json.load(open(sys.argv[1])); out = sys.argv[2]
    levels = [int(x) for x in sys.argv[3].split(',')]; ntops = [int(x) for x in os.environ.get('NTOPS', '6,16,40').split(',')]
    PH = {n: phu(n, seed=n) for n in levels}
    scene_cache = {}; kq = {}
    if os.path.exists(out): kq = json.load(open(out))
    for v in viec:
        key = '%s|%s|%d' % (v['seed'], v['ct'], v['q'])
        if key in kq: continue
        t0 = time.time()
        z = np.load(ROOT + 'vomay/kq/vm_pa_%s/mesh_vo_bao_truoc.npz' % v['seed'])
        ct = ChiTiet(z[v['ct'] + '__v'], z[v['ct'] + '__f'])
        if v['q'] not in scene_cache: scene_cache[v['q']] = Canh(v['q'], pad=0.0)
        cn = scene_cache[v['q']]
        r = dict(v, rmax_mm=ct.rmax * 10, r_in_ct_mm=ct.r_in * 10, r_cau_mien_mm=cn.r_ball * 10, vol_ct_cm3=ct.vol,
                 vol_omega_mien_cm3=cn.vol_omega, cac_muc=[])
        for n, nt in zip(levels, ntops):
            Rs, thmax, th99 = PH[n]
            m = danh_gia(ct, cn, v['q'], Rs, thmax, th99, nt); r['cac_muc'].append(m)
            print(key, 'nrot %d UB %.2f d_in_min %.2f LB(full rot) %.2f (%.0fs)' % (n, m['pen_tot_nhat_mm'], m['d_in_min_mm'], m['lb_mm_neu_xoay_du'], time.time() - t0), flush=True)
            if m['pen_tot_nhat_mm'] <= 0: break
        r['pen_tot_nhat_mm'] = min(m['pen_tot_nhat_mm'] for m in r['cac_muc']); r['giay'] = time.time() - t0
        kq[key] = r
        json.dump(kq, open(out, 'w'), indent=1)
