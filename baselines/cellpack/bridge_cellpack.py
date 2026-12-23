"""cau_noi_v122.py — cellPACK ↔ v12.2 builder bridge (18/11/2026; derived from cau_noi_v12b.py, md5 of cau_noi_v12b recorded in CAU_NOI_GOC).
Does NOT modify botri_chung_v122.py (md5 8abb7b1c… checked before running). Compared with cau_noi_v12b.py the ONLY changes are:
  (1) v12.2 builder (md5, default path, label 'ban');
  (2) pinning the membrane SDF file of the main animal-cell run (sdf_75005fbc7d88018f.npz, md5 ee14b688…): hash key + file + md5 are checked BEFORE running
      part A (so the builder never rebuilds the SDF), and re-checked after part A (builder's V121);
  (3) extra output fields: V121 (sdf_tep, sdf_md5, adam_lr…), beta, beta_M, L_M, bridge md5, spec md5, h_luoi_ngan.
The A/L/C cut, block L, sphere tree, compartment mesh construction, import and selection: kept verbatim from cau_noi_v12b.py.
Run with cwd = ch3_tebao_dep (relative paths of builder, spec, templates, SDF as in the main run).

Method: read the frozen builder source verbatim, cut it at three fixed text markers, and execute:
  part A  = start of file → before 't_dat0 = …' (spec, templates, atlas, counts, initialization, warm-up)   — verbatim
  part L  = the 'large parts, rejection' block of the rejection arm (lam_lai_nhom loop)                 — verbatim
  part C  = from '_, lon, nh, k_chon, pl, pn = tot' → end of file (PROJECT, mesh, thong_tin.json)        — verbatim
Only the middle part (placement loop over K configurations) is replaced by the code here.

Two modes (same --seed, same builder arguments after '--'):
  xuat : A → khoi_tao(0) (templates, sizes, initialization SHARED by all arms at k = 0) → L (large parts placed by rejection, as in the rejection arm)
         → write cellPACK input: container shell mesh (membrane inset by T_mang + β_M − a), forbidden region (ER ∪ centrosome ∪ Golgi dilated by S + β − a),
         nuclear interior for nucleoli (nucleus inset by T_nhancon + β − a_nc), sphere tree enclosing each small part / nucleolus (sampled size, dilated by a).
  nhap : A → khoi_tao(0) → L (same random numbers ⇒ same result) → assign cellPACK poses to small parts + nucleoli, drop parts
         cellPACK could not place → phat_day_du → C (PROJECT + mesh + thong_tin.json) → add a 'cellpack' block and tu_the entries
         {khuon, s, t: null, khong_dat: true} for unplaced parts.
--device cpu: only for test runs on CPU (replaces DEV = "cuda" in the in-memory copy, stubs the torch.cuda functions); real runs use cuda.

Usage: python bridge_cellpack.py xuat|chon|nhap --thu_muc D [--results_cp tu_the_cp.json] [--device cpu|cuda] -- <arguments of parpack/builder_n1_v122e3.py>
"""
import argparse, hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("che_do", choices=["xuat", "chon", "nhap"]); ap.add_argument("--thu_muc", required=True)
ap.add_argument("--results_cp", default=None); ap.add_argument("--k", type=int, default=0, help="configuration k (template, size, initialization shared with configuration k of every arm)"); ap.add_argument("--device", default="cuda", choices=["cpu", "cuda"])
ap.add_argument("--builder", default="bo_dung_chung/ma3/builder_n1_v122e3.py"); ap.add_argument("--giay_dat", type=float, default=None, help="nhap: total placement time (Σ_k) summed by the coordinator")
ap.add_argument("--h_cmpt_grid", type=float, default=0.25, help="grid step (µm) for building compartment meshes for cellPACK")
ap.add_argument("--tree_area", type=int, default=4000, help="number of surface points for the greedy step (the patch step + check use ALL surface points and interior points)")
ap.add_argument("--delta_tree", type=float, default=0.05, help="spheres bulge out of the template surface by ≤ delta (template units)")
if "--" not in sys.argv: sys.exit("need '--' before the builder arguments")
_i = sys.argv.index("--"); A_ = ap.parse_args(sys.argv[1:_i]); ARGV_BUILDER = sys.argv[_i + 1:]
MD5_FROZEN = "185e6dca70e584c9e0cfa2b1fee079b2"
BRIDGE_ORIG = "cau_noi_v12b.py"
SDF_KEY = "75005fbc7d88018f"; SDF_FILE = "bo_dung_chung/v121/sdf_mang/sdf_75005fbc7d88018f.npz"; SDF_MD5 = "ee14b688e6225311735c3ebfbeecc902"
LABEL = "cau_noi_cp_e3"
MD5_BRIDGE = hashlib.md5(open(os.path.abspath(__file__), "rb").read()).hexdigest()
src = open(A_.builder, encoding="utf-8").read()
m5 = hashlib.md5(src.encode("utf-8")).hexdigest()
if m5 != MD5_FROZEN: sys.exit(f"builder md5 {m5} ≠ {MD5_FROZEN}: stopping")
ANCHOR_A = 't_place0 = time.time(); t_full = 0.0\n'
ANCHOR_C = '_, lon, nh, k_chon, pl, pn = tot; HT = {b.loai: b for b in lon if b.loai in DON}\n'
ANCHOR_L0 = '        if ARG.method == "ngau_nhien":\n'
ANCHOR_L1 = '        reject_small(nh, lon, g, bao)\n'
for m_ in (ANCHOR_A, ANCHOR_C, ANCHOR_L0, ANCHOR_L1): assert src.count(m_) == 1, m_[:40]

def _check_sdf_first():
    """Pin the membrane SDF BEFORE part A: recompute the hash key as builder v12.2 does (line _key) from spec + N1; require key = SDF_KHOA, file present,
    file md5 = SDF_MD5. Otherwise the builder would build a new SDF (expensive) => stop immediately."""
    ap0 = argparse.ArgumentParser(add_help=False); ap0.add_argument("--dac_ta", default="dac_ta/dong_vat_botri2.json"); ap0.add_argument("--N1", type=int, default=128)
    a0, _ = ap0.parse_known_args(ARGV_BUILDER)
    SPEC0 = json.load(open(a0.dac_ta)); PARAMS = {**SPEC0["tham_so_khong_thuoc_luat"], **SPEC0.get("tham_so_so_hoc", {})}
    def resolve(x):
        if isinstance(x, str) and x.startswith("@"):
            ten, _, sub_idx = x[1:].partition("#"); v = resolve(PARAMS[ten]["gia_tri"]); return v[int(sub_idx)] if sub_idx else v
        if isinstance(x, list): return [resolve(v) for v in x]
        if isinstance(x, dict): return {k: resolve(v) for k, v in x.items()}
        return x
    SHELL = resolve(SPEC0["vo"]); assert SHELL["hinh"] == "cau_nhieu", "the v12.2 bridge is only for animal cells (shell cau_nhieu)"
    HMC = 0.04; ext = SHELL["ban_kinh"] + SHELL["nhieu"]["bien_do"] * SHELL["nhieu"]["so_song"] / SHELL["nhieu"]["chia"] + 3 * HMC
    key = hashlib.md5(json.dumps({"vo": SHELL, "A": SHELL["nua_hop"], "N1": a0.N1, "HMC": HMC, "ext": ext, "ma": "v121a"}, sort_keys=True).encode()).hexdigest()[:16]
    if key != SDF_KEY: sys.exit(f"membrane SDF key {key} ≠ {SDF_KEY} (spec/N1 differs from main run): stopping")
    trial = os.environ.get("SDF_MANG_THU_MUC", "bo_dung_chung/v121/sdf_mang"); tep = f"{trial}/sdf_{key}.npz"
    if os.path.normpath(tep) != os.path.normpath(SDF_FILE): sys.exit(f"SDF file {tep} ≠ {SDF_FILE}: run with cwd = ch3_tebao_dep, without setting SDF_MANG_THU_MUC")
    if not os.path.isfile(tep): sys.exit(f"missing {tep} (wrong cwd?): stopping, do NOT let the builder rebuild the SDF")
    m = hashlib.md5(open(tep, "rb").read()).hexdigest()
    if m != SDF_MD5: sys.exit(f"SDF md5 {m} ≠ {SDF_MD5}: stopping")
    return {"dac_ta": a0.dac_ta, "md5_dac_ta": hashlib.md5(open(a0.dac_ta, "rb").read()).hexdigest(), "N1": a0.N1, "sdf_khoa": key}

PRECHECK = _check_sdf_first()
pA = src[:src.index(ANCHOR_A)]; pC = src[src.index(ANCHOR_C):]
pL = src[src.index(ANCHOR_L0) + len(ANCHOR_L0):src.index(ANCHOR_L1)]
pL = "\n".join(l[12:] if l.startswith(" " * 12) else l for l in pL.splitlines()) + "\n"
import torch
if A_.device == "cpu":
    assert pA.count('DEV = "cuda"') == 1; pA = pA.replace('DEV = "cuda"', 'DEV = "cpu"', 1)
    torch.cuda.synchronize = lambda *a, **k: None; torch.cuda.max_memory_allocated = lambda *a, **k: 0
    torch.cuda.get_rng_state = lambda *a, **k: torch.get_rng_state(); torch.cuda.set_rng_state = lambda *a, **k: None
os.makedirs(A_.thu_muc, exist_ok=True)
sys.argv = [A_.builder] + ARGV_BUILDER
if "--method" not in ARGV_BUILDER: sys.argv += ["--method", "ngau_nhien"]
NS = {"__name__": "__bo_dung__", "__file__": os.path.abspath(A_.builder)}
exec(compile(pA, A_.builder + "#A", "exec"), NS)
assert NS["ARG"].method == "ngau_nhien", "the bridge only uses --method ngau_nhien (large-part block of rejection sampling)"
assert NS["ARG"].eval_fixed_from_start and not NS["ARG"].pose_from, "cau_noi_cp_e3: --eval_fixed_from_start is required (fixed builder, as in N1)"
assert not NS["CUCBO"], "the bridge only supports a full grid (animal cell)"
V121 = NS["V121"]; assert V121.get("sdf_tep") == SDF_FILE and V121.get("sdf_md5") == SDF_MD5, ("SDF màng của phần A lệch lượt chính", V121.get("sdf_tep"), V121.get("sdf_md5"))
assert NS["L_M"] == 1.0, "v12.2: L_M must be = 1 (exact SDF)"
exec(compile(f"lon, nh, g = khoi_tao({int(A_.k)}); HT = {{b.loai: b for b in lon if b.loai in DON}}\n", "cau_noi#k", "exec"), NS)
_tL = time.time(); exec(compile(pL, A_.builder + "#L", "exec"), NS); L_SEC = time.time() - _tL
import numpy as np
F64 = torch.float64; DEV = NS["DEV"]; T = NS["T"]
lon, nh = NS["lon"], NS["nh"]; SH = NS["SH"]; DEL = NS["DEL"]; DEL_M = NS["DEL_M"]
CHUA = NS["CHUA"]; T_NHO = NS["T_NHO"]; S_NN = NS["S_NN"]; S_NL = NS["S_NL"]; S_CN = NS["S_CN"]; FORBID = NS["CAM_NHO"]
KCL_NN = NS["KCL_NN"]; KCL_LON = NS["KCL_LON"]

S_SMALL = max([S_NN] + list(KCL_NN.values())); a_nho = (S_SMALL + DEL) / 2
L_NUCLEOLUS = [b for b in lon if b.loai == "nhan_con"]
a_nucleolus = (KCL_LON.get("nhan_con", 0.0) + DEL) / 2

TH = {"a_nho": a_nho, "a_nhan_con": a_nucleolus, "beta": DEL, "beta_M": DEL_M, "L_M": NS["L_M"], "S_nho_chung": S_SMALL,
      "muc_vo_luat": -(CHUA["ti_the"]["t"] + DEL_M), "muc_cam_luat": S_CN + DEL, "muc_doi_tac_lon_luat": S_NL + DEL,
      "muc_long_nhan_luat": -(CHUA["nhan_con"]["t"] + DEL), "doi_vo_um": +a_nho, "doi_cam_um": -a_nho, "doi_long_nhan_um": +a_nucleolus}
assert CHUA["ti_the"]["t"] == CHUA["lysosome"]["t"] == T_NHO

def sphere_tree(tid, delta, n_mat):
    """2-level sphere tree covering template tid (unit frame): level 1 = bounding sphere at the original center; level 2 = spheres centered at atlas nodes inside the template, radius
    |φ(c)| + delta, chosen greedily from candidates, then PATCHED: uncovered surface/interior points get a sphere at the nearest interior node (always covered since
    the distance to the nearest node ≤ half the cell diagonal = 0,043 < delta). Every sphere ⊂ template ⊕ B_delta. Coverage is checked on EVERY surface point (MATS)
    and every interior point (TRONGS) used by the builder."""
    from scipy.spatial import cKDTree
    grid = NS["KHUON"][NS["TEN_K"][tid]]["grid"][0, 0].permute(2, 1, 0).double().cpu().numpy()
    G = NS["G"]; GB = NS["GB"]; ax = np.linspace(-GB, GB, G); hg = ax[1] - ax[0]
    assert delta > hg * math.sqrt(3) / 2 + 1e-9, "delta must be > half the atlas cell diagonal"
    P = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3); f = grid.reshape(-1)
    cand_all = np.nonzero(f < 0)[0]; rng = np.random.default_rng(12345)
    cand = cand_all if len(cand_all) <= 3000 else np.unique(np.concatenate([cand_all[np.argsort(f[cand_all])[:200]], rng.choice(cand_all, 2800, replace=False)]))
    samples_all = np.concatenate([NS["MATS"][tid].cpu().numpy(), NS["TRONGS"][tid].cpu().numpy()])
    mat = samples_all[rng.permutation(len(samples_all))[:n_mat]] if n_mat < len(samples_all) else samples_all
    C = P[cand]; rC = -f[cand] + delta
    tr = cKDTree(mat); phu = [np.array(tr.query_ball_point(C[j], rC[j]), int) for j in range(len(C))]
    con = np.ones(len(mat), bool); chon = []
    while con.any():
        gain = np.array([con[p].sum() if len(p) else 0 for p in phu]); j = int(gain.argmax())
        if gain[j] == 0: break
        chon.append(j); con[phu[j]] = False
    tam = list(C[chon]); r = list(rC[chon])
    def covers(Q):
        d = np.full(len(Q), np.inf)
        for c_, r_ in zip(tam, r): d = np.minimum(d, np.linalg.norm(Q - c_, axis=1) - r_)
        return d > 0
    tri = cKDTree(P[cand_all]); n_collide = 0
    for _ in range(50):
        cov_ = covers(samples_all)
        if not cov_.any(): break
        _, ii = tri.query(samples_all[cov_]); ii = np.unique(ii)
        for q_ in ii: tam.append(P[cand_all[q_]]); r.append(-f[cand_all[q_]] + delta); n_collide += 1
    tam = np.array(tam); r = np.array(r); remaining = int(covers(samples_all).sum())
    assert remaining == 0, f"sphere tree {NS['TEN_K'][tid]} remaining {remaining} points not covered"
    R0 = float((np.linalg.norm(tam, axis=1) + r).max())
    return {"tam": tam.tolist(), "r": r.tolist(), "R0": R0, "so_cau": len(r), "so_cau_va": n_collide, "so_diem_kiem_phu": int(len(samples_all)), "phu_ti_le": 1.0}

def mesh_from_field(f, lo, hi, h, muc, doi, ten):
    """(1) mesh M = level set {f = muc} of the field (the builder's rule level); (2) TRUE SDF to M (igl, sign by winding number) on the same grid;
    (3) final mesh = {sdf_M = doi} (doi > 0: dilate by a µm; doi < 0: erode by a µm). Keeps all components; requires a watertight mesh."""
    from skimage.measure import marching_cubes
    import trimesh, igl
    ax = [np.arange(lo[i], hi[i] + h / 2, h) for i in range(3)]; sh = [len(a) for a in ax]
    Q = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3); vals = np.empty(len(Q))
    with torch.no_grad():
        for a0 in range(0, len(Q), 500000): vals[a0:a0 + 500000] = f(T(Q[a0:a0 + 500000])).cpu().numpy()
    def mc(V):
        v, fa, _, _ = marching_cubes(np.pad(V.reshape(sh), 1, constant_values=1.0).astype(np.float32), 0.0)
        m = trimesh.Trimesh((v - 1) * h + np.array(lo), fa, process=True)
        if m.volume < 0: m.invert()
        return m
    M = mc(vals - muc); assert M.is_watertight, f"{ten}: rule-level mesh is not watertight"
    sd = igl.signed_distance(Q, np.asarray(M.vertices, float), np.asarray(M.faces, np.int64), sign_type=igl.SIGNED_DISTANCE_TYPE_FAST_WINDING_NUMBER)[0]
    m = mc(sd - doi); kin = bool(m.is_watertight); assert kin, f"{ten}: compartment mesh is not watertight"
    m.export(os.path.join(A_.thu_muc, ten + ".obj"))
    return {"tep": ten + ".obj", "so_dinh": int(len(m.vertices)), "kin": kin, "the_tich_um3": float(m.volume), "so_thanh_phan": len(m.split(only_watertight=False)),
            "the_tich_muc_luat_um3": float(M.volume), "doi_um": doi}

if A_.che_do == "xuat":
    t0 = time.time(); HT = NS["HT"]
    Av = NS["A"]; lo = [-Av] * 3; hi = [Av] * 3; h = A_.h_cmpt_grid
    out = {"ban": LABEL, "k": A_.k, "md5_bo_dung": m5, "md5_cau_noi": MD5_BRIDGE, "argv_bo_dung": sys.argv[1:], "seed": NS["ARG"].seed, "nguong": TH, "ngan": {}, "bo_phan": [], "lon_co_dinh": {},
           "ban_v121": {k_: V121[k_] for k_ in V121}, "kiem_truoc": PRECHECK, "thiet_bi_xuat": A_.device, "h_luoi_ngan": h}
    out["ngan"]["vo_chua"] = mesh_from_field(NS["phi_vo"], lo, hi, h, TH["muc_vo_luat"], TH["doi_vo_um"], "vo_chua")
    dt = [b for b in lon if b.loai in NS["RNL"]["doi_tac"]]
    def f_forbid(P):
        v = NS["phi_cam"](P, NS["VANH"][FORBID]) - TH["muc_cam_luat"]
        for b in dt: v = torch.minimum(v, b.phi(P) - TH["muc_doi_tac_lon_luat"])
        return v
    out["ngan"]["vung_cam"] = mesh_from_field(f_forbid, lo, hi, h, 0.0, TH["doi_cam_um"], "vung_cam")
    q = HT["nhan"]; rq = q.rb() + 0.5; c = q.t.cpu().numpy()
    out["ngan"]["long_nhan"] = mesh_from_field(q.phi, (c - rq).tolist(), (c + rq).tolist(), h / 2, TH["muc_long_nhan_luat"], TH["doi_long_nhan_um"], "long_nhan")
    for b in lon:
        if b.loai != "nhan_con": out["lon_co_dinh"][b.ten] = {"loai": b.loai, "khuon": b.khuon, "t": b.t.cpu().numpy().tolist(), "R": b.R().cpu().numpy().tolist(), "s": float(b.sc())}
    tree = {}
    def them(ten, loai, tid, s, a, ngan):
        if tid not in tree: tree[tid] = sphere_tree(tid, A_.delta_tree, A_.tree_area)
        cc = tree[tid]; tam = (np.array(cc["tam"]) * s).tolist(); r = (np.array(cc["r"]) * s + a).tolist()
        out["bo_phan"].append({"ten": ten, "loai": loai, "khuon": NS["TEN_K"][tid], "s": s, "ngan": ngan, "tam": tam, "r": r, "R0": cc["R0"] * s + a,
                               "lo_khoi_khuon_um": A_.delta_tree * s + a})
    S_ = nh.sc()
    for i in range(nh.n): them(nh.ten[i], nh.loai[i], int(nh.tid[i]), float(S_[i]), a_nho, "te_bao_chat")
    for b in L_NUCLEOLUS: them(b.ten, b.loai, b.tid, float(b.sc()), a_nucleolus, "long_nhan")
    out["cay_khuon"] = {NS["TEN_K"][k]: {kk: v[kk] for kk in ("so_cau", "so_cau_va", "so_diem_kiem_phu", "phu_ti_le", "R0")} for k, v in tree.items()}
    out["giay_khoi_L"] = round(L_SEC, 3)
    out["hop"] = [lo, hi]; out["giay_xuat"] = round(time.time() - t0, 2)
    json.dump(out, open(os.path.join(A_.thu_muc, "dau_vao_cellpack.json"), "w"), ensure_ascii=False, indent=1)
    print("XUAT_XONG", len(out["bo_phan"]), "bo_phan", json.dumps(out["ngan"], ensure_ascii=False), json.dumps(out["cay_khuon"]), flush=True)
    sys.exit(0)

kq = json.load(open(A_.results_cp)); dat = kq["dat"]
dv = json.load(open(os.path.join(A_.thu_muc, "dau_vao_cellpack.json")))
Nhom = NS["Nhom"]; TEN_K = NS["TEN_K"]
def r6(R): R = np.asarray(R, float); return np.concatenate([R[:, 0], R[:, 1]])

assert dv["k"] == A_.k and dv["seed"] == NS["ARG"].seed and dv["argv_bo_dung"] == sys.argv[1:], "mismatch with the export (k/seed/arguments)"
assert kq.get("seed_cp") is not None
import hashlib as _hl
assert kq.get("md5_dau_vao") == _hl.md5(open(os.path.join(A_.thu_muc, "dau_vao_cellpack.json"), "rb").read()).hexdigest(), "tu_the_cp.json was not generated from this dau_vao_cellpack.json"
if A_.che_do == "nhap" and A_.device == "cuda": assert A_.giay_dat is not None, "real runs must pass --giay_dat = Σ_k (pack_grid + block L + selection scoring)"
_part_by_name = {b["ten"]: b for b in dv["bo_phan"]}; S0 = nh.sc()
for i in range(nh.n):
    e = _part_by_name[nh.ten[i]]; assert e["khuon"] == TEN_K[int(nh.tid[i])] and abs(e["s"] - float(S0[i])) < 1e-9, ("lệch khuôn/cỡ", nh.ten[i])
dev_L = 0.0
for b in lon:
    if b.loai == "nhan_con":
        e = _part_by_name[b.ten]; assert e["khuon"] == b.khuon and abs(e["s"] - float(b.sc())) < 1e-9; continue
    e = dv["lon_co_dinh"][b.ten]; assert e["khuon"] == b.khuon and abs(e["s"] - float(b.sc())) < 1e-9
    dev_L = max(dev_L, float(np.abs(b.t.cpu().numpy() - np.array(e["t"])).max()), float(np.abs(b.R().cpu().numpy() - np.array(e["R"])).max()))
    b.t = T(e["t"]); b.r = T(r6(e["R"]))
print("LECH_KHOI_L_so_voi_luc_xuat", dev_L, flush=True)
khong_dat = {}
ds = []
Rn = nh.R().cpu().numpy(); Sn = nh.sc()
for i in range(nh.n):
    ten = nh.ten[i]
    if ten not in dat: khong_dat[ten] = {"khuon": TEN_K[int(nh.tid[i])], "s": round(float(Sn[i]), 7), "t": None, "R": None, "khong_dat": True, "loai": nh.loai[i]}; continue
    R = np.asarray(dat[ten]["R"], float); assert abs(np.linalg.det(R) - 1) < 1e-6, (ten, np.linalg.det(R))
    ds.append((ten, nh.loai[i], TEN_K[int(nh.tid[i])], np.asarray(dat[ten]["t"], float), r6(R), float(nh.z[i])))
nh2 = Nhom(ds) if ds else None
assert nh2 is not None, "cellPACK placed no small parts"
larges2 = []
for b in lon:
    if b.loai == "nhan_con":
        if b.ten not in dat: khong_dat[b.ten] = {"khuon": b.khuon, "s": round(float(b.sc()), 7), "t": None, "R": None, "khong_dat": True, "loai": b.loai}; continue
        R = np.asarray(dat[b.ten]["R"], float); assert abs(np.linalg.det(R) - 1) < 1e-6
        b.t = T(dat[b.ten]["t"]); b.r = T(r6(R))
    larges2.append(b)
NS["lon"], NS["nh"] = larges2, nh2; NS["HT"] = {b.loai: b for b in larges2 if b.loai in NS["DON"]}
NS["_GIAY_CP"] = float(A_.giay_dat) if A_.giay_dat is not None else kq["giay_dat"] + dv.get("giay_khoi_L", 0.0)

_tp = time.time()
exec(compile(f"pl, pn = penalty_full(lon, nh); tot = (sum(pl.values()) + sum(pn.values()), lon, nh, {int(A_.k)}, pl, pn)\n"
             "PLACE_SEC = float(_GIAY_CP)\n", "cau_noi#nhap", "exec"), NS)
SCORE_SEC = time.time() - _tp
NS["bao"]["khong_dat_cellpack_vang"] = len(khong_dat)
_pen_all = {**NS["pl"], **NS["pn"]}; NG_ = SH["nguong_phat"]
print("PHAT_TRUOC_CHIEU cellpack: bo_phan phat > nguong", sum(v > NG_ for v in _pen_all.values()), "/", len(_pen_all), "tong", round(sum(_pen_all.values()), 6),
      "max", max(_pen_all, key=_pen_all.get), round(max(_pen_all.values()), 6), flush=True)
if A_.che_do == "chon":
    json.dump({"k": A_.k, "so_khong_dat": len(khong_dat), "phat_cung_day_du": float(NS["tot"][0]), "so_bo_phan_phat_tren_nguong": sum(v > NG_ for v in _pen_all.values()),
               "giay_dat_cp": kq["giay_dat"], "giay_khoi_L": dv.get("giay_khoi_L"), "giay_cham_chon": round(SCORE_SEC, 3), "lech_khoi_L": dev_L}, open(os.path.join(A_.thu_muc, f"chon_k{A_.k}.json"), "w"), indent=1)
    print("CHON_XONG", A_.k, len(khong_dat), float(NS["tot"][0]), flush=True); sys.exit(0)
NS["bao"]["cellpack"] = {k: kq[k] for k in kq if k != "dat"}
NS["bao"]["cellpack"]["bo_phan_phat_tren_nguong"] = sorted(k for k, v in _pen_all.items() if v > NG_); NS["bao"]["cellpack"]["khong_dat"] = sorted(khong_dat)
NS["bao"]["cellpack"]["so_dat"] = len(dat); NS["bao"]["cellpack"]["so_yeu_cau"] = len(dat) + len(khong_dat); NS["bao"]["cellpack"]["lech_khoi_L"] = dev_L
exec(compile('E3_REPORT = {"tu_the_tu": ARG.pose_from, "eval_dung": ARG.eval_fixed, "eval_dung_tu_dau": ARG.eval_fixed_from_start, "G2": E3["G2"], "GB2": E3["GB2"]}\n'
             'if ARG.eval_fixed_from_start: E3_REPORT.update({"kiem_xa": E3["kiem_xa"], "giay_xay_xa": E3["giay_xay"]})\n', "cau_noi#E3_BC", "exec"), NS)
exec(compile(pC, A_.builder + "#C", "exec"), NS)
info_ = os.path.join(NS["OUT"], "thong_tin.json"); j = json.load(open(info_))
j["tu_the"].update(khong_dat); j["cach"] = "cellpack"; j["cau_noi"] = {"ban": LABEL, "md5_bo_dung": m5, "md5_cau_noi": MD5_BRIDGE, "thiet_bi": A_.device, "k": A_.k,
                                                                       "sdf_md5": V121["sdf_md5"], "thiet_bi_xuat": dv.get("thiet_bi_xuat"), "md5_dau_vao": kq.get("md5_dau_vao")}
json.dump(j, open(info_, "w"), ensure_ascii=False, indent=1)
print("NHAP_XONG", NS["OUT"], "khong_dat", len(khong_dat), flush=True)
