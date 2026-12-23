"""sua_mesh_dn.py (22/11/2026) — UNIFORM MESH REPAIR, the second preprocessing step before scoring (after ve_sinh_luoi.py, before cham_lo.sh).
Design: Inside3D/ThuNghiem/ThietKe_SuaMesh_DongNhat_20261122.md (error class L2 of LoiMesh_va_TrichXuatChungNhan_20261121.md;
same operation as analysis (b) reviewed twice, bo_dung_chung/v122/hau_xu_ly_b.py version 3).

Usage:  python mesh_repair.py <vao.npz> <ra.npz> --vat dong_vat|thuc_vat [--log <ra.json>] [--compress lzma|deflate]

Operation (ONE fixed pair table, applied identically to every arm / every method, arm labels not read):
  for each pair (primary A, secondary B) in CAP[vat] where both are present:  B ← B ∖ A  (manifold3d boolean difference, double), A unchanged.
    dong_vat: (nhan, luoi_noi_chat)  — the only pair allowed to touch (dv.mien_cap; M.c₀ + 4.4a)
    thuc_vat: (vach, mang)           — membrane against the inner wall surface (2.3a, 2.3c: membrane does not intersect wall material); here the outer membrane surface and
                                       the inner wall surface COINCIDE (flat), the "intersection" is a degenerate film from symbolic noise (depends on operand order)
  Repair only when B intrudes into A at the GRID-ARTIFACT LEVEL (non-empty intersection AND penetration depth ≤ D_MAX = 0,5·h AND removed volume ≤ R_MAX·V(B)).
  Larger intrusions are real violations of the method ⇒ NOT repaired (left for the checker to report), status "vuot_nguong_hien_vat".
New vertices are double-precision intersections ⇒ B′ stores float64 vertices (rounding to float32 reintroduces ≈1e-6 µm penetration); faces keep the original integer type.
All other zip members are copied BYTE FOR BYTE, order preserved. Nothing changed ⇒ <ra.npz> is a hard link to <vao.npz>.
Post-checks (on exactly the arrays to be written): Manifold NoError, watertight + consistently oriented, number of bodies (V > 1e-9) and genus unchanged, gate kiem2.BoPhan
without loi_chan / no self-intersection, |V(B′ ∩ A)| ≤ 1e-9 µm³ in BOTH operand orders, post-repair penetration depth (measured on the intersection surface,
same quantity as kiem3.do_sau_xuyen) ≤ SAU_SAU_MAX[vat] (1e-5 µm animal, 1e-4 µm plant), local: the centroid of every face of
B′ lies within ≤ 1e-6 µm of ∂A ∪ ∂B. If the boolean output has faces with area ≤ 1e-14 µm² (the checker would delete them ⇒ holes), then BEFORE checking, the
vertices joined by edges ≤ 2e-6 µm of exactly those faces are merged (han_vi_mo), then degenerate faces and resulting opposite duplicate face pairs are removed; the
adjacent faces with merged vertices move accordingly (measured ≤ 2,4e-7 µm). Checks still failing after welding ⇒ "loi_han:<ly_do>" (B unchanged).
Status per pair: da_sua | khong_giao | giu_nguyen:<ly_do> | vuot_nguong_hien_vat | loi_han:<ly_do> | thieu_bo_phan; --bang writes TSV. Any failure ⇒ B unchanged (no manual repair), status "giu_nguyen:<ly_do>".
The input file is not modified; writes are atomic. JSON log: every before/after measurement per pair + seconds.
The code only READS (imports) the frozen bo_kiem_v3/kiem2.py (BoPhan = the checker's M.f validity gate) and calls no rules."""
import os, sys, io, json, time, zipfile, argparse, hashlib, shutil
import numpy as np
import manifold3d as mf
import trimesh
import igl

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKER_DIR = os.environ.get("BO_KIEM_V3", HERE)
if CHECKER_DIR not in sys.path: sys.path.insert(0, CHECKER_DIR)
CAP = {"dong_vat": [("nhan", "luoi_noi_chat")], "thuc_vat": [("vach", "mang")]}
H_BY_ORGANISM = {"dong_vat": 23.0 / 128.0, "thuc_vat": 0.05}
D_MAX_H = 0.5

R_MAX = 1e-4
EPS_GIAO_SAU = 1e-9
SAU_SAU_MAX = {"dong_vat": 1e-5,
               "thuc_vat": 1e-4}

CUC_BO_MAX = 1e-6

def man(V, F):
    m = mf.Manifold(mf.Mesh64(np.ascontiguousarray(V, np.float64), np.ascontiguousarray(F, np.uint64)))
    return m, str(m.status())

def export_mesh(m):
    me = m.to_mesh64()
    return np.asarray(me.vert_properties, np.float64)[:, :3].copy(), np.asarray(me.tri_verts, np.int64).copy()

def mau(V, F, k=8):
    u, v = np.meshgrid(np.arange(k + 1), np.arange(k + 1), indexing="ij"); m = (u + v) <= k
    b = np.stack([u[m], v[m]], 1) / k; w = np.stack([1 - b.sum(1), b[:, 0], b[:, 1]], 1)
    return np.einsum("bj,fjd->fbd", w, V[F]).reshape(-1, 3)

def intersection_depth(I, VA, FA, ENVS, FB):
    """two-sided penetration depth measured on the SURFACE of the intersection solid I = A ∩ B: ∂I = (∂A ∩ B) ∪ (∂B ∩ A), so the max over sample points of ∂I
    (k = 8 per triangle, as in kiem3.do_sau_xuyen) of max(d(·, ∂A), d(·, ∂B)) = the same quantity as kiem3.do_sau_xuyen, but only
    the intersection is sampled (cheap for wall–membrane pairs covering the whole cell). Lower bound, like the checker's function."""
    if I.is_empty():
        return 0.0
    VI, FI = export_mesh(I)
    if len(FI) == 0:
        return 0.0
    P = mau(VI, FI)
    return float(np.maximum(kc(P, VA, FA), kc(P, ENVS, FB)).max())

def so_khoi(V, F):
    t = trimesh.Trimesh(np.asarray(V, float), np.asarray(F, np.int64), process=False)
    c = t.split(only_watertight=False)
    return int(sum(1 for x in c if abs(x.volume) > 1e-9)), bool(t.is_watertight), bool(t.is_winding_consistent)

def kc(P, V, F):
    out = []
    for i in range(0, len(P), 400000):
        d2, _, _ = igl.point_mesh_squared_distance(np.ascontiguousarray(P[i:i + 400000], np.float64), np.ascontiguousarray(V, np.float64), np.ascontiguousarray(F, np.int64))
        out.append(np.sqrt(np.maximum(d2, 0)))
    return np.concatenate(out) if out else np.zeros(0)

A_TINY = 1e-14
E_WELD = 2e-6

def drop_dup_reversed_pairs(F):
    """Vertex merging can turn two adjacent faces into the SAME vertex set with opposite orientation (a zero-volume fold: an edge used 4 times ⇒ mesh not watertight
    according to trimesh; measured on the cellPACK bridge trials D1/D1b/D4_9001, review 2 K1). Both faces of every such pair are dropped (volume and geometric
    surface unchanged). Coincident pairs with the SAME orientation are not dropped (so that later checks catch them)."""
    S = np.sort(F, axis=1); key = S[:, 0] * (2 ** 42) + S[:, 1] * (2 ** 21) + S[:, 2] if F.max() < 2 ** 21 else None
    if key is None:
        _, inv, cnt = np.unique(S, axis=0, return_inverse=True, return_counts=True); inv = inv.ravel()
    else:
        _, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    bo = np.zeros(len(F), bool)
    for g in np.nonzero(cnt == 2)[0]:
        i, j = np.nonzero(inv == g)[0]

        a_, b_ = list(F[i]), list(F[j]); k = b_.index(a_[0]); same = b_[k:] + b_[:k] == a_
        if not same: bo[i] = bo[j] = True
    return F[~bo]

def weld_micro(V, F):
    """Merge vertex clusters connected by edges ≤ E_HAN belonging to faces of area ≤ A_VI_MO (the kept vertex = smallest index in the cluster, keeping its
    coordinates), drop degenerate faces + unused vertices. At most 3 rounds. Returns (V, F, number of micro faces before, number of merged vertices). Validity checks are done by the caller."""
    n0 = None; gop = 0
    for _ in range(3):
        T = V[F]; ar = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1)
        vm = np.nonzero(ar <= A_TINY)[0]
        if n0 is None: n0 = int(len(vm))
        if not len(vm): break
        cha = np.arange(len(V))
        def goc(i):
            while cha[i] != i: cha[i] = cha[cha[i]]; i = cha[i]
            return i
        for f in vm:
            for i, j in ((0, 1), (1, 2), (2, 0)):
                a_, b_ = F[f, i], F[f, j]
                if np.linalg.norm(V[a_] - V[b_]) <= E_WELD:
                    ra_, rb = goc(a_), goc(b_)
                    if ra_ != rb: cha[max(ra_, rb)] = min(ra_, rb); gop += 1
        m = np.array([goc(i) for i in range(len(V))])
        F = m[F]; F = F[(F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])]
        F = drop_dup_reversed_pairs(F)
        dung = np.zeros(len(V), bool); dung[F.ravel()] = True; so = np.cumsum(dung) - 1
        V = V[dung]; F = so[F]
    return V, F, n0, gop

def repair_pair(VA, FA, ENVS, FB, h, depth_max):
    """returns (V', F' or None, record)."""
    t0 = time.time(); r = {}
    mA, sA = man(VA, FA); mB, sB = man(ENVS, FB)
    r["manifold_vao"] = [sA, sB]
    if sA != "Error.NoError" or sB != "Error.NoError" or mA.is_empty() or mB.is_empty():
        r["trang_thai"] = "giu_nguyen:dau_vao_khong_dung_duoc_manifold"; r["giay"] = round(time.time() - t0, 2); return None, r

    I1, I2_ = mA ^ mB, mB ^ mA
    r["giao_truoc_um3"] = [float(I1.volume()), float(I2_.volume())]; r["V_B_truoc_um3"] = float(mB.volume()); r["giong_B"] = int(mB.genus())
    if I1.is_empty() and I2_.is_empty():
        r["trang_thai"] = "khong_giao"; r["giay"] = round(time.time() - t0, 2); return None, r
    r["sau_truoc_um"] = max(intersection_depth(I1, VA, FA, ENVS, FB), intersection_depth(I2_, VA, FA, ENVS, FB))
    D = mB - mA
    if str(D.status()) != "Error.NoError" or D.is_empty():
        r["trang_thai"] = "giu_nguyen:bool_loi_" + str(D.status()); r["giay"] = round(time.time() - t0, 2); return None, r
    r["V_bo_um3"] = r["V_B_truoc_um3"] - float(D.volume()); r["V_bo_tuong_doi"] = r["V_bo_um3"] / max(r["V_B_truoc_um3"], 1e-300)
    if r["sau_truoc_um"] > D_MAX_H * h or r["V_bo_tuong_doi"] > R_MAX:
        r["trang_thai"] = "vuot_nguong_hien_vat"; r["nguong"] = {"D_MAX_um": D_MAX_H * h, "R_MAX": R_MAX}
        r["giay"] = round(time.time() - t0, 2); return None, r
    V2, F2 = export_mesh(D)
    V2, F2, nvm, n_merged = weld_micro(V2, F2)
    r["mat_vi_mo_bool"] = nvm; r["dinh_han"] = n_merged

    m2, s2 = man(V2, F2)
    kb, kin, cc = so_khoi(V2, F2); kb0, _, _ = so_khoi(ENVS, FB)
    r.update({"so_dinh": [int(len(ENVS)), int(len(V2))], "so_mat": [int(len(FB)), int(len(F2))], "manifold_sau": s2,
              "kin_cung_chieu": [kin, cc], "so_khoi": [kb0, kb]})
    why = []
    if s2 != "Error.NoError": why.append("manifold_sau")
    else:
        J1, J2 = m2 ^ mA, mA ^ m2
        r["giong_B_sau"] = int(m2.genus()); r["giao_sau_um3"] = [float(J1.volume()), float(J2.volume())]
        r["sau_sau_um"] = max(intersection_depth(J1, VA, FA, V2, F2), intersection_depth(J2, VA, FA, V2, F2))
        if r["giong_B_sau"] != r["giong_B"]: why.append("giong_doi")
        if max(abs(x) for x in r["giao_sau_um3"]) > EPS_GIAO_SAU: why.append("giao_sau")
        if not r["sau_sau_um"] <= depth_max: why.append("sau_sau")
    if not (kin and cc): why.append("khong_kin_hoac_nguoc_chieu")
    if kb != kb0: why.append("so_khoi_doi")
    import check_v2 as K2
    b = K2.Part("phu", "phu", V2, F2)
    r["bophan_sau"] = {"loi_chan": list(b.loi_chan), "loi": list(b.loi), "so_mat_tu_cat": int(b.so_mat_tu_cat)}
    if b.loi_chan or b.so_mat_tu_cat: why.append("cong_BoPhan")
    C = V2[F2].mean(1); dmin = np.minimum(kc(C, ENVS, FB), kc(C, VA, FA))
    r["cuc_bo_max_um"] = float(dmin.max()) if len(dmin) else 0.0
    if not r["cuc_bo_max_um"] <= CUC_BO_MAX: why.append("cuc_bo")
    r["giay"] = round(time.time() - t0, 2)
    if why:
        r["trang_thai"] = ("loi_han:" if nvm else "giu_nguyen:") + ",".join(why); return None, r
    r["trang_thai"] = "da_sua"
    return (V2, F2), r

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("in_path"); ap.add_argument("ra"); ap.add_argument("--vat", required=True, choices=sorted(CAP))
    ap.add_argument("--log", default=None); ap.add_argument("--compress", default="lzma", choices=["lzma", "deflate"])
    ap.add_argument("--bang", default=None, help="TSV file: append ONE status line per pair (always written, including khong_giao / giu_nguyen)")
    a = ap.parse_args()
    in_path, ra = os.path.abspath(a.in_path), os.path.abspath(a.ra)
    if os.path.lexists(ra): sys.exit("output already exists: %s (not overwriting)" % ra)
    t0 = time.time()
    zf = zipfile.ZipFile(in_path); tho = [(i, zf.read(i.filename)) for i in zf.infolist()]
    comp_names = [i.filename for i, _ in tho]; assert all(t.endswith(".npy") for t in comp_names)
    khoa = [t[:-4] for t in comp_names]
    z = np.load(in_path, allow_pickle=False)
    nk = {"vao": in_path, "ra": ra, "vat": a.vat, "md5_ma": hashlib.md5(open(os.path.abspath(__file__), "rb").read()).hexdigest(),
          "md5_vao": hashlib.md5(open(in_path, "rb").read()).hexdigest(), "manifold3d": getattr(mf, "__version__", None),
          "tham_so": {"CAP": CAP[a.vat], "h": H_BY_ORGANISM[a.vat], "D_MAX_um": D_MAX_H * H_BY_ORGANISM[a.vat], "R_MAX": R_MAX,
                      "EPS_GIAO_SAU": EPS_GIAO_SAU, "SAU_SAU_MAX": SAU_SAU_MAX[a.vat], "CUC_BO_MAX": CUC_BO_MAX}, "cap": {}}
    moi = {}
    for A_, B_ in CAP[a.vat]:
        ten = A_ + "|" + B_
        if not all(k in khoa for k in (A_ + "__v", A_ + "__f", B_ + "__v", B_ + "__f")):
            nk["cap"][ten] = {"trang_thai": "thieu_bo_phan"}; continue
        FBo = z[B_ + "__f"]
        try:
            kq, r = repair_pair(z[A_ + "__v"].astype(np.float64), z[A_ + "__f"].astype(np.int64),
                            z[B_ + "__v"].astype(np.float64), FBo.astype(np.int64), H_BY_ORGANISM[a.vat], SAU_SAU_MAX[a.vat])
        except Exception as ex:
            import traceback
            kq, r = None, {"trang_thai": "giu_nguyen:ngoai_le", "loi": traceback.format_exc()[-1500:]}
        nk["cap"][ten] = r
        if kq is not None:
            V2, F2 = kq
            if F2.max() > np.iinfo(FBo.dtype).max: nk["cap"][ten]["trang_thai"] = "giu_nguyen:tran_kieu_mat"; continue
            moi[B_ + "__v"] = np.ascontiguousarray(V2, np.float64); moi[B_ + "__f"] = np.ascontiguousarray(F2.astype(FBo.dtype))
    z.close()
    tam = os.path.join(os.path.dirname(ra), ".tam_%d_%s" % (os.getpid(), os.path.basename(ra)))
    if not moi:
        try: os.link(in_path, tam); nk["cach_ghi"] = "lien_ket_cung (khong doi gi)"
        except OSError: shutil.copy2(in_path, tam); nk["cach_ghi"] = "chep (khong doi gi)"
    else:
        kieu = zipfile.ZIP_LZMA if a.compress == "lzma" else zipfile.ZIP_DEFLATED
        with zipfile.ZipFile(tam, "w", kieu, allowZip64=True) as o:
            for (i, data), k in zip(tho, khoa):
                if k in moi:
                    buf = io.BytesIO(); np.lib.format.write_array(buf, moi[k], allow_pickle=False); o.writestr(i.filename, buf.getvalue())
                else:
                    o.writestr(i.filename, data)
        nk["cach_ghi"] = "npz moi (%s)" % a.compress
        z2 = zipfile.ZipFile(tam); assert [i.filename for i in z2.infolist()] == comp_names
        for (i, data), k in zip(tho, khoa):
            d2 = z2.read(i.filename)
            if k in moi:
                x = np.load(io.BytesIO(d2), allow_pickle=False); assert x.dtype == moi[k].dtype and x.tobytes() == moi[k].tobytes(), k
            else:
                assert d2 == data, k
    os.replace(tam, ra)
    nk["md5_ra"] = hashlib.md5(open(ra, "rb").read()).hexdigest(); nk["giay"] = round(time.time() - t0, 2)
    if a.log: json.dump(nk, open(a.log, "w"), ensure_ascii=False, indent=1, default=float)
    if a.bang:
        with open(a.bang, "a") as f_:
            for ten, v in nk["cap"].items():
                tt = v.get("trang_thai", "")
                lop = tt.split(":")[0]
                g = v.get("giao_truoc_um3") or [None, None]
                f_.write("\t".join(str(x) for x in (os.path.dirname(ra), a.vat, ten, lop, tt, v.get("sau_truoc_um"), v.get("V_bo_um3"),
                                                       v.get("mat_vi_mo_bool"), v.get("dinh_han"), v.get("giay"), g[0], g[1])) + "\n")
    print("%s: %s, %s, %.1fs" % (os.path.basename(os.path.dirname(ra)), {k: v.get("trang_thai") for k, v in nk["cap"].items()}, nk["cach_ghi"], nk["giay"]))

if __name__ == "__main__":
    main()
