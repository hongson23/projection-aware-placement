"""do_e7.py <id> (10/12/2026) — E7-mini measurement on CPU per GhiTruoc_E7mini_20261210.md §6. Env BS = queue directory. Writes $BS/do/<id>.json.
Builder unit 1 = 10 mm; all exported lengths in mm (suffix _mm) and in h (suffix _h).
(1) two-sided HD_i between the MC mesh before ↔ after projection (vertex → surface, igl, as in do_mesh_dot2): max, p95.
(2) voxel lost volume (the_tich_truoc_sau) + mesh volume (secondary).  (3) number of parts < 50 % (voxel), fully lost.
(4) voxel topology on the sub-box (phi_hop.npz: psi before, phi after): b0 (26-connected), b2 (enclosed 6-connected background), χ (euler_number, connectivity 3),
    b1 = b0 + b2 − χ; count parts whose b0 or b1 changes.  Secondary: mesh genus when both meshes are watertight (trimesh is_watertight).
(5) no carving: node level diem_vi_pham_ban_dau == 0; surface level max HD_i ≤ τ, τ ∈ {1e-4 units, 0,01h, 0,1h}.
(6) discretization: original mesh (npz template, normalized as in them_khuon, placed by pose x = s·R·p + t) ↔ MC before projection: two-sided HD (surface samples),
    b0/b1 of the original mesh (trimesh: body_count, euler) ↔ voxels before projection; subset of 'faithful templates' (b0, b1 preserved, V_vox_truoc ≥ 50 % V_goc).
(7) φ = ΣV_mesh_sau / V_trong (analytic).  (8) copy P, Ĝ, remaining violations, time.
Finally: replace phi_hop.npz with dau_hop.npz (bit-packed sign mask + lo + shp), delete phi_hop.npz (disk cleanup; pre-registered §6.4).
"""
import json, os, sys, time, math
import numpy as np, trimesh, igl
from scipy import ndimage as ndi
from skimage.measure import euler_number
O = os.environ.get("BS", "bo_dung_chung/tang_dg/bs1208/e7"); id_ = sys.argv[1]; d = f"{O}/kq/{id_}"; t0 = time.time()
T = json.load(open(f"{d}/thong_tin.json")); h = float(T["h1"]); MM = 10.0
SPEC = json.load(open(T.get("dac_ta") if isinstance(T.get("dac_ta"), str) and os.path.exists(T.get("dac_ta", "")) else
                    [a for a in open(f"{O}/log/{id_}.cmd").read().split() if a.endswith(".json")][0]))
def load(p):
    if not os.path.exists(p): return {}
    z = np.load(p); ks = sorted(set(k.rsplit("__", 1)[0] for k in z.files))
    return {k: trimesh.Trimesh(np.asarray(z[k + "__v"], float), np.asarray(z[k + "__f"], np.int64), process=False) for k in ks if k + "__f" in z.files}
DEEPEST, BEFORE = load(f"{d}/mesh_vo_bao.npz"), load(f"{d}/mesh_vo_bao_truoc.npz")
NAMES = sorted(T["tu_the"]); out = {"id": id_, "h_mm": h * MM, "n": len(NAMES)}
def hd_vertex(A, B):
    if len(A.vertices) == len(B.vertices) and len(A.faces) == len(B.faces) and np.array_equal(A.vertices, B.vertices) and np.array_equal(A.faces, B.faces): return 0.0
    a = igl.point_mesh_squared_distance(A.vertices, B.vertices, B.faces)[0].max(); b = igl.point_mesh_squared_distance(B.vertices, A.vertices, A.faces)[0].max()
    return float(math.sqrt(max(a, b)))
def hd_sampled(A, B, n=20000):
    pa = trimesh.sample.sample_surface_even(A, n, seed=1)[0]; pb = trimesh.sample.sample_surface_even(B, n, seed=1)[0]
    return float(math.sqrt(max(igl.point_mesh_squared_distance(pa, B.vertices, B.faces)[0].max(), igl.point_mesh_squared_distance(pb, A.vertices, A.faces)[0].max())))

HD = {}
for k in NAMES:
    A, B = BEFORE.get(k), DEEPEST.get(k)
    HD[k] = None if (A is None or B is None) else hd_vertex(A, B)
hv = np.array([v for v in HD.values() if v is not None])
out["HD"] = {"max_mm": float(hv.max() * MM) if len(hv) else None, "max_h": float(hv.max() / h) if len(hv) else None,
             "p95_mm": float(np.percentile(hv, 95) * MM) if len(hv) else None, "n_thieu_mesh": sum(v is None for v in HD.values())}

V = T["the_tich_truoc_sau"]; pre = sum(V[k][0] for k in NAMES)
out["lost_vox_pt"] = 100 * sum(max(V[k][0] - V[k][1], 0) for k in NAMES) / pre
out["n_duoi50_vox"] = sum(1 for k in NAMES if V[k][1] < 0.5 * V[k][0]); out["n_mat_han"] = sum(1 for k in NAMES if V[k][1] <= 0 or DEEPEST.get(k) is None)
vm = {k: (abs(BEFORE[k].volume) if k in BEFORE else None, abs(DEEPEST[k].volume) if k in DEEPEST else 0.0) for k in NAMES}
pm = sum(a for a, b in vm.values() if a); out["lost_mesh_pt"] = 100 * sum(max((a or 0) - b, 0) for a, b in vm.values()) / pm if pm else None

def betti(m):
    if not m.any(): return 0, 0, 0
    _, b0 = ndi.label(m, structure=np.ones((3, 3, 3), bool))
    compress = np.pad(~m, 1, constant_values=True); lab, nb = ndi.label(compress); b2 = nb - 1
    sub_idx = int(euler_number(m, connectivity=3)); return int(b0), int(b0 + b2 - sub_idx), int(b2)
TOPO = {}; ph = f"{d}/phi_hop.npz"; dau = f"{d}/dau_hop.npz"
if os.path.exists(ph):
    z = np.load(ph); M = {}
    for k in NAMES:
        if f"{k}__phi" not in z.files: continue
        shp = tuple(int(x) for x in z[f"{k}__shp"]); mt = (z[f"{k}__psi"] < 0).reshape(shp); ms = (z[f"{k}__phi"] < 0).reshape(shp)
        TOPO[k] = {"truoc": betti(mt), "sau": betti(ms), "lo": [int(x) for x in z[f"{k}__lo"]], "shp": list(shp), "V_vox_truoc": float(mt.sum()) * h ** 3}
        M[f"{k}__truoc"] = np.packbits(mt.ravel()); M[f"{k}__sau"] = np.packbits(ms.ravel()); M[f"{k}__lo"] = z[f"{k}__lo"]; M[f"{k}__shp"] = z[f"{k}__shp"]
    np.savez_compressed(dau + ".tam.npz", **M); os.replace(dau + ".tam.npz", dau)
elif os.path.exists(dau):
    z = np.load(dau)
    for k in NAMES:
        if f"{k}__shp" not in z.files: continue
        shp = tuple(int(x) for x in z[f"{k}__shp"]); n_ = int(np.prod(shp))
        mt = np.unpackbits(z[f"{k}__truoc"])[:n_].astype(bool).reshape(shp); ms = np.unpackbits(z[f"{k}__sau"])[:n_].astype(bool).reshape(shp)
        TOPO[k] = {"truoc": betti(mt), "sau": betti(ms), "lo": [int(x) for x in z[f"{k}__lo"]], "shp": list(shp), "V_vox_truoc": float(mt.sum()) * h ** 3}
out["topo_vox"] = {"co": len(TOPO), "n_doi_b0": sum(1 for v in TOPO.values() if v["truoc"][0] != v["sau"][0]),
                   "n_doi_b1": sum(1 for v in TOPO.values() if v["truoc"][1] != v["sau"][1]),
                   "n_doi_b0_hoac_b1": sum(1 for v in TOPO.values() if v["truoc"][:2] != v["sau"][:2])}
gm = []
for k in NAMES:
    A, B = BEFORE.get(k), DEEPEST.get(k)
    if A is not None and B is not None and A.is_watertight and B.is_watertight: gm.append((A.body_count, A.euler_number) != (B.body_count, B.euler_number))
out["topo_mesh_kin"] = {"so_cap_kin": len(gm), "n_doi": int(sum(gm))}

out["khong_khac_nut"] = T.get("diem_vi_pham_ban_dau") == 0
out["khong_khac_mat"] = {str(tau): bool(len(hv) and hv.max() <= tau) for tau in (1e-4, 0.01 * h, 0.1 * h)}

ai = SPEC["thu_vien"]["T"]["ai"]; RR = {}
for k in NAMES:
    tt = T["tu_the"][k]; kh = tt["khuon"][len(ai["tien_to"]):]; z = np.load(f"{ai['thu_muc']}/{kh}.npz")
    Vt = z["v"].astype(float); Vt = Vt - (Vt.max(0) + Vt.min(0)) / 2; ext = np.ptp(Vt, 0); Vt = Vt[:, np.argsort(-ext)]; Vt = Vt * 2.0 / np.ptp(Vt, 0).max()
    m = trimesh.Trimesh(Vt, np.asarray(z["f"], np.int64), process=True)
    if m.volume < 0: m.invert()
    R = np.asarray(tt["R"], float); m = trimesh.Trimesh(tt["s"] * m.vertices @ R.T + np.asarray(tt["t"], float), m.faces, process=False)
    b0g = int(m.body_count); b1g = int((2 * b0g - m.euler_number) // 2)
    A = BEFORE.get(k); r = {"V_goc": float(m.volume), "b0_goc": b0g, "b1_goc": b1g, "HD_mm": hd_sampled(m, A) * MM if A is not None else None}
    if k in TOPO:
        b0t, b1t, _ = TOPO[k]["truoc"]; r.update(b0_vox_truoc=b0t, b1_vox_truoc=b1t,
            trung_thuc=bool(b0t == b0g and b1t == b1g and TOPO[k]["V_vox_truoc"] >= 0.5 * m.volume))
    RR[k] = r
info_ = [k for k in NAMES if RR[k].get("trung_thuc")]; hdr = [RR[k]["HD_mm"] for k in NAMES if RR[k]["HD_mm"] is not None]
out["roi_rac"] = {"HD_max_mm": max(hdr) if hdr else None, "HD_tv_mm": float(np.median(hdr)) if hdr else None, "n_trung_thuc": len(info_), "trung_thuc": info_,
                  "n_goi_giu_b1": sum(1 for k in NAMES if RR[k].get("b1_vox_truoc") == RR[k]["b1_goc"]), "n_co_lo_goc": sum(1 for k in NAMES if RR[k]["b1_goc"] >= 1)}
hv_t = np.array([HD[k] for k in info_ if HD[k] is not None])
out["trung_thuc_do"] = {"HD_max_mm": float(hv_t.max() * MM) if len(hv_t) else None,
                        "lost_vox_pt": 100 * sum(max(V[k][0] - V[k][1], 0) for k in info_) / max(sum(V[k][0] for k in info_), 1e-12) if info_ else None,
                        "n_duoi50_vox": sum(1 for k in info_ if V[k][1] < 0.5 * V[k][0]),
                        "n_doi_topo_vox": sum(1 for k in info_ if k in TOPO and TOPO[k]["truoc"][:2] != TOPO[k]["sau"][:2])}

tl = SPEC["vo"]["nua_canh"][0] / 10.0; V_interior = (200 * 150 * 100 * tl ** 3 - 4 * 200 * tl * 2 * 20 * tl - 4 * math.pi * 16 * 30 * tl) / 1000.0
out["phi"] = sum(abs(DEEPEST[k].volume) for k in NAMES if k in DEEPEST) / V_interior; out["V_trong_dv3"] = V_interior

rpt = T.get("bao_cao_bo_tri", {}); u5 = rpt.get("u5") or {}
out["P_chon"] = rpt.get("phat_cung_day_du"); out["G_du_bao"] = [c.get("G_du_bao") for c in u5.get("cau_hinh", [])] or None
out.update({k: T.get(k) for k in ("diem_vi_pham_ban_dau", "diem_vi_pham_con_lai", "con_vp_max_um", "kha_thi", "giay_bo_tri", "giay_chieu", "giay_tong")})
out["chi_tiet"] = {k: {"HD_mm": None if HD[k] is None else HD[k] * MM, "V": V[k], "topo": TOPO.get(k, {}).get("truoc"), "topo_sau": TOPO.get(k, {}).get("sau"), "roi_rac": RR[k]} for k in NAMES}
out["giay_do"] = round(time.time() - t0, 1)
os.makedirs(f"{O}/do", exist_ok=True); json.dump(out, open(f"{O}/do/{id_}.json.tam", "w"), indent=1); os.replace(f"{O}/do/{id_}.json.tam", f"{O}/do/{id_}.json")
if os.path.exists(ph) and os.path.exists(dau): os.remove(ph)
print("DO_XONG", id_, json.dumps({k: out[k] for k in ("HD", "lost_vox_pt", "n_duoi50_vox", "topo_vox", "phi")}))
