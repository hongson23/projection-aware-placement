"""E7-mini (10/12/2026, NOT reviewed): selects mechanical parts from Thingi10K + checks template feasibility on CPU.
Run on the server: cd bo_dung_chung/e7mini && nice -n 19 taskset -c 24-31 PYTHONNOUSERSITE=1 python select_parts.py
Step 1: candidates = clean files according to metadata (watertight, manifold, 1 component, PWN, no self-intersection, solid) ∩ licences allowing
         modification + commercial use (CC-BY, CC0/PD, BSD; CC-BY-SA only when E7_SA=1) ∩ mechanical category; shuffled with seed 8100.
Step 2: download each npz (HF Thingi10K/npz/<id>.npz), normalize the bounding-box diagonal to 35 mm, compute the advisor's 3 criteria:
         sharp (≥5 % of edges with normal angle > 60°), thin (thickness along the inward normal ray < 3,12 mm on ≥1 % of 2000 points), holes (genus ≥ 1).
Step 3: pick 40 in shuffled order, with ≥10 thin and ≥10 holes.
Step 4: for each selected part, build the SDF atlas exactly as them_khuon does (long axis = ai_dai_truc = 2, G³ grid on ±GB, igl),
         trilinearly interpolate onto the projection grid with step h at 3 diagonal sizes (20/35/50 mm), MC, measure: HD(original mesh, unprojected template MC),
         genus/components of the MC vs the original (whether holes survive DISCRETIZATION, even before PROJECT).
Step 5: CSG housing (inner box 200×150×100, 4 floor ribs 2×20, 4 screw bosses r4 h30) on a 128³ grid, inner volume, density φ at 40/80 parts.
Units in this file: mm. The builder uses the unit 1 = 10 mm (see ThietKe_E7mini).
"""
import csv, json, os, sys, time, urllib.request
import numpy as np, trimesh, igl
from scipy.ndimage import map_coordinates
from skimage.measure import marching_cubes

OUT = "ket_qua"; os.makedirs(OUT, exist_ok=True); os.makedirs("thingi", exist_ok=True)
SEED_BASE = 8100; N_DANH_GIA = int(os.environ.get("N_DANH_GIA", 140)); N_CHOSEN = 40
LIC = {"Creative Commons - Attribution", "Creative Commons - Public Domain Dedication", "Public Domain", "BSD License"}
if os.environ.get("E7_SA"): LIC.add("Creative Commons - Attribution - Share Alike")
SUB = {"parts", "mechanical-parts", "replacement-parts", "3d-printer-parts", "3d-printer-accessories", "3d-printer-extruders", "3d-printers",
       "machine-tools", "hand-tools", "robotics", "electronics", "automotive", "diy", "engineering", "3d-printing-tests", "tool-holders-and-boxes"}
MAX_FACES = 150000

def ung_vien():
    ctx = {r["Thing ID"]: r for r in csv.DictReader(open("contextual_data.csv"))}
    geo = {r["file_id"]: r for r in csv.DictReader(open("geometry_data.csv"))}
    ds = []
    for r in csv.DictReader(open("input_summary.csv")):
        c = ctx.get(r["Thing ID"]); g = geo.get(r["ID"])
        if c is None or g is None: continue
        sach = all(r[k] == "TRUE" for k in ["Closed", "Edge manifold", "Vertex manifold", "Single Component", "PWN", "No degenerate faces"]) \
            and g["num_self_intersections"] == "0" and g["solid"] == "1" and int(g["num_faces"]) <= MAX_FACES
        if sach and r["License"] in LIC and (c["Sub-category"] in SUB or c["Category"] in ("3d-printing", "tools")):
            ds.append({"id": r["ID"], "thing": r["Thing ID"], "license": r["License"], "nhom": c["Category"] + "/" + c["Sub-category"],
                       "ten": c["Name"].strip(), "tac_gia": c["Author"]})
    ds.sort(key=lambda d: int(d["id"]))
    np.random.default_rng(SEED_BASE).shuffle(ds)
    if os.environ.get("E7_KHU_TRUNG", "1") == "1":
        gap = set(); ds = [d for d in ds if not (d["thing"] in gap or gap.add(d["thing"]))]
    return ds

def tai(i):
    p = f"thingi/{i}.npz"
    if not os.path.exists(p):
        urllib.request.urlretrieve(f"https://huggingface.co/datasets/Thingi10K/Thingi10K/resolve/main/npz/{i}.npz", p + ".tmp"); os.replace(p + ".tmp", p)
    z = np.load(p); return trimesh.Trimesh(z["vertices"].astype(float), z["facets"].astype(np.int64), process=True)

def genus_C(m):
    C = len(trimesh.graph.connected_components(m.face_adjacency, nodes=np.arange(len(m.faces)), min_len=1))
    sub_idx = len(m.vertices) - len(m.edges_unique) + len(m.faces); return (2 * C - sub_idx) // 2, C, sub_idx

def thickness(m, n=2000, seed=SEED_BASE):
    P, fi = trimesh.sample.sample_surface_even(m, n, seed=seed); N = m.face_normals[fi]; O = P - 1e-4 * N; D = -N
    V0, V1, V2 = (m.vertices[m.faces[:, k]] for k in range(3)); E1, E2 = V1 - V0, V2 - V0; out = np.full(len(P), np.inf)
    for a in range(0, len(P), 64):
        o, d = O[a:a + 64, None], D[a:a + 64, None]
        pv = np.cross(d, E2[None]); det = (E1[None] * pv).sum(-1); ok = np.abs(det) > 1e-12; inv = np.where(ok, 1 / np.where(ok, det, 1), 0)
        tv = o - V0[None]; u = (tv * pv).sum(-1) * inv; qv = np.cross(tv, E1[None]); v = (d * qv).sum(-1) * inv; t = (E2[None] * qv).sum(-1) * inv
        hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 1e-6); t = np.where(hit, t, np.inf); out[a:a + 64] = t.min(1)
    return out

def tieu_chi(m):
    m = m.copy(); m.apply_translation(-m.bounds.mean(0)); m.apply_scale(35.0 / np.linalg.norm(m.extents))
    sharp = float((m.face_adjacency_angles > np.deg2rad(60)).mean()) if len(m.face_adjacency) else 0.0
    t = thickness(m); thin = float((t < 3.12).mean()); g, C, sub_idx = genus_C(m)
    return {"sharp_ti_le": sharp, "sharp": sharp >= 0.05, "thin_ti_le": thin, "thin": thin >= 0.01, "genus": int(g), "C": int(C), "holes": g >= 1,
            "kin": bool(m.is_watertight), "the_tich_35": float(m.volume), "do_day_p50": float(np.median(t[np.isfinite(t)])) if np.isfinite(t).any() else None}

G, GB, AXIS_LEN = int(os.environ.get("ATLAS_G", 128)), float(os.environ.get("ATLAS_GB", 2.0)), 2.0
def atlas(m):
    V = np.asarray(m.vertices, float); V = V - (V.max(0) + V.min(0)) / 2; ext = np.ptp(V, 0); V = V[:, np.argsort(-ext)]; ext = np.ptp(V, 0)
    V = V * AXIS_LEN / ext.max(); mk = trimesh.Trimesh(V, m.faces, process=True)
    if mk.volume < 0: mk.invert()
    ax = np.linspace(-GB, GB, G); GP = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3)
    sd = igl.signed_distance(GP, np.asarray(mk.vertices, float), np.asarray(mk.faces, np.int64))[0].reshape(G, G, G)
    return mk, sd

def hd2(A, B, n=20000):
    pa = trimesh.sample.sample_surface_even(A, n, seed=1)[0]; pb = trimesh.sample.sample_surface_even(B, n, seed=1)[0]
    da = np.sqrt(igl.point_mesh_squared_distance(pa, np.asarray(B.vertices, float), np.asarray(B.faces, np.int64))[0]).max()
    db = np.sqrt(igl.point_mesh_squared_distance(pb, np.asarray(A.vertices, float), np.asarray(A.faces, np.int64))[0]).max()
    return float(max(da, db))

def mc_on_grid(mk, sd, diag_mm, h, rng):
    """place the template at the size with diagonal cheo_mm, random rotation + off-grid translation, get ψ at projection-grid nodes by atlas interpolation (as in eval_at), MC."""
    s = diag_mm / np.linalg.norm(mk.extents)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); off = rng.uniform(0, h, 3)
    R = s * np.linalg.norm(mk.vertices, axis=1).max() + 3 * h
    ax = np.arange(-R, R + h, h); X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3) + off
    Pl = (X @ Q) / s
    idx = (Pl + GB) / (2 * GB) * (G - 1)
    v = map_coordinates(sd, idx.T, order=1, mode="nearest") * s
    v = v.reshape(len(ax), len(ax), len(ax))
    if v.min() >= 0: return None, None
    vv, ff, _, _ = marching_cubes(v.astype(np.float32), 0.0, spacing=(h, h, h)); vv = vv + ax[0] + off
    mmc = trimesh.Trimesh(vv, ff, process=True)
    goc = trimesh.Trimesh((mk.vertices * s) @ Q.T, mk.faces, process=True)
    return goc, mmc

def shell_csg(h=1.71875, N=128):
    A = N * h / 2; ax = -A + h * np.arange(N); X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3)
    def sd_box(P, c, b):
        q = np.abs(P - c) - b; return np.linalg.norm(np.maximum(q, 0), axis=-1) + np.minimum(q.max(-1), 0)
    def sd_cylinder_z(P, c, r, z0, z1):
        d1 = np.linalg.norm(P[:, :2] - c[:2], axis=-1) - r; d2 = np.abs(P[:, 2] - (z0 + z1) / 2) - (z1 - z0) / 2
        return np.minimum(np.maximum(d1, d2), 0) + np.sqrt(np.maximum(d1, 0) ** 2 + np.maximum(d2, 0) ** 2)
    hop = sd_box(X, np.zeros(3), np.array([100.0, 75.0, 50.0]))
    gan = np.min([sd_box(X, np.array([0, y, -50 + 10]), np.array([100.0, 1.0, 10.0])) for y in (-45.0, -15.0, 15.0, 45.0)], 0)
    tru = np.min([sd_cylinder_z(X, np.array([sx * 96.0, sy * 71.0, 0]), 4.0, -50.0, -20.0) for sx in (-1, 1) for sy in (-1, 1)], 0)
    phi = np.maximum(hop, np.maximum(-gan, -tru))
    V_trong = 200 * 150 * 100 - 4 * 200 * 2 * 20 - 4 * np.pi * 16 * 30
    return {"h": h, "A": A, "V_trong_giai_tich_mm3": V_trong, "V_trong_luoi_mm3": float((phi < 0).sum() * h ** 3),
            "nut_trong": int((phi < 0).sum()), "nut_vao_sau_3mm": int((phi < -3).sum()),
            "gan_nut_day_toi_da": int(((gan < 0) & (np.abs(X[:, 0]) < 1)).sum()), "phi": phi}

def main():
    t0 = time.time(); ds = ung_vien(); print("ung_vien", len(ds), flush=True)
    bang = []
    for d in ds[:N_DANH_GIA]:
        try:
            m = tai(d["id"]); t_cand = tieu_chi(m); bang.append({**d, **t_cand, "so_mat": len(m.faces)})
        except Exception as e:
            bang.append({**d, "loi": repr(e)})
        print(len(bang), d["id"], {k: bang[-1].get(k) for k in ("sharp", "thin", "holes", "genus", "loi")}, round(time.time() - t0), flush=True)
    json.dump(bang, open(f"{OUT}/danh_gia_{N_DANH_GIA}" + ("_kt" if os.environ.get("E7_KHU_TRUNG", "1") == "1" else "") + ".json", "w"), ensure_ascii=False, indent=1)
    dat = [b for b in bang if "loi" not in b and b["kin"] and (b["sharp"] or b["thin"] or b["holes"])]
    chon = dat[:N_CHOSEN]
    for nhan in ("thin", "holes"):
        thua = [b for b in dat[N_CHOSEN:] if b[nhan] and b not in chon]
        while sum(b[nhan] for b in chon) < 10 and thua:
            bo = next(b for b in reversed(chon) if not b[nhan] and not (nhan == "holes" and b["thin"] and sum(c["thin"] for c in chon) <= 10))
            chon[chon.index(bo)] = thua.pop(0)
    tk = {k: int(sum(b[k] for b in chon)) for k in ("sharp", "thin", "holes")}
    print("CHON", len(chon), tk, "dat/danh_gia", len(dat), len(bang), flush=True)
    json.dump({"hat": SEED_BASE, "chon": chon, "thong_ke": tk, "so_ung_vien": len(ds), "so_danh_gia": len(bang), "so_dat": len(dat)},
              open(f"{OUT}/chon_40" + ("_kt" if os.environ.get("E7_KHU_TRUNG", "1") == "1" else "") + ".json", "w"), ensure_ascii=False, indent=1)
    if os.environ.get("E7_CHI_CHON"): return

    rng = np.random.default_rng(SEED_BASE + 1); kq = []
    for b in chon:
        m = tai(b["id"]); mk, sd = atlas(m)
        for cheo in (20.0, 35.0, 50.0):
            for h in (1.71875, 1.5625):
                goc, mmc = mc_on_grid(mk, sd, cheo, h, rng)
                if mmc is None: kq.append({"id": b["id"], "cheo": cheo, "h": h, "mat": True}); continue
                gg, Cg, _ = genus_C(goc); gm, Cm, _ = genus_C(mmc)
                kq.append({"id": b["id"], "cheo": cheo, "h": h, "HD_mm": hd2(goc, mmc), "genus_goc": int(gg), "genus_mc": int(gm), "C_goc": int(Cg), "C_mc": int(Cm),
                           "V_goc": float(goc.volume), "V_mc": float(mmc.volume) if mmc.is_watertight else None, "thin": b["thin"], "holes": b["holes"]})
                print("KHUON", kq[-1], round(time.time() - t0), flush=True)
    json.dump(kq, open(f"{OUT}/roi_rac_khuon.json", "w"), indent=1)

    vo = shell_csg(); phi = vo.pop("phi")
    V35 = np.array([b["the_tich_35"] for b in chon]); r = np.random.default_rng(SEED_BASE + 2); md = {}
    for n in (40, 80, 120, 160):
        vs = []
        for _ in range(200):
            pick = r.integers(len(chon), size=n); cheo = r.uniform(20, 50, n); vs.append(float((V35[pick] * (cheo / 35.0) ** 3).sum()))
        md[n] = {"tong_V_trung_vi_mm3": float(np.median(vs)), "phi_trung_vi": float(np.median(vs) / vo["V_trong_giai_tich_mm3"])}
    json.dump({"vo": vo, "mat_do": md, "V35_trung_vi_mm3": float(np.median(V35))}, open(f"{OUT}/vo_mat_do.json", "w"), indent=1)
    print("VO", vo, "\nMAT_DO", md, "giay", round(time.time() - t0), flush=True)

if __name__ == "__main__":
    main()
