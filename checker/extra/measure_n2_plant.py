"""n2_tv.py (22/11/2026, M7 of the pre-run review) — N2 measure for PLANT cells, on the same grid, from the BEFORE-projection mesh (mesh_truoc_giu.npz) and the
AFTER-projection mesh (mesh_vo_bao.npz) of the job itself; does not read the arm. For each solid part in tu_the:
  two-sided HD (vertex → surface, igl.point_mesh_squared_distance, as in --hd_before_after of v122u5b); identical meshes ⇒ 0;
  mesh volume before/after (divergence formula, |V|); lost ⇔ no mesh after; < 50 % ⇔ V_sau < 0,5 V_truoc.
Per type: Σ V before, Σ V after (absolute), % lost = Σ max(V_truoc − V_sau, 0) / Σ V_truoc. Whole cell: HD max, HD p95 over parts (unchanged
parts = 0). ER, vacuole: taken from thong_tin.json ban_u5b.hd_vung_truoc (rebuilt from the before-projection mesh in the builder) if available.
Cross-check: maximum deviation from the builder's HD (ban_u5b.hd_truoc_sau) ⇒ recorded as 'lech_bo_dung'.
Usage: python measure_n2_plant.py <thu_muc_viec>  ⇒ <thu_muc_viec>/n2.json"""
import sys, os, json, numpy as np, igl
d = sys.argv[1]; T = json.load(open(f"{d}/thong_tin.json"))
A = np.load(f"{d}/mesh_truoc_giu.npz"); B = np.load(f"{d}/mesh_vo_bao.npz")
def mesh(Z, k):
    return (np.asarray(Z[f"{k}__v"], np.float64), np.asarray(Z[f"{k}__f"], np.int64)) if f"{k}__v" in Z.files else None
def vol(m):
    V, F = m; a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]; return abs(float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum()) / 6.0)
def kc(P, m): return np.sqrt(np.maximum(igl.point_mesh_squared_distance(P, m[0], m[1])[0], 0))
lo = T["loai"]; bp = {}; hd_builder = (T.get("ban_u5b") or {}).get("hd_truoc_sau") or {}; lech = 0.0
for k in T["tu_the"]:
    m0, m1 = mesh(A, k), mesh(B, k)
    e = {"loai": lo.get(k, k), "V0": vol(m0) if m0 else None, "V1": vol(m1) if m1 else 0.0, "mat": m1 is None}
    if m0 is None or m1 is None: e["hd"] = None
    elif m0[0].shape == m1[0].shape and m0[1].shape == m1[1].shape and np.array_equal(m0[0], m1[0]) and np.array_equal(m0[1], m1[1]): e["hd"] = [0.0, 0.0]
    else: e["hd"] = [float(kc(m1[0], m0).max()), float(kc(m0[0], m1).max())]
    if e["hd"] is not None and k in hd_builder and hd_builder[k] is not None: lech = max(lech, abs(max(e["hd"]) - max(hd_builder[k])))
    e["duoi50"] = bool(e["V0"] and e["V1"] < 0.5 * e["V0"]); bp[k] = e
hds = np.array([max(e["hd"]) if e["hd"] is not None else np.nan for e in bp.values()])
by_type = {}
for e in bp.values():
    t = by_type.setdefault(e["loai"], {"n": 0, "V0": 0.0, "V1": 0.0, "mat_V": 0.0, "mat": 0, "duoi50": 0, "hd_max": 0.0})
    t["n"] += 1; t["V0"] += e["V0"] or 0.0; t["V1"] += e["V1"]; t["mat_V"] += max((e["V0"] or 0.0) - e["V1"], 0.0); t["mat"] += e["mat"]; t["duoi50"] += e["duoi50"]
    t["hd_max"] = max(t["hd_max"], max(e["hd"]) if e["hd"] is not None else np.inf)
for t in by_type.values(): t["pt_mat"] = 100 * t["mat_V"] / t["V0"] if t["V0"] else None
V0 = sum(t["V0"] for t in by_type.values()); ML = sum(t["mat_V"] for t in by_type.values())
vung = {}
for k, e in ((T.get("ban_u5b") or {}).get("hd_vung_truoc") or {}).items():
    if k.startswith("_") or not isinstance(e, dict): continue
    vung[k] = {"hd": e.get("hd"), "V0": e.get("the_tich_truoc"), "V1": e.get("the_tich_sau"),
               "pt_mat": 100 * max(e["the_tich_truoc"] - e["the_tich_sau"], 0) / e["the_tich_truoc"] if e.get("the_tich_truoc") else None}
hd_region = [max(v["hd"]) for v in vung.values() if v.get("hd")]
out = {"hd_max_ran": float(np.nanmax(hds)) if len(hds) else None, "hd_p95_ran": float(np.nanpercentile(hds, 95)) if len(hds) else None,
       "hd_max_tat_ca": max([float(np.nanmax(hds))] + hd_region) if len(hds) else None, "n_nan": int(np.isnan(hds).sum()),
       "pt_mat_ran": 100 * ML / V0 if V0 else None, "mat": sum(t["mat"] for t in by_type.values()), "duoi50": sum(t["duoi50"] for t in by_type.values()),
       "theo_loai": by_type, "vung": vung, "lech_bo_dung": lech, "bo_phan": bp}
json.dump(out, open(f"{d}/n2.json.moi", "w"), default=float); os.replace(f"{d}/n2.json.moi", f"{d}/n2.json")
print("N2", d, {k: out[k] for k in ("hd_max_ran", "hd_p95_ran", "hd_max_tat_ca", "pt_mat_ran", "mat", "duoi50", "lech_bo_dung")})
