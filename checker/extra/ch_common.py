"""vm_chung.py (13/12/2026) — shared functions for the VM scene (CPU, numpy): φ_vo (same formula as the builder's hop_gan), region labels, templates placed by pose."""
import json, os
import numpy as np
SPEC = "bo_dung_chung/e7mini/dac_ta_vomay_tl0.65.json"
def load_spec(p=SPEC): return json.load(open(p))
def phi_shell_np(vo, P):
    def sd_box(P, c, b):
        q = np.abs(P - np.asarray(c)) - np.asarray(b); return np.linalg.norm(np.clip(q, 0, None), axis=-1) + np.minimum(q.max(-1), 0)
    def sd_cylinder(P, c, r, z0, z1):
        d1 = np.linalg.norm(P[..., :2] - np.asarray(c[:2]), axis=-1) - r; d2 = np.abs(P[..., 2] - (z0 + z1) / 2) - (z1 - z0) / 2
        return np.minimum(np.maximum(d1, d2), 0) + np.linalg.norm(np.stack([np.clip(d1, 0, None), np.clip(d2, 0, None)], -1), axis=-1)
    f = sd_box(P, [0, 0, 0], vo["nua_canh"])
    for g in vo.get("gan", []): f = np.maximum(f, -sd_box(P, g["tam"], g["nua"]))
    for t in vo.get("tru", []): f = np.maximum(f, -sd_cylinder(P, t["tam"], t["r"], t["z"][0], t["z"][1]))
    return f
def label_region(vo, P):
    """per-point label: 1..K = inside the cavity of compartment k; 0 = free space of the housing (outside all outer compartment boxes); −1 = inside an outer compartment box but outside the cavity (wall)."""
    P = np.asarray(P, float); lab = np.zeros(len(P), int)
    for k, cmpt in enumerate(vo.get("ngan_con", []), 1):
        o = np.all([(P[:, i] >= cmpt["ngoai"][i][0]) & (P[:, i] <= cmpt["ngoai"][i][1]) for i in range(3)], 0)
        c = np.all([(P[:, i] >= cmpt["khoang"][i][0]) & (P[:, i] <= cmpt["khoang"][i][1]) for i in range(3)], 0)
        lab[o & ~c] = -1; lab[c] = k
    return lab
def part_region(vo, V):
    """region of a part over all mesh vertices: number of regions (≥ 1; = 1 means entirely within one region) and the majority label."""
    lab = label_region(vo, V); u, c = np.unique(lab, return_counts=True)
    return {"mien": int(u[np.argmax(c)]), "cac_mien": [int(x) for x in u], "trong_mot_mien": bool(len(u) == 1 and u[0] >= 0)}
def load_mesh_npz(p):
    if not os.path.exists(p): return {}
    z = np.load(p); ks = sorted(set(k.rsplit("__", 1)[0] for k in z.files))
    return {k: (np.asarray(z[k + "__v"], float), np.asarray(z[k + "__f"], np.int64)) for k in ks if k + "__f" in z.files}
def unit_template(spec, ten):
    """template in the unit frame (normalized as in the builder: bounding-box center, longest axis = 2)."""
    ai = spec["thu_vien"]["T"]["ai"]; z = np.load(f"{ai['thu_muc']}/{ten}.npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
    ext = np.ptp(V, axis=0); V = V[:, np.argsort(-ext)]; ext = np.ptp(V, axis=0); return V * 2.0 / ext.max(), np.asarray(z["f"], np.int64)
def place_by_pose(V, tt):
    return (np.asarray(V) * tt["s"]) @ np.asarray(tt["R"]).T + np.asarray(tt["t"])
