"""ve_te_bao_moi.py (13/12/2026) — PF step 1d: visual-check images of the REAL containers of the new cells (CPU, matplotlib, no GPU, no placement runs).
One 4-panel PNG per cell: (a) XY projection of membrane mesh vertices (gray) + nucleus (blue); (b) XZ projection; (c) z slice through the nucleus center: membrane (sdf<0), nucleus,
small-part usable region outside the cone (≥ 0,5 µm from the membrane, > 2,3 µm from the nucleus, green); (d) y slice through the nucleus center. Title: CellId, stratum, structure,
size, grid node count, watertight, mito/lyso by the density rule. Plus a montage tong_hop.png. Usage: python plot_allen15_cells.py <output directory> <MAT_DO_MOI.json>"""
import os, sys, json
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep/"); N_SURF = R + "bo_dung_chung/n14_moi/"
OUT = sys.argv[1]; MD = json.load(open(sys.argv[2]))["moi"]; os.makedirs(OUT, exist_ok=True)
OCC = json.load(open(N_SURF + "CHON_MOI.json"))["te_bao"]; H1 = 23 / 128
def draw(c, ax4):
    d = N_SURF + f"te_bao/{c}/"; m = json.load(open(d + "meta.json")); z = np.load(d + "mesh.npz"); s = np.load(d + "sdf.npz"); NV = s["NV"]
    sm = s["sdf"][2:2 * NV[0] + 2:2, 2:2 * NV[1] + 2:2, 2:2 * NV[2] + 2:2]; sn = s["sdf_nhan"][2:2 * NV[0] + 2:2, 2:2 * NV[1] + 2:2, 2:2 * NV[2] + 2:2]
    vm, vn = z["mang__v"], z["nhan__v"]; rg = np.random.default_rng(0)
    im = rg.choice(len(vm), min(len(vm), 20000), replace=False); inn = rg.choice(len(vn), min(len(vn), 8000), replace=False)
    for a, (i, j, ten) in zip(ax4[:2], ((0, 1, "XY"), (0, 2, "XZ"))):
        a.scatter(vm[im, i], vm[im, j], s=0.2, c="0.6"); a.scatter(vn[inn, i], vn[inn, j], s=0.2, c="tab:blue"); a.set_aspect("equal"); a.set_title(ten, fontsize=8); a.tick_params(labelsize=6)
    AV = s["AV"]; o = np.array(m["nhan_goc_um"]); iz = int(np.clip(round((o[2] + AV[2] - H1 / 2) / H1), 0, NV[2] - 1)); iy = int(np.clip(round((o[1] + AV[1] - H1 / 2) / H1), 0, NV[1] - 1))
    for a, (sl_m, sl_n, ext, ten) in zip(ax4[2:], ((sm[:, :, iz], sn[:, :, iz], [-AV[0], AV[0], -AV[1], AV[1]], "lát z qua tâm nhân"), (sm[:, iy, :], sn[:, iy, :], [-AV[0], AV[0], -AV[2], AV[2]], "lát y qua tâm nhân"))):
        rgb = np.ones(sl_m.shape + (3,)); rgb[sl_m < 0] = (0.85, 0.85, 0.85); rgb[(sl_m < -0.5) & (sl_n > 2.3)] = (0.65, 0.9, 0.65); rgb[sl_n < 0] = (0.55, 0.7, 1.0)
        a.imshow(np.transpose(rgb, (1, 0, 2)), origin="lower", extent=ext); a.set_title(ten, fontsize=8); a.tick_params(labelsize=6)
    x = MD.get(c, {}); return (f"{c} tầng {m['tang']} {m['structure_name']} | ext {np.round(m['ext_um'], 1).tolist()} µm | nút {m['so_nut']:,} | kín "
                               f"{m['mesh_mang']['kin_nuoc'] and m['mesh_nhan']['kin_nuoc']} | V_kd~{x.get('V_kd_dai_dien', float('nan')):.0f} µm³ ti/ly {x.get('ti_the')}/{x.get('lysosome')}")
for c in OCC:
    f, ax = plt.subplots(1, 4, figsize=(16, 4)); t = draw(c, ax); f.suptitle(t, fontsize=9); f.tight_layout(); f.savefig(OUT + f"/{c}.png", dpi=110); plt.close(f); print("VE", c, flush=True)
n = len(OCC); f, ax = plt.subplots(n, 4, figsize=(16, 3.2 * n))
for r, c in enumerate(OCC): t = draw(c, ax[r]); ax[r][0].set_ylabel(t[:60], fontsize=7)
f.tight_layout(); f.savefig(OUT + "/tong_hop.png", dpi=70); print("XONG_VE", n)
