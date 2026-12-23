"""verify_bridge_cellpack.py — checks ONE export of bridge_cellpack.py (18/11/2026) against the v12.2 builder of the main run.

Run AFTER `bridge_cellpack.py xuat` (cwd = ch3_tebao_dep, same builder arguments after '--'):
  python verify_bridge_cellpack.py --thu_muc D --info_rej1x <thong_tin.json of arm nn1x, same cell/seed> [--info_place <thong_tin.json of arm td>] -- <builder arguments>
Re-runs part A + khoi_tao(k) + block L of botri_chung_v122.py on CPU (as the bridge does), then compares:
  (1) fingerprints: builder md5, membrane SDF (file, md5), L_M = 1, β, β_M = values of the main run (thong_tin.json ban_v12);
  (2) rule levels: muc_vo_luat = −(T_nho + β_M), muc_cam_luat = S_CN + β, muc_long_nhan_luat = −(T_nhancon + β), a = (S_nho_chung + β)/2;
  (3) FIELDS: on the vertices of the exported compartment meshes, the v12.2 builder's field values versus the levels (rule level ± a):
        vo_chua : φ_vo(v) − (muc_vo_luat + a_nho)      (φ_vo is an exact SDF ⇒ must be ≈ 0)
        long_nhan: ψ_nhan(v) − (muc_long_nhan + a_nc)   (ψ_nhan = s·template SDF ⇒ ≈ 0)
        vung_cam : f_cam(v) (union of forbidden regions at the rule level; not an exact SDF ⇒ only requires f_cam(v) < 0 and reports quantiles)
  (4) ingredients: name, type, template, size s of every small part + nucleolus = builder (configuration k) = thong_tin.json of arm nn1x/td
      (template, s comparable only when that arm selected configuration k); sphere-tree r = r_template·s + a;
  (5) fixed large parts (nucleus, centrosome, Golgi): poses in the export file versus tu_the of nn1x when nn1x selected k (CPU block L versus GPU).
Thresholds (pre-registered): (1)(2)(4) exactly equal (floats: |Δ| ≤ 1e-12); (3) max |error| ≤ 0,05 µm for vo_chua and long_nhan,
f_cam(v) < 0 at every vung_cam vertex; (5) report only (non-blocking): lech_khoi_L_vs_nn1x (tu_the in thong_tin.json is rounded to 7–9 digits ⇒ a deviation of ~1e-7 counts as a match). Result: <D>/kiem_cau_noi.json, line KIEM_DAT / KIEM_TRUOT.
"""
import argparse, hashlib, json, os, sys
ap = argparse.ArgumentParser()
ap.add_argument("--thu_muc", required=True); ap.add_argument("--info_rej1x", default=None); ap.add_argument("--info_place", default=None)
ap.add_argument("--builder", default="bo_dung_chung/ma3/builder_n1_v122e3.py"); ap.add_argument("--threshold_field", type=float, default=0.05)
if "--" not in sys.argv: sys.exit("need '--' before the builder arguments")
_i = sys.argv.index("--"); A_ = ap.parse_args(sys.argv[1:_i]); ARGV_BUILDER = sys.argv[_i + 1:]
dv = json.load(open(os.path.join(A_.thu_muc, "dau_vao_cellpack.json")))
MD5_BUILDER = "185e6dca70e584c9e0cfa2b1fee079b2"; SDF_FILE = "bo_dung_chung/v121/sdf_mang/sdf_75005fbc7d88018f.npz"; SDF_MD5 = "ee14b688e6225311735c3ebfbeecc902"
src = open(A_.builder, encoding="utf-8").read(); m5 = hashlib.md5(src.encode("utf-8")).hexdigest()
if m5 != MD5_BUILDER: sys.exit(f"builder md5 {m5} ≠ {MD5_BUILDER}")
if not os.path.isfile(SDF_FILE) or hashlib.md5(open(SDF_FILE, "rb").read()).hexdigest() != SDF_MD5: sys.exit("membrane SDF missing/mismatched: stopping (not letting the builder rebuild it)")
assert dv["argv_bo_dung"][:len(ARGV_BUILDER)] == ARGV_BUILDER or dv["argv_bo_dung"] == ARGV_BUILDER + ["--method", "ngau_nhien"], "builder arguments differ from export time"
ANCHOR_A = 't_place0 = time.time(); t_full = 0.0\n'
ANCHOR_L0 = '        if ARG.method == "ngau_nhien":\n'
ANCHOR_L1 = '        reject_small(nh, lon, g, bao)\n'
pA = src[:src.index(ANCHOR_A)]; pL = src[src.index(ANCHOR_L0) + len(ANCHOR_L0):src.index(ANCHOR_L1)]
pL = "\n".join(l[12:] if l.startswith(" " * 12) else l for l in pL.splitlines()) + "\n"
import torch, numpy as np, trimesh
pA = pA.replace('DEV = "cuda"', 'DEV = "cpu"', 1)
torch.cuda.synchronize = lambda *a, **k: None; torch.cuda.max_memory_allocated = lambda *a, **k: 0
torch.cuda.get_rng_state = lambda *a, **k: torch.get_rng_state(); torch.cuda.set_rng_state = lambda *a, **k: None
sys.argv = [A_.builder] + dv["argv_bo_dung"]
NS = {"__name__": "__bo_dung__", "__file__": os.path.abspath(A_.builder)}
if os.environ.get("SDF_MANG_THU_MUC") not in (None, "bo_dung_chung/v121/sdf_mang"): sys.exit("SDF_MANG_THU_MUC differs from the main run: stopping")
exec(compile(pA, A_.builder + "#A", "exec"), NS)
assert NS["V121"].get("sdf_tep") == SDF_FILE and NS["V121"].get("sdf_md5") == SDF_MD5, "membrane SDF of part A (check) differs from the main run"
K = int(dv["k"])
exec(compile(f"lon, nh, g = khoi_tao({K}); HT = {{b.loai: b for b in lon if b.loai in DON}}\n", "kiem#k", "exec"), NS)
exec(compile(pL, A_.builder + "#L", "exec"), NS)
T = NS["T"]; lon, nh = NS["lon"], NS["nh"]; TH = dv["nguong"]; kq = {"thu_muc": A_.thu_muc, "k": K, "loi": [], "bao": {}}
def bang(ten, a, b, tol=1e-12):
    ok = (a == b) if not isinstance(a, float) else abs(a - b) <= tol
    kq["bao"][ten] = {"xuat": a, "bo_dung": b, "khop": bool(ok)}
    if not ok: kq["loi"].append(ten)

bang("md5_bo_dung", dv["md5_bo_dung"], MD5_BUILDER); bang("ban", dv["ban"], "cau_noi_cp_e3")
bang("sdf_tep", dv["ban_v121"]["sdf_tep"], SDF_FILE); bang("sdf_md5", dv["ban_v121"]["sdf_md5"], SDF_MD5)
bang("L_M", float(TH["L_M"]), 1.0); bang("beta", float(TH["beta"]), float(NS["DEL"])); bang("beta_M", float(TH["beta_M"]), float(NS["DEL_M"]))
for labels, file_ in (("nn1x", A_.info_rej1x), ("td", A_.info_place)):
    if file_:
        j = json.load(open(file_)); b12 = j["ban_v12"]
        bang(f"beta_vs_{labels}", float(TH["beta"]), float(b12["beta"])); bang(f"beta_M_vs_{labels}", float(TH["beta_M"]), float(b12["beta_M"]))
        bang(f"sdf_md5_vs_{labels}", dv["ban_v121"]["sdf_md5"], j["ban_v121"]["sdf_md5"]); bang(f"ban_bo_dung_{labels}", j["ban"], "botri_chung_v122e3")

CHUA = NS["CHUA"]; DEL = float(NS["DEL"]); DEL_M = float(NS["DEL_M"])
S_SMALL = max([NS["S_NN"]] + list(NS["KCL_NN"].values())); a_nho = (S_SMALL + DEL) / 2; a_nucleolus = (NS["KCL_LON"].get("nhan_con", 0.0) + DEL) / 2
bang("muc_vo_luat", float(TH["muc_vo_luat"]), -(CHUA["ti_the"]["t"] + DEL_M)); bang("muc_cam_luat", float(TH["muc_cam_luat"]), NS["S_CN"] + DEL)
bang("muc_long_nhan_luat", float(TH["muc_long_nhan_luat"]), -(CHUA["nhan_con"]["t"] + DEL)); bang("a_nho", float(TH["a_nho"]), a_nho); bang("a_nhan_con", float(TH["a_nhan_con"]), a_nucleolus)

def vertices_of(ten): return np.asarray(trimesh.load(os.path.join(A_.thu_muc, dv["ngan"][ten]["tep"]), process=False).vertices, float)
def thong_ke(x): x = np.asarray(x, float); return {"n": int(len(x)), "max_abs": float(np.abs(x).max()), "p99_abs": float(np.quantile(np.abs(x), 0.99)), "tb": float(x.mean()), "min": float(x.min()), "max": float(x.max())}
with torch.no_grad():
    v = vertices_of("vo_chua"); s_shell = NS["phi_vo"](T(v)).cpu().numpy() - (TH["muc_vo_luat"] + TH["doi_vo_um"]); kq["bao"]["truong_vo_chua"] = thong_ke(s_shell)
    q = NS["HT"]["nhan"]; v = vertices_of("long_nhan"); s_nested = q.phi(T(v)).cpu().numpy() - (TH["muc_long_nhan_luat"] + TH["doi_long_nhan_um"]); kq["bao"]["truong_long_nhan"] = thong_ke(s_nested)
    dt = [b for b in lon if b.loai in NS["RNL"]["doi_tac"]]; v = T(vertices_of("vung_cam"))
    fc = NS["phi_cam"](v, NS["VANH"][NS["CAM_NHO"]]) - TH["muc_cam_luat"]
    for b in dt: fc = torch.minimum(fc, b.phi(v) - TH["muc_doi_tac_lon_luat"])
    fc = fc.cpu().numpy(); kq["bao"]["truong_vung_cam"] = thong_ke(fc); kq["bao"]["truong_vung_cam"]["so_dinh_f_cam_khong_am"] = int((fc >= 0).sum())
for name_, x_ in (("truong_vo_chua", s_shell), ("truong_long_nhan", s_nested)):
    if float(np.abs(x_).max()) > A_.threshold_field: kq["loi"].append(name_)
if (fc >= 0).any(): kq["loi"].append("truong_vung_cam")

TEN_K = NS["TEN_K"]; S_ = nh.sc(); bd = {}
for i in range(nh.n): bd[nh.ten[i]] = (nh.loai[i], TEN_K[int(nh.tid[i])], float(S_[i]))
for b in lon:
    if b.loai == "nhan_con": bd[b.ten] = (b.loai, b.khuon, float(b.sc()))
exported = {b["ten"]: (b["loai"], b["khuon"], float(b["s"])) for b in dv["bo_phan"]}
bang("tap_nguyen_lieu", sorted(exported), sorted(bd)); kq["bao"]["so_nguyen_lieu"] = len(exported)
dev_nl = [t for t in exported if t in bd and (exported[t][:2] != bd[t][:2] or abs(exported[t][2] - bd[t][2]) > 1e-12)]
kq["bao"]["nguyen_lieu_lech_bo_dung"] = dev_nl[:20]; kq["bao"]["so_nguyen_lieu_lech_bo_dung"] = len(dev_nl)
if dev_nl: kq["loi"].append("nguyen_lieu_vs_bo_dung")
ct = {t["ten"]: t for t in dv["bo_phan"]}
wrong_r = 0
for t, (ptype_, kh_, s_) in exported.items():
    a_ = a_nucleolus if ptype_ == "nhan_con" else a_nho; r = np.asarray(ct[t]["r"]); wrong_r += int(not (r.min() > a_ - 1e-12))
bang("r_cay_cau_lon_hon_a", wrong_r, 0)
for labels, file_ in (("nn1x", A_.info_rej1x), ("td", A_.info_place)):
    if not file_: continue
    j = json.load(open(file_)); kc = j.get("bao_cao_bo_tri", {}).get("cau_hinh_chon"); tt = j["tu_the"]; kq["bao"][f"k_chon_{labels}"] = kc
    if kc != K: kq["bao"][f"so_voi_{labels}"] = f"không so được: {labels} chọn k = {kc} ≠ {K}"; continue
    lech = [t for t, (l_, kh_, s_) in exported.items() if t not in tt or tt[t].get("khuon") != kh_ or abs(float(tt[t].get("s", -1)) - s_) > 1e-6]
    kq["bao"][f"nguyen_lieu_lech_{labels}"] = lech[:20]; kq["bao"][f"so_nguyen_lieu_lech_{labels}"] = len(lech)
    if lech: kq["loi"].append(f"nguyen_lieu_vs_{labels}")
    if labels == "nn1x":
        lm = 0.0
        for name_l, e in dv["lon_co_dinh"].items():
            if name_l in tt and tt[name_l].get("t") is not None:
                lm = max(lm, float(np.abs(np.asarray(e["t"]) - np.asarray(tt[name_l]["t"])).max()))
                if tt[name_l].get("R") is not None: lm = max(lm, float(np.abs(np.asarray(e["R"]) - np.asarray(tt[name_l]["R"])).max()))
        kq["bao"]["lech_khoi_L_vs_nn1x"] = lm
kq["ket_luan"] = "KIEM_DAT" if not kq["loi"] else "KIEM_TRUOT"
json.dump(kq, open(os.path.join(A_.thu_muc, "kiem_cau_noi.json"), "w"), ensure_ascii=False, indent=1, default=str)
print(kq["ket_luan"], kq["loi"], json.dumps({k: kq["bao"][k] for k in kq["bao"] if k.startswith("truong") or k.startswith("lech") or k.startswith("k_chon")}, ensure_ascii=False, default=str), flush=True)
sys.exit(0 if not kq["loi"] else 3)
