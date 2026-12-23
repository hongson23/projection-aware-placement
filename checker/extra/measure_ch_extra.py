"""do_vomay_them.py <id> (13/12/2026) — EXTRA measurements for the VM scene on CPU, after do_e7.py (do_e7 unchanged, md5 1b08ad76). Writes bs1208/vomay/do/<id>_vm.json.
(1) correct compartment: for each part, every mesh vertex AFTER projection (and BEFORE projection) must lie in the assigned region (vm_phan_mien.json); count n_sai_ngan
    (hard rule of the VM scene, added to the violation table together with diem_vi_pham_con_lai); plus the number of parts per assigned region.
(2) φ_VM = Σ|V mesh after| / V_trong of VM (grid h = 0,05, UOC_MAT_DO.json) — do_e7's φ uses the interior volume of Ed and is therefore wrong for VM (record only).
(3) P per restart (tu_the_cac_k.json), P of the first restart (k = 0) — for the per-scene difficulty filter; Ĝ per restart if available (U5); selected k."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch_common import load_spec, label_region, load_mesh_npz
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
O = os.environ.get("BS_VM", "bo_dung_chung/tang_dg/bs1208/vomay"); id_ = sys.argv[1]; d = f"{O}/kq/{id_}"
T = json.load(open(f"{d}/thong_tin.json")); spec = T.get("dac_ta"); D = load_spec(spec); vo = D["vo"]
out = {"id": id_, "dac_ta": spec}
vm = json.load(open(f"{d}/vm_phan_mien.json")) if os.path.exists(f"{d}/vm_phan_mien.json") else {}
ASSIGN = (vm.get("phan_mien") or {}).get("0", {}).get("mien")
if ASSIGN and "ngan_con" in vo:
    for nhan, tep in (("sau", "mesh_vo_bao.npz"), ("truoc", "mesh_vo_bao_truoc.npz")):
        M = load_mesh_npz(f"{d}/{tep}"); sai = []; by_type = {}
        for k, m in sorted(ASSIGN.items()):
            if k not in M: continue
            lab = label_region(vo, M[k][0]); u = set(int(x) for x in np.unique(lab)); by_type[str(m)] = by_type.get(str(m), 0) + 1
            if u != {m}: sai.append({"bo_phan": k, "gan": m, "cac_mien": sorted(u), "ti_le_dinh_ngoai": float((lab != m).mean())})
        out[f"dung_ngan_{nhan}"] = {"n_sai_ngan": len(sai), "n_co_mesh": sum(1 for k in ASSIGN if k in M), "sai": sai, "so_theo_mien_gan": by_type}
    out["n_sai_ngan"] = out["dung_ngan_sau"]["n_sai_ngan"]; out["du_phong_khoi_tao"] = vm.get("du_phong", 0)
    out["dem_mien_gan"] = vm["phan_mien"]["0"]["dem"]; out["V_ti_le_mien_gan"] = vm["phan_mien"]["0"]["V_ti_le"]
    out["md5_gan_cac_k_trung"] = len({json.dumps(v["mien"], sort_keys=True) for v in vm["phan_mien"].values()}) == 1
uoc = json.load(open(f"{O}/dau/UOC_MAT_DO.json")) if os.path.exists(f"{O}/dau/UOC_MAT_DO.json") else None
if uoc and spec and spec.endswith("dac_ta_vomay_tl0.65.json"):
    import trimesh
    S = load_mesh_npz(f"{d}/mesh_vo_bao.npz")
    out["phi_VM"] = sum(abs(trimesh.Trimesh(v, f, process=False).volume) for k, (v, f) in S.items() if k in T["tu_the"]) / uoc["VM"]["V_trong"]
ck = f"{d}/tu_the_cac_k.json"
if os.path.exists(ck):
    C = json.load(open(ck)); out["P_cac_k"] = {k: v["P"] for k, v in C["cac_k"].items()}; out["P_k0"] = C["cac_k"].get("0", {}).get("P")
    out["k_chon"] = C.get("cau_hinh_chon"); out["md5_rut_cac_k"] = sorted({v.get("md5_rut") for v in C["cac_k"].values()})
u5 = (T.get("bao_cao_bo_tri") or {}).get("u5") or {}
if u5.get("cau_hinh"): out["G_cac_k"] = {str(c["k"]): c.get("G_du_bao") for c in u5["cau_hinh"]}
un = (T.get("bao_cao_bo_tri") or {}).get("u_nhiet") or []
if un: out["sa_tu_choi_mien"] = [x["nho"].get("tu_choi_mien", 0) for x in un]; out["sa_nhan_ti_le"] = [x["nho"]["nhan"] / max(x["nho"]["de_xuat"], 1) for x in un]
os.makedirs(f"{O}/do", exist_ok=True); json.dump(out, open(f"{O}/do/{id_}_vm.json.tam", "w"), ensure_ascii=False, indent=1); os.replace(f"{O}/do/{id_}_vm.json.tam", f"{O}/do/{id_}_vm.json")
print("DO_VM_XONG", id_, json.dumps({k: out.get(k) for k in ("n_sai_ngan", "phi_VM", "P_k0", "k_chon", "dem_mien_gan")}, ensure_ascii=False))
