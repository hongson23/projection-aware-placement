"""E7-mini spec (10/12/2026, NOT YET reviewed). Builder unit: 1 = 10 mm (cm). Run from ch3_tebao_dep/:
  python bo_dung_chung/e7mini/make_spec_ribbed.py
Writes bo_dung_chung/e7mini/dac_ta_e7mini.json, bo_dung_chung/e7mini/khuon/<id>.npz (original v, f) and khuon/danh_sach.json.
Two tiers: parts (one type 'chi_tiet', library of 40 templates) inside the fixed shell 'vo'. No cavities, no soft rules.
Numerical parameters (atlas, Adam, PROJECT, thresholds) copied VERBATIM from the plant spec v12 (used in the paper), only atlas_G = 128 changed.
"""
import json, os, numpy as np, trimesh
E = "bo_dung_chung/e7mini"; os.makedirs(f"{E}/khuon", exist_ok=True)
TV = json.load(open("dac_ta/v12/thuc_vat_v12.json"))
chon = json.load(open(f"{E}/ket_qua/chon_40_kt.json"))["chon"]
AG, AGB = 224, 1.1

import igl
def valid(i):
    z = np.load(f"{E}/thingi/{i}.npz"); V = z["vertices"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
    ext = np.ptp(V, 0); V = V[:, np.argsort(-ext)]; V = V * 2.0 / np.ptp(V, 0).max(); m = trimesh.Trimesh(V, z["facets"].astype(np.int64), process=True)
    if m.volume < 0: m.invert()
    ax = np.linspace(-AGB, AGB, AG // 2); GP = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3)
    sd = igl.signed_distance(GP, np.asarray(m.vertices, float), np.asarray(m.faces, np.int64))[0]
    return sd.min() < 0 and int((sd < 0.2 * sd.min()).sum()) >= 1
penalty_evals = [b for b in json.load(open(f"{E}/ket_qua/danh_gia_214_kt.json")) if "loi" not in b and b["kin"] and (b["sharp"] or b["thin"] or b["holes"])]
ids = {b["id"] for b in chon}; du_phong = [b for b in penalty_evals if b["id"] not in ids]; REPLACED = []
for j, b in enumerate(list(chon)):
    if valid(b["id"]): continue
    while du_phong:
        c = du_phong.pop(0)
        if (c["holes"] or not b["holes"]) and valid(c["id"]): chon[j] = c; REPLACED.append([b["id"], c["id"]]); break
print("THAY", REPLACED)
json.dump({"chon": chon, "thay": REPLACED}, open(f"{E}/ket_qua/chon_40_kt_hop_le.json", "w"), ensure_ascii=False, indent=1)
DIAG_RANGE = (2.0, 5.0)
DS, SIZE_RANGE_BY_TMPL = [], {}
for b in chon:
    z = np.load(f"{E}/thingi/{b['id']}.npz"); V = z["vertices"].astype(float); F = z["facets"].astype(np.int64)
    np.savez(f"{E}/khuon/t{b['id']}.npz", v=V, f=F)
    ext = np.ptp(V, 0); frame_diag = 2.0 * np.linalg.norm(ext) / ext.max()
    SIZE_RANGE_BY_TMPL[f"t{b['id']}"] = [DIAG_RANGE[0] / frame_diag, DIAG_RANGE[1] / frame_diag]
    DS.append({"ten": f"t{b['id']}", "loai": "chi_tiet", "nguon": f"Thingi10K {b['id']} (thing {b['thing']}, {b['license']}, {b['tac_gia']})"})
json.dump({"khuon": DS}, open(f"{E}/khuon/danh_sach.json", "w"), ensure_ascii=False, indent=1)
SH = dict(TV["tham_so_so_hoc"]); SH["atlas_G"] = {"gia_tri": AG, "ghi_chu": "E7: bước atlas ≤ h/2"}; SH["atlas_GB"] = {"gia_tri": AGB, "ghi_chu": "E7: khuôn trục dài ±1"}
SH["atlas_cache"] = {"gia_tri": "bo_dung_chung/e7mini/atlas_cache", "ghi_chu": "E7: lưu SDF atlas theo băm (mesh, G, GB)"}
D_PP, D_C = 0.2, 0.3
TL = float(os.environ.get("VO_TL", 1.0))
dt = {
    "phien_ban": "e7mini-co_khi-20261210", "sinh_boi": "e7mini/tao_dac_ta_e7.py", "don_vi": "1 = 10 mm",
    "pham_vi": "hai tầng: chi tiết cơ khí trong vỏ hộp có gân sàn + trụ vít (cố định)",
    "vo": {"ten": "vo", "hinh": "hop_gan", "nguon": f"E7 (thầy) × {TL:g}: hộp trong 200×150×100 mm, 4 gân sàn 2×20 mm, 4 trụ vít r 4 mm cao 30 mm (dày gân, bán kính trụ giữ nguyên)",
           "nua_canh": [10.0 * TL, 7.5 * TL, 5.0 * TL],
           "gan": [{"tam": [0.0, y * TL, -4.0 * TL], "nua": [10.0 * TL, 0.1, 1.0 * TL]} for y in (-4.5, -1.5, 1.5, 4.5)],
           "tru": [{"tam": [sx * (10.0 * TL - 0.4), sy * (7.5 * TL - 0.4), 0.0], "r": 0.4, "z": [-5.0 * TL, -2.0 * TL]} for sx in (-1, 1) for sy in (-1, 1)]},
    "luoi": {"kieu": "cuc_bo", "h": 0.05},
    "khuon": [],
    "thu_vien": {"T": {"co_san": {"chi_tiet": []},
                       "ai": {"tep_mac_dinh": f"{E}/khuon/danh_sach.json", "bien_moi_truong": "DS_E7", "thu_muc": f"{E}/khuon", "tien_to": "ck_",
                              "bo_qua_loai": [], "anh_xa_loai": {"chi_tiet": "chi_tiet"}, "dai_co": SIZE_RANGE_BY_TMPL,
                              "nguon_dai_co": "đường chéo hộp bao 20–50 mm (đổi theo khung trục dài = 2)"}}},
    "bo_phan": [{"ten": "chi_tiet", "vai": "nho", "dat_ten": "danh_so", "so_luong": {"ngau_nhien": [40, 41]}, "khuon": "thu_vien", "dai": [0.5, 3.0]}],
    "so_luong_thu_tu": ["chi_tiet"],
    "quan_he": {"chua": [{"a": "chi_tiet", "b": "vo", "t": D_C, "nguon": "E7: chi tiết trong vỏ, δ = 3 mm"}],
                "roi_lon": {"s": D_PP, "loai": [], "khe_cung_loai": {}, "nguon": "E7"},
                "roi_nho_lon": {"s": D_PP, "doi_tac": [], "doi_tac_thu_loai": [], "nguon": "E7"},
                "roi_nho_nho": {"s": D_PP, "mien_cung_loai": [], "khe_cung_loai": {"chi_tiet": D_PP}, "nguon": "E7: chi tiết–chi tiết rời, δ = 2 mm"},
                "roi_chieu": {"s": D_PP, "loai": ["chi_tiet"], "mien_cap": [], "mien_cung_loai": [], "khe_cung_loai": {"chi_tiet": D_PP}, "nguon": "E7: chi tiết–chi tiết rời, δ = 2 mm", "nguon_cung_loai": "E7"}},
    "khoi_tao": {"kieu": "do_thi"}, "rut_co_deu": True, "ngau_nhien": {"goc_lam_lai": None},
    "tham_so_khong_thuoc_luat": {}, "tham_so_so_hoc": SH,
}
json.dump(dt, open(f"{E}/dac_ta_e7mini" + ("" if TL == 1.0 else f"_tl{TL:g}") + ".json", "w"), ensure_ascii=False, indent=1)
print("khuon", len(DS), "dai_co e.g.", list(SIZE_RANGE_BY_TMPL.items())[:2])
