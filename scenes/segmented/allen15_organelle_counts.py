"""mat_do_n14_moi.py (13/12/2026) — PF bước 1c: SỐ BÀO QUAN cho tế bào mới theo ĐÚNG luật mật độ của N14 trong chương trình HAI PHA
(luật C của bo_dung_chung/n14d5/kha_thi_n14d5.py, 'd5'): cùng φ_eff TỔNG như trung vị ô tổng hợp D5 (φ_D5 = kha_thi.json muc_tieu.phi_eff_D5),
ti : ly = 3 : 1:   k = max(φ_D5 − cn/V_kd, 0) · V_kd / (3·v1_ti + v1_ly),  n_ti = max(1, round(3k)),  n_ly = max(1, round(k)).
Ở N14 cũ, V_kd / v1_ti / v1_ly / cn lấy từ 9 lượt đặt cũ của chính tế bào (trung vị). Tế bào mới CHƯA có lượt nào (và không được chạy lượt
đặt trước ghi trước) ⇒ thay bằng hai đại lượng CPU, KHÔNG cần lượt đặt (phải khai):
  V_kd  = trung vị trên một tập cố định vị trí trung thể của V_kd(S_roi = 0,3) tính đúng công thức phi_cam của bộ dựng (như vkd_dung_n14d5.py:
          cam = min(max(sn − D_er, (cos − 0,55)·r), sn), vùng = {sm < −T_mang} ∩ {cam > 0,3}, nút lưới chiếu), với trung thể ở các nút của
          VÙNG KHỞI TẠO trung thể trong đặc tả N14 (độ sâu trong màng ≥ T_mang + β + r̄, khe tới mặt nhân ∈ [S_roi + β + r̄, gan_tt_nhan + r̄],
          r̄ = giữa dải dai_trung_the), rút 256 nút bằng default_rng(20261213) trên danh sách nút sắp theo chỉ số (hoặc tất cả nếu ít hơn);
          tâm nhân = nhan_goc_um (điểm sâu nhất của nhân, = tư thế cố định của nhân trong bộ dựng).
  v1_ti, v1_ly, cn = TRUNG VỊ GỘP của 5 tế bào N14 cũ (kha_thi.json; luật cỡ bào quan không phụ thuộc tế bào).
KIỂM HỢP LỆ (chạy trên 5 tế bào N14 cũ, in ra, ghi vào tệp ra): V_kd đại diện so với trung vị V_kd 9 lượt cũ, và số (n_ti, n_ly) theo luật đại diện
so với số đóng băng trong so_luong_n14d5.json. Chỉ mô tả; số của tế bào mới luôn theo luật đại diện (không chỉnh sau khi xem).
Dùng: python mat_do_n14_moi.py <ra.json> <CellId mới>...   (CPU nhẹ; nice 19)."""
import os, sys, json, hashlib
import numpy as np
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep/"); B = R + "bo_dung_chung/"
KT = json.load(open(B + "n14d5/kha_thi.json")); COUNTS_OLD = json.load(open(B + "n14d5/so_luong_n14d5.json"))["so_luong"]["d5"]
PHI = KT["muc_tieu"]["phi_eff_D5"]; OLD_CELLS = ["798836", "989830", "593409", "707681", "997092"]
V1_MITO = float(np.median([KT["te_bao"][c]["v1_ti"] for c in OLD_CELLS])); V1L = float(np.median([KT["te_bao"][c]["v1_ly"] for c in OLD_CELLS])); CN = float(np.median([KT["te_bao"][c]["cn_um3"] for c in OLD_CELLS]))
H1 = 23 / 128; BETA = 0.3112278794850326; D_ER = 2.0; CK = 0.55; TM = 0.5; S_DISJOINT = 0.3; SEED_BASE = 20261213; M_NODE = 256
def tham_so(dt):
    PARAMS = json.load(open(dt))["tham_so_khong_thuoc_luat"]; g = lambda k: PARAMS[k]["gia_tri"]
    assert abs(g("T_mang") - TM) < 1e-12 and abs(g("S_roi") - S_DISJOINT) < 1e-12 and abs(g("D_er") - D_ER) < 1e-12
    return float(g("gan_tt_nhan")), float(np.mean(g("dai_trung_the")))
def V_kd_dai_dien(cell_dir, dt):
    z = np.load(cell_dir + "sdf.npz"); NV = z["NV"]; AV = z["AV"]; meta = json.load(open(cell_dir + "meta.json"))
    sm = z["sdf"][2:2 * NV[0] + 2:2, 2:2 * NV[1] + 2:2, 2:2 * NV[2] + 2:2]; sn = z["sdf_nhan"][2:2 * NV[0] + 2:2, 2:2 * NV[1] + 2:2, 2:2 * NV[2] + 2:2]
    ax = [(-AV[i] + H1 / 2 + np.arange(NV[i]) * H1) for i in range(3)]; X = np.stack(np.meshgrid(*ax, indexing="ij"), -1)
    tn = np.array(meta["nhan_goc_um"]); gan, rb = tham_so(dt)
    vung = (sm <= -(TM + BETA + rb)) & (sn >= S_DISJOINT + BETA + rb) & (sn <= gan + rb)
    idx = np.flatnonzero(vung.ravel()); rg = np.random.default_rng(SEED_BASE); pick = idx if len(idx) <= M_NODE else np.sort(rg.choice(idx, M_NODE, replace=False))
    tr = sm < -TM; d = X - tn; rr = np.linalg.norm(d, axis=-1); V = []
    for j in pick:
        t_cand = X.reshape(-1, 3)[j]; u = (t_cand - tn) / np.linalg.norm(t_cand - tn); cosv = (d @ u) / np.maximum(rr, 1e-9)
        cam = np.minimum(np.maximum(sn - D_ER, (cosv - CK) * rr), sn); V.append(float((tr & (cam > S_DISJOINT)).sum()) * H1 ** 3)
    return float(np.median(V)), {"n_nut_vung": int(len(idx)), "n_nut_rut": int(len(pick)), "V_min": float(min(V)), "V_max": float(max(V)), "gan_tt_nhan": gan, "r_tb": rb}
def rule_C(Vkd):
    k = max(PHI - CN / Vkd, 0) * Vkd / (3 * V1_MITO + V1L); return max(1, round(3 * k)), max(1, round(k))
def mot(c, cell_dir, dt):
    V, info = V_kd_dai_dien(cell_dir, dt); n = rule_C(V); return {"V_kd_dai_dien": V, **info, "ti_the": n[0], "lysosome": n[1]}
if __name__ == "__main__":
    ra = sys.argv[1]; moi = sys.argv[2:]; assert not os.path.exists(ra), "refusing to overwrite"
    out = {"ma": os.path.abspath(__file__), "md5_ma": hashlib.md5(open(__file__, "rb").read()).hexdigest(), "luat": __doc__, "phi_D5": PHI,
           "v1_ti": V1_MITO, "v1_ly": V1L, "cn_um3": CN, "kiem_hop_le_cu": {}, "moi": {}}
    for c in OLD_CELLS:
        x = mot(c, B + f"n14/te_bao/{c}/", B + f"n14/dac_ta/dong_vat_n14_{c}.json")
        x.update(V_kd_9_luot_cu=KT["te_bao"][c]["V_kd"], so_dong_bang=[COUNTS_OLD[c]["ti_the"], COUNTS_OLD[c]["lysosome"]], lech_V_kd_tuong_doi=x["V_kd_dai_dien"] / KT["te_bao"][c]["V_kd"] - 1)
        out["kiem_hop_le_cu"][c] = x; print("CU", c, round(x["V_kd_dai_dien"], 1), "vs", round(x["V_kd_9_luot_cu"], 1), "so", (x["ti_the"], x["lysosome"]), "vs", x["so_dong_bang"], flush=True)
    for c in moi:
        x = mot(c, B + f"n14_moi/te_bao/{c}/", B + f"n14_moi/dac_ta/dong_vat_n14_{c}.json"); out["moi"][c] = x
        print("MOI", c, round(x["V_kd_dai_dien"], 1), (x["ti_the"], x["lysosome"]), flush=True)
    json.dump(out, open(ra, "w"), ensure_ascii=False, indent=1)
