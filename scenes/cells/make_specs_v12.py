"""tao_dac_ta_v12 — generates builder specs from the FROZEN v1.2 fact rule set (11/11/2026).
Reads three JSON files (animal fact rules, plant fact rules, convention parameters), records their SHA-256 hashes in the spec, then generates:
  dac_ta/v12/dong_vat_v12.json            (animal; libraries T and A; densities D1–D5 selected via --so at run time)
  dac_ta/v12/dong_vat_v12_khe{0.1,0.5}.json (gap sensitivity chung.khe_roi; everything else unchanged)
  dac_ta/v12/thuc_vat_v12.json            (plant, procedural templates, box 80×32×32, nucleus 6,0–7 µm)
  dac_ta/v12/thuc_vat_v12_ai.json         (plant, library A = gated AI templates)
  dac_ta/v12/TRUY_VET_v12.json            (every geometric number → fact-rule id or parameter id; numbers without id)
Traceability rule: each tham_so_khong_thuoc_luat entry carries 'id_v12' (parameter id) and/or 'luat_v12' (fact-rule id).
Numbers in tham_so_so_hoc are numerical solver parameters (v1.2 'khong_gom': they belong to the code), not geometric numbers of the cell,
except entries marked 'hinh_hoc_chua_co_id' (listed in TRUY_VET as limitations).
No numbers are added on its own: any number without an id goes into the 'chua_co_id' list and is reported.
Usage (on the server, directory ch3_tebao_dep):  python bo_dung_chung/ma3/make_specs_v12.py <directory with the 3 v1.2 JSON files>"""
import copy, hashlib, json, math, os, sys
import numpy as np

LD = sys.argv[1]; OUT = "dac_ta/v12"; os.makedirs(OUT, exist_ok=True)
FILES = {"dv": "luat_su_that_dong_vat_v1_2_20261111.json", "tv": "luat_su_that_thuc_vat_v1_2_20261111.json", "ts": "tham_so_quy_uoc_v1_2_20261111.json"}
HASHES = {k: hashlib.sha256(open(f"{LD}/{f}", "rb").read()).hexdigest() for k, f in FILES.items()}
FROZEN = {"luat_su_that_dong_vat_v1_2_20261111.json": "fdc3d2de08235c969ec91cc7bd7bafccb5f47f112d8d9348b80856d366223f1c",
             "luat_su_that_thuc_vat_v1_2_20261111.json": "aea7e271b1d489e3d1719bc5de6d06f9146c65ea589e701b64de7cf74823d199",
             "tham_so_quy_uoc_v1_2_20261111.json": "96e681dba80787609ad9f9de6153d6ce393ff255ff4f06ca38deef5214d6e0e4"}
for k, f in FILES.items(): assert HASHES[k] == FROZEN[f], f"hash {f} differs from frozen version"
L = {k: json.load(open(f"{LD}/{f}")) for k, f in FILES.items()}
P = {p["id"]: p for p in L["ts"]["tham_so"]}
RULEBOOK = {v: {r["id"]: r for r in L[v]["luat"]} for v in ("dv", "tv")}
SOURCES = {"tep": {f: HASHES[k] for k, f in FILES.items()}, "ghi_chu": "SHA-256 khớp DONG_BANG_LuatSuThat_v1_2.txt"}
TRACE = {"dong_vat": [], "thuc_vat": [], "chua_co_id": [], "kiem_su_that": [], "mau_thuan_xu_ly": []}

def p(i): return copy.deepcopy(P[i]["gia_tri"])
def cond(vat, lid, loai, a=None):
    m = RULEBOOK[vat][lid]["may"]; ds = m["dieu_kien"] if m["loai"] == "nhom" else [m]
    for d in ds:
        if d["loai"] == loai and (a is None or d.get("a") == a): return d
    raise KeyError((vat, lid, loai, a))
def kiem(vat, ten, dat, chi_tiet):
    TRACE["kiem_su_that"].append({"vat": vat, "kiem": ten, "dat": bool(dat), "chi_tiet": chi_tiet})
    if not dat: print("!! FACT CHECK FAILED:", vat, ten, chi_tiet)

dv = json.load(open("dac_ta/chaylai_mh1_nn1.json"))
PARAMS = dv["tham_so_khong_thuoc_luat"]
COUNT_KEYS = {"so_ti_the", "so_lysosome", "so_nhan_con"}
for k, v in PARAMS.items():
    i = "dv." + k
    if i not in P: TRACE["chua_co_id"].append({"vat": "dv", "khoa": k, "gia_tri": v["gia_tri"]}); continue
    g = p(i)
    if k in COUNT_KEYS: g = [g[0], g[1] + 1]
    cu = v["gia_tri"]; v.clear()
    v.update(gia_tri=g, id_v12=i, nhan_v12=P[i]["nhan"], loai_ly_do=P[i]["loai_ly_do"], luat_v12=P[i].get("tach_tu_luat_su_that", []) + P[i].get("tuong_tac_luat_su_that", []),
             y_nghia=P[i].get("y_nghia", P[i].get("vi_sao", "")), gia_tri_cu=cu)
    TRACE["dong_vat"].append({"khoa": k, "id": i, "gia_tri": g, "doi": g != cu})
assert PARAMS["S_roi"]["gia_tri"] == P["chung.khe_roi"]["theo_cap"]["dv"]["mac_dinh"]
PARAMS["S_roi"]["id_v12_trung"] = "chung.khe_roi.theo_cap.dv.mac_dinh"

SAME_TYPE_GAP = p("chung.khe_cung_loai")["dv"]
for t_, s_ in SAME_TYPE_GAP.items():
    PARAMS[f"kcl_{t_}"] = {"gia_tri": s_, "id_v12": f"chung.khe_cung_loai.dv.{t_}", "luat_v12": ["dv:M.h"], "y_nghia": f"khe cùng loại {t_} (0 = chỉ còn sự thật M.h: được chạm, không giao)"}
    TRACE["dong_vat"].append({"khoa": f"kcl_{t_}", "id": f"chung.khe_cung_loai.dv.{t_}", "gia_tri": s_})
q = dv["quan_he"]
q["roi_lon"]["khe_cung_loai"] = {"nhan_con": "@kcl_nhan_con"}
q["roi_nho_nho"]["khe_cung_loai"] = {"lysosome": "@kcl_lysosome", "ti_the": "@kcl_ti_the"}
q["roi_nho_nho"]["mien_cung_loai"] = "@mien_cung_loai"; q["roi_chieu"]["mien_cung_loai"] = "@mien_cung_loai"
q["roi_chieu"]["khe_cung_loai"] = {"lysosome": "@kcl_lysosome", "nhan_con": "@kcl_nhan_con", "ti_the": "@kcl_ti_the"}
assert PARAMS["mien_cung_loai"]["gia_tri"] == []
TRACE["mau_thuan_xu_ly"].append({"luat": "M.h", "xu_ly": "SỬA: dv.mien_cung_loai = [] (v1.2); cặp cùng loại lysosome/nhân con khe 0 (chung.khe_cung_loai), ti thể 0,3"})

COUNT = dv["tham_so_so_hoc"]
COUNT["thu_loai_M"] = dict(COUNT["thu_loai_M"], gia_tri="@M_kiem_vong", y_nghia="[số học] điểm mẫu mặt ứng viên thử–loại = M_kiem_vong (cùng số điểm với phép kiểm vòng của PLACE; v12 đối xứng nhánh)")
COUNT["bien_mang_he_so"] = {"gia_tri": "tu_dong", "y_nghia": "[số học] biên hàng màng β_M = hệ số·β; tu_dong = (1 + L_M)/2 với L_M hằng Lipschitz của trường màng (MoHinhToan 7.1.3)", "nhan": "so_hoc"}

fr = cond("dv", "4.3b", "kich_thuoc", "ti_the")["rong"]; st = PARAMS["dai_ti_the"]["gia_tri"]; ro = [2 * r * s for r, _ in PARAMS["khuon_ong"]["gia_tri"] for s in st]
kiem("dv", "4.3b bề rộng ống thủ tục ⊂ 0,2–1 µm", fr[0] <= min(ro) and max(ro) <= fr[1], {"rong_min": min(ro), "rong_max": max(ro), "su_that": fr})
TRACE["mau_thuan_xu_ly"].append({"luat": "4.3b", "xu_ly": f"ĐÃ THOẢ theo số khuôn: bề rộng {min(ro):.2f}–{max(ro):.2f} µm ⊂ {fr} (dv.khuon_ong × dv.dai_ti_the); khuôn AI kiểm ở dưới"})
fn = cond("dv", "1.5", "kich_thuoc", "nhan")["duong_kinh"]; tr = cond("dv", "1.5", "ti_le_the_tich", "nhan")["khoang"]; ax = PARAMS["khuon_nhan_truc"]["gia_tri"]; R = PARAMS["R_vo"]["gia_tri"]
de = [2 * s * (ax[0] * ax[1] * ax[2]) ** (1 / 3) for s in PARAMS["dai_nhan"]["gia_tri"]]; vr = [(d / (2 * R)) ** 3 for d in de]
kiem("dv", "1.5 nhân thủ tục: đường kính tương đương ⊂ 5–10, tỉ lệ thể tích ⊂ 0,043–0,216 (màng cầu R, chưa trừ gợn)", fn[0] <= de[0] and de[1] <= fn[1] and tr[0] <= vr[0] and vr[1] <= tr[1], {"d_tuong_duong": de, "ti_le": vr})
fl = cond("dv", "4.6a", "kich_thuoc", "lysosome")["duong_kinh"]; dl = [2 * x for x in PARAMS["dai_lysosome"]["gia_tri"]]
kiem("dv", "4.6a lysosome thủ tục", fl[0] <= dl[0] and dl[1] <= fl[1], {"d": dl, "su_that": fl})
fc = cond("dv", "4.2a", "kich_thuoc", "nhan_con")["duong_kinh"]; dc = [2 * x for x in PARAMS["dai_nhan_con"]["gia_tri"]]; nc = PARAMS["so_nhan_con"]["gia_tri"]
n42 = cond("dv", "4.2a", "so_luong", "nhan_con")["khoang"]
kiem("dv", "4.2a nhân con cỡ + số", fc[0] <= dc[0] and dc[1] <= fc[1] and nc[0] >= n42[0] and nc[1] - 1 <= n42[1], {"d": dc, "so": nc, "su_that_so": n42})
try:
    import trimesh
    ds = json.load(open("ai/khuon_chon/danh_sach_v2.json"))["khuon"]; ai_measured = {}
    for k_ in ds:
        z = np.load(f"ai/khuon_chon/{k_['ten']}.npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
        e = np.ptp(V, 0); V = V[:, np.argsort(-e)]; e = np.ptp(V, 0); V = V * COUNT["ai_dai_truc"]["gia_tri"] / e.max(); e = np.ptp(V, 0)
        m = trimesh.Trimesh(V, z["f"], process=True); ai_measured[k_["ten"]] = {"loai": k_["loai"], "ext": e.tolist(), "V": float(abs(m.volume))}
    import igl
    SIZE_RANGE_AI = {}
    for t_, (lo, hi) in (("ti_the", PARAMS["dai_ti_the"]["gia_tri"]), ("lysosome", PARAMS["dai_lysosome"]["gia_tri"])):
        for n_, a_ in ai_measured.items():
            if a_["loai"] != t_: continue
            if t_ == "ti_the":
                z = np.load(f"ai/khuon_chon/{n_}.npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
                e = np.ptp(V, 0); V = V[:, np.argsort(-e)]; V = V * COUNT["ai_dai_truc"]["gia_tri"] / np.ptp(V, 0).max()
                g1 = [np.linspace(V[:, j].min(), V[:, j].max(), 96) for j in range(3)]; G3 = np.stack(np.meshgrid(*g1, indexing="ij"), -1).reshape(-1, 3)
                mm = trimesh.Trimesh(V, z["f"], process=True)
                if mm.volume < 0: mm.invert()
                r_in = float(-igl.signed_distance(G3, np.asarray(mm.vertices, float), np.asarray(mm.faces, np.int64))[0].min())
                lo2 = max(lo, fr[0] / (2 * r_in)); hi2 = min(hi, fr[1] / (2 * r_in)); SIZE_RANGE_AI[n_] = [lo2, hi2]
                kiem("dv", f"4.3b khuôn AI {n_}: độ dày 2·r_trong·s ⊂ 0,2–1 sau khi thu hẹp dải cỡ", lo2 <= hi2, {"r_trong_khuon": r_in, "dai_co": [lo2, hi2], "do_day_um": [2 * r_in * lo2, 2 * r_in * hi2], "thu_hep": [lo2 != lo, hi2 != hi]})
            else: kiem("dv", f"4.6a khuôn AI {n_}: trục dài × s ⊂ 0,1–1,2", fl[0] <= 2 * lo and 2 * hi <= fl[1], {"d": [2 * lo, 2 * hi]})
    dv["thu_vien"]["A"]["ai"]["dai_co"] = SIZE_RANGE_AI; dv["thu_vien"]["A"]["ai"]["nguon_dai_co"] = "4.3b (độ dày cục bộ) ∩ dv.dai_ti_the — tao_dac_ta_v12.py"
    for n_, a_ in ai_measured.items():
        if a_["loai"] != "nhan": continue
        lo, hi = PARAMS["dai_nhan"]["gia_tri"]; into = [2 * (3 * a_["V"] * s ** 3 / (4 * math.pi)) ** (1 / 3) for s in (lo, hi)]
        kiem("dv", f"1.5 khuôn AI {n_}: đường kính tương đương ⊂ 5–10", fn[0] <= into[0] and into[1] <= fn[1], {"d_tuong_duong": into})
except FileNotFoundError as e_: TRACE["kiem_su_that"].append({"vat": "dv", "kiem": "khuôn AI", "dat": None, "chi_tiet": str(e_)})

c48 = cond("dv", "4.8a", "kich_thuoc", "trung_tu"); g48 = cond("dv", "4.8a", "huong", "trung_tu"); n48 = cond("dv", "4.8a", "so_luong", "trung_tu")
c45 = cond("dv", "4.5a", "kich_thuoc", "tui_golgi"); n45 = cond("dv", "4.5a", "so_luong", "tui_golgi")
PARAMS["so_tui_golgi_ve"] = {"gia_tri": p("dv.so_tui_golgi_ve"), "id_v12": "dv.so_tui_golgi_ve", "luat_v12": ["dv:4.5a"], "y_nghia": "số túi Golgi vẽ (khoảng đóng, ⊂ 4–11)"}
TRACE["dong_vat"].append({"khoa": "so_tui_golgi_ve", "id": "dv.so_tui_golgi_ve", "gia_tri": PARAMS["so_tui_golgi_ve"]["gia_tri"]})
assert n45["khoang"][0] <= PARAMS["so_tui_golgi_ve"]["gia_tri"][0] and PARAMS["so_tui_golgi_ve"]["gia_tri"][1] <= n45["khoang"][1]
dv["tang2"] = [
  {"loai": "trung_tu", "cha": "trung_the", "kieu": "hai_tru_vuong_goc", "so": n48["khoang"], "dai": c48["dai"], "rong": c48["rong"], "goc_do": g48["goc_do"],
   "nguon": "4.8a", "ghi_chu": "hai trụ bo tròn (dài, rộng rút đều trong dải sự thật), trục vuông góc 90°, tiếp xúc (M.h: được chạm), tâm tại điểm sâu nhất của khối trung thể; cha là khối bao dv.khuon_trung_the"},
  {"loai": "tui_golgi", "cha": "golgi", "kieu": "chong_dia", "so": "@so_tui_golgi_ve", "rong": c45["rong"], "nguon": "4.5a",
   "ghi_chu": "chồng n đĩa phẳng đồng trục dọc trục ngắn của khối Golgi (n rút đều trong dv.so_tui_golgi_ve = 4–8, ⊂ sự thật 4–11); đường kính rút đều trong 0,7–1,1; bề dày = khe = H/(2n−1), H do mép đĩa ngoài cùng chạm vỏ elip (không có hằng số tự do)"}]
TRACE["mau_thuan_xu_ly"] += [{"luat": "4.8a", "xu_ly": "SỬA (cờ --tang2): hai trung tử trụ, dài/rộng theo 4.8a, vuông góc 90° ≥ dv.goc_vuong_toi_thieu; khối cầu dv.dai_trung_the giữ làm vỏ bao để sắp đặt"},
                            {"luat": "4.5a", "xu_ly": "SỬA (cờ --tang2): chồng 4–8 túi dẹt rời nhau, rộng 0,7–1,1; khối elip dv.dai_golgi giữ làm vỏ bao để sắp đặt"},
                            {"luat": "M.d", "xu_ly": "GIỚI HẠN CÓ CHỦ ĐÍCH: nhân đặc một khối; vỏ hai lớp + lỗ nhân là chi tiết tầng 2 chưa dựng (khoang 20–50 nm dưới lưới h1 ≈ 0,18 µm)"},
                            {"luat": "M.e", "xu_ly": "GIỚI HẠN CÓ CHỦ ĐÍCH: ti thể ống đặc, không mào (tầng 2 chưa dựng)"},
                            {"luat": "4.4a", "xu_ly": "THOẢ theo cấu tạo cho vế 'liền màng ngoài nhân': mép trong vành ER = mặt không của trường nhân trên cùng lưới (dv.er_trong = 0) và cặp ER–nhân không có hàng chiếu (dv.mien_cap) ⇒ hai mesh chung mặt; bộ dựng đo khe ER–nhân trong lượt thử. Vế 'trải khắp chất tế bào' là GIỚI HẠN (dv.pham_vi_ve_er)"}]
dv["phien_ban"] = "v12-dong_vat-20261111"; dv["muc_dich"] = "Đặc tả sinh từ bộ luật sự thật v1.2 ĐÓNG BĂNG (luật + tham số quy ước); khung cấu trúc từ chaylai_mh1_nn1 (v3 + M.h)."
dv["tep_luat"] = SOURCES; dv["sinh_boi"] = "tao_dac_ta_v12.py"
json.dump(dv, open(f"{OUT}/dong_vat_v12.json", "w"), ensure_ascii=False, indent=1)
for khe in (0.1, 0.5):
    d2 = copy.deepcopy(dv); d2["tham_so_khong_thuoc_luat"]["S_roi"]["gia_tri"] = khe; d2["tham_so_khong_thuoc_luat"]["S_roi"]["do_nhay"] = f"đổi từ 0,3 sang {khe} (độ nhạy đăng ký trước)"
    d2["phien_ban"] = f"v12-dong_vat-khe{khe}-20261111"; json.dump(d2, open(f"{OUT}/dong_vat_v12_khe{khe}.json", "w"), ensure_ascii=False, indent=1)

plant0 = json.load(open("dac_ta/thuc_vat_v1_4.json")); plantA = json.load(open("dac_ta/thuc_vat_v1_4_ai.json"))
POSES = {}
def ts(k, g, i=None, luat=(), y="", so_hoc=False):
    POSES[k] = {"gia_tri": g, "id_v12": i, "luat_v12": list(luat), "y_nghia": y}
    TRACE["thuc_vat"].append({"khoa": k, "id": i, "luat": list(luat), "gia_tri": g})
    if i is None and not luat: TRACE["chua_co_id"].append({"vat": "tv", "khoa": k, "gia_tri": g, "y_nghia": y})
    return "@" + k
vach = p("tv.kich_thuoc_vach")
vo = {"ten": "mang", "hinh": p("tv.hinh_vo"), "nua_canh": [ts("nua_canh_x", vach["dai"] / 2, "tv.kich_thuoc_vach"), ts("nua_canh_y", vach["rong"] / 2, "tv.kich_thuoc_vach"), ts("nua_canh_z", vach["cao"] / 2, "tv.kich_thuoc_vach")],
      "ban_kinh_bo": ts("ban_kinh_bo", vach["ban_kinh_bo"], "tv.kich_thuoc_vach"),
      "lop": [{"ten": "vach", "day": ts("day_vach", p("tv.day_vach"), "tv.day_vach", ["tv:2.3a"]), "nguon": "2.3a"}, {"ten": "mang", "day": ts("day_mang", p("tv.day_mang"), "tv.day_mang"), "nguon": "2.1/2.3a"}], "nguon": "2.2a"}

CHLORO = p("tv.kich_thuoc_luc_lap_ve"); MITO = p("tv.kich_thuoc_ti_the_ve"); GV = p("tv.golgi_ve"); NUC_DIAM = p("tv.duong_kinh_nhan"); DP = p("tv.duong_kinh_peroxisome_ve")
NUM_t = plant0["tham_so_so_hoc"]
def ho(k, mien):
    g = NUM_t[k]["gia_tri"]; assert all(mien[0] <= x <= mien[1] for x in g), (k, g, mien); NUM_t[k]["suy_ra_tu"] = mien; return g
khuon = []
for i_, q_ in enumerate(ho("tk_nua_day", [CHLORO["day"][0] / CHLORO["duong_kinh"][1], CHLORO["day"][1] / CHLORO["duong_kinh"][0]])):
    lo = max(CHLORO["duong_kinh"][0] / 2, CHLORO["day"][0] / (2 * q_)); hi = min(CHLORO["duong_kinh"][1] / 2, CHLORO["day"][1] / (2 * q_)); assert lo <= hi
    khuon.append({"ten": f"thau_kinh{i_}", "hinh": "thau_kinh", "nua_day": q_, "dai_co": [lo, hi], "nguon": "2.7c/2.7d", "id_v12": "tv.kich_thuoc_luc_lap_ve"})
for i_, r_ in enumerate(ho("nang_r", [MITO["rong"][0] / MITO["dai"][1], MITO["rong"][1] / MITO["dai"][0]])):
    lo = max(MITO["dai"][0] / 2, MITO["rong"][0] / (2 * r_)); hi = min(MITO["dai"][1] / 2, MITO["rong"][1] / (2 * r_)); assert lo <= hi
    khuon.append({"ten": f"nang{i_}", "hinh": "nang", "nua_dai": 1.0, "r": r_, "dai_co": [lo, hi], "nguon": "tham số", "id_v12": "tv.kich_thuoc_ti_the_ve"})
fillet_ratio = ts("tru_bo_ti", 0.1, None, (), "bán kính bo mép trụ Golgi / bán kính (v1.4 cho_duyet; v1.2 KHÔNG có id) — hình học chưa có id")
for i_, c_ in enumerate(ho("tru_nua_cao", [GV["day_chong"][0] / GV["rong"][1], GV["day_chong"][1] / GV["rong"][0]])):
    lo = max(GV["rong"][0] / 2, GV["day_chong"][0] / (2 * c_)); hi = min(GV["rong"][1] / 2, GV["day_chong"][1] / (2 * c_)); assert lo <= hi
    khuon.append({"ten": f"tru{i_}", "hinh": "tru_bo", "ban_kinh": 1.0, "nua_cao": c_, "bo": fillet_ratio, "dai_co": [lo, hi], "nguon": "tham số", "id_v12": "tv.golgi_ve"})
khuon += [{"ten": "cau_nhan", "hinh": "cau", "ban_kinh": 1.0, "dai_co": [NUC_DIAM[0] / 2, NUC_DIAM[1] / 2], "nguon": "2.6e", "id_v12": "tv.duong_kinh_nhan"},
          {"ten": "cau_per", "hinh": "cau", "ban_kinh": 1.0, "dai_co": [DP[0] / 2, DP[1] / 2], "nguon": "5.7a", "id_v12": "tv.duong_kinh_peroxisome_ve"}]
f57 = cond("tv", "5.7a", "kich_thuoc", "peroxisome")["duong_kinh"]; kiem("tv", "5.7a peroxisome", f57[0] <= DP[0] and DP[1] <= f57[1], {"d": DP})
f27 = RULEBOOK["tv"]["2.7d"]["may"]; dd_ = [2 * k_["dai_co"][j] for k_ in khuon if k_["hinh"] == "thau_kinh" for j in (0, 1)]
th_ = [2 * k_["nua_day"] * k_["dai_co"][j] for k_ in khuon if k_["hinh"] == "thau_kinh" for j in (0, 1)]
kiem("tv", "2.7d lục lạp: đường kính ⊂ 4–10, dày ⊂ 1,11–2,5", f27["duong_kinh"][0] <= min(dd_) and max(dd_) <= f27["duong_kinh"][1] and f27["day"][0] <= min(th_) and max(th_) <= f27["day"][1] + 1e-9, {"d": [min(dd_), max(dd_)], "day": [min(th_), max(th_)]})
kk = P["tv.kich_thuoc_vach"]["kiem_kha_thi"]; Vmax = max(kk["the_tich_trong_mang_pL"].values()) * 1000; Vmin = min(kk["the_tich_trong_mang_pL"].values()) * 1000
f26 = cond("tv", "2.6e", "ti_le_the_tich", "nhan")["khoang"]
kiem("tv", "2.6e nhân cầu: V/V_trong ∈ 0,16–2,3 % ở hai cực", f26[0] <= 4 / 3 * math.pi * (NUC_DIAM[0] / 2) ** 3 / Vmax and 4 / 3 * math.pi * (NUC_DIAM[1] / 2) ** 3 / Vmin <= f26[1],
     {"ti_le_min": 4 / 3 * math.pi * (NUC_DIAM[0] / 2) ** 3 / Vmax, "ti_le_max": 4 / 3 * math.pi * (NUC_DIAM[1] / 2) ** 3 / Vmin})
f22 = cond("tv", "2.2a", "kich_thuoc", "mang")["the_tich_trong_pL"]; kiem("tv", "2.2a thể tích trong màng 60–100 pL (kiem_kha_thi v1.2)", f22[0] * 1000 <= Vmin and Vmax <= f22[1] * 1000, {"pL": [Vmin / 1000, Vmax / 1000]})
TRACE["mau_thuan_xu_ly"] += [{"luat": "2.2a", "xu_ly": "SỬA: hộp tv.kich_thuoc_vach 80×32×32 µm bo 3"}, {"luat": "2.6e", "xu_ly": "SỬA: nhân tv.duong_kinh_nhan 6,0–7,0 µm (khuôn AI: cận dưới nâng theo thể tích khuôn, xem dưới)"},
                            {"luat": "(chung)", "xu_ly": "bộ dựng thật cho thực vật = botri_chung_v12 (lưới cục bộ); lượt thử ở mục 4"}]
def dem(i): g = p(i); return {"ngau_nhien": [g[0], g[1] + 1]}
def sl(k): return [x["ten"] for x in khuon if x["ten"].startswith(k)]
bo_phan = [{"ten": "nhan", "vai": "lon", "dat_ten": "don", "so_luong": 1, "khuon": "thu_vien", "dai": [NUC_DIAM[0] / 2, NUC_DIAM[1] / 2], "nguon": "2.1/2.6e", "id_v12": "tv.so_nhan/tv.duong_kinh_nhan"}]
assert p("tv.so_nhan") == 1
for ten, pre, ns, i_ in (("luc_lap", "thau_kinh", "2.1/2.7d", "tv.so_luc_lap"), ("ti_the", "nang", "M.d", "tv.so_ti_the"), ("golgi", "tru", "5.6a", "tv.so_golgi"), ("peroxisome", "cau_per", "5.7a", "tv.so_peroxisome")):
    ks = [x for x in khuon if x["ten"].startswith(pre)]
    bo_phan.append({"ten": ten, "vai": "nho", "dat_ten": "danh_so", "so_luong": dem(i_), "khuon": "thu_vien", "dai": [min(x["dai_co"][0] for x in ks), max(x["dai_co"][1] for x in ks)], "nguon": ns, "id_v12": i_})
kiem("tv", "5.6a ≥ 2 thể Golgi", p("tv.so_golgi")[0] >= 2, p("tv.so_golgi"))
bo_phan += [{"ten": "luoi_noi_chat", "vai": "phu_thuoc", "nguon": "5.4a", "id_v12": "tv.luoi_noi_chat_ve"}, {"ten": "khong_bao", "vai": "phu_thuoc", "nguon": "2.4a/2.4b", "id_v12": "tv.cach_dung_khong_bao"}]
SOLID_TYPES = ["nhan", "luc_lap", "ti_the", "golgi", "peroxisome"]
thu_vien = {"T": {"co_san": {"nhan": ["cau_nhan"], "luc_lap": sl("thau_kinh"), "ti_the": sl("nang"), "golgi": sl("tru"), "peroxisome": ["cau_per"]}}}
GAP_DISJOINT = P["chung.khe_roi"]; s_c = ts("khe_roi", GAP_DISJOINT["theo_cap"]["tv"]["mac_dinh"], "chung.khe_roi", ["tv:M.c₀"], "khe rời khác loại (thực vật)")
t_nucleus = ts("khe_nhan_mang", p("tv.khe_nhan_mang")[0], "tv.khe_nhan_mang", ["tv:2.6b"], "khe nhân–màng (cận dưới)")
t_chloroplast = ts("khe_luc_lap_mang", p("tv.khe_luc_lap_mang")[0], "tv.khe_luc_lap_mang", ["tv:2.7b"], "khe lục lạp–màng (cận dưới)")
t_other = ts("khe_chua_mang", GAP_DISJOINT["theo_cap"]["tv"]["mac_dinh"], "chung.khe_roi", ["tv:M.a"], "khe bào quan–màng (v1.4 K.1 t 0,3 → chung.khe_roi)")
SAME_TYPE_GAP_T = p("chung.khe_cung_loai")["tv"]
same_type_gap = {t_: ts(f"kcl_{t_}", SAME_TYPE_GAP_T[t_], f"chung.khe_cung_loai.tv.{t_}", ["tv:M.h"]) for t_ in ("luc_lap", "ti_the", "peroxisome")}
same_type_gap["golgi"] = ts("khe_golgi_golgi", p("tv.khe_golgi_golgi"), "tv.khe_golgi_golgi", ["tv:5.6a"], "khe Golgi–Golgi (> 0 theo 5.6a; 2 µm là tham số)")
quan_he = {
  "chua": [{"a": "nhan", "b": "mang", "t": t_nucleus, "nguon": "2.1/2.6b"}, {"a": "luc_lap", "b": "mang", "t": t_chloroplast, "nguon": "2.1/2.7b"}] +
          [{"a": t_, "b": "mang", "t": t_other, "nguon": "M.a"} for t_ in ("ti_the", "golgi", "peroxisome")],
  "roi_lon": {"s": s_c, "loai": ["nhan"], "khe_cung_loai": {}, "nguon": "M.c₀"},
  "roi_nho_lon": {"s": s_c, "doi_tac": ["nhan"], "doi_tac_thu_loai": ["nhan"]},
  "roi_nho_nho": {"s": s_c, "mien_cung_loai": [], "khe_cung_loai": dict(same_type_gap)},
  "roi_chieu": {"s": s_c, "loai": SOLID_TYPES, "mien_cap": [], "mien_cung_loai": [], "khe_cung_loai": dict(same_type_gap), "nguon": "M.c₀", "nguon_cung_loai": "M.h/5.6a"},
  "gan": [{"a": "nhan", "b": "mang", "toi_da": ts("gan_nhan_mang", p("tv.gan_nhan_mang_toi_da"), "tv.gan_nhan_mang_toi_da", ["tv:2.6b"]), "nguon": "2.6b"}],
  "gan_nho": [{"a": "luc_lap", "b": ["mang"], "toi_da": ts("gan_luc_lap_mang", p("tv.gan_luc_lap_mang_toi_da"), "tv.gan_luc_lap_mang_toi_da", ["tv:2.7b"]), "do": "mau", "trong_so": "@w_gan_cung", "nguon": "2.7b"}] +
             [{"a": a_, "b": ["mang", "nhan"], "toi_da": ts("gan_mang_hoac_nhan", p("tv.gan_mang_hoac_nhan"), "tv.gan_mang_hoac_nhan", ["tv:M.d"]), "do": "mau", "trong_so": "@w_gan_cung", "nguon": "M.d"} for a_ in ("ti_the", "golgi", "peroxisome")],
  "huong": [{"a": "luc_lap", "lech_toi_da_do": ts("lech_huong_luc_lap", p("tv.lech_huong_luc_lap"), "tv.lech_huong_luc_lap", ["tv:2.7f"]), "trong_so": "@w_huong", "nguon": "2.7f"}],
  "lien_khoi_mien": [x for x in p("tv.lien_khoi_mien") if x in SOLID_TYPES + ["luoi_noi_chat"]]}
TRACE["thuc_vat"].append({"khoa": "bo_5.7d", "ghi_chu": "luật mềm peroxisome gần lục lạp đã BỎ ở v1.2 (luat_bo) ⇒ không còn số hạng phạt; tv.gan_peroxisome_luc_lap chỉ để truy vết"})
ER = p("tv.luoi_noi_chat_ve"); KB = p("tv.cach_dung_khong_bao")
assert ER["ong_do_sau_um"][0] <= 0.5 <= ER["ong_do_sau_um"][1]
vung = [{"ten": "luoi_noi_chat", "quanh": "nhan", "day": ts("er_day_quanh_nhan", ER["day_quanh_nhan_um"], "tv.luoi_noi_chat_ve"), "trong": 0.0, "cach_vo": ts("er_cach_mang", ER["cach_mang_um"], "tv.luoi_noi_chat_ve"),
         "ong_ngoai_vi": {"ban_kinh": ts("ong_ban_kinh", ER["ong_duong_kinh_um"][1] / 2, "tv.luoi_noi_chat_ve", (), "bán kính ống = đường kính lớn nhất / 2 (ống liền trên lưới h)"),
                          "do_sau_tam": ts("ong_do_sau_tam", 0.5, "tv.luoi_noi_chat_ve", (), "độ sâu tâm ống, chọn trong ong_do_sau_um 0,3–0,6"),
                          "khoang_nut": ts("ong_khoang_nut", 2.0, None, (), "khoảng nút đồ thị ống ER (v1.4 cho_duyet; v1.2 KHÔNG có id)"),
                          "canh_toi_da": ts("ong_canh_toi_da", 3.5, None, (), "cạnh dài nhất đồ thị ống ER (v1.4 cho_duyet; v1.2 KHÔNG có id)"), "buoc_mau": "@ong_buoc_mau"},
         "tru": "*", "cach_bo_phan": ts("er_cach_bo_phan", ER["cach_bo_phan_um"], "tv.luoi_noi_chat_ve"), "mien_cach": ["nhan"], "lien_khoi": "luoi_noi_chat" not in p("tv.lien_khoi_mien"),
         "cham_toi_thieu_um2": ts("vung_noi_er_mang_nhan", p("tv.vung_noi_er_mang_nhan"), "tv.vung_noi_er_mang_nhan", ["tv:5.4a"]), "nguon": "5.4a/M.c₀", "nguon_lien_khoi": "M.e", "nguon_cham": "5.4a"},
        {"ten": "khong_bao", "cach_vo": ts("kb_cach_mang", KB["cach_mang_um"], "tv.cach_dung_khong_bao", ["tv:2.4b"]), "tru": KB["tru"], "cach_bo_phan": ts("kb_cach_bo_phan", KB["cach_bo_phan_um"], "tv.cach_dung_khong_bao"),
         "mien_cach": [], "ti_le_the_tich": cond("tv", "2.4b", "ti_le_the_tich", "khong_bao")["khoang"], "lien_khoi": KB["lien_khoi"], "nguon": "2.4a/2.6b/2.7b/M.d", "nguon_ti_le": "2.4b", "nguon_lien_khoi": "2.4a"}]
assert KB["cach_mang_um"] == p("tv.lop_chat_te_bao")
ngan_sach = {"vung": "khong_bao", "cach_vo": "@kb_cach_mang", "no": "@kb_cach_bo_phan", "no_them": {"nhan": ER["day_quanh_nhan_um"][1]}, "nguong": "@ns_nguong", "giam": ["luc_lap"], "h": "@ns_h"}
NUM_t["ns_nguong"] = dict(plant0["tham_so_khong_thuoc_luat"]["ns_nguong"], nhan="so_hoc", y_nghia="[số học] ngưỡng ước ngân sách thể tích (≥ cận dưới 2.4b 0,68); heuristic của bộ dựng, không phải số hình học")
for k_ in ("w_gan_cung", "w_gan_mem", "w_huong"): assert k_ in NUM_t
NUM_t["thu_loai_M"] = dict(NUM_t["thu_loai_M"], gia_tri="@M_kiem_vong", y_nghia="[số học] điểm mẫu ứng viên thử–loại = M_kiem_vong (đối xứng nhánh)")
NUM_t["bien_mang_he_so"] = {"gia_tri": "tu_dong", "y_nghia": "[số học] biên hàng màng; hộp bo tròn là SDF đúng (L_M = 1) ⇒ hệ số 1", "nhan": "so_hoc"}
tv = {"phien_ban": "v12-thuc_vat-20261111", "tep_luat": SOURCES, "sinh_boi": "tao_dac_ta_v12.py",
      "pham_vi": "tầng 1: vách, màng, nhân, lục lạp, ti thể, Golgi, peroxisome, lưới nội chất, không bào",
      "luoi": {"kieu": "cuc_bo", "h": "@h_luoi"}, "vo": vo, "khuon": khuon, "thu_vien": thu_vien, "bo_phan": bo_phan,
      "so_luong_thu_tu": ["luc_lap", "ti_the", "golgi", "peroxisome"], "quan_he": quan_he, "vung_phu_thuoc": vung, "ngan_sach": ngan_sach,
      "khoi_tao": {"kieu": "do_thi"}, "ngau_nhien": {"goc_lam_lai": "nhan"}, "tham_so_khong_thuoc_luat": POSES, "tham_so_so_hoc": NUM_t}
json.dump(tv, open(f"{OUT}/thuc_vat_v12.json", "w"), ensure_ascii=False, indent=1)

plant_a = copy.deepcopy(tv); A = copy.deepcopy(plantA["thu_vien"]["A"]); NUM_a = plantA["tham_so_so_hoc"]
import trimesh
dc = A["ai"]["dai_co"]; ghi = {}
for n_ in list(dc):
    loai = n_.split("_s")[0] if n_.startswith(("nhan", "ti_the")) else n_.split("__")[0]
    if loai == "nhan":
        z = np.load(f"ai/khuon_tv/{n_}.npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2; V = V * NUM_a["ai_dai_truc"]["gia_tri"] / np.ptp(V, 0).max()
        Vt = abs(trimesh.Trimesh(V, z["f"], process=True).volume); lo = max(NUC_DIAM[0] / 2, (f26[0] * Vmax / Vt) ** (1 / 3)); dc[n_] = [lo, NUC_DIAM[1] / 2]; ghi[n_] = {"V_khuon": Vt, "id": "tv.duong_kinh_nhan + 2.6e"}
        kiem("tv", f"2.6e khuôn AI {n_}", lo <= NUC_DIAM[1] / 2, {"dai_co": dc[n_]})
    elif loai == "peroxisome": dc[n_] = [DP[0] / 2, DP[1] / 2]; ghi[n_] = {"id": "tv.duong_kinh_peroxisome_ve"}
    elif loai == "ti_the": ghi[n_] = {"id": "tv.kich_thuoc_ti_the_ve (cong_tv.py; tham số không đổi ở v1.2)"}
A["ai"]["truy_vet_dai_co"] = ghi
plant_a["thu_vien"]["A"] = A; plant_a["quan_he"]["gan"][0]["do"] = "mau"
for k_ in ("atlas_G", "atlas_GB", "atlas_cache"): plant_a["tham_so_so_hoc"][k_] = NUM_a[k_]
plant_a["phien_ban"] = "v12-thuc_vat-ai-20261111"
json.dump(plant_a, open(f"{OUT}/thuc_vat_v12_ai.json", "w"), ensure_ascii=False, indent=1)

TRACE["mau_thuan_xu_ly"] += [{"vat": "tv", "luat": l_, "xu_ly": "GIỚI HẠN CÓ CHỦ ĐÍCH: chi tiết tầng 2 chưa dựng"} for l_ in ("5.2a (màng nhân hai lớp + lỗ)", "5.3e (mào)", "10.1a (màng trong lục lạp)", "10.2a/b/c (grana, thylakoid)", "10.3a/b (tấm nối)")]
TRACE["bam"] = SOURCES
json.dump(TRACE, open(f"{OUT}/TRUY_VET_v12.json", "w"), ensure_ascii=False, indent=1)
print("ghi", sorted(os.listdir(OUT)))
print("numbers without id:", [(x["vat"], x["khoa"], x["gia_tri"]) for x in TRACE["chua_co_id"]])
print("fact check:", sum(1 for x in TRACE["kiem_su_that"] if x["dat"]), "/", len(TRACE["kiem_su_that"]), "passed")
for x in TRACE["kiem_su_that"]:
    if not x["dat"]: print("  FAIL", x)
