"""tao_dac_ta_vomay.py (13/12/2026) — builds the spec of the HOUSING WITH SUB-COMPARTMENTS (VM) scene from the Ed spec and estimates density on CPU (no GPU).
Design: bosung_1208/ThietKe_VoMay_NganCon_20261213.md.
(1) Spec: COPIES dac_ta_e7mini_tl0.65.json VERBATIM (box ×0,65, ribs, bosses, gaps, rules), only ADDING the sub-compartment walls to vo.gan
    (wall = solid box 2 mm thick, same kind as the floor ribs; the hop_gan builder subtracts every box in 'gan' from the free region via CSG max ⇒
    containment gap t = 0,3 (3 mm) applies unchanged to partition walls). Also writes vo.ngan_con (cavity box/outer box) and vo.phan_mien (region-assignment rule by
    size class, read only by the _vm builder: initialization/re-placement/SA proposals inside the assigned region).
(2) Density (pre-registered rule, geometry only): Ω_t = {x : φ_vo(x) ≤ −t}; U = morphological opening of Ω_t by a ball of radius ρ,
    ρ = median inradius (r_trong·s) of the part distribution (40 uniform templates, s uniform over each template's size range, rut_co_deu).
    N_VM = round(60 · |U_VM| / |U_Ed|) (same effective density as Ed N = 60). Sensitivity: N from |Ω_t| (no opening).
Usage: python make_spec_ch.py <json output directory>   (run at the ch3_tebao_dep root; nice 19)."""
import json, os, sys, math, hashlib
import numpy as np
from scipy import ndimage as ndi

R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
SRC = "bo_dung_chung/e7mini/dac_ta_e7mini_tl0.65.json"; DST = "bo_dung_chung/e7mini/dac_ta_vomay_tl0.65.json"
OUT = sys.argv[1] if len(sys.argv) > 1 else "bo_dung_chung/tang_dg/bs1208/vomay/dau"
W = 0.2

COMPARTMENTS = [
    {"ten": "N1_banh_rang", "khoang": [[2.2, 6.5], [0.575, 4.875], [-3.25, 1.05]], "mo_ta": "góc +x +y, khoang 43×43×43 mm, nắp ở z = 10,5–12,5 mm"},
    {"ten": "N2_khay_dien", "khoang": [[-6.5, -4.0], [-4.875, 1.625], [-3.25, 0.25]], "mo_ta": "dọc cạnh −x, khoang 25×65×35 mm (hẹp)"},
    {"ten": "N3_hop_bulong", "khoang": [[-1.75, 1.75], [-4.875, -1.375], [-3.25, -0.25]], "mo_ta": "giữa cạnh −y, khoang 35×35×30 mm (nhỏ, một gân sàn chạy qua khoang)"},
]
HALF_EXTENTS = np.array([6.5, 4.875, 3.25])
def wall_of(k):
    """walls (solid boxes) enclosing compartment k on the faces NOT coinciding with the shell; walls joined at the corners (extended by W)."""
    (x0, x1), (y0, y1), (z0, z1) = k; lo = np.array([x0, y0, z0]); hi = np.array([x1, y1, z1]); out = []

    lo_o = np.array([x0 - (W if x0 > -HALF_EXTENTS[0] + 1e-9 else 0), y0 - (W if y0 > -HALF_EXTENTS[1] + 1e-9 else 0), z0 - (W if z0 > -HALF_EXTENTS[2] + 1e-9 else 0)])
    hi_o = np.array([x1 + (W if x1 < HALF_EXTENTS[0] - 1e-9 else 0), y1 + (W if y1 < HALF_EXTENTS[1] - 1e-9 else 0), z1 + (W if z1 < HALF_EXTENTS[2] - 1e-9 else 0)])
    for ax in range(3):
        for side, v in ((0, lo[ax]), (1, hi[ax])):
            if (side == 0 and v <= -HALF_EXTENTS[ax] + 1e-9) or (side == 1 and v >= HALF_EXTENTS[ax] - 1e-9): continue
            a = lo_o.copy(); b = hi_o.copy()
            if side == 0: a[ax], b[ax] = v - W, v
            else: a[ax], b[ax] = v, v + W
            out.append({"tam": [round(float(c), 6) for c in (a + b) / 2], "nua": [round(float(c), 6) for c in (b - a) / 2]})
    return out, lo_o, hi_o

def make_spec():
    d = json.load(open(SRC)); vo = d["vo"]; n_ribs0 = len(vo["gan"]); subcmpts = []
    for cmpt in COMPARTMENTS:
        vs, lo_o, hi_o = wall_of(cmpt["khoang"]); i0 = len(vo["gan"]); vo["gan"] += vs
        subcmpts.append({**cmpt, "ngoai": [[float(lo_o[i]), float(hi_o[i])] for i in range(3)], "chi_so_vach_trong_gan": list(range(i0, len(vo["gan"])))})
    vo["ngan_con"] = subcmpts

    t = d["quan_he"]["chua"][0]["t"]; h = 0.05
    ax = [np.arange(-HALF_EXTENTS[i] + h / 2, HALF_EXTENTS[i], h) for i in range(3)]; X = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
    om = phi_shell_np(vo, X) <= -t; tl = {}
    for cmpt in subcmpts:
        c = np.all([(X[:, i] >= cmpt["khoang"][i][0]) & (X[:, i] <= cmpt["khoang"][i][1]) for i in range(3)], 0); tl[cmpt["ten"]] = round(float((om & c).sum() / om.sum()), 6)
    vo["phan_mien"] = {"thu_tu": ["N3_hop_bulong", "N2_khay_dien", "N1_banh_rang"], "ty_le": tl, "khoa_co": "RB_khuon * s (bán kính bao)",
                       "luat": "xếp chi tiết theo RB·s tăng dần (hoà theo chỉ số); chi tiết j vào miền thứ q nếu trung điểm đoạn thể tích tích luỹ của nó (chia tổng thể tích) rơi vào [W_q−1, W_q), W = tổng dồn ty_le theo thu_tu; vượt W cuối ⇒ phần trống của vỏ (0); ngăn rỗng ⇒ lấy chi tiết nhỏ nhất của miền sau",
                       "nguon": "ThietKe_VoMay_NganCon_20261213.md §3 (ghi trước; không chỉnh theo kết quả)"}
    vo["nguon"] = vo["nguon"] + " + VM (13/12/2026): 3 ngăn con kín, vách 2 mm cùng kiểu gân, khe chứa 3 mm như vỏ; vo.gan[0:%d] là gân Ed, phần sau là vách ngăn" % n_ribs0
    d["phien_ban"] = "vomay-ngan_con-20261213"; d["sinh_boi"] = "bs1208/vomay/ma/tao_dac_ta_vomay.py"
    d["pham_vi"] = "vỏ máy có ngăn con: chi tiết cơ khí trong vỏ hộp có gân sàn + trụ vít + 3 ngăn con kín (vách 2 mm, nắp); mỗi chi tiết nằm trọn trong MỘT miền trống (khoang ngăn hoặc phần trống của vỏ), cách mọi vách ≥ 3 mm"
    s = json.dumps(d, ensure_ascii=False, indent=1)
    if os.path.exists(DST) and open(DST).read() != s: raise SystemExit(f"{DST} already exists with different content — not overwriting")
    if not os.path.exists(DST): open(DST, "w").write(s)
    return d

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

def template_stats(d):
    """volume + inradius of the 40 templates in the unit frame (normalized as in the builder); r_trong taken from the builder's atlas_cache (same hash)."""
    import trimesh
    ai = d["thu_vien"]["T"]["ai"]; PARAMS = d["tham_so_so_hoc"]; G = PARAMS["atlas_G"]["gia_tri"]; GB = PARAMS["atlas_GB"]["gia_tri"]; cache = PARAMS["atlas_cache"]["gia_tri"]
    out = {}
    for d_ in json.load(open(ai["tep_mac_dinh"]))["khuon"]:
        z = np.load(f"{ai['thu_muc']}/{d_['ten']}.npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
        ext = np.ptp(V, axis=0); V = V[:, np.argsort(-ext)]; ext = np.ptp(V, axis=0); V = V * 2.0 / ext.max()
        m = trimesh.Trimesh(V, np.asarray(z["f"], np.int64), process=True)
        if m.volume < 0: m.invert()
        ck = f"{cache}/{hashlib.md5(np.asarray(m.vertices, np.float64).tobytes() + np.asarray(m.faces, np.int64).tobytes() + f'{G}_{GB}'.encode()).hexdigest()}.npy"
        rt = float(-np.load(ck).min()) if os.path.exists(ck) else None
        out[d_["ten"]] = {"V": float(m.volume), "r_trong": rt, "rb": float(np.linalg.norm(m.vertices, axis=1).max()), "dai_co": ai["dai_co"][d_["ten"]], "cache": os.path.exists(ck)}
    return out

def region_volume(vo, t, rho, h=0.05):
    ax = [np.arange(-HALF_EXTENTS[i] + h / 2, HALF_EXTENTS[i], h) for i in range(3)]
    X = np.stack(np.meshgrid(*ax, indexing="ij"), -1); f = phi_shell_np(vo, X.reshape(-1, 3)).reshape(X.shape[:3])
    om = f <= -t; D = ndi.distance_transform_edt(om, sampling=h)
    loi = D >= rho; mo = ndi.distance_transform_edt(~loi, sampling=h) <= rho
    mo &= om
    v = h ** 3
    return {"V_trong": float((f <= 0).sum() * v), "V_Omega_t": float(om.sum() * v), "V_mo_rho": float(mo.sum() * v), "h": h, "t": t, "rho": rho}

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    spec_housing = make_spec(); spec_src = json.load(open(SRC))
    K = template_stats(spec_src); g = np.random.default_rng(20261213); rr, vv = [], []
    ten = sorted(K)
    for _ in range(200000):
        k = K[ten[int(g.integers(len(ten)))]]; s = g.uniform(*k["dai_co"]); rr.append(k["r_trong"] * s); vv.append(k["V"] * s ** 3)
    rho = float(np.median(rr)); EV = float(np.mean(vv))
    t = spec_src["quan_he"]["chua"][0]["t"]
    A = region_volume(spec_src["vo"], t, rho); B = region_volume(spec_housing["vo"], t, rho)
    N_mo = 60 * B["V_mo_rho"] / A["V_mo_rho"]; N_om = 60 * B["V_Omega_t"] / A["V_Omega_t"]

    res = {"khuon": K, "rho_trung_vi_r_trong": rho, "r_trong_p10_p90": [float(np.percentile(rr, 10)), float(np.percentile(rr, 90))], "E_V_chi_tiet": EV,
           "Ed": A, "VM": B, "N_VM_luat_mo": N_mo, "N_VM": int(round(N_mo)), "N_VM_do_nhay_Omega_t": N_om,
           "mat_do_hieu_dung_Ed60": 60 * EV / A["V_mo_rho"], "mat_do_hieu_dung_VM": int(round(N_mo)) * EV / B["V_mo_rho"],
           "phi_danh_nghia_Ed60": 60 * EV / A["V_trong"], "phi_danh_nghia_VM": int(round(N_mo)) * EV / B["V_trong"],
           "ty_le_mien_Omega_t": spec_housing["vo"]["phan_mien"]["ty_le"], "dac_ta": DST, "md5_dac_ta": hashlib.md5(open(DST, "rb").read()).hexdigest(), "md5_ma": hashlib.md5(open(__file__, "rb").read()).hexdigest()}
    json.dump(res, open(f"{OUT}/UOC_MAT_DO.json", "w"), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "khuon"}, ensure_ascii=False, indent=1))
    print("thieu_cache", [k for k, v in K.items() if not v["cache"]])
