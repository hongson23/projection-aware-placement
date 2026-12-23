"""gan_e7l.py (18/12/2026) — GÁN NGĂN CÓ KIỂM VỪA + TƯ THẾ CHỨNG CỨ cho E7 nhẹ (GhiTruoc_E7Nhe_20261218.md §2.3). CPU, tất định. CHƯA rà soát chéo.
LUẬT GÁN (theo chỉ số rút j = 0, 1, …; tập lồng nhau ⇒ gán của một chi tiết KHÔNG phụ thuộc N): đích = C1 nếu j mod 4 = 0, C2 nếu j mod 4 = 2,
phần trống (0) nếu j lẻ (≈ một nửa vào ngăn). Có kiểm vừa: đích là ngăn mà chi tiết không vừa ⇒ ngăn kia ⇒ phần trống.
KHE ĐÚNG phép chiếu: φ_vo (vỏ, gân, trụ; vách ngăn dời bot_khe 0,1) ≤ −(t + β), t = 0,3, β = 0,08660254 ⇒ 3,866 mm tới vỏ/gân/trụ, 2,866 mm tới vách ngăn.
KIỂM VỪA miền m (điều kiện đủ, bảo thủ; lề LE = 0,5 mm mỗi phía cho sai lệch mesh nguồn ↔ bề mặt bộ dựng):
 (a) HỘP: hộp bao (trục khung khuôn hoặc OBB nhỏ nhất) + 2·LE, song song trục, một hoán vị, lọt trọn điểm lưới 0,5 mm của Ω_m = {φ_vo ≤ −(t+β)} ∩ {miền = m}; hoặc
 (b) HÌNH (khi (a) trượt): vua_ngan_e7l.py, 200 rồi 3 000 hướng; ĐẠT ⇔ pen ≤ −0,5 mm.
 Cặp đã TRƯỢT chứng nhận (dau/CERT_TRUOT.json) = không vừa miền đó.
TƯ THẾ CHỨNG CỨ (cho chung_nhan_e7l.py): theo seed và miền, xếp tham lam các chi tiết vừa-theo-hộp vào các LÔ: trong một lô, hộp (đã cộng lề) đặt vào cửa sổ
lọt đầu tiên (thứ tự chỉ số lưới) rồi chặn vùng đó nở thêm khe chi tiết–chi tiết 2,866 mm; không còn chỗ ⇒ sang lô sau. Chi tiết chỉ vừa-theo-hình: một mình một lô.
Việc chứng nhận k = hợp các lô k của mọi miền (các miền cách nhau bằng vách ⇒ không tương tác).
Dùng: SEEDS_CHI=s gan_e7l.py (bộ đệm kiểm vừa một seed) | gan_e7l.py (gộp ⇒ dau/GAN_VUA.json, dau/TU_THE_VUA.json, dau/LO_CHUNG_NHAN.json)."""
import glob, hashlib, json, math, os, sys, time
import numpy as np
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
BS = "bo_dung_chung/tang_dg/bs1208"; O = os.environ.get("E7L_O", f"{BS}/e7l"); REPO_MODE = f"{BS}/e7l/thu_cpu/kho"
sys.path.insert(0, f"{BS}/e7l/ma"); os.environ.setdefault("NPROC", "3")
import compartment_fit_rigid_box as VN
import trimesh
BETA = 0.08660254037844387; VN.T_KHE = 0.3 + BETA; PAD = 0.05; PEN_MAX = -10 * PAD; H = VN.H; GAP_PART_PART = 0.2 + BETA
LV = [20, 40, 60, 80, 100]; NMAX = 100
SEEDS = [int(x) for x in os.environ["SEEDS_CHI"].split(",")] if os.environ.get("SEEDS_CHI") else [8001] + list(range(8101, 8111))
LEVELS = [(200, 6), (3000, 16)]
D = VN.SPEC; vo = D["vo"]; AI = D["thu_vien"]["T"]["ai"]; PENALTY_THR = vo["ngan_con"]; ID = {cmpt["ten"]: k + 1 for k, cmpt in enumerate(PENALTY_THR)}
TAG = os.environ.get("SEEDS_CHI", "gop").replace(",", "_"); os.makedirs(f"{O}/dau/vua", exist_ok=True)
CACHE_P = f"{O}/dau/vua/CACHE_{TAG}.json"; CACHE = {}
for f_ in sorted(glob.glob(f"{O}/dau/vua/CACHE_*.json")): CACHE.update(json.load(open(f_)))
TRUOT = set(json.load(open(f"{O}/dau/CERT_TRUOT.json"))) if os.path.exists(f"{O}/dau/CERT_TRUOT.json") else set()
def luu(): json.dump(CACHE, open(CACHE_P + ".tmp", "w")); os.replace(CACHE_P + ".tmp", CACHE_P)
MESH = {}
def mesh(kh, s):
    k = (kh, repr(s))
    if k not in MESH:
        z = np.load(f"{AI['thu_muc']}/{kh[len(AI['tien_to']):]}.npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
        ext = np.ptp(V, axis=0); V = V[:, np.argsort(-ext)]; ext = np.ptp(V, axis=0); V = V * 2.0 / ext.max(); MESH[k] = (V * s, np.asarray(z["f"], np.int64))
    return MESH[k]
GRID = {}
def luoi(m):
    if m not in GRID:
        if m == 0: lo, hi = -np.asarray(vo["nua_canh"]), np.asarray(vo["nua_canh"])
        else: lo, hi = np.asarray([a for a, _ in PENALTY_THR[m - 1]["khoang"]]), np.asarray([b for _, b in PENALTY_THR[m - 1]["khoang"]])
        ax = [np.arange(lo[i], hi[i] + 1e-9, H) for i in range(3)]; P = np.stack(np.meshgrid(*ax, indexing="ij"), -1); sh = P.shape[:3]; Q = P.reshape(-1, 3)
        GRID[m] = (((VN.phi_vo(Q) <= -VN.T_KHE) & (VN.mien(Q) == m)).reshape(sh), lo)
    return GRID[m]
SATC = {}
def sat(G): S = np.zeros(tuple(x + 1 for x in G.shape), np.int64); S[1:, 1:, 1:] = G.cumsum(0).cumsum(1).cumsum(2); return S
def bboxes_of(V):
    c0 = (V.max(0) + V.min(0)) / 2; to, ext = trimesh.bounds.oriented_bounds(V)
    return [(np.eye(3), -c0, np.ptp(V, axis=0)), (np.asarray(to)[:3, :3], np.asarray(to)[:3, 3], np.asarray(ext))]
def fits_box(G, S, lo, V):
    for A, b0, e in bboxes_of(V):
        for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            nn = [math.ceil((e[p[i]] + 2 * PAD) / H - 1e-9) + 1 for i in range(3)]; a, b, c = nn
            if a > G.shape[0] or b > G.shape[1] or c > G.shape[2]: continue
            W = S[a:, b:, c:] - S[:-a, b:, c:] - S[a:, :-b, c:] - S[a:, b:, :-c] + S[:-a, :-b, c:] + S[:-a, b:, :-c] + S[a:, :-b, :-c] - S[:-a, :-b, :-c]
            ok = np.argwhere(W == a * b * c)
            if not len(ok): continue
            j = ok[0]; ctr = lo + (j + (np.asarray(nn) - 1) / 2) * H
            P = np.zeros((3, 3)); P[range(3), list(p)] = 1.0; Rm = P @ A
            if np.linalg.det(Rm) < 0: Rm[0] *= -1; P[0] *= -1
            return {"R": Rm.tolist(), "t": (P @ b0 + ctr).tolist()}, (j, nn)
    return None
def kiem(sd, n, kh, s, m):
    if f"{sd}|{n}|{m}" in TRUOT: return "truot_chung_nhan", None
    key = f"{sd}|{n}|{m}"
    if key in CACHE and CACHE[key]["kl"] in ("vua", "khong_vua_gan_chac", "chua_ket_luan"): return CACHE[key]["kl"], CACHE[key].get("nguon")
    V, F = mesh(kh, s); G, lo = luoi(m)
    if m not in SATC: SATC[m] = sat(G)
    if fits_box(G, SATC[m], lo, V): r = {"kl": "vua", "nguon": "hop"}
    else:
        ct = VN.ChiTiet(V, F); cn = VN.Canh(m, pad=0.0); r = {"kl": None, "nguon": "hinh", "muc": [], "pen": 1e9, "pose": None}; t0 = time.time()
        for nr, nt in LEVELS:
            Rs, thmax, th99 = VN.phu(nr, seed=nr); mm = VN.danh_gia(ct, cn, m, Rs, thmax, th99, nt)
            for c in sorted([c for c in mm["ung_vien"] if c["sai_tc"] == 0], key=lambda c: c["pen_tc"]):
                if c["pen_tc"] < r["pen"]: Rm = np.asarray(c["R"]); tm = np.asarray(c["t"]); r.update(pen=float(c["pen_tc"]), pose={"R": Rm.tolist(), "t": (tm - Rm @ ct.c).tolist()})
            r["muc"].append({"nrot": nr, "pen": mm["pen_tot_nhat_mm"], "lb": mm["lb_mm_neu_xoay_du"]}); r["lb"] = mm["lb_mm_neu_xoay_du"]
            if r["pen"] <= PEN_MAX: break
        r["kl"] = "vua" if r["pen"] <= PEN_MAX else ("khong_vua_gan_chac" if (r.get("lb") or 0) > 0 else "chua_ket_luan"); r["giay"] = round(time.time() - t0, 1)
        print("hinh", key, r["kl"], round(r["pen"], 3), r["giay"], "s", flush=True)
    CACHE[key] = r; luu(); return r["kl"], r["nguon"]
def kho(sd, N):
    d = f"{REPO_MODE}/N{N}_{sd}"; ck = json.load(open(f"{d}/tu_the_cac_k.json"))["cac_k"]["0"]; pm = json.load(open(f"{d}/vm_phan_mien.json"))["phan_mien"]["0"]
    return ck, pm
bang = {}; tu_the = {}; cert_batches = {}; t0 = time.time()
for sd in SEEDS:
    ck, pm = kho(sd, NMAX); tt = ck["tu_the"]; ten = sorted(tt, key=lambda n: int(n.split("_")[-1]))
    gan = {}; nguon = {}; doi = []
    for n in ten:
        j = int(n.split("_")[-1]) - 1; dich = ID["C1"] if j % 4 == 0 else (ID["C2"] if j % 4 == 2 else 0); kh, s = tt[n]["khuon"], tt[n]["s"]
        trial = [dich, ID["C2"] if dich == ID["C1"] else ID["C1"], 0] if dich else [0]; ch = None; vet = []
        for m in trial:
            kl, thr_ = kiem(sd, n, kh, s, m); vet.append([m, kl])
            if kl == "vua": ch = m; nguon[n] = thr_; break
        if ch is None: ch = -9
        gan[n] = ch
        if ch != dich: doi.append({"ct": n, "dich": dich, "moi": ch, "vet": vet})
    print("SEED", sd, "dem", {m: sum(1 for v in gan.values() if v == m) for m in (0, 1, 2, -9)}, "doi", len(doi), round(time.time() - t0), "s", flush=True)
    if os.environ.get("SEEDS_CHI"): continue

    cert_batches[str(sd)] = []
    for m in (1, 2, 0):
        G0, lo = luoi(m); ds = [n for n in ten if gan[n] == m]; con = [n for n in ds if nguon[n] == "hop"]; b = 0
        for n in [n for n in ds if nguon[n] == "hinh"]:
            r = CACHE[f"{sd}|{n}|{m}"]; tu_the[f"{sd}|{n}|{m}"] = {"khuon": tt[n]["khuon"], "s": tt[n]["s"], **r["pose"], "nguon": "hinh"}
            while len(cert_batches[str(sd)]) <= b: cert_batches[str(sd)].append({})
            cert_batches[str(sd)][b][str(m)] = [n]; b += 1
        while con:
            G = G0.copy(); S = sat(G); dat = []; sau = []
            for n in con:
                V, _ = mesh(tt[n]["khuon"], tt[n]["s"]); x = fits_box(G, S, lo, V)
                if x is None: sau.append(n); continue
                pose, (j, nn) = x; tu_the[f"{sd}|{n}|{m}"] = {"khuon": tt[n]["khuon"], "s": tt[n]["s"], **pose, "nguon": "hop"}; dat.append(n)
                d_ = math.ceil(GAP_PART_PART / H) + 1; a0 = np.maximum(j - d_, 0); a1 = j + np.asarray(nn) + d_
                G[a0[0]:a1[0], a0[1]:a1[1], a0[2]:a1[2]] = False; S = sat(G)
            if not dat: raise SystemExit(f"empty batch at {sd} domain {m}: {sau[:3]}")
            while len(cert_batches[str(sd)]) <= b: cert_batches[str(sd)].append({})
            cert_batches[str(sd)][b][str(m)] = dat; b += 1; con = sau
    for N in LV:
        ckN, pmN = kho(sd, N); goc = {n: int(v) for n, v in pmN["mien"].items()}; tN = ckN["tu_the"]
        assert ckN["md5_rut"] and all(tN[n]["khuon"] == tt[n]["khuon"] and abs(tN[n]["s"] - tt[n]["s"]) <= 1e-12 * abs(tt[n]["s"]) for n in tN), f"not nested {sd} {N}"
        mien = {n: gan[n] for n in goc}; dem = {str(m): sum(1 for v in mien.values() if v == m) for m in (0, 1, 2)}
        bang[f"{sd}_{N}"] = {"md5_rut": ckN["md5_rut"], "mien_goc": goc, "mien": mien, "dem": dem, "dem_goc": pmN["dem"], "chi_so": {n: int(n.split("_")[-1]) - 1 for n in goc},
                             "doi": [x for x in doi if x["ct"] in goc], "ngan_rong": [cmpt["ten"] for k, cmpt in enumerate(PENALTY_THR, 1) if dem[str(k)] == 0],
                             "khong_vua_mien_gan": [n for n in goc if mien[n] == -9]}
if not os.environ.get("SEEDS_CHI"):
    out = {"luat": __doc__, "tham_so": {"khe_vo_dv": VN.T_KHE, "khe_vach_ngan_dv": VN.T_KHE - 0.1, "khe_ct_ct_dv": GAP_PART_PART, "beta": BETA, "le_dv": PAD, "pen_max_mm": PEN_MAX, "muc": LEVELS},
           "md5": {"gan_e7l.py": hashlib.md5(open(__file__, "rb").read()).hexdigest(), "vua_ngan_e7l.py": hashlib.md5(open(VN.__file__, "rb").read()).hexdigest()},
           "cert_truot": sorted(TRUOT), "bang": bang,
           "tom_tat": {"khong_vua": {k: v["khong_vua_mien_gan"] for k, v in bang.items() if v["khong_vua_mien_gan"]}, "ngan_rong": {k: v["ngan_rong"] for k, v in bang.items() if v["ngan_rong"]},
                       "dem_N100": {k: v["dem"] for k, v in bang.items() if k.endswith("_100")}, "so_doi_N100": {k: len(v["doi"]) for k, v in bang.items() if k.endswith("_100")}}}
    for p, obj in ((f"{O}/dau/GAN_VUA.json", out), (f"{O}/dau/TU_THE_VUA.json", tu_the), (f"{O}/dau/LO_CHUNG_NHAN.json", cert_batches)):
        json.dump(obj, open(p + ".tmp", "w"), ensure_ascii=False, indent=1); os.replace(p + ".tmp", p)
    print("ghi", hashlib.md5(open(f"{O}/dau/GAN_VUA.json", "rb").read()).hexdigest(), json.dumps(out["tom_tat"], ensure_ascii=False)[:2500])
