"""kiem_e7.py <id> (10/12/2026) — post-run check for E7-mini (called by chay_bs2.sh, env BS = queue directory). Last line: DAT … | TRUOT ….
Checks: (1) files present: thong_tin.json, tu_the_cac_k.json, mesh_vo_bao.npz, mesh_vo_bao_truoc.npz (except rs probes, which do not require meshes);
(2) seed, part count, K in tu_the_cac_k match the command; all restarts share md5_rut (fixed draw); builder md5 = pinned md5;
(3) flags: --draw_fixed, --eval_fixed_from_start, --save_all_k present; --u5 in the right arm; no --buoc (default 400 for every arm);
(4) P of every restart finite; if another arm at the same level + seed has finished: md5_rut of restart 0 must MATCH (same part set for every arm).
"""
import json, math, os, re, sys, glob
O = os.environ.get("BS", "bo_dung_chung/tang_dg/bs1208/e7"); id_ = sys.argv[1]; d = f"{O}/kq/{id_}"
MD5_BUILDER = open(f"{O}/MD5_BODUNG").read().split()[0]
if "_sa_" in sys.argv[1]: MD5_BUILDER = open(f"{O}/MD5_BODUNG_SA").read().split()[0]
loi = []
def bao(x): loi.append(x)
c = open(f"{O}/log/{id_}.cmd").read()
m = re.match(r"e7_(e40|ed|q65n\d+|dvl\d+|edl\d+|edsacal)_(u5|p4|p8|rs|sa)_(\d+)$", id_); muc, nh, seed = m.group(1), m.group(2), int(m.group(3))
if "--chi_dat" in c:
    f_ = f"{d}/thong_tin_dat.json"; ok_ = os.path.exists(f_) and os.path.getsize(f_) > 0
    print(("DAT " if ok_ else "TRUOT ") + id_ + (f" danh_gia_phat {json.load(open(f_))['bao_cao_bo_tri']['danh_gia_phat']}" if ok_ else " missing thong_tin_dat.json")); sys.exit(0)
for f in ("thong_tin.json", "tu_the_cac_k.json") + (() if nh == "rs" else ("mesh_vo_bao.npz", "mesh_vo_bao_truoc.npz")):
    if not (os.path.exists(f"{d}/{f}") and os.path.getsize(f"{d}/{f}") > 0): bao(f"thieu {f}")
if not loi:
    T = json.load(open(f"{d}/thong_tin.json")); C = json.load(open(f"{d}/tu_the_cac_k.json"))
    n_ = int(re.search(r"--so chi_tiet=(\d+)", c).group(1)); K_ = int(re.search(r"--K (\d+)", c).group(1))
    if T.get("seed") != seed or C.get("seed", seed) != seed: bao("seed")
    if T.get("so_luong", {}).get("chi_tiet") != n_: bao(f"so_luong {T.get('so_luong')}")
    if len(T.get("tu_the", {})) != n_: bao(f"tu_the {len(T.get('tu_the', {}))}")
    ck = C.get("cac_k", {})
    if len(ck) != K_: bao(f"K {len(ck)} != {K_}")
    draws = {v.get("md5_rut") for v in ck.values()}
    if len(draws) != 1 or None in draws: bao(f"md5_rut khac nhau giua restart {draws}")
    if not all(isinstance(v.get("P"), (int, float)) and math.isfinite(v["P"]) for v in ck.values()): bao("P khong huu han")
    if (C.get("u5g") or {}).get("md5_nguon") != MD5_BUILDER: bao(f"md5 bo dung {(C.get('u5g') or {}).get('md5_nguon')} != {MD5_BUILDER}")
    if not C.get("rut_co_dinh"): bao("rut_co_dinh tat")
    for co in ("--rut_co_dinh", "--eval_dung_tu_dau", "--luu_cac_k"):
        if co not in c: bao(f"thieu co {co}")
    if (" --u5 " in c + " ") != (nh == "u5"): bao("co --u5 sai nhanh")
    if "--buoc" in c: bao("co --buoc (ngan sach phai mac dinh)")
    if {"u5": 4, "p4": 4, "p8": 8, "rs": 6 if muc == "ed" else 1, "sa": 4}[nh] != K_: bao("K sai nhanh")
    ghi = ""
    if muc == "ed" and nh in ("rs", "sa"):
        T0 = json.load(open(f"{O}/kq/e7_ed_u5_{seed}/thong_tin.json"))["bao_cao_bo_tri"]["danh_gia_phat"]; r_ = T["bao_cao_bo_tri"]["danh_gia_phat"] / T0; ghi = f" r={r_:.4f}"
        if r_ > 1.10 or (nh == "sa" and r_ < 0.95): bao(f"ngan sach r={r_:.4f} ngoai cong")
        elif r_ < 0.95: ghi += " (dung som, phai khai)"
    r0 = ck.get("0", {}).get("md5_rut")
    for f in glob.glob(f"{O}/kq/e7_{muc}_*_{seed}/tu_the_cac_k.json"):
        if f.startswith(f"{d}/"): continue
        try: r1 = json.load(open(f))["cac_k"]["0"]["md5_rut"]
        except Exception: continue
        if r1 != r0: bao(f"md5_rut khac nhanh {f.split('/')[-2]}")
print(("DAT " + id_ + (ghi if "ghi" in dir() else "")) if not loi else ("TRUOT " + id_ + " " + "; ".join(loi)))
