"""hp.py — locked job queue + step chain of the TWO-PHASE program (GhiTruoc_HaiPha_DayDu_FINAL_20261212.md, md5 6bfe0043).
Usage: nr.py chay (coordinator, run with setsid nohup; reloads itself when the file md5 changes) | nr.py xem (print job list, no run) | nr.py bang (current table).
Principles: the job list is recomputed EVERY round from markers (stateless); GPU jobs via chay_gpu.sh (CHUNG=1 when overlapping; exclusive in S2/S4t);
GPU chosen by reservation ledger (/tmp/gpu<g>.datcho, total ≤ 22 GB) + reservation for large jobs; CPU jobs nice 19 cores 24–31 (≤ 3, paused during exclusive runs);
disk: start jobs only with ≥ 8 GB free, stop at < 5 GB; failed runs are rerun ONCE; only kill by PID; no data deletion."""
import glob, hashlib, json, math, os, shlex, statistics as st, subprocess, sys, time, itertools
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; E = f"{TG}/bs1208/e7"; L0 = f"{E}/lai"; L00 = f"{E}/lai0"; O = f"{TG}/bs1208/hp"
PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python"); GPU = os.path.expanduser("~/Vision_team_data_189/sonhh20/chay_gpu.sh")
for d in ("kq", "log", "do", "xong", "loi", "pid", "dau", "kq_cu", "bang"): os.makedirs(f"{O}/{d}", exist_ok=True)
TOTAL = 22; CPU_MAX = 3
def dau(x): return os.path.exists(f"{O}/dau/{x}")
def dat_dau(x, nd=""):
    with open(f"{O}/dau/{x}", "w") as f: f.write(f"{time.strftime('%F %T')} {nd}\n")
def log(m):
    with open(f"{O}/nhat_ky.txt", "a") as f: f.write(f"{time.strftime('%F %T')} {m}\n")
def doc(p):
    try: return json.load(open(p))
    except Exception: return None
def ghi_json(p, d): json.dump(d, open(p + ".tmp", "w"), ensure_ascii=False, indent=1); os.replace(p + ".tmp", p)

ENV_C = f"GO_LOI=1 env LUU_PHI=1 PYTHONNOUSERSITE=1 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True {PY}"
MA_LAI = "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai.py"; MA_LOG = "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log.py"
def ED_LOG(): return dau("GLOG_OK") or (dau("GLOG_PL1_OK") and dau("S2_XONG"))
def CELL_LOG(): return dau("GLOG_CELL_OK")
def MA(): return MA_LOG if ED_LOG() else MA_LAI
def LOGF(T): return f" --hoi_tu_T {T}" if ED_LOG() else ""
def CODE_CELL(): return MA_LOG if CELL_LOG() else MA_LAI
def LOGFc(T): return f" --hoi_tu_T {T}" if CELL_LOG() else ""
ED_C = "--dac_ta bo_dung_chung/e7mini/dac_ta_e7mini_tl0.65.json --K 4 --so chi_tiet=60 --thu_vien T --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau --rut_co_dinh"
U5_ED = "--u5_kappa 0 --u5_chon gc --u5_tam"
SPEC = {"k08": "dac_ta/v12/dong_vat_v12_khe0.8.json", "k10": "dac_ta/v12/dong_vat_v12_khe1.0.json", "d5": "dac_ta/v12/dong_vat_v12.json"}
def CELL_C(sc, K=4): return f"--dac_ta {SPEC[sc]} --N1 128 --K {K} --thu_vien T --so ti_the=600 --so lysosome=200 --tang2 --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau"
SA_D5 = open(f"{TG}/b2/SA_D5.txt").read().strip()
def U5_CELL(lam): return f"--u5 --u5_lambda {lam} --u5_kappa 0 --u5_chon gc --u5_er --u5_tam"
def T_ed(s): return doc(f"{E}/kq/e7_ed_u5_{s}/thong_tin.json")["bao_cao_bo_tri"]["danh_gia_phat"]
def T_cell(sc, s):
    p = {"k08": f"{TG}/kq/u5_r_U5b_k08_{s}", "k10": f"{TG}/bs1208/kq/bs_k10_U5b_{s}", "d5": f"{TG}/kq/u5_r_U5b_D5_{s}"}[sc]
    return doc(f"{p}/thong_tin.json")["bao_cao_bo_tri"]["danh_gia_phat"]
def out(i): return f"--out {O}/kq/{i}"
def c_ed_hp(i, s, lam, A=1718, B=5023, extra=""): return f"{ENV_C} {MA()} {ED_C} --seed {s} --cach u_nhiet --un_vong_lon {A} --un_vong_nho {B} --u5 --u5_lambda {lam} {U5_ED} --lai_buoc 800 --luu_cac_k{LOGF(T_ed(s))}{extra} {out(i)}"
def c_ed_pa(i, s, lam, K=4, extra=""): return f"{ENV_C} {MA()} {ED_C.replace('--K 4', f'--K {K}')} --seed {s} --cach tu_dong --u5 --u5_lambda {lam} {U5_ED} --luu_cac_k{LOGF(T_ed(s))}{extra} {out(i)}"
def c_ed_p(i, s, K=4, extra=""): return f"{ENV_C} {MA()} {ED_C.replace('--K 4', f'--K {K}')} --seed {s} --cach tu_dong --luu_cac_k{LOGF(T_ed(s))}{extra} {out(i)}"
def c_ed_sa(i, s, A=3436, B=10045, extra=""): return f"{ENV_C} {MA()} {ED_C} --seed {s} --cach u_nhiet --un_vong_lon {A} --un_vong_nho {B} --luu_cac_k{LOGF(T_ed(s))}{extra} {out(i)}"
def c_cell_hp(i, sc, s, lam, A, B, extra=""): return f"{ENV_C} {CODE_CELL()} {CELL_C(sc)} --seed {s} --cach u_nhiet --un_vong_lon {A} --un_vong_nho {B} {SA_D5} {U5_CELL(lam)} --lai_buoc 800 --luu_cac_k{LOGFc(T_cell(sc, s))}{extra} {out(i)}"
def c_cell_sa(i, sc, s, A, B, extra=""): return f"{ENV_C} {CODE_CELL()} {CELL_C(sc)} --seed {s} --cach u_nhiet --un_vong_lon {A} --un_vong_nho {B} {SA_D5} --luu_cac_k{LOGFc(T_cell(sc, s))}{extra} {out(i)}"
def c_cell_pa(i, sc, s, K=4, extra="", log_=True): return f"{ENV_C} {CODE_CELL()} {CELL_C(sc, K)} --seed {s} --cach tu_dong {U5_CELL(1.0)} --luu_cac_k{LOGFc(T_cell(sc, s)) if log_ else ''}{extra} {out(i)}"
def c_cell_p(i, sc, s, K=4, extra="", log_=True): return f"{ENV_C} {CODE_CELL()} {CELL_C(sc, K)} --seed {s} --cach tu_dong --luu_cac_k{LOGFc(T_cell(sc, s)) if log_ else ''}{extra} {out(i)}"

def xong(i): return os.path.exists(f"{O}/xong/{i}")
def loi(i): return os.path.exists(f"{O}/loi/{i}")
def ket(i): return xong(i) or loi(i)
def song(pid):
    try: os.kill(pid, 0)
    except Exception: return False
    try:
        if open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()[0] == "Z": return False
    except Exception: pass
    return True
def thu_zombie():
    while True:
        try:
            p_, _ = os.waitpid(-1, os.WNOHANG)
            if p_ == 0: break
        except ChildProcessError: break
def running(i):
    p = f"{O}/pid/{i}"
    if not os.path.exists(p): return False
    try: return song(int(open(p).read().split()[0]))
    except Exception: return False
def has_started(i):
    try: return "BAT_DAU_VIEC" in open(f"{O}/log/{i}.log").read(4000)
    except Exception: return False
def gpu_of(i):
    try: return int(open(f"{O}/pid/{i}").read().split()[1])
    except Exception: return None
def tt(i, base=None):
    b = base or f"{O}/kq"; return doc(f"{b}/{i}/thong_tin.json") or doc(f"{b}/{i}/thong_tin_dat.json")

def hd_ba(t): return {k: max(v) for k, v in t["ban_u5b"]["hd_truoc_sau"].items() if not k.startswith("_") and v}
def v_lost(t): vol = t["the_tich_truoc_sau"]; return 100 * sum(max(a - b, 0) for a, b in vol.values()) / sum(a for a, b in vol.values())
def meas_cell(t): return {"lost": v_lost(t), "HD": max(hd_ba(t).values()), "u50": len(t.get("con_lai_duoi_50pt") or []), "mat": len(t.get("mat_bo_phan") or []), "P": t["bao_cao_bo_tri"]["phat_cung_day_du"], "dgp": t["bao_cao_bo_tri"]["danh_gia_phat"], "k": t["bao_cao_bo_tri"]["cau_hinh_chon"]}
def measure_ed(base, i):
    d = doc(f"{base}/do/{i}.json")
    return None if d is None else {"lost": d["lost_vox_pt"], "HD": d["HD"]["max_mm"], "HDp95": d["HD"]["p95_mm"], "n_thieu_mesh": d["HD"]["n_thieu_mesh"], "kha_thi": d.get("kha_thi")}

def wilcoxon_exact(d):
    d = [x for x in d if abs(x) > 1e-12]; n = len(d)
    if n == 0: return 1.0
    a = sorted(range(n), key=lambda j: abs(d[j])); rk = [0.0] * n; j = 0
    while j < n:
        k = j
        while k + 1 < n and abs(abs(d[a[k + 1]]) - abs(d[a[j]])) <= 1e-12 * max(abs(d[a[j]]), 1e-300): k += 1
        for m in range(j, k + 1): rk[a[m]] = (j + k) / 2 + 1
        j = k + 1
    Wp = sum(r for r, x in zip(rk, d) if x > 0); tot = sum(rk); c = abs(Wp - tot / 2); ext = 0
    for sg in itertools.product((0, 1), repeat=n):
        w = sum(r for r, s_ in zip(rk, sg) if s_)
        if abs(w - tot / 2) >= c - 1e-9: ext += 1
    return ext / 2 ** n
def thang(a, b):
    w = l = h = 0
    for x, y in zip(a, b):
        if abs(x - y) <= 1e-9 * max(abs(x), abs(y)) or (x == 0 and y == 0): h += 1
        elif x < y: w += 1
        else: l += 1
    return w, l, h

class Job:
    def __init__(s, id, gb, nl, to, cmd, prio, mode="C", base=None): s.id, s.gb, s.nl, s.to, s.cmd, s.prio, s.mode = id, gb, nl, to, cmd, prio, mode
def V_ed(i, cmd, prio, mode="C"): return Job(i, 9, 2, 7200, cmd, prio, mode)
def V_cell(i, cmd, prio, mode="C", gb=16): return Job(i, gb, 4, 14400, cmd, prio, mode)
def V_cpu(i, cmd, prio): return Job(i, 0, 1, 7200, cmd, prio, "CPU")
def measure_e7_job(i, prio):
    return V_cpu(f"do_{i}", f"BS={O} nice -n 19 taskset -c 24-31 env OMP_NUM_THREADS=2 PYTHONNOUSERSITE=1 {PY} {E}/dot1/do_e7.py {i} && test -s {O}/do/{i}.json && mkdir -p {O}/kq/do_{i} && echo '{{}}' > {O}/kq/do_{i}/thong_tin.json", prio)
S_K08 = list(range(6511, 6517)); S_ED = list(range(8101, 8107)); S3K = [6511, 6512, 6513]; S3E = [8101, 8102, 8103]
def ROUNDS(sc):
    v = doc(f"{O}/dau/VONG_{sc.upper()}.json"); return v
def rounds_k08(): return {"A": 4719, "B": 13797, "A2": 2360, "B2": 6899}
def danh_sach():
    V = []

    V.append(Job("glog_hp_8101", 9, 2, 7200, f"{ENV_C} {MA_LOG} {ED_C} --seed 8101 --cach u_nhiet --un_vong_lon 1718 --un_vong_nho 5023 --u5 --u5_lambda 0.1 {U5_ED} --lai_buoc 800 --luu_cac_k --hoi_tu_T {T_ed(8101)} {out('glog_hp_8101')}", 0))
    V.append(Job("glog_pa_8101", 9, 2, 7200, f"{ENV_C} {MA_LOG} {ED_C} --seed 8101 --cach tu_dong --u5 --u5_lambda 0.1 {U5_ED} --luu_cac_k --hoi_tu_T {T_ed(8101)} {out('glog_pa_8101')}", 0))
    if not (dau("GLOG_OK") or dau("GLOG_TRUOT")): return V

    kv = rounds_k08()
    for s in S3K:
        V.append(V_cell(f"t_hp_k08_{s}", c_cell_hp(f"t_hp_k08_{s}", "k08", s, 1.0, kv["A2"], kv["B2"], " --chi_dat"), 10, "DQ"))
        V.append(V_cell(f"t_sa_k08_{s}", c_cell_sa(f"t_sa_k08_{s}", "k08", s, kv["A"], kv["B"], " --chi_dat"), 10, "DQ"))
        V.append(V_cell(f"t_pa_k08_{s}", c_cell_pa(f"t_pa_k08_{s}", "k08", s, 4, " --chi_dat"), 10, "DQ"))
        V.append(V_cell(f"t_p4_k08_{s}", c_cell_p(f"t_p4_k08_{s}", "k08", s, 4, " --chi_dat"), 10, "DQ"))
    for s in S3E:
        V.append(V_ed(f"t_hp_ed_{s}", c_ed_hp(f"t_hp_ed_{s}", s, 0.1, extra=" --chi_dat"), 10, "DQ"))
        V.append(V_ed(f"t_sa_ed_{s}", c_ed_sa(f"t_sa_ed_{s}", s, extra=" --chi_dat"), 10, "DQ"))
        V.append(V_ed(f"t_pa_ed_{s}", c_ed_pa(f"t_pa_ed_{s}", s, 0.1, extra=" --chi_dat"), 10, "DQ"))
        V.append(V_ed(f"t_p4_ed_{s}", c_ed_p(f"t_p4_ed_{s}", s, extra=" --chi_dat"), 10, "DQ"))
    kt = doc(f"{O}/dau/KT.json")
    if kt:
        for key, v in kt["xac_minh"].items():
            X, sc = key.split("_"); s = 6511 if sc == "k08" else 8101; i = f"v{v['lan']}_{X}_{sc}_K{v['K']}"
            if sc == "k08": cmd = (c_cell_pa if X == "pa" else c_cell_p)(i, "k08", s, v["K"], " --chi_dat")
            else: cmd = c_ed_pa(i, s, 0.1, v["K"], " --chi_dat") if X == "pa" else c_ed_p(i, s, v["K"], " --chi_dat")
            T_ = T_cell("k08", s) if sc == "k08" else T_ed(s); cmd = cmd.replace(f"--hoi_tu_T {T_}", f"--hoi_tu_T {T_ * v['K'] / 4}")
            V.append((V_cell if sc == "k08" else V_ed)(i, cmd, 11, "DQ"))
    if not dau("S2_XONG"): return V

    V.append(V_cell("glog_hp_k08_6511", f"{ENV_C} {MA_LOG} {CELL_C('k08')} --seed 6511 --cach u_nhiet --un_vong_lon {kv['A2']} --un_vong_nho {kv['B2']} {SA_D5} {U5_CELL(1.0)} --lai_buoc 800 --luu_cac_k --hoi_tu_T {T_cell('k08', 6511)} {out('glog_hp_k08_6511')}", 15))
    V.append(V_cell("glog_pa_k08_6511", f"{ENV_C} {MA_LOG} {CELL_C('k08')} --seed 6511 --cach tu_dong {U5_CELL(1.0)} --luu_cac_k --hoi_tu_T {T_cell('k08', 6511)} {out('glog_pa_k08_6511')}", 15))
    CELL_DECIDED = dau("GLOG_CELL_OK") or dau("GLOG_CELL_TRUOT")

    for s in (S3K if CELL_DECIDED else []):
        for lam, tag in ((0.1, "l01"), (0.3, "l03")): V.append(V_cell(f"lam_k08_{tag}_{s}", c_cell_hp(f"lam_k08_{tag}_{s}", "k08", s, lam, kv["A2"], kv["B2"]), 20))
    for s in S3E:
        V.append(V_ed(f"lam_ed_l03_{s}", c_ed_hp(f"lam_ed_l03_{s}", s, 0.3), 19))
        if xong(f"lam_ed_l03_{s}"): V.append(measure_e7_job(f"lam_ed_l03_{s}", 20))

    V.append(V_cell("gd_pa_k08_6511", c_cell_pa("gd_pa_k08_6511", "k08", 6511, log_=False), 15))
    V.append(V_cell("gd_p4_k08_6511", c_cell_p("gd_p4_k08_6511", "k08", 6511, log_=False), 21))
    V.append(V_cell("gd_pa_k10_6511", c_cell_pa("gd_pa_k10_6511", "k10", 6511, log_=False), 21))
    V.append(V_cell("gd_pa_d5_6511", c_cell_pa("gd_pa_d5_6511", "d5", 6511, log_=False), 21))
    for sc in ("k10", "d5"):
        i = f"cal_{sc}_6511"; V.append(V_cell(i, f"{ENV_C} {MA_LAI} {CELL_C(sc)} --seed 6511 --cach u_nhiet --un_vong_lon 1102 --un_vong_nho 3222 {SA_D5} --chi_dat {out(i)}", 21, gb=12))
    for sc, ten in (("k08", "K08"), ("k10", "K10"), ("d5", "D5")):
        if dau(f"GDRAW_{ten}_TRUOT"):
            ss = S_K08 if sc == "k08" else [6511, 6512, 6513, 6514, 6515]
            for s in ss:
                V.append(V_cell(f"rr_pa_{sc}_{s}", c_cell_pa(f"rr_pa_{sc}_{s}", sc, s, log_=False), 22))
                V.append(V_cell(f"rr_p4_{sc}_{s}", c_cell_p(f"rr_p4_{sc}_{s}", sc, s, log_=False), 22))
                V.append(V_cell(f"rr_p8_{sc}_{s}", c_cell_p(f"rr_p8_{sc}_{s}", sc, s, 8, log_=False), 23))
                if sc == "k08": V.append(V_cell(f"rr_pa8_{sc}_{s}", c_cell_pa(f"rr_pa8_{sc}_{s}", sc, s, 8, log_=False), 23))

    if CELL_DECIDED:
        V.append(V_cell("k08_sa_6516", c_cell_sa("k08_sa_6516", "k08", 6516, kv["A"], kv["B"]), 20))
        V.append(V_cell("k08_hp_6516", c_cell_hp("k08_hp_6516", "k08", 6516, 1.0, kv["A2"], kv["B2"]), 20))
        V.append(V_cell("k08_hp0_6516", c_cell_hp("k08_hp0_6516", "k08", 6516, 0, kv["A2"], kv["B2"]), 20))
        for s, r in ((6514, 0.9482982318038836), (6515, 0.945054257176294)):
            V.append(V_cell(f"k08_sa_{s}r", c_cell_sa(f"k08_sa_{s}r", "k08", s, math.ceil(kv["A"] / r), math.ceil(kv["B"] / r)), 20))
    for i in (("k08_sa_6516", "k08_hp_6516", "k08_hp0_6516", "k08_sa_6514r", "k08_sa_6515r") if CELL_DECIDED else ()):
        rr = r_budget(i)
        if rr is not None and not (0.95 <= rr <= 1.10):
            base = [v for v in V if v.id == i][0]; i2 = i + "_r2"; A, B = vong_tu_lenh(base.cmd)
            V.append(V_cell(i2, base.cmd.replace(f"--un_vong_lon {A} --un_vong_nho {B}", f"--un_vong_lon {math.ceil(A / rr)} --un_vong_nho {math.ceil(B / rr)}").replace(out(i), out(i2)), 20))
    lam = doc(f"{O}/dau/LAMBDA_HP.json")
    if lam:
        border = lam["Ed"]
        V.append(V_ed("ed_hp_8106", c_ed_hp("ed_hp_8106", 8106, border), 19)); V.append(V_ed("ed_hp0_8106", c_ed_hp("ed_hp0_8106", 8106, 0), 19))
        for i in ("ed_hp_8106", "ed_hp0_8106"):
            if xong(i): V.append(measure_e7_job(i, 20))
    phase2(V, kv, lam)
    return V
def vong_tu_lenh(cmd):
    t = cmd.split(); return int(t[t.index("--un_vong_lon") + 1]), int(t[t.index("--un_vong_nho") + 1])
def r_budget(i):
    if not xong(i): return None
    t = tt(i); s = t["seed"]; return t["bao_cao_bo_tri"]["danh_gia_phat"] / T_cell("k08", s)

S_5 = [6511, 6512, 6513, 6514, 6515]
N14C = {593409: (97, 32, 2147, 6275), 707681: (94, 31, 1901, 5558), 798836: (56, 19, 1545, 4516), 989830: (79, 26, 1738, 5080), 997092: (249, 83, 2786, 8143)}
N14ENV = f"GO_LOI=1 E3_ATLAS_XA=bo_dung_chung/n14/atlas_xa_cache env PYTHONNOUSERSITE=1 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True {PY}"
def n14_T(c): return doc(f"{TG}/kq/u5_n14d5_d5_{c}_U5b_6541/thong_tin.json")["bao_cao_bo_tri"]["danh_gia_phat"]
def n14_base(c, ma): t_, l_ = N14C[c][:2]; return f"{N14ENV} bo_dung_chung/ma3/{ma} --dac_ta bo_dung_chung/n14/dac_ta/dong_vat_n14_{c}.json --seed 6541 --N1 128 --K 4 --thu_vien T --so ti_the={t_} --so lysosome={l_}"
N14_TAIL = "--tang2 --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau"
def c_n14_hp(i, c, lam, A, B, log_=True, chon="gc", lb=800):
    return f"{n14_base(c, 'botri_chung_v122u5n14_lai.py')} --cach u_nhiet --un_vong_lon {A} --un_vong_nho {B} {SA_D5} --u5 --u5_lambda {lam} --u5_kappa 0 --u5_chon {chon} --u5_er --u5_tam --lai_buoc {lb} {N14_TAIL}{f' --hoi_tu_T {n14_T(c)}' if (log_ and ED_LOG()) else ''} {out(i)}"
TVS = {7311: (110, 384), 7312: (98, 237), 7313: (96, 409), 7314: (83, 348), 7315: (110, 363)}
PLANT_ENV = f"env PYTHONNOUSERSITE=1 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True IGL_PHU=@bo_dung_chung/tang_dg/u5tv/IGL_PHU.txt IGL_PHU_LUONG=4 {PY}"
TV_SA = "--un_T1 0.000401 --un_p0 0.1 --un_buoc_t 0.2452 0.007197 --un_buoc_r 0.1915 0.005621 --un_ti_le_lon 0.4 --un_p_doi 0.792 --un_lam_moi 25"
TV_TAIL = "--eval_dung_tu_dau --tang2 --khong_tu_do --hd_truoc_sau --giu_truoc --hd_vung_truoc"
def tv_T(s): return doc(f"{TG}/kq/u5_tv_c_real_u5ktt_{s}/thong_tin.json")["bao_cao_bo_tri"]["danh_gia_phat"]
def plant_base(s, ma): a_, b_ = TVS[s]; return f"{PLANT_ENV} bo_dung_chung/ma3/{ma} --dac_ta dac_ta/v12/thuc_vat_v12.json --seed {s} --N1 128 --K 4 --thu_vien T --so luc_lap={a_} --so ti_the={b_} --so golgi=8 --so peroxisome=30"
def plant_rtilde():
    rs = [doc(f"{TG}/kq/u5_tv_c_real_un1x_{s}/thong_tin.json")["bao_cao_bo_tri"]["danh_gia_phat"] / tv_T(s) for s in TVS]; return st.median(rs)
def plant_rounds(): r_ = plant_rtilde(); return math.ceil(45847 / 2 / r_), math.ceil(3494 / 2 / r_)
def c_tv_hp(i, s, lam, A, B, log_=True, extra=""):
    return f"{plant_base(s, 'botri_chung_v123u5c_lai.py')} --cach u_nhiet --un_vong_lon {A} --un_vong_nho {B} {TV_SA} --u5 --u5_lambda {lam} --u5_kappa 0 --u5_chon gc --u5_tam --ktt --s_co_hat --khoa_kt --lai_buoc 800 {TV_TAIL}{f' --hoi_tu_T {tv_T(s)}' if (log_ and ED_LOG()) else ''}{extra} {out(i)}"
def T_s7(N): v = doc(f"{O}/dau/VONG_S7.json"); return v[str(N)]["T"] if v else None
def c_s7(i, a, s, N, lam):
    v = doc(f"{O}/dau/VONG_S7.json")[str(N)]; C = ED_C.replace("--so chi_tiet=60", f"--so chi_tiet={N}"); T = v["T"]; lg = f" --hoi_tu_T {T}" if ED_LOG() else ""
    if a == "hp": return f"{ENV_C} {MA()} {C} --seed {s} --cach u_nhiet --un_vong_lon {v['A2']} --un_vong_nho {v['B2']} --u5 --u5_lambda {lam} {U5_ED} --lai_buoc 800 --luu_cac_k{lg} {out(i)}"
    if a == "sa": return f"{ENV_C} {MA()} {C} --seed {s} --cach u_nhiet --un_vong_lon {v['A']} --un_vong_nho {v['B']} --luu_cac_k{lg} {out(i)}"
    if a == "p4": return f"{ENV_C} {MA()} {C} --seed {s} --cach tu_dong --luu_cac_k{lg} {out(i)}"
    return f"{ENV_C} {MA()} {C} --seed {s} --cach tu_dong --u5 --u5_lambda 0.1 {U5_ED} --luu_cac_k{lg} {out(i)}"
def orig_cmd(sc, arm, s):
    if sc in ("k08", "d5"):
        ma = "bo_dung_chung/ma3/botri_chung_v122u5e.py"; K = 8 if arm in ("p8", "pa8") else 4; u = f" {U5_CELL(1.0)}" if arm in ("pa", "pa8") else ""
        return f"{ENV_C} {ma} --dac_ta {SPEC[sc]} --seed {s} --N1 128 --K {K} --thu_vien T --so ti_the=600 --so lysosome=200 --cach tu_dong --tang2 --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau{u}"
    if sc == "k10":
        K = 8 if arm == "p8" else 4; u = f" {U5_CELL(1.0)}" if arm == "pa" else ""
        return f"{ENV_C} bo_dung_chung/ma3/botri_chung_v122u5f.py --dac_ta {SPEC[sc]} --seed {s} --N1 128 --K {K} --thu_vien T --so ti_the=600 --so lysosome=200 --cach tu_dong --tang2 --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau{u}"
    if sc == "ed":
        ma = "bo_dung_chung/ma3/botri_chung_v122u5g_e7sa.py" if arm == "sa" else "bo_dung_chung/ma3/botri_chung_v122u5g_e7.py"
        base = f"{ENV_C} {ma} --dac_ta bo_dung_chung/e7mini/dac_ta_e7mini_tl0.65.json --seed {s}"
        tail = "--so chi_tiet=60 --thu_vien T --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau --rut_co_dinh --luu_cac_k"
        return {"sa": f"{base} --K 4 --cach u_nhiet --un_vong_lon 3436 --un_vong_nho 10045 {tail}", "p4": f"{base} --K 4 --cach tu_dong {tail}", "p8": f"{base} --K 8 --cach tu_dong {tail}",
                "pa": f"{base} --K 4 --cach tu_dong --u5 --u5_lambda 0.1 {U5_ED} {tail}"}[arm]
    if sc == "n14":
        c = 593409; b = n14_base(c, "botri_chung_v122u5n14.py")
        return {"e6sa": f"{b} --cach u_nhiet --un_vong_lon 2147 --un_vong_nho 6275 {SA_D5} {N14_TAIL}", "td": f"{b} --cach tu_dong {N14_TAIL}", "u5b": f"{b} --cach tu_dong {U5_CELL(1.0)} {N14_TAIL}"}[arm]
    if sc == "tv":
        b = plant_base(s, "botri_chung_v123u5c.py")
        return {"u5ktt": f"{b} --cach tu_dong --u5 --u5_lambda 1.0 --u5_kappa 0 --u5_chon gc --u5_tam --ktt --s_co_hat --khoa_kt {TV_TAIL}", "td": f"{b} --cach tu_dong {TV_TAIL}",
                "un1x": f"{b} --cach u_nhiet --un_vong_lon 45847 --un_vong_nho 3494 {TV_SA} {TV_TAIL}", "nn1x": f"{b} --cach ngau_nhien --so_lo 3 --K 56 {TV_TAIL}"}[arm]
def V_plant(i, cmd, prio, mode="C"): return Job(i, 6, 4, 21600, cmd, prio, mode)
def V_n14(i, cmd, prio, mode="C"): return Job(i, 12, 4, 10800, cmd, prio, mode)
def r_gate(V, i, T, mk):
    if not xong(i): return
    t = tt(i); r = t["bao_cao_bo_tri"]["danh_gia_phat"] / T
    if 0.95 <= r <= 1.10: return
    base = [v for v in V if v.id == i]
    if not base: return
    A, B = vong_tu_lenh(base[0].cmd); i2 = i + "_r2"
    V.append(mk(i2, base[0].cmd.replace(f"--un_vong_lon {A} --un_vong_nho {B}", f"--un_vong_lon {math.ceil(A / r)} --un_vong_nho {math.ceil(B / r)}").replace(out(i), out(i2)), base[0].prio))
def phase2(V, kv, lam):

    V.append(V_n14("gm_n14_593409", c_n14_hp("gm_n14_593409", 593409, 1.0, 2147, 6275, chon="P", lb=0), 21))
    V.append(V_plant("gm_tv_7311", f"{plant_base(7311, 'botri_chung_v123u5c_lai.py')} --cach u_nhiet --un_vong_lon 45847 --un_vong_nho 3494 {TV_SA} --u5 --u5_lambda 1.0 --u5_kappa 0 --u5_chon P --u5_tam --lai_buoc 0 {TV_TAIL}{f' --hoi_tu_T {tv_T(7311)}' if ED_LOG() else ''} {out('gm_tv_7311')}", 21))
    A_plant, B_plant = plant_rounds()
    V.append(V_plant("rk_tv_7311", c_tv_hp("rk_tv_7311", 7311, 1.0, A_plant, B_plant, extra=" --chi_dat"), 21))
    g1 = doc(f"{O}/dau/G1.json")
    if not g1 or not lam: return
    di = g1["ket_luan"] in ("DI", "DI_EDHD"); border = lam["Ed"]

    X = []
    X += [V_cell("x_hp_k08_6511", c_cell_hp("x_hp_k08_6511", "k08", 6511, 1.0, kv["A2"], kv["B2"]).replace(LOGFc(T_cell("k08", 6511)), ""), 30, "DQ"),
          V_cell("x_hp0_k08_6511", c_cell_hp("x_hp0_k08_6511", "k08", 6511, 0, kv["A2"], kv["B2"]).replace(LOGFc(T_cell("k08", 6511)), ""), 30, "DQ"),
          V_cell("x_sa_k08_6511", c_cell_sa("x_sa_k08_6511", "k08", 6511, kv["A"], kv["B"]).replace(LOGFc(T_cell("k08", 6511)), ""), 30, "DQ")]
    for a in ("p4", "p8", "pa", "pa8"): X.append(V_cell(f"x_{a}_k08_6511", f"{orig_cmd('k08', a, 6511)} {out(f'x_{a}_k08_6511')}", 30, "DQ"))
    X += [V_ed("x_hp_ed_8101", c_ed_hp("x_hp_ed_8101", 8101, border).replace(LOGF(T_ed(8101)), ""), 30, "DQ"), V_ed("x_hp0_ed_8101", c_ed_hp("x_hp0_ed_8101", 8101, 0).replace(LOGF(T_ed(8101)), ""), 30, "DQ")]
    for a in ("sa", "p4", "p8", "pa"): X.append(V_ed(f"x_{a}_ed_8101", f"{orig_cmd('ed', a, 8101)} {out(f'x_{a}_ed_8101')}", 30, "DQ"))
    if border == 1.0:
        for s in S3E:
            i = f"t1_hp_ed_{s}"; X.append(V_ed(i, f"{ENV_C} {MA_LAI} {ED_C} --seed {s} --cach u_nhiet --un_vong_lon 1718 --un_vong_nho 5023 --u5 --u5_lambda 1.0 {U5_ED} --lai_buoc 800 --luu_cac_k --chi_dat {out(i)}", 30, "DQ"))
        k1 = doc(f"{O}/dau/KT_ED1.json")
        if k1:
            for X_, v in k1["xac_minh"].items():
                i = f"v{v['lan']}e1_{X_}_ed_K{v['K']}"
                X.append(V_ed(i, f"{ENV_C} {MA_LAI} {ED_C.replace('--K 4', '--K ' + str(v['K']))} --seed 8101 --cach tu_dong" + (f" --u5 --u5_lambda 0.1 {U5_ED}" if X_ == "pa" else "") + f" --luu_cac_k --chi_dat {out(i)}", 31, "DQ"))
    if di:
        vk10, vd5 = doc(f"{O}/dau/VONG_K10.json"), doc(f"{O}/dau/VONG_D5.json")
        if vk10:
            X += [V_cell("k10_hp_6511", c_cell_hp("k10_hp_6511", "k10", 6511, 1.0, vk10["A2"], vk10["B2"]).replace(LOGFc(T_cell("k10", 6511)), ""), 30, "DQ"),
                  V_cell("k10_hp0_6511", c_cell_hp("k10_hp0_6511", "k10", 6511, 0, vk10["A2"], vk10["B2"]).replace(LOGFc(T_cell("k10", 6511)), ""), 30, "DQ"),
                  V_cell("k10_sa_6511", c_cell_sa("k10_sa_6511", "k10", 6511, vk10["A"], vk10["B"]).replace(LOGFc(T_cell("k10", 6511)), ""), 30, "DQ")]
            for a in ("p4", "p8", "pa"): X.append(V_cell(f"x_{a}_k10_6511", f"{orig_cmd('k10', a, 6511)} {out(f'x_{a}_k10_6511')}", 30, "DQ"))
        if vd5:
            X.append(V_cell("d5_hp_6511", c_cell_hp("d5_hp_6511", "d5", 6511, 1.0, vd5["A2"], vd5["B2"]).replace(LOGFc(T_cell("d5", 6511)), ""), 30, "DQ"))
            for a in ("p4", "p8", "pa"): X.append(V_cell(f"x_{a}_d5_6511", f"{orig_cmd('d5', a, 6511)} {out(f'x_{a}_d5_6511')}", 30, "DQ"))
        if dau("GM_N14_OK"):
            c = 593409; A, B = math.ceil(N14C[c][2] / 2), math.ceil(N14C[c][3] / 2)
            X += [V_n14(f"n14_hp_{c}", c_n14_hp(f"n14_hp_{c}", c, 1.0, A, B, log_=False), 30, "DQ"), V_n14(f"n14_hp0_{c}", c_n14_hp(f"n14_hp0_{c}", c, 0, A, B, log_=False), 30, "DQ")]
            for a in ("e6sa", "td", "u5b"): X.append(V_n14(f"x_{a}_n14_{c}", f"{orig_cmd('n14', a, 6541)} {out(f'x_{a}_n14_{c}')}", 30, "DQ"))
        if dau("GM_TV_OK"):
            X += [V_plant("tv_hp_7311", c_tv_hp("tv_hp_7311", 7311, 1.0, A_plant, B_plant, log_=False), 30, "DQ"), V_plant("tv_hp0_7311", c_tv_hp("tv_hp0_7311", 7311, 0, A_plant, B_plant, log_=False), 30, "DQ")]
            for a in ("u5ktt", "td", "un1x", "nn1x"): X.append(V_plant(f"x_{a}_tv_7311", f"{orig_cmd('tv', a, 7311)} {out(f'x_{a}_tv_7311')}", 30, "DQ"))
    V += X
    for i in ("x_hp_ed_8101", "x_hp0_ed_8101", "x_sa_ed_8101", "x_p4_ed_8101", "x_p8_ed_8101", "x_pa_ed_8101"):
        if xong(i): V.append(measure_e7_job(i, 30))
    if not dau("S4T_XONG"): return

    if di and doc(f"{O}/dau/VONG_K10.json"):
        v = doc(f"{O}/dau/VONG_K10.json")
        for s in S_5[1:]:
            V += [V_cell(f"k10_sa_{s}", c_cell_sa(f"k10_sa_{s}", "k10", s, v["A"], v["B"]), 40), V_cell(f"k10_hp_{s}", c_cell_hp(f"k10_hp_{s}", "k10", s, 1.0, v["A2"], v["B2"]), 40),
                  V_cell(f"k10_hp0_{s}", c_cell_hp(f"k10_hp0_{s}", "k10", s, 0, v["A2"], v["B2"]), 40)]
        for s in S_5:
            for a in ("sa", "hp", "hp0"): r_gate(V, f"k10_{a}_{s}", T_cell("k10", s), V_cell)

    for N in (30, 45):
        C = ED_C.replace("--so chi_tiet=60", f"--so chi_tiet={N}")
        V.append(V_ed(f"s7calpa_N{N}_8001", f"{ENV_C} {MA_LAI} {C} --seed 8001 --cach tu_dong --u5 --u5_lambda 0.1 {U5_ED} --chi_dat {out(f's7calpa_N{N}_8001')}", 41))
        V.append(V_ed(f"s7calsa_N{N}_8001", f"{ENV_C} {MA_LAI} {C} --seed 8001 --cach u_nhiet --un_vong_lon 3436 --un_vong_nho 10045 --chi_dat {out(f's7calsa_N{N}_8001')}", 41))
    if doc(f"{O}/dau/VONG_S7.json"):
        for N in (30, 45):
            for s in range(8101, 8106):
                for a in ("hp", "sa", "p4", "pa"):
                    i = f"s7_{a}_N{N}_{s}"; V.append(V_ed(i, c_s7(i, a, s, N, border), 41))
                    if xong(i): V.append(measure_e7_job(i, 41))
                for a in ("hp", "sa"):
                    if xong(f"s7_pa_N{N}_{s}"): r_gate(V, f"s7_{a}_N{N}_{s}", tt(f"s7_pa_N{N}_{s}")["bao_cao_bo_tri"]["danh_gia_phat"], V_ed)
                    if xong(f"s7_{a}_N{N}_{s}_r2"): V.append(measure_e7_job(f"s7_{a}_N{N}_{s}_r2", 41))

    if di and dau("GM_N14_OK"):
        for c in N14C:
            A, B = math.ceil(N14C[c][2] / 2), math.ceil(N14C[c][3] / 2)
            if c != 593409: V += [V_n14(f"n14_hp_{c}", c_n14_hp(f"n14_hp_{c}", c, 1.0, A, B), 42), V_n14(f"n14_hp0_{c}", c_n14_hp(f"n14_hp0_{c}", c, 0, A, B), 42)]
            for a in ("hp", "hp0"): r_gate(V, f"n14_{a}_{c}", n14_T(c), V_n14)

    if di and dau("GM_TV_OK"):
        for s in TVS:
            if s != 7311: V += [V_plant(f"tv_hp_{s}", c_tv_hp(f"tv_hp_{s}", s, 1.0, A_plant, B_plant), 43), V_plant(f"tv_hp0_{s}", c_tv_hp(f"tv_hp0_{s}", s, 0, A_plant, B_plant), 43)]
            for a in ("hp", "hp0"): r_gate(V, f"tv_{a}_{s}", tv_T(s), V_plant)

    kt = doc(f"{O}/dau/KT.json")
    if di and kt and kt.get("K_T_chot"):
        K = dict(kt["K_T_chot"]); ed_ok = True
        k1 = doc(f"{O}/dau/KT_ED1.json")
        if border == 1.0 and k1 and k1.get("K_T_chot"):
            for X_ in ("pa", "p4"): K[f"{X_}_ed"] = k1["K_T_chot"][f"{X_}_ed"]
            kt = dict(kt); kt["rho"] = dict(kt["rho"]); kt["rho"]["sa_ed"] = k1["rho"]["sa_ed"]
        elif border == 1.0: ed_ok = False
        if K:
            def _conv(cmd, T, K_): return cmd.replace(f"--hoi_tu_T {T}", f"--hoi_tu_T {T * K_ / 4}")
            if not (K["pa_k08"] <= 8):
                for s in S3K: V.append(V_cell(f"s3_pa_k08_K{K['pa_k08']}_{s}", _conv(c_cell_pa(f"s3_pa_k08_K{K['pa_k08']}_{s}", "k08", s, K["pa_k08"]), T_cell("k08", s), K["pa_k08"]), 44))
            if not (K["p4_k08"] <= 8):
                for s in S3K: V.append(V_cell(f"s3_p_k08_K{K['p4_k08']}_{s}", _conv(c_cell_p(f"s3_p_k08_K{K['p4_k08']}_{s}", "k08", s, K["p4_k08"]), T_cell("k08", s), K["p4_k08"]), 44))
            for s in (S3E if ed_ok else []):
                i = f"s3_pa_ed_K{K['pa_ed']}_{s}"; V.append(V_ed(i, _conv(c_ed_pa(i, s, 0.1, K["pa_ed"]), T_ed(s), K["pa_ed"]), 44))
                if xong(i): V.append(measure_e7_job(i, 44))
                if not (K["p4_ed"] <= 8):
                    i = f"s3_p_ed_K{K['p4_ed']}_{s}"; V.append(V_ed(i, _conv(c_ed_p(i, s, K["p4_ed"]), T_ed(s), K["p4_ed"]), 44))
                    if xong(i): V.append(measure_e7_job(i, 44))
            for sc in (("k08", "ed") if ed_ok else ("k08",)):
                rs = kt["rho"].get(f"sa_{sc}") or 0
                if rs > 1:
                    for s in (S3K if sc == "k08" else S3E):
                        if sc == "k08": i = f"s3_sat_k08_{s}"; V.append(V_cell(i, c_cell_sa(i, "k08", s, math.ceil(kv["A"] * rs), math.ceil(kv["B"] * rs)), 44))
                        else:
                            i = f"s3_sat_ed_{s}"; V.append(V_ed(i, c_ed_sa(i, s, math.ceil(3436 * rs), math.ceil(10045 * rs)), 44))
                            if xong(i): V.append(measure_e7_job(i, 44))

    if di and doc(f"{O}/dau/VONG_D5.json"):
        v = doc(f"{O}/dau/VONG_D5.json")
        for s in S_5[1:]: V.append(V_cell(f"d5_hp_{s}", c_cell_hp(f"d5_hp_{s}", "d5", s, 1.0, v["A2"], v["B2"]), 45))
        for s in S_5: r_gate(V, f"d5_hp_{s}", T_cell("d5", s), V_cell)

    for f_, tag, nb in ((0.25, "f025", 1200), (0.75, "f075", 400)):
        for s in S3K:
            i = f"s5_{tag}_k08_{s}"; cmd = c_cell_hp(i, "k08", s, 1.0, math.ceil(f_ * kv["A"]), math.ceil(f_ * kv["B"])).replace("--lai_buoc 800", f"--lai_buoc {nb}")
            V.append(V_cell(i, cmd, 46)); r_gate(V, i, T_cell("k08", s), V_cell)
        for s in S3E:
            i = f"s5_{tag}_ed_{s}"; cmd = c_ed_hp(i, s, border, math.ceil(f_ * 3436), math.ceil(f_ * 10045)).replace("--lai_buoc 800", f"--lai_buoc {nb}")
            V.append(V_ed(i, cmd, 46)); r_gate(V, i, T_ed(s), V_ed)
            for j in (i, i + "_r2"):
                if xong(j): V.append(measure_e7_job(j, 46))
    phase2_s6(V, kv, lam)
    phase2_score(V)
def prepare_scoring(nhom, cap):
    os.makedirs(f"{O}/cham_ds", exist_ok=True)
    if not os.path.lexists(f"{O}/dot1"): os.symlink(os.path.abspath(f"{TG}/bs1208/dot1"), f"{O}/dot1")
    ids = []
    for ten, d in cap:
        if not d.startswith(f"{O}/kq/"):
            ten = "ref_" + os.path.basename(d)
            if not os.path.lexists(f"{O}/kq/{ten}"): os.symlink(os.path.abspath(d), f"{O}/kq/{ten}")
        ids.append(ten)
    open(f"{O}/cham_ds/{nhom}.txt", "w").write("\n".join(ids) + "\n"); return f"{O}/cham_ds/{nhom}.txt"
def phase2_score(V):
    lam = doc(f"{O}/dau/LAMBDA_HP.json")
    if not lam or not dau("S4T_XONG"): return
    groups = {"hpk08": [(f"k08_{a}_{s}", d) for s in S_K08 for a, d in (("hp", f"{L0}/kq/k08_lai_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_hp_{s}')}"),
                         ("hp0", f"{L00}/kq/k08_l0_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_hp0_{s}')}"),
                         ("sa", f"{O}/kq/{chon(f'k08_sa_{s}r')}" if s in (6514, 6515) else (f"{L0}/kq/k08_sa_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_sa_{s}')}")))],
             "hpk10": [(chon(f"k10_{a}_{s}"), f"{O}/kq/{chon(f'k10_{a}_{s}')}") for s in S_5 for a in ("hp", "hp0", "sa")],
             "hpd5": [(chon(f"d5_hp_{s}"), f"{O}/kq/{chon(f'd5_hp_{s}')}") for s in S_5]}
    for nh, cap in groups.items():
        if not all(os.path.exists(f"{d}/thong_tin.json") and os.path.exists(f"{d}/mesh_vo_bao.npz") for _, d in cap): continue
        i = f"cham_{nh}"
        if not os.path.exists(f"{O}/cham_ds/{nh}.txt") and not ket(i): prepare_scoring(nh, cap)
        ds = f"{O}/cham_ds/{nh}.txt"
        V.append(Job(i, 0, 1, 43200, f"BS={O} bash {TG}/bs1208/dot1/cham_bs.sh {nh} {ds} && BS={O} bash {TG}/bs1208/dot1/cham_bs_sb.sh {nh} {ds} && mkdir -p {O}/kq/{i} && echo '{{}}' > {O}/kq/{i}/thong_tin.json", 48, "CPU"))
def source_all_k(src, dst):
    if os.path.exists(dst): return dst
    d = doc(src); d["cach_goc"] = d["cach"]; d["cach"] = "tu_dong"; d["cac_k"] = {k: {kk: vv for kk, vv in v.items() if kk != "tu_the_sa"} for k, v in d["cac_k"].items()}
    os.makedirs(os.path.dirname(dst), exist_ok=True); ghi_json(dst, d); return dst
def s6_runs(lam):
    border = lam["Ed"]; tag = "l01" if border == 0.1 else "l1"; L = []
    for s in S_K08:
        L.append(("k08", s, "hp", f"{L0}/kq/k08_lai_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_hp_{s}')}", "u_nhiet"))
        if s in (6514, 6515): sa = f"{O}/kq/{chon(f'k08_sa_{s}r')}"
        else: sa = f"{L0}/kq/k08_sa_{s}" if s <= 6515 else f"{O}/kq/{chon(f'k08_sa_{s}')}"
        L.append(("k08", s, "sa", sa, "u_nhiet"))
        L.append(("k08", s, "p4", f"{O}/kq/gd_p4_k08_6511" if s == 6511 else f"{O}/kq/s6_p4_k08_{s}", "tu_dong"))
    for s in S_ED:
        L.append(("ed", s, "hp", f"{L0}/kq/e7_lai_{tag}_{s}" if s <= 8105 else f"{O}/kq/ed_hp_8106", "u_nhiet"))
        L.append(("ed", s, "sa", f"{E}/kq/e7_ed_sa_{s}", "u_nhiet")); L.append(("ed", s, "p4", f"{E}/kq/e7_ed_p4_{s}", "tu_dong"))
    return L
def cmd_gdb(sc, s, src, k, i):
    if sc == "k08": return f"{ENV_C} bo_dung_chung/ma3/botri_chung_v122u5g_e7.py {CELL_C('k08').replace(' --eval_dung_tu_dau', '')} --seed {s} --cach tu_dong {U5_CELL(1.0)} --tu_the_tu {src} --k_nap {k} --eval_dung --chi_du_bao --M_du_bao {out(i)}"
    return f"{ENV_C} bo_dung_chung/ma3/botri_chung_v122u5g_e7.py {ED_C.replace(' --eval_dung_tu_dau', '')} --seed {s} --cach tu_dong --u5 --u5_lambda 1.0 {U5_ED} --tu_the_tu {src} --k_nap {k} --eval_dung --chi_du_bao --M_du_bao {out(i)}"
def cmd_reproject(sc, s, d, method, k, i):
    sa = f" --un_vong_lon 1 --un_vong_nho 1 {SA_D5 if sc == 'k08' else ''}" if method == "u_nhiet" else ""
    if sc == "k08": return f"{ENV_C} {MA_LAI} {CELL_C('k08').replace(' --eval_dung_tu_dau', '')} --seed {s} --cach {method}{sa} --tu_the_tu {d}/tu_the_cac_k.json --k_nap {k} --eval_dung {out(i)}"
    return f"{ENV_C} {MA_LAI} {ED_C.replace(' --eval_dung_tu_dau', '')} --seed {s} --cach {method}{sa} --tu_the_tu {d}/tu_the_cac_k.json --k_nap {k} --eval_dung {out(i)}"
def phase2_s6(V, kv, lam):
    if not lam or not dau("S4T_XONG"): return
    for s in S_K08[1:]: V.append(V_cell(f"s6_p4_k08_{s}", c_cell_p(f"s6_p4_k08_{s}", "k08", s, log_=False), 47))
    chosen_ = {}; slack = True
    for sc, s, a, d, method in s6_runs(lam):
        ck = doc(f"{d}/tu_the_cac_k.json"); info_ = doc(f"{d}/thong_tin.json")
        if ck is None or info_ is None: slack = False; continue
        kc = int(info_["bao_cao_bo_tri"]["cau_hinh_chon"]); Pk = {int(k): v["P"] for k, v in ck["cac_k"].items()}
        if a == "hp": kn = min(Pk, key=lambda k: (Pk[k], k))
        else:
            src = source_all_k(f"{d}/tu_the_cac_k.json", f"{O}/kq_nguon/s6_{a}_{sc}_{s}.json"); G = {}
            for k in Pk:
                i = f"s6g_{a}_{sc}_{s}_k{k}"; V.append(Job(i, 14 if sc == "k08" else 6, 2, 7200, cmd_gdb(sc, s, src, k, i), 47))
                g = doc(f"{O}/kq/{i}/thong_tin_dubao.json")
                if g: G[k] = g["ket_qua"]["goc"]["G"]
            if len(G) < len(Pk): slack = False; continue
            kn = min(Pk, key=lambda k: (G[k], Pk[k], k))
        chosen_[f"{a}_{sc}_{s}"] = {"k_goc": kc, "k_doi_xung": kn, "dir": d}
        if kn != kc:
            i = f"s6p_{a}_{sc}_{s}_k{kn}"; V.append((V_cell if sc == "k08" else V_ed)(i, cmd_reproject(sc, s, d, method, kn, i), 47))
            if sc == "ed" and xong(i): V.append(measure_e7_job(i, 47))
    if slack and not os.path.exists(f"{O}/dau/S6_CHON.json"): ghi_json(f"{O}/dau/S6_CHON.json", chosen_); log("S6_CHON")
def compute_KT_ED1():
    kt = doc(f"{O}/dau/KT.json"); p = f"{O}/dau/KT_ED1.json"; k1 = doc(p)
    if not kt or (doc(f"{O}/dau/LAMBDA_HP.json") or {}).get("Ed") != 1.0: return
    ids = [f"t1_hp_ed_{s}" for s in S3E]
    if k1 is None:
        if not all(ket(i) for i in ids): return
        T1 = {s: t_sec(f"t1_hp_ed_{s}") for s in S3E}; rho = {}
        for X_ in ("pa", "p4", "sa"):
            rs = [T1[s] / kt["t"][f"t_{X_}_ed_{s}"] for s in S3E if T1[s] and kt["t"].get(f"t_{X_}_ed_{s}")]; rho[f"{X_}_ed"] = st.median(rs) if rs else None
        xm = {}
        for X_ in ("pa", "p4"):
            K = math.ceil(4 * rho[f"{X_}_ed"]); xm[X_] = {"K_T": K, "K": 8 if (X_ == "p4" and K <= 8) else K, "lan": 1}
        k1 = {"t_hp_l1": T1, "rho": rho, "xac_minh": xm, "SA_T_can": (rho["sa_ed"] or 0) > 1, "ghi_chu": "S2 X-times (t_pa/t_p4/t_sa_ed) giu nguyen; HP do lai lambda=1"}
        ghi_json(p, k1); log(f"KT_ED1 rho {json.dumps(rho)} xac_minh {json.dumps(xm)}"); return
    if k1.get("K_T_chot"): return
    all_done = True
    for X_, v in k1["xac_minh"].items():
        i = f"v{v['lan']}e1_{X_}_ed_K{v['K']}"
        if not ket(i): all_done = False; continue
        if "t" in v: continue
        v["t"] = t_sec(i); v["t_hp"] = k1["t_hp_l1"][str(S3E[0])] if str(S3E[0]) in k1["t_hp_l1"] else k1["t_hp_l1"][S3E[0]]
        if v["t"] is not None and v["t"] < v["t_hp"] and v["lan"] == 1: v.update(K=v["K"] + 1, lan=2); v.pop("t"); all_done = False
    if all_done: k1["K_T_chot"] = {f"{X_}_ed": v["K"] for X_, v in k1["xac_minh"].items()}; log(f"KT_ED1 K_T_chot {k1['K_T_chot']}")
    ghi_json(p, k1)
def step2():
    compute_KT_ED1()
    g1 = doc(f"{O}/dau/G1.json")
    if g1 and dau("S4T_XONG") and os.path.exists(f"{O}/dau/S6_CHON.json") and os.path.exists(f"{O}/dau/VONG_S7.json") and not dau("HET_KE_HOACH"):
        dat_dau("HET_KE_HOACH", "moi khoi da sinh viec; GPU_RANH khi het viec cho/chay"); log("HET_KE_HOACH")

    for i, ref, mk in (("gm_n14_593409", f"{TG}/bs1208/kq/bs_e6sa_593409_6541", "GM_N14"), ("gm_tv_7311", f"{TG}/kq/u5_tv_c_real_un1x_7311", "GM_TV")):
        if not (dau(mk + "_OK") or dau(mk + "_TRUOT")) and ket(i):
            ok, why = compare_gma(i, ref); dat_dau(mk + ("_OK" if ok else "_TRUOT"), why); log(f"{mk} {'OK' if ok else 'TRUOT'} {why}")
    if xong("rk_tv_7311") and not dau("RK_TV"):
        r = tt("rk_tv_7311")["bao_cao_bo_tri"]["danh_gia_phat"] / tv_T(7311); dat_dau("RK_TV", f"r={r:.4f}"); log(f"RK_TV r={r:.4f} (log only; budget gate applies to the main run)")

    p = f"{O}/dau/VONG_S7.json"
    if not os.path.exists(p) and all(xong(f"s7cal{a}_N{N}_8001") for a in ("pa", "sa") for N in (30, 45)):
        d = {}
        for N in (30, 45):
            T = tt(f"s7calpa_N{N}_8001")["bao_cao_bo_tri"]["danh_gia_phat"]; Ecal = tt(f"s7calsa_N{N}_8001")["bao_cao_bo_tri"]["danh_gia_phat"]; f_ = T / Ecal
            A, B = math.ceil(3436 * f_), math.ceil(10045 * f_); d[str(N)] = {"T": T, "E_SA": Ecal, "f": f_, "A": A, "B": B, "A2": math.ceil(A / 2), "B2": math.ceil(B / 2)}
        ghi_json(p, d); log(f"VONG_S7 {json.dumps(d)}")
def compare_gma(i, ref):
    if not xong(i): return False, f"{i} loi"
    a, b = doc(f"{ref}/thong_tin.json"), tt(i); ba, bb = a["bao_cao_bo_tri"], b["bao_cao_bo_tri"]; why = []
    pz = lambda d_: {n: (v_.get("khuon"), v_.get("t"), v_.get("s"), v_.get("R")) for n, v_ in d_["tu_the"].items()}
    if ba["cau_hinh_chon"] != bb["cau_hinh_chon"]: why.append("k chon")
    if pz(a) != pz(b): why.append("pose")
    if ba["danh_gia_phat"] != bb["danh_gia_phat"]: why.append(f"dgp {ba['danh_gia_phat']} {bb['danh_gia_phat']}")
    pa, pb = ba["phat_cung_day_du"], bb["phat_cung_day_du"]
    if abs(pa - pb) > 1e-12 * max(abs(pa), 1e-300): why.append(f"P lech {abs(pa - pb) / max(abs(pa), 1e-300):.1e}")
    q = lambda u: (u["k"], u["nho"]["de_xuat"], u["nho"]["nhan"], u["nho"]["vong"], u["lon"].get("de_xuat"), u["lon"].get("nhan"))
    if [q(x) for x in ba.get("u_nhiet", [])] != [q(x) for x in bb.get("u_nhiet", [])]: why.append("quy dao SA")
    if (bb.get("lai") or {}).get("lai_buoc") != 0: why.append("lai_buoc != 0")
    if ED_LOG() and not bb.get("hoi_tu"): why.append("khong co hoi_tu")
    return (not why), ("trung pose/k/dgp/quy dao SA; P <= 1e-12" if not why else "; ".join(why))

def buoc():

    if not (dau("GLOG_OK") or dau("GLOG_TRUOT")) and ket("glog_hp_8101") and ket("glog_pa_8101"):
        ok, why = compare_glog(); dat_dau("GLOG_OK" if ok else "GLOG_TRUOT", why); log(f"GLOG {'OK' if ok else 'TRUOT'} {why}")
        if not ok: dat_dau("BAO_PI_GLOG", why)
    if dau("GLOG_TRUOT") and not (dau("GLOG_PL1_OK") or dau("GLOG_PL1_TRUOT")):
        ok, why = compare_glog(1e-12); dat_dau("GLOG_PL1_OK" if ok else "GLOG_PL1_TRUOT", why); log(f"GLOG_PL1 {'OK' if ok else 'TRUOT'} {why}")
    if dau("S2_XONG") and not (dau("GLOG_CELL_OK") or dau("GLOG_CELL_TRUOT")) and ket("glog_hp_k08_6511") and ket("glog_pa_k08_6511") and ket("gd_pa_k08_6511"):
        ok, why = compare_glog(1e-12, (("glog_hp_k08_6511", f"{L0}/kq/k08_lai_6511"), ("glog_pa_k08_6511", f"{O}/kq/gd_pa_k08_6511")))
        dat_dau("GLOG_CELL_OK" if ok else "GLOG_CELL_TRUOT", why); log(f"GLOG_CELL {'OK' if ok else 'TRUOT'} {why}")

    if (dau("GLOG_OK") or dau("GLOG_TRUOT")) and not dau("S2_XONG"):
        t_ids = [f"t_{a}_{sc}_{s}" for sc, ss in (("k08", S3K), ("ed", S3E)) for s in ss for a in ("hp", "sa", "pa", "p4")]
        if all(ket(i) for i in t_ids) and not os.path.exists(f"{O}/dau/KT.json"): compute_KT(t_ids)
        kt = doc(f"{O}/dau/KT.json")
        if kt and not dau("S2_XONG"):
            xm = kt["xac_minh"]; doi = False; all_done = True
            for key, v in xm.items():
                X, sc = key.split("_"); i = f"v{v['lan']}_{X}_{sc}_K{v['K']}"
                if not ket(i): all_done = False; continue
                if "t" in v: continue
                t_ = t_sec(i); v["t"] = t_; v["t_hp"] = kt["t_hp_seed_dau"][sc]
                if t_ is not None and t_ < v["t_hp"] and v["lan"] == 1: v.update(K=v["K"] + 1, lan=2); v.pop("t"); doi = True; all_done = False
            ghi_json(f"{O}/dau/KT.json", kt)
            if all_done and not doi:
                kt["K_T_chot"] = {k: v["K"] for k, v in xm.items()}; ghi_json(f"{O}/dau/KT.json", kt); dat_dau("S2_XONG", json.dumps(kt["K_T_chot"]))
                if os.path.exists(f"{O}/dau/DOC_QUYEN"): os.remove(f"{O}/dau/DOC_QUYEN")
                log(f"S2_XONG K_T {kt['K_T_chot']} rho {kt['rho']}")

    for sc, ten, ids in (("k08", "K08", ["gd_pa_k08_6511", "gd_p4_k08_6511"]), ("k10", "K10", ["gd_pa_k10_6511"]), ("d5", "D5", ["gd_pa_d5_6511"])):
        if not (dau(f"GDRAW_{ten}_OK") or dau(f"GDRAW_{ten}_TRUOT")) and all(ket(i) for i in ids):
            ok, why = compare_gdraw(sc, ids); dat_dau(f"GDRAW_{ten}_OK" if ok else f"GDRAW_{ten}_TRUOT", why); log(f"GDRAW {ten} {'OK' if ok else 'TRUOT'} {why}")

    for sc in ("k10", "d5"):
        p = f"{O}/dau/VONG_{sc.upper()}.json"
        if not os.path.exists(p) and xong(f"cal_{sc}_6511"):
            Ecal = tt(f"cal_{sc}_6511")["bao_cao_bo_tri"]["danh_gia_phat"]; T = T_cell(sc, 6511); f = T / Ecal; A, B = math.ceil(1102 * f), math.ceil(3222 * f)
            ghi_json(p, {"E_SA": Ecal, "T": T, "f": f, "A": A, "B": B, "A2": math.ceil(A / 2), "B2": math.ceil(B / 2)}); log(f"VONG_{sc} A {A} B {B}")

    if not os.path.exists(f"{O}/dau/LAMBDA_HP.json") and dau("S2_XONG"): eval_lambda()

    if not os.path.exists(f"{O}/dau/G1.json"): eval_G1()
    step2()
def t_sec(i):
    t = tt(i)
    if t is None: return None
    b = t["bao_cao_bo_tri"]; conv = b.get("hoi_tu"); return conv["giay_dat_tru_ghi"] if conv else b["giay_dat"]
def compute_KT(t_ids):
    T_ = {i: t_sec(i) for i in t_ids}; rho = {}; out_ = {"t": T_, "xac_minh": {}, "t_hp_seed_dau": {}}
    for sc, ss in (("k08", S3K), ("ed", S3E)):
        for X in ("pa", "p4", "sa"):
            rs = [T_[f"t_hp_{sc}_{s}"] / T_[f"t_{X}_{sc}_{s}"] for s in ss if T_[f"t_hp_{sc}_{s}"] and T_[f"t_{X}_{sc}_{s}"]]
            rho[f"{X}_{sc}"] = st.median(rs) if rs else None
        out_["t_hp_seed_dau"][sc] = T_[f"t_hp_{sc}_{ss[0]}"]
        for X in ("pa", "p4"):
            K = math.ceil(4 * rho[f"{X}_{sc}"]); has_k8 = (sc == "k08") or (X == "p4")
            out_["xac_minh"][f"{X}_{sc}"] = {"K_T": K, "K": 8 if (K <= 8 and has_k8) else K, "dung_lai_K8": bool(K <= 8 and has_k8), "lan": 1}
    out_["rho"] = rho; out_["SA_T_can"] = {sc: (rho[f"sa_{sc}"] or 0) > 1 for sc in ("k08", "ed")}
    ghi_json(f"{O}/dau/KT.json", out_); log(f"KT {json.dumps(out_['rho'])} {json.dumps(out_['xac_minh'])}")
def P_match(a, b, tol): return a == b or (tol > 0 and a is not None and b is not None and abs(a - b) <= tol * max(abs(a), 1e-300))
def compare_glog(tol=0.0, cap=None):
    why = []
    for i, ref in (cap or (("glog_hp_8101", f"{L0}/kq/e7_lai_l01_8101"), ("glog_pa_8101", f"{E}/kq/e7_edl01_u5_8101"))):
        if not xong(i): return False, f"{i} loi"
        a, b = doc(f"{ref}/tu_the_cac_k.json"), doc(f"{O}/kq/{i}/tu_the_cac_k.json")
        ta, tb = doc(f"{ref}/thong_tin.json")["bao_cao_bo_tri"], tt(i)["bao_cao_bo_tri"]
        if set(a["cac_k"]) != set(b["cac_k"]): why.append(f"{i}: tap k")
        for k in a["cac_k"]:
            for f in ("tu_the", "md5_rut"):
                if a["cac_k"][k].get(f) != b["cac_k"].get(k, {}).get(f): why.append(f"{i}: k{k}.{f}")
            if not P_match(a["cac_k"][k].get("P"), b["cac_k"].get(k, {}).get("P"), tol): why.append(f"{i}: k{k}.P")
        if ta["cau_hinh_chon"] != tb["cau_hinh_chon"]: why.append(f"{i}: k chon")
        if ta["danh_gia_phat"] != tb["danh_gia_phat"]: why.append(f"{i}: dgp {ta['danh_gia_phat']} {tb['danh_gia_phat']}")
        if "lai" in ta:
            for x, y in zip(ta["lai"]["ghi"], tb["lai"]["ghi"]):
                if abs(x["P_sa"] - y["P_sa"]) > 1e-12 * max(abs(x["P_sa"]), 1e-300): why.append(f"{i}: P_sa k{x['k']}")
        if not tb.get("hoi_tu"): why.append(f"{i}: khong co hoi_tu")
    return (not why), ("trung pose/P/md5_rut/k/dgp" if not why else "; ".join(why[:10]))
def compare_gdraw(sc, ids):
    why = []; phu = []
    ref = {"gd_pa_k08_6511": f"{TG}/kq/u5_r_U5b_k08_6511", "gd_p4_k08_6511": f"{TG}/kq/u5_r_P4_k08_6511", "gd_pa_k10_6511": f"{TG}/bs1208/kq/bs_k10_U5b_6511", "gd_pa_d5_6511": f"{TG}/kq/u5_r_U5b_D5_6511"}
    for i in ids:
        if not xong(i): return False, f"{i} loi"
        a, b = doc(f"{ref[i]}/thong_tin.json"), tt(i)
        if a["bao_cao_bo_tri"]["cau_hinh_chon"] != b["bao_cao_bo_tri"]["cau_hinh_chon"]: why.append(f"{i}: k chon")
        pz = lambda d_: {n: (v_.get("khuon"), v_.get("t"), v_.get("s"), v_.get("R")) for n, v_ in d_["tu_the"].items()}
        if pz(a) != pz(b): why.append(f"{i}: pose")
        pa, pb = a["bao_cao_bo_tri"]["phat_cung_day_du"], b["bao_cao_bo_tri"]["phat_cung_day_du"]; phu.append(f"{i}: lechP {abs(pa - pb) / max(abs(pa), 1e-300):.1e}")
        ma, mb = meas_cell(a), meas_cell(b)
        phu.append(f"lechHD {abs(ma['HD'] - mb['HD']) / max(ma['HD'], 1e-300):.1e} lechV {abs(ma['lost'] - mb['lost']) / max(ma['lost'], 1e-300):.1e}")
    return (not why), ("k va pose trung; " if not why else "; ".join(why) + "; ") + " ".join(phu)
def eval_lambda():
    ids_k = [f"lam_k08_{t}_{s}" for t in ("l01", "l03") for s in S3K]; ids_e = [f"lam_ed_l03_{s}" for s in S3E]
    if not all(xong(i) for i in ids_k + ids_e) or not all(os.path.exists(f"{O}/do/{i}.json") for i in ids_e): return
    K1 = [meas_cell(tt(f"k08_lai_{s}", f"{L0}/kq"))["lost"] for s in S3K]
    KL = {"0.1": [meas_cell(tt(f"lam_k08_l01_{s}"))["lost"] for s in S3K], "0.3": [meas_cell(tt(f"lam_k08_l03_{s}"))["lost"] for s in S3K]}
    E1 = [measure_ed(L0, f"e7_lai_l1_{s}")["lost"] for s in S3E]
    EL = {"0.1": [measure_ed(L0, f"e7_lai_l01_{s}")["lost"] for s in S3E], "0.3": [measure_ed(O, f"lam_ed_l03_{s}")["lost"] for s in S3E]}
    K0 = [(meas_cell(tt(f"k08_l0_{s}", f"{L00}/kq")) if tt(f"k08_l0_{s}", f"{L00}/kq") else {}).get("lost") for s in S3K]; E0 = [(measure_ed(L00, f"e7_l0_{s}") or {}).get("lost") for s in S3E]
    wins_ = {l: {"K08": thang(KL[l], K1)[0], "Ed": thang(EL[l], E1)[0]} for l in ("0.1", "0.3")}
    giu = [l for l in ("0.1", "0.3") if wins_[l]["K08"] == 3 and wins_[l]["Ed"] == 3]
    d = {"luat": "giu λ theo mien neu co λ∈{0.1,0.3} (cung gia tri) thang λ=1 ve lost 3/3 ca K08 va Ed; nguoc lai λ=1 moi canh",
         "thang_vs_l1": wins_, "lambda_thang_ca_hai": giu, "Ed": 0.1 if giu else 1.0, "te_bao": 1.0,
         "lost": {"K08": {"0": K0, "0.1": KL["0.1"], "0.3": KL["0.3"], "1": K1}, "Ed": {"0": E0, "0.1": EL["0.1"], "0.3": EL["0.3"], "1": E1}, "seed": {"K08": S3K, "Ed": S3E}}}
    ghi_json(f"{O}/dau/LAMBDA_HP.json", d); log(f"LAMBDA_HP Ed={d['Ed']} thang={wins_}")
def chon(i):
    return i + "_r2" if xong(i + "_r2") else i
def k08_hp(s): return tt(f"k08_lai_{s}", f"{L0}/kq") if s <= 6515 else tt(chon(f"k08_hp_{s}"))
def k08_pa(s):
    return tt(f"rr_pa_k08_{s}") if dau("GDRAW_K08_TRUOT") else tt(f"u5_r_U5b_k08_{s}", f"{TG}/kq")
def k08_sa(s):
    if s in (6514, 6515): return tt(chon(f"k08_sa_{s}r"))
    return tt(f"k08_sa_{s}", f"{L0}/kq") if s <= 6515 else tt(chon(f"k08_sa_{s}"))
def ed_hp(s, border):
    tag = "l01" if border == 0.1 else "l1"
    return measure_ed(L0, f"e7_lai_{tag}_{s}") if s <= 8105 else measure_ed(O, "ed_hp_8106")
def ed_sa(s): return measure_ed(E, f"e7_ed_sa_{s}")
def ed_pa(s): return measure_ed(E, f"e7_edl01_u5_{s}")
def eval_G1():
    lam = doc(f"{O}/dau/LAMBDA_HP.json")
    if not lam or not (dau("GDRAW_K08_OK") or dau("GDRAW_K08_TRUOT")): return
    if dau("GDRAW_K08_TRUOT") and not all(xong(f"rr_pa_k08_{s}") for s in S_K08): return
    try:
        KH = [k08_hp(s) for s in S_K08]; KP = [k08_pa(s) for s in S_K08]; KS = [k08_sa(s) for s in S_K08]
        EH = [ed_hp(s, lam["Ed"]) for s in S_ED]; ES = [ed_sa(s) for s in S_ED]; EP = [ed_pa(s) for s in S_ED]
    except Exception: return
    if any(x is None for x in KH + KP + KS + EH + ES + EP): return
    KH, KP, KS = [meas_cell(t) for t in KH], [meas_cell(t) for t in KP], [meas_cell(t) for t in KS]
    bang = {}; cond = {}
    def so(ten, a, b, m):
        w, l_, h = thang([x[m] for x in a], [y[m] for y in b]); p = wilcoxon_exact([x[m] - y[m] for x, y in zip(a, b)])
        bang[ten] = {"HP": [x[m] for x in a], "doi": [y[m] for y in b], "thang_thua_hoa": [w, l_, h], "p_wilcoxon": p}; return w
    cond["K08_PA_lost"] = so("K08 HP vs PA lost(%V)", KH, KP, "lost") >= 5; cond["K08_PA_HD"] = so("K08 HP vs PA HD max (um)", KH, KP, "HD") >= 5
    cond["Ed_SA_lost"] = so("Ed HP vs SA lost_vox_pt", EH, ES, "lost") >= 5; cond["Ed_SA_HD"] = so("Ed HP vs SA HD max (mm)", EH, ES, "HD") >= 5
    so("[bao] K08 HP vs SA lost", KH, KS, "lost"); so("[bao] K08 HP vs SA HD", KH, KS, "HD"); so("[bao] Ed HP vs PA lost", EH, EP, "lost"); so("[bao] Ed HP vs PA HD", EH, EP, "HD")
    if all(cond.values()): kl = "DI"
    elif [k for k, v in cond.items() if not v] == ["Ed_SA_HD"]: kl = "DI_EDHD"
    else: kl = "KHONG_DI"
    d = {"dieu_kien": cond, "ket_luan": kl, "lambda_Ed": lam["Ed"], "seed": {"K08": S_K08, "Ed": S_ED}, "bang": bang, "ghi_chu": "5/6 seed moi canh la pilot (6511-6515, 8101-8105); CHUA ra"}
    ghi_json(f"{O}/dau/G1.json", d); dat_dau(f"G1_{kl}"); log(f"G1 {kl} {json.dumps(cond)}")

def tai_dat(g):
    s_ = 0
    try:
        for ln in open(f"/tmp/gpu{g}.datcho"):
            p, gb = ln.split(); s_ += int(gb) if song(int(p)) else 0
    except Exception: pass
    return s_
def mem_trong(g):
    try: return int(subprocess.check_output(["nvidia-smi", "--query-gpu=memory.free", "--format=csv,noheader,nounits", "-i", str(g)]).decode().strip()) / 1024
    except Exception: return 0
def free_disk_gb(): s_ = os.statvfs(R); return s_.f_bavail * s_.f_frsize / 1e9
LO = {"i": 0}
def launch(v, g):
    nl = max(v.nl, 1)
    if v.mode == "CPU": cores = "24-31"
    else:
        if LO["i"] + nl > 24: LO["i"] = 0
        cores = f"{LO['i']}-{LO['i'] + nl - 1}"; LO["i"] += nl
    open(f"{O}/log/{v.id}.cmd", "w").write(v.cmd + "\n")
    if os.path.exists(f"{O}/kq/{v.id}"): os.rename(f"{O}/kq/{v.id}", f"{O}/kq_cu/{v.id}.cu_{int(time.time())}")
    thr = f"OMP_NUM_THREADS={nl} MKL_NUM_THREADS={nl} OPENBLAS_NUM_THREADS={nl} NUMBA_NUM_THREADS={nl} IGL_NUM_THREADS={nl}"
    inner = shlex.quote(f"echo BAT_DAU_VIEC $(date +%s); {v.cmd}")
    if v.mode == "CPU": run = f"timeout -k 60 {v.to} bash -c {inner}"
    else: run = f"{'CHUNG=1 ' if v.mode == 'C' else ''}{GPU} {g} {v.gb} timeout -k 60 {v.to} taskset -c {cores} env {thr} bash -c {inner}"
    w = (f"t0=$(date +%s); {run} > {O}/log/{v.id}.log 2>&1; rc=$?; "
         f"if [ $rc = 0 ] && ls {O}/kq/{v.id}/thong_tin*.json > /dev/null 2>&1; then touch {O}/xong/{v.id}; echo \"$(date '+%F %T') XONG {v.id} $(( $(date +%s) - t0 ))s\" >> {O}/nhat_ky.txt; "
         f"else echo rc=$rc > {O}/loi/{v.id}; echo \"$(date '+%F %T') LOI {v.id} rc=$rc\" >> {O}/nhat_ky.txt; fi")
    p = subprocess.Popen(["setsid", "bash", "-c", w], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, close_fds=True)
    open(f"{O}/pid/{v.id}", "w").write(f"{p.pid} {g if g is not None else -1} {v.mode} {int(time.time())}\n")
    log(f"BAT_DAU {v.id} mode {v.mode} gpu {g} {v.gb} GB error {cores}")
def retry_on_error(V):
    for v in V:
        if loi(v.id) and not os.path.exists(f"{O}/loi/{v.id}.lan1"):
            os.rename(f"{O}/loi/{v.id}", f"{O}/loi/{v.id}.lan1"); log(f"THU_LAI {v.id}")
def log_exclusive():
    try:
        q = subprocess.check_output(["nvidia-smi", "--query-compute-apps=gpu_uuid,pid,used_memory", "--format=csv,noheader"]).decode().strip().splitlines()
    except Exception: q = []
    la = []
    for ln in q:
        try:
            pid = int(ln.split(",")[1]); cm = open(f"/proc/{pid}/cmdline").read().replace("\0", " ")
            if "/hp/kq/" not in cm: la.append(f"{pid}:{cm[:80]}")
        except Exception: pass
    with open(f"{O}/dau/doc_quyen_log.txt", "a") as f: f.write(f"{int(time.time())} {time.strftime('%F %T')} load {open('/proc/loadavg').read().split()[:3]} apps {len(q)} la {la}\n")
def check_interference(V):
    for v in V:
        if v.mode != "DQ" or not xong(v.id) or os.path.exists(f"{O}/dau/sach_{v.id}") or os.path.exists(f"{O}/dau/nhiem_{v.id}"): continue
        t1 = os.path.getmtime(f"{O}/xong/{v.id}")
        try: t0 = int(open(f"{O}/log/{v.id}.log").read(4000).split("BAT_DAU_VIEC")[1].split()[0])
        except Exception: t0 = t1 - 1e9
        nhiem = False
        for ln in open(f"{O}/dau/doc_quyen_log.txt"):
            ts = int(ln.split()[0])
            if t0 <= ts <= t1 and "la []" not in ln: nhiem = True; break
        if nhiem and not os.path.exists(f"{O}/dau/nhiem_{v.id}.lan1"):
            dat_dau(f"nhiem_{v.id}.lan1"); os.rename(f"{O}/kq/{v.id}", f"{O}/kq_cu/{v.id}.nhiem_{int(time.time())}"); os.remove(f"{O}/xong/{v.id}"); log(f"NHIEM {v.id} (unknown GPU process) — re-measuring")
        else: dat_dau(f"sach_{v.id}" if not nhiem else f"nhiem_{v.id}")
def main_round(V):
    retry_on_error(V); dq = any(v.mode == "DQ" and not ket(v.id) for v in V)
    if dq and not dau("DOC_QUYEN"): dat_dau("DOC_QUYEN", "S2/S4t"); log("DOC_QUYEN on")
    if dau("DOC_QUYEN"): log_exclusive(); check_interference(V)
    if dau("DOC_QUYEN") and dau("S2_XONG") and not dq:
        os.remove(f"{O}/dau/DOC_QUYEN"); log("DOC_QUYEN off")
        if any(v.id.startswith("x_") for v in V) and not dau("S4T_XONG"): dat_dau("S4T_XONG"); log("S4T_XONG")
    cho = [v for v in V if not ket(v.id) and not running(v.id)]
    chay = [v for v in V if running(v.id)]
    waiting = [v for v in chay if v.mode != "CPU" and not has_started(v.id)]
    disk = free_disk_gb()
    if disk < 5:
        if not dau("DUNG_DIA"): dat_dau("DUNG_DIA", f"{disk:.1f} GB"); log(f"DUNG_DIA {disk:.1f} GB")
        return
    if dau("DUNG_DIA") and disk >= 8: os.remove(f"{O}/dau/DUNG_DIA"); log("HET_DUNG_DIA")
    if disk < 8: return

    ncpu = sum(1 for v in chay if v.mode == "CPU")
    for v in sorted([v for v in cho if v.mode == "CPU"], key=lambda x: x.prio):
        if dau("DOC_QUYEN") or ncpu >= CPU_MAX: break
        launch(v, None); ncpu += 1
    if waiting: return

    if dau("DOC_QUYEN"):
        for v in sorted([v for v in cho if v.mode == "DQ"], key=lambda x: (x.prio, x.id)):
            ban = {gpu_of(c.id) for c in chay if c.mode != "CPU"}
            g = next((g for g in (0, 1) if g not in ban and tai_dat(g) == 0), None)
            if g is None: break
            launch(v, g); chay.append(v)
        return
    giu = {0: 0, 1: 0}
    for v in sorted([v for v in cho if v.mode == "C"], key=lambda x: (x.prio, x.id)):
        cand = []
        for g in (0, 1):
            con = TOTAL - tai_dat(g) - giu[g]
            if con >= v.gb and mem_trong(g) >= v.gb: cand.append((con - v.gb, g))
        if cand: g = min(cand)[1]; launch(v, g); return
        if v.gb >= 12 and giu[0] == 0 and giu[1] == 0:
            g = min((0, 1), key=lambda g: tai_dat(g)); giu[g] = v.gb
def chay():
    import fcntl
    fk = open(f"{O}/dau/hp.khoa", "w")
    try: fcntl.flock(fk, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError: print("hp.py already running"); return
    open(f"{O}/dau/hp.pid", "w").write(str(os.getpid())); md0 = hashlib.md5(open(__file__, "rb").read()).hexdigest()
    log(f"BAT_DAU hp.py pid {os.getpid()} md5 {md0[:8]}")
    while True:
        if hashlib.md5(open(__file__, "rb").read()).hexdigest() != md0:
            log("hp.py md5 changed — reloading"); fk.close(); os.execv(PY, [PY, __file__, "chay"])
        try:
            thu_zombie(); buoc(); V = danh_sach(); main_round(V)
            con = [v for v in V if not ket(v.id)]
            if not con and dau("HET_KE_HOACH"):
                dat_dau("GPU_RANH", "GPU rảnh, không còn việc xếp"); log("GPU_RANH"); return
        except Exception as e:
            import traceback; log("LOI_DIEU_PHOI " + repr(e)); open(f"{O}/dau/loi_dieu_phoi.txt", "a").write(traceback.format_exc())
        time.sleep(20)
if __name__ == "__main__":
    if sys.argv[1] == "chay": chay()
    elif sys.argv[1] == "xem":
        brief = len(sys.argv) > 2
        V = danh_sach()
        for v in sorted(V, key=lambda x: (x.prio, x.id)): print(f"{v.prio:3} {v.mode:3} {v.gb:2} {'XONG' if xong(v.id) else ('LOI' if loi(v.id) else ('CHAY' if running(v.id) else 'cho'))} {v.id}  {v.cmd[:200] if brief else ''}")
