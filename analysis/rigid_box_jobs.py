"""e7l.py (18/12/2026) — LOCKED JOB QUEUE for LIGHT E7 (GhiTruoc_E7Nhe_20261218.md). = succhua3.py (below) with: O = bs1208/e7l; spec dac_ta_e7l.json
(box 200×150×100 mm, ribs, bosses, 2 fixed compartments); N ∈ {20, 40, 60, 80, 100} (prefixes of 100 drawn parts: --strip_prefix 100); seeds 8101–8110 for ALL arms
(A2, HP-R, SA, P4, PA-PLACE, TL; priority 10 = 8101–8105, 20 = 8106–8110, 30 = TL; dau/BO_TL drops TL); calibration seed 8001; builder _e7l;
assignment table GAN_VUA.json (gan_e7l.py, md5 pinned GAN_MD5, runs only when dau/CHUNG_NHAN_OK has the right md5); nothing reused; restarts re-PROJECTed only when
dau/CO_RESTART exists (off by default); time limit 6 h per run (TL N = 100 may take > 2 h).
succhua3 version:
succhua3.py (18/12/2026) — LOCKED JOB QUEUE for the CAPACITY CURVE version 3 (exact gap 3,866 mm + end-to-end certification), per GhiTruoc_SucChua2_VoMay_20261217.md
+ PhuLuc1_GhiTruoc_SucChua2_VoMay_20261218.md. Differences from succhua2: O = succhua3; assignment table succhua3/dau/GAN_VUA.json (md5 pinned GAN_MD5, runs only when
dau/CHUNG_NHAN_OK records exactly that md5); adds seeds 8406–8410 at N ∈ {10,15,20,25} for A2, HP-R, P4, SA and PA (PA needed for T with the same seed; priority 25);
runs reused from succhua2 (dau/DUNG_LAI.json; kq/<id> is a link) have their normalized command (log/<id>.cmd_goc, succhua2→succhua3) checked byte for byte;
'clean restart' analysis (priority 40): re-PROJECT the restarts k ≠ selected k of A2/HP-R (--pose_from tu_the_cac_k.json --k_load k --eval_fixed) + measure.
succhua2 version:
= succhua.py (version 1, stopped) with: every level N ∈ {10,…,40,50} run FRESH (old VM runs not reused), calibration at every level (including 50), builder _sc2
(= _sc that passed gate G-SC + --compartment_assign_file dau/GAN_VUA.json, md5 pinned GAN_MD5; wrong md5 ⇒ nothing started + BAO_PI_GAN), no more identity gates.
The version 1 description below still holds except for the points above.
NOT YET cross-reviewed. Usage: succhua.py chay (coordinator; started by giam_sat_sc.sh via setsid nohup; reloads itself when its md5 changes)
  | xem (print jobs + status, no run) | lenh (print all planned commands, no run) | ds (JSON) | trang_thai (print final summary).
No dau/GO_SC ⇒ nothing started (the monitor sets GO_SC when the A2 chain bs1208/hpr/a2x has GPU_RANH/XONG_A2X/DUNG/KET_CHAN or has been dead ≥ 10 minutes).
dau/DUNG ⇒ no new jobs started. Environment variable SC_O (only for dry checks in a mock directory) changes the working directory.
Priority: 1 = 3 identity gates (_sc, M = 50, reproduce existing N = 50 runs: vm_pa_8401, hr_vm_8401, a2_vm_8401);
  2 = calibration per N (seed 8001, --place_only): PA (T), SA 3436/10045 (E_SA), TL K = 2 so_lo = 3 (Ē); TL adds N = 50;
  10 = main runs of 5 arms (A2, HP-R, SA, PA, P4) seeds 8401–8403; 20 = seeds 8404–8405; 30 = TL (all seeds; most expensive, last);
  _r2 runs share the priority of the original run; 5 = CPU scoring (do_e7 + do_vomay_them) overlapped; 3 = interim tables (preliminary block 1 / all 5 seeds without TL).
  Within the same priority: longest runs first. Main runs of a family (e7: SA/PA/P4/TL; hr: HP-R; a2: A2) open only when the family's gate is OK.
Budget gate (as in VM/FINAL): r = dgp / T_PA(same seed, same N) ∉ [0,95; 1,10] ⇒ ONE _r2 run with SA rounds × 1/r (SA, HP-R, A2).
  TL (E7 rule rs_sa): only r > 1,10 ⇒ _r2 with so_lo = max(1, ⌊S/r⌋); r < 0,95 (early stop because placement succeeded) only recorded + declared.
Failed runs are rerun ONCE; failing again ⇒ ket (the table counts it as NOT carving-free for that arm). Calibration failing completely ⇒ CHAN_N<N>[_tl] (level dropped, reported).
No GPU jobs left ⇒ dau/GPU_RANH ("GPU idle, no jobs queued"). All jobs done ⇒ bang_succhua.py chinh ⇒ dau/XONG_SC (written even if the table fails).
chay_gpu.sh CHUNG=1 (≤ 22 GB/GPU, 9 GB/run ⇒ ≤ 2 runs/GPU); CPU nice 19 cores 24–31 ≤ 3; start only with disk ≥ 8 GB, stop starting at < 5 GB.
Only kill by PID (the coordinator kills nothing). No data deletion (kq directories with clashing names are renamed to kq_cu/)."""
import ast, hashlib, json, math, os, shlex, subprocess, sys, time
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; BS = f"{TG}/bs1208"; E = f"{BS}/e7"; CH_DIR = f"{BS}/vomay"; DD = f"{BS}/hpr/dd"; AX = f"{BS}/hpr/a2x"
O = os.environ.get("SC_O", f"{BS}/e7l")
PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python"); GPU = os.path.expanduser("~/Vision_team_data_189/sonhh20/chay_gpu.sh")
for d in ("kq", "log", "do", "xong", "loi", "pid", "dau", "kq_cu", "bang"): os.makedirs(f"{O}/{d}", exist_ok=True)
TOTAL = 22; CPU_MAX = 3; LO_R, HI_R = 0.95, 1.10; GB = 14; NL = 4; TO = 21600

NS = [20, 40, 60, 80, 100]; N_REF = None; M_TT = 100
SEEDS = list(range(8101, 8107)); KHOI1 = list(range(8101, 8106)); S_CAL = 8001
S_THEM = []; NS_THEM = []; PP_THEM = []
PP = ["a2", "hpr", "sa", "pa", "p4", "tl"]; HO = {"a2": "a2", "hpr": "hr", "sa": "e7", "pa": "e7", "p4": "e7", "tl": "e7"}
SPEC = "bo_dung_chung/e7mini/dac_ta_e7l.json"
MA = {"e7": "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm_e7l.py", "hr": "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm_hpr_e7l.py",
      "a2": "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm_hpr_a2_e7l.py"}
CODE_ORIG = {"e7": "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm.py", "hr": "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm_hpr.py",
          "a2": "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm_hpr_a2.py"}
ENV_C = f"GO_LOI=1 env LUU_PHI=1 PYTHONNOUSERSITE=1 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True {PY}"
U5_ED = "--u5_kappa 0 --u5_chon gc --u5_tam"; LAM_HP = 1.0; LAM_PA = 0.1
GAN_TEP = f"{O}/dau/GAN_VUA.json"; GAN_MD5 = "ffbd840fe04366c999d869b0c94474ca"
RT = f"--rut_tien_to {M_TT} --gan_ngan_tep {GAN_TEP}"
DR_FLAGS = "--un_p_reloc 0.02 --un_reloc_M 8 --un_reloc_C 20.0"; HPR_CHIA = 1.13
SA_ANCHOR = (3436, 10045); REJ_K = 6; REJ_KCAL = 2; REJ_LO_CAL = 3
def VM_C(N, K=4): return f"--dac_ta {SPEC} --K {K} --so chi_tiet={N} --thu_vien T --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau --rut_co_dinh"
GATE = {}

REF50 = {"a2": (AX, "a2_vm_{s}"), "hpr": (DD, "hr_vm_{s}"), "sa": (CH_DIR, "vm_sa_{s}"), "pa": (CH_DIR, "vm_pa_{s}"), "p4": (CH_DIR, "vm_p4_{s}")}

T50 = {"a2": 970, "hpr": 860, "sa": 810, "pa": 340, "p4": 330, "tl": 1600, "cal_pa": 185, "cal_sa": 583, "cal_tl": 600}
CN = {"a2": 11, "hpr": 11, "sa": 42, "pa": 68, "p4": 21, "tl": 30, "cal_pa": 68, "cal_sa": 42, "cal_tl": 30}
def uoc(m, N): return T50[m] * (CN[m] + N) / (CN[m] + 50)

def dau(x): return os.path.exists(f"{O}/dau/{x}")
def dat_dau(x, nd=""):
    with open(f"{O}/dau/{x}", "w") as f: f.write(f"{time.strftime('%F %T')} {nd}\n")
def log(m):
    with open(f"{O}/nhat_ky.txt", "a") as f: f.write(f"{time.strftime('%F %T')} {m}\n")
def doc(p):
    try: return json.load(open(p))
    except Exception: return None
def ghi_json(p, d): json.dump(d, open(p + ".tmp", "w"), ensure_ascii=False, indent=1); os.replace(p + ".tmp", p)
def xong(i, base=None): return os.path.exists(f"{base or O}/xong/{i}")
def loi(i): return os.path.exists(f"{O}/loi/{i}")
def hong_han(i): return loi(i) and os.path.exists(f"{O}/loi/{i}.lan1")
def ket(i): return xong(i) or hong_han(i)
def tt(i, base=None): b = base or O; return doc(f"{b}/kq/{i}/thong_tin.json") or doc(f"{b}/kq/{i}/thong_tin_dat.json")
def dgp(i, base=None): t = tt(i, base); return t["bao_cao_bo_tri"]["danh_gia_phat"] if t else None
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
def ref50(m, s):
    b, p = REF50[m]; i = p.format(s=s); return (b, i + "_r2") if xong(i + "_r2", b) else (b, i)

def vong(N):
    if N == N_REF:
        v = doc(f"{CH_DIR}/dau/VONG_VM.json"); return dict(v, B2r=math.ceil(v["B2"] / HPR_CHIA)) if v else None
    return doc(f"{O}/dau/VONG_N{N}.json")
def rounds_rej(N): return doc(f"{O}/dau/TL_N{N}.json")
def compute_rounds(N):
    p = f"{O}/dau/VONG_N{N}.json"
    if N != N_REF and not os.path.exists(p) and xong(f"cal_pa_N{N}") and xong(f"cal_sa_N{N}"):
        T = dgp(f"cal_pa_N{N}"); Ec = dgp(f"cal_sa_N{N}"); f_ = T / Ec; A, B = math.ceil(SA_ANCHOR[0] * f_), math.ceil(SA_ANCHOR[1] * f_)
        d = {"N": N, "T": T, "E_SA": Ec, "f": f_, "A": A, "B": B, "A2": math.ceil(A / 2), "B2": math.ceil(B / 2), "B2r": math.ceil(math.ceil(B / 2) / HPR_CHIA),
             "nguon": "S7/VM: mốc 3436/10045, seed 8001, --chi_dat; HP-R/A2: A2 = ⌈A/2⌉, B2r = ⌈⌈B/2⌉/1,13⌉"}
        ghi_json(p, d); log(f"VONG_N{N} {json.dumps(d)}")
    q = f"{O}/dau/TL_N{N}.json"; v = vong(N)
    T_ = v["T"] if v else (dgp(f"cal_pa_N{N}") if xong(f"cal_pa_N{N}") else None)
    if not os.path.exists(q) and T_ and xong(f"cal_tl_N{N}"):
        Eb = dgp(f"cal_tl_N{N}") / REJ_KCAL; S = math.ceil(REJ_LO_CAL * T_ / (REJ_K * Eb))
        d = {"N": N, "T": T_, "E_bar": Eb, "S": max(S, 1), "nguon": f"E7 rs_sa: S = ⌈3·T/(6·Ē)⌉, Ē = dgp(cal_tl K={REJ_KCAL}, so_lo={REJ_LO_CAL})/{REJ_KCAL}"}
        ghi_json(q, d); log(f"TL_N{N} {json.dumps(d)}")
    for c, tag in ((("cal_pa", "cal_sa"), ""), (("cal_tl",), "_tl")):
        if N == N_REF and tag == "": continue
        if any(hong_han(f"{x}_N{N}") for x in c) and not dau(f"CHAN_N{N}{tag}"):
            dat_dau(f"CHAN_N{N}{tag}", "hiệu chỉnh hỏng hẳn — bỏ mức này (báo PI)"); log(f"CHAN_N{N}{tag}")
    if N != N_REF and hong_han(f"cal_pa_N{N}") and not dau(f"CHAN_N{N}_tl"): dat_dau(f"CHAN_N{N}_tl", "cal_pa hỏng hẳn"); log(f"CHAN_N{N}_tl")
def chan(m, N): return (dau("BO_TL") or dau(f"CHAN_N{N}_tl")) if m == "tl" else dau(f"CHAN_N{N}")

def out(i): return f"--out {O}/kq/{i}"
def lenh(m, N, s, i, v, dep_type=None):
    T = v["T"]; c = VM_C(N)
    if m == "pa": return f"{ENV_C} {MA['e7']} {c} --seed {s} --cach tu_dong --u5 --u5_lambda {LAM_PA} {U5_ED} --luu_cac_k --hoi_tu_T {T} {RT} {out(i)}"
    if m == "p4": return f"{ENV_C} {MA['e7']} {c} --seed {s} --cach tu_dong --luu_cac_k --hoi_tu_T {T} {RT} {out(i)}"
    if m == "sa": return f"{ENV_C} {MA['e7']} {c} --seed {s} --cach u_nhiet --un_vong_lon {v['A']} --un_vong_nho {v['B']} --luu_cac_k --hoi_tu_T {T} {RT} {out(i)}"
    if m in ("hpr", "a2"):
        tr = " --un_reloc_trong phat" if m == "a2" else ""
        return (f"{ENV_C} {MA[HO[m]]} {c} --seed {s} --cach u_nhiet --un_vong_lon {v['A2']} --un_vong_nho {v['B2r']} --u5 --u5_lambda {LAM_HP} {U5_ED} "
                f"--lai_buoc 800 --luu_cac_k {DR_FLAGS}{tr} {RT} {out(i)}")
    if m == "tl": return f"{ENV_C} {MA['e7']} {VM_C(N, REJ_K)} --seed {s} --cach ngau_nhien --so_lo {dep_type['S']} --luu_cac_k {RT} {out(i)}"
    raise ValueError(m)
def lenh_cal(x, N, i):
    if x == "cal_pa": return f"{ENV_C} {MA['e7']} {VM_C(N)} --seed {S_CAL} --cach tu_dong --u5 --u5_lambda {LAM_PA} {U5_ED} --chi_dat {RT} {out(i)}"
    if x == "cal_sa": return f"{ENV_C} {MA['e7']} {VM_C(N)} --seed {S_CAL} --cach u_nhiet --un_vong_lon {SA_ANCHOR[0]} --un_vong_nho {SA_ANCHOR[1]} --chi_dat {RT} {out(i)}"
    return f"{ENV_C} {MA['e7']} {VM_C(N, REJ_KCAL)} --seed {S_CAL} --cach ngau_nhien --so_lo {REJ_LO_CAL} --chi_dat {RT} {out(i)}"
def cmd_gate(g):
    h, cmdf, ref = GATE[g]; c = open(cmdf).read().strip(); goc = ref.rsplit("/", 1)[0] + "/" + ref.rsplit("/", 1)[1]
    assert c.count(CODE_ORIG[h] + " ") == 1 and c.count(f"--out {goc}") == 1 and c.endswith(f"--out {goc}") and "rut_tien_to" not in c, g
    return c.replace(CODE_ORIG[h] + " ", MA[h] + " ").replace(f"--out {goc}", f"{RT} {out(g)}")

class Job:
    def __init__(s, id, cmd, prio, mode="C", uoc=0, m=None, N=None, sd=None, T=None):
        s.id, s.cmd, s.prio, s.mode, s.uoc, s.m, s.N, s.sd, s.T = id, cmd, prio, mode, uoc, m, N, sd, T
        s.gb = GB if mode == "C" else 0; s.nl = NL if mode == "C" else 1; s.to = TO
def V_cpu(i, cmd, prio=5): return Job(i, cmd, prio, "CPU")
def cham(i, prio=5):
    env = "nice -n 19 taskset -c 24-31 env OMP_NUM_THREADS=2 PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES="
    return V_cpu(f"do_{i}", f"BS={O} {env} {PY} {E}/dot1/do_e7.py {i} && test -s {O}/do/{i}.json && BS_VM={O} {env} {PY} {CH_DIR}/ma/do_vomay_them.py {i} && "
                 f"test -s {O}/do/{i}_vm.json && mkdir -p {O}/kq/do_{i} && echo '{{}}' > {O}/kq/do_{i}/thong_tin.json", prio)
def id_sc(m, N, s): return f"sc_{m}_N{N}_{s}"
def priority(m, s): return 30 if m == "tl" else (10 if s in KHOI1 else 20)
def family_ok(h): return True
def ho_dung(h): return dau(f"DUNG_GATE_{h}")
def T_N(N):
    v = vong(N)
    if v: return v["T"]
    dep_type = rounds_rej(N); return dep_type["T"] if dep_type else None
def T_pa(N, s):
    if N == N_REF: b, i = ref50("pa", s); return dgp(i, b)
    i = id_sc("pa", N, s)
    if xong(i): return dgp(i)
    if hong_han(i) or ho_dung("e7") or chan("pa", N): return T_N(N)
    return None
def r_gate(V, v):
    if not xong(v.id) or v.m not in ("sa", "hpr", "a2", "tl"): return
    T = T_pa(v.N, v.sd)
    if T is None: return
    r = dgp(v.id) / T; i2 = v.id + "_r2"
    if v.m == "tl":
        if r <= HI_R: return
        t = v.cmd.split(); S = int(t[t.index("--so_lo") + 1]); S2 = max(1, math.floor(S / r))
        c2 = v.cmd.replace(f"--so_lo {S} ", f"--so_lo {S2} ")
    else:
        if LO_R <= r <= HI_R: return
        t = v.cmd.split(); A, B = int(t[t.index("--un_vong_lon") + 1]), int(t[t.index("--un_vong_nho") + 1])
        c2 = v.cmd.replace(f"--un_vong_lon {A} --un_vong_nho {B}", f"--un_vong_lon {math.ceil(A / r)} --un_vong_nho {math.ceil(B / r)}")
    c2 = c2.replace(out(v.id), out(i2)); assert c2 != v.cmd and c2.count(out(i2)) == 1
    V.append(Job(i2, c2, v.prio, uoc=v.uoc, m=v.m, N=v.N, sd=v.sd))
def chon(i): return i + "_r2" if (xong(i + "_r2") or (os.path.exists(f"{O}/log/{i}_r2.cmd") and not hong_han(i + "_r2"))) else i
def don_vi():
    U = [(m, N, s) for N in NS for m in PP for s in SEEDS] + [(m, N, s) for N in NS_THEM for m in PP_THEM for s in S_THEM]
    return U
def tat_ca(ghi_chu=False):
    """all GPU jobs planned in the current state (main-run commands exist only once the number of rounds is known + the family gate is OK)."""
    V = []
    for g in GATE: V.append(Job(g, cmd_gate(g), 1, uoc=1000, m="gate"))
    for N in NS:
        for x in ("cal_pa", "cal_sa", "cal_tl"):
            if N == N_REF and x != "cal_tl": continue
            i = f"{x}_N{N}"; V.append(Job(i, lenh_cal(x, N, i), 2, uoc=uoc(x, N), m=x, N=N))
    for m, N, s in don_vi():
        h = HO[m]
        if not family_ok(h) or chan(m, N): continue
        dep_type = rounds_rej(N) if m == "tl" else None; v = ({"T": dep_type["T"]} if dep_type else None) if m == "tl" else vong(N)
        if v is None: continue
        i = id_sc(m, N, s); V.append(Job(i, lenh(m, N, s, i, v, dep_type), priority(m, s), uoc=uoc(m, N), m=m, N=N, sd=s, T=v["T"]))
    return V
def danh_sach():
    if dau("DUNG") or not dau("GO_SC"): return []
    try: md_ = hashlib.md5(open(GAN_TEP, "rb").read()).hexdigest()
    except Exception: md_ = None
    try: ok_cert = GAN_MD5 in open(f"{O}/dau/CHUNG_NHAN_OK").read()
    except Exception: ok_cert = False
    if md_ != GAN_MD5 or not ok_cert:
        if not dau("BAO_PI_GAN"): dat_dau("BAO_PI_GAN", f"GAN_VUA.json md5 {md_} != {GAN_MD5}: không khởi gì"); log("BAO_PI_GAN")
        return []
    for N in NS: compute_rounds(N)
    V = []
    for v in tat_ca():
        check_cmd_old(v); V.append(v); r_gate(V, v)
    for v in [x for x in V if x.id.endswith("_r2")]: check_cmd_old(v)
    if dau("CO_RESTART"):
        for m, N, s in don_vi():
            if m not in ("a2", "hpr") or chan(m, N): continue
            i = chon(id_sc(m, N, s))
            if not (xong(i) and xong(f"do_{i}")): continue
            ck = doc(f"{O}/kq/{i}/tu_the_cac_k.json")
            if not ck: continue
            for k in sorted(ck["cac_k"], key=int):
                if int(k) == int(ck["cau_hinh_chon"]): continue
                j = f"rp_{i}_k{k}"
                V.append(Job(j, f"{ENV_C} {MA['e7']} {VM_C(N).replace(' --eval_dung_tu_dau', '')} --seed {s} --cach u_nhiet --tu_the_tu {O}/kq/{i}/tu_the_cac_k.json --k_nap {k} --eval_dung {RT} {out(j)}", 40, uoc=60, m="rp", N=N, sd=s))
    for v in list(V):
        if v.mode == "C" and v.id.startswith(("sc_", "rp_")) and xong(v.id): V.append(cham(v.id))

    for b_, S_ in (("sobo", KHOI1), ("khong_tl", SEEDS)):
        if table_ready(S_, skip_rs=True) and not ket(f"bang_{b_}"):
            V.append(V_cpu(f"bang_{b_}", f"nice -n 19 taskset -c 24-31 env PYTHONNOUSERSITE=1 SC_O={O} {PY} {O}/ma/bang_e7l.py {b_} && mkdir -p {O}/kq/bang_{b_} && echo '{{}}' > {O}/kq/bang_{b_}/thong_tin.json", 3))
    return V
def unit_done(m, N, s):
    h = HO[m]
    if ho_dung(h) or chan(m, N): return True
    i = id_sc(m, N, s)
    if not xong(i): return hong_han(i)
    if not (ket(f"do_{i}")): return False
    T = T_pa(N, s)
    if T is None: return False
    r = dgp(i) / T; needs_r2 = (r > HI_R) if m == "tl" else (m in ("sa", "hpr", "a2") and not (LO_R <= r <= HI_R))
    if needs_r2:
        i2 = i + "_r2"
        if not ket(i2): return False
        if xong(i2) and not ket(f"do_{i2}"): return False
    return True
def check_cmd_old(v):
    p = f"{O}/log/{v.id}.cmd"; pg = p + "_goc"
    if v.mode != "C": return
    if os.path.exists(pg): cu = open(pg).read().strip().replace("bs1208/succhua2/", "bs1208/succhua3/")
    elif os.path.exists(p): cu = open(p).read().strip()
    else: return
    if cu == v.cmd.strip(): return
    if running(v.id): return
    d = f"{O}/kq_cu/lenh_khac_{int(time.time())}"
    for j in (v.id, v.id + "_r2"):
        for q in (f"kq/{j}", f"xong/{j}", f"pid/{j}", f"log/{j}.cmd", f"log/{j}.cmd_goc", f"log/{j}.log", f"loi/{j}", f"loi/{j}.lan1", f"do/{j}.json", f"do/{j}_vm.json", f"kq/do_{j}", f"xong/do_{j}"):
            if os.path.lexists(f"{O}/{q}"): os.makedirs(os.path.dirname(f"{d}/{q}"), exist_ok=True); os.rename(f"{O}/{q}", f"{d}/{q}")
    log(f"LENH_KHAC {v.id}: switching to {d}, rerunning")
def table_ready(S, skip_rs=False): return dau("GO_SC") and all(unit_done(m, N, s) for m, N, s in don_vi() if s in S and not (skip_rs and m == "tl"))

SKIP_KEYS = ("giay", "thoi_gian", "bo_nho", "hoi_tu", "md5_nguon")
def lech(a, b): return abs(a - b) / max(abs(a), 1e-300)
def compare_deep(a, b, p="", why=None):
    if why is None: why = []
    if isinstance(a, str) and isinstance(b, str) and a[:1] in "[{" and a != b:
        try: a, b = ast.literal_eval(a), ast.literal_eval(b)
        except Exception: pass
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            if any(x in str(k) for x in SKIP_KEYS) or str(k).startswith("t_"): continue
            if k not in a or k not in b: why.append(f"{p}/{k} chi mot ben"); continue
            compare_deep(a[k], b[k], f"{p}/{k}", why)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): why.append(f"{p} dai {len(a)} {len(b)}")
        for j, (x, y) in enumerate(zip(a, b)): compare_deep(x, y, f"{p}[{j}]", why)
    elif isinstance(a, float) or isinstance(b, float):
        try:
            if not (a == b or (math.isfinite(a) and math.isfinite(b) and lech(a, b) <= 1e-12)): why.append(f"{p} {a} {b}")
        except TypeError: why.append(f"{p} kieu")
    elif a != b: why.append(f"{p} {a!r} {b!r}")
    return why
def compare_gate(ref, new):
    a, b = doc(f"{ref}/thong_tin.json"), doc(f"{new}/thong_tin.json")
    if a is None or b is None: return False, "thieu thong_tin"
    why = []
    for k in ("bao_cao_bo_tri", "tu_the", "the_tich_truoc_sau"): compare_deep(a.get(k), b.get(k), k, why)
    compare_deep(doc(f"{ref}/tu_the_cac_k.json"), doc(f"{new}/tu_the_cac_k.json"), "tu_the_cac_k", why)
    pa_, pb_ = doc(f"{ref}/vm_phan_mien.json") or {}, doc(f"{new}/vm_phan_mien.json") or {}
    compare_deep(pa_.get("phan_mien"), pb_.get("phan_mien"), "vm_phan_mien", why)
    if pb_.get("rut_tien_to") != M_TT: why.append("vm_phan_mien thieu rut_tien_to")
    return (not why), ("trung moi la (<= 1e-12)" if not why else "; ".join(why[:12]))
def buoc():
    for g, (h, _, ref) in GATE.items():
        if dau(f"GATE_{h}_OK") or dau(f"GATE_{h}_TRUOT") or not ket(g): continue
        try: ok, why = compare_gate(ref, f"{O}/kq/{g}") if xong(g) else (False, "luot hong hai lan")
        except Exception as e_: ok, why = False, f"loi so_gate {e_!r}"
        dat_dau(f"GATE_{h}_" + ("OK" if ok else "TRUOT"), f"{g}: {why}"); log(f"GATE {g} {'OK' if ok else 'TRUOT'} {why}")
        if not ok: dat_dau(f"DUNG_GATE_{h}", g); dat_dau(f"BAO_PI_GATE_{h}", why); log(f"DUNG_GATE_{h}: not running the runs of family {h}; notify PI")
    if xong("bang_sobo") and not dau("BANG_SOBO_XONG"): dat_dau("BANG_SOBO_XONG", f"{O}/bang/BANG_SC_SOBO.md"); log("BANG_SOBO_XONG")
    if xong("bang_khong_tl") and not dau("BANG_KHONG_TL_XONG"): dat_dau("BANG_KHONG_TL_XONG", f"{O}/bang/BANG_SC_KHONG_TL.md"); log("BANG_KHONG_TL_XONG")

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
    if v.mode != "CPU" and os.path.exists(f"{O}/kq/{v.id}"): os.rename(f"{O}/kq/{v.id}", f"{O}/kq_cu/{v.id}.cu_{int(time.time())}")
    thr = f"OMP_NUM_THREADS={nl} MKL_NUM_THREADS={nl} OPENBLAS_NUM_THREADS={nl} NUMBA_NUM_THREADS={nl} IGL_NUM_THREADS={nl}"
    inner = shlex.quote(f"echo BAT_DAU_VIEC $(date +%s); {v.cmd}")
    if v.mode == "CPU": run = f"timeout -k 60 {v.to} bash -c {inner}"
    else: run = f"CHUNG=1 {GPU} {g} {v.gb} timeout -k 60 {v.to} taskset -c {cores} env {thr} bash -c {inner}"
    w = (f"t0=$(date +%s); {run} > {O}/log/{v.id}.log 2>&1; rc=$?; "
         f"if [ $rc = 0 ] && ls {O}/kq/{v.id}/thong_tin*.json > /dev/null 2>&1; then touch {O}/xong/{v.id}; echo \"$(date '+%F %T') XONG {v.id} $(( $(date +%s) - t0 ))s\" >> {O}/nhat_ky.txt; "
         f"else echo rc=$rc > {O}/loi/{v.id}; echo \"$(date '+%F %T') LOI {v.id} rc=$rc\" >> {O}/nhat_ky.txt; fi")
    p = subprocess.Popen(["setsid", "bash", "-c", w], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, close_fds=True)
    open(f"{O}/pid/{v.id}", "w").write(f"{p.pid} {g if g is not None else -1} {v.mode} {int(time.time())}\n")
    log(f"BAT_DAU {v.id} mode {v.mode} gpu {g} {v.gb} GB error {cores} prio {v.prio}")
def retry_on_error(V):
    for v in V:
        if loi(v.id) and not os.path.exists(f"{O}/loi/{v.id}.lan1"):
            os.rename(f"{O}/loi/{v.id}", f"{O}/loi/{v.id}.lan1"); log(f"THU_LAI {v.id}")
def classify(V):
    cho = [v for v in V if not ket(v.id) and not running(v.id) and not loi(v.id)]
    chay = [v for v in V if running(v.id)]
    return cho, chay
def main_round(V):
    retry_on_error(V); cho, chay = classify(V)
    waiting = [v for v in chay if v.mode != "CPU" and not has_started(v.id)]
    disk = free_disk_gb()
    if disk < 5:
        if not dau("DUNG_DIA"): dat_dau("DUNG_DIA", f"{disk:.1f} GB"); log(f"DUNG_DIA {disk:.1f} GB")
        return
    if dau("DUNG_DIA") and disk >= 8: os.rename(f"{O}/dau/DUNG_DIA", f"{O}/dau/DUNG_DIA.het_{int(time.time())}"); log("HET_DUNG_DIA")
    if disk < 8: return
    ncpu = sum(1 for v in chay if v.mode == "CPU")
    for v in sorted([v for v in cho if v.mode == "CPU"], key=lambda x: (x.prio, x.id)):
        if ncpu >= CPU_MAX: break
        launch(v, None); ncpu += 1
    if waiting: return
    ours = {0: 0, 1: 0}
    for v in chay:
        try:
            g_ = int(open(f"{O}/pid/{v.id}").read().split()[1])
            if v.mode == "C" and g_ in ours: ours[g_] += 1
        except Exception: pass
    for v in sorted([v for v in cho if v.mode == "C"], key=lambda x: (x.prio, -x.uoc, x.id)):
        cand = []
        for g in (0, 1):
            con = TOTAL - tai_dat(g)
            if con >= v.gb and mem_trong(g) >= v.gb: cand.append((ours[g], -con, g))
        if cand: g = min(cand)[2]; launch(v, g); return
        break
def gpu_con(V):
    if any(v.mode == "C" and not ket(v.id) for v in V): return True
    if dau("CO_RESTART"):
        for m, N, s in don_vi():
            if m in ("a2", "hpr") and not chan(m, N):
                i = chon(id_sc(m, N, s))
                if xong(i) and not ket(f"do_{i}"): return True
    if any(not ket(g) for g in GATE): return True
    for m, N, s in don_vi():
        h = HO[m]
        if ho_dung(h) or chan(m, N): continue
        if not family_ok(h): return True
        i = id_sc(m, N, s)
        if not xong(i):
            if not hong_han(i): return True
            continue
        T = T_pa(N, s)
        if T is None: return True
        r = dgp(i) / T; needs_r2 = (r > HI_R) if m == "tl" else (m in ("sa", "hpr", "a2") and not (LO_R <= r <= HI_R))
        if needs_r2 and not ket(i + "_r2"): return True
    return False
def write_status(V):
    cho, chay = classify(V)
    ghi_json(f"{O}/dau/trang_thai.json", {"luc": time.strftime("%F %T"), "go": dau("GO_SC"), "chay": [v.id for v in chay],
             "cho_khoi": [v.id for v in cho if v.mode == "C"][:40], "n_cho_khoi": sum(1 for v in cho if v.mode == "C"), "n_cho_cpu": sum(1 for v in cho if v.mode == "CPU"),
             "chan": sorted(x for x in os.listdir(f"{O}/dau") if x.startswith(("CHAN_", "DUNG_GATE_"))), "gpu_con": gpu_con(V) if dau("GO_SC") else None})
def ket_thuc(V):
    if not dau("GO_SC"): return False
    if not gpu_con(V) and not dau("GPU_RANH"): dat_dau("GPU_RANH", "GPU rảnh, không còn việc xếp (sức chứa VM)"); log("GPU_RANH: GPU idle, no more jobs queued")
    left_cpu = [v for v in V if v.mode == "CPU" and not ket(v.id)]
    if dau("GPU_RANH") and not left_cpu and not any(running(v.id) for v in V) and not any(v.mode == "C" and not ket(v.id) for v in V) and not dau("XONG_SC"):
        rc = subprocess.run(f"nice -n 19 taskset -c 24-31 env PYTHONNOUSERSITE=1 SC_O={O} {PY} {O}/ma/bang_e7l.py chinh > {O}/bang/bang_chinh.log 2>&1", shell=True).returncode
        dat_dau("XONG_SC", f"bang/BANG_SC.md + bang/KQ_SC.json (rc bảng {rc})"); log(f"XONG_SC rc_bang {rc}"); return True
    return dau("XONG_SC")
def chay():
    import fcntl
    fk = open(f"{O}/dau/succhua.khoa", "w")
    try: fcntl.flock(fk, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError: print("succhua.py already running"); return
    open(f"{O}/dau/succhua.pid", "w").write(str(os.getpid())); md0 = hashlib.md5(open(__file__, "rb").read()).hexdigest()
    log(f"BAT_DAU succhua.py pid {os.getpid()} md5 {md0[:8]}")
    while True:
        if hashlib.md5(open(__file__, "rb").read()).hexdigest() != md0:
            log("succhua.py md5 changed — reloading"); fk.close(); os.execv(PY, [PY, __file__, "chay"])
        try:
            thu_zombie(); buoc(); V = danh_sach(); main_round(V); write_status(V)
            if ket_thuc(V): log("succhua.py finished"); return
        except Exception as e:
            import traceback; log("LOI_DIEU_PHOI " + repr(e)); open(f"{O}/dau/loi_dieu_phoi.txt", "a").write(traceback.format_exc())
        time.sleep(20)
if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else "xem"
    if a == "chay": chay()
    elif a == "lenh":
        for g in GATE: print(g, "| 1 |", cmd_gate(g))
        for N in NS:
            for x in ("cal_pa", "cal_sa", "cal_tl"):
                if N == N_REF and x != "cal_tl": continue
                print(f"{x}_N{N} | 2 |", lenh_cal(x, N, f"{x}_N{N}"))
        v50 = vong(NS[-1]) or {"T": 642000, "A": 3436, "B": 10045, "A2": 1718, "B2": 5023, "B2r": 4446}
        for m, N, s in don_vi():
            v = vong(N) or dict(v50, MAU=True); dep_type = rounds_rej(N) or {"S": 17, "MAU": True}
            print(id_sc(m, N, s), "|", priority(m, s), "|", ("[MAU] " if v.get("MAU") or (m == "tl" and dep_type.get("MAU")) else "") + lenh(m, N, s, id_sc(m, N, s), v, dep_type))
    elif a == "ds":
        print(json.dumps([{"id": v.id, "prio": v.prio, "m": v.m, "N": v.N, "s": v.sd, "uoc": round(v.uoc)} for v in tat_ca()], ensure_ascii=False))
    elif a == "xem":
        for v in sorted(danh_sach(), key=lambda x: (x.prio, x.id)):
            print(f"{v.prio:3} {v.mode:3} {'XONG' if xong(v.id) else ('LOI' if loi(v.id) else ('CHAY' if running(v.id) else 'cho'))} {v.id}")
    elif a == "trang_thai":
        V = danh_sach(); print(json.dumps({"go": dau("GO_SC"), "gpu_con": gpu_con(V) if dau("GO_SC") else None, "n_viec": len(V)}, ensure_ascii=False))
