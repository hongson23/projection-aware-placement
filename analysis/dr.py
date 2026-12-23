"""hpr.py (16/12/2026) — locked job queue for the HP-R PROBE (predicted relocation inside HP's SA), pre-registered in GhiTruoc_HP_R_DoiChoDuBao_20261216.md. NOT YET cross-reviewed.
Usage: dr.py chay (coordinator; setsid nohup via giam_sat_hpr.sh; reloads itself when its md5 changes) | dr.py xem | dr.py lenh (print probe + gate commands, dry run)
      | hpr.py lenh_day_du (print FULL PROGRAM commands if GO — print only, NOTHING started).
Marker dau/GO_PROBE ⇒ 3 flag-off identity gates (K08 6511, Ed 8101, N14 593409; highest priority) + 6 HP-R probe runs (N14 593409/707681, K08 6511/6512, Ed 8101/8102)
+ do_e7 (Ed) + table + GO rule (self-computed, NOT YET reviewed). Gate fails ⇒ dau/DUNG_GATE (nothing more started, running runs finish, table marked INVALID).
Smoke test fails ⇒ dau/DUNG_SMOKE. No GPU jobs left ⇒ dau/GPU_RANH. No GO_PROBE ⇒ nothing started. dau/DUNG ⇒ no new jobs started.
Failed runs are rerun ONCE; chay_gpu.sh CHUNG=1 (≤ 22 GB/GPU); CPU nice 19 cores 24–31 ≤ 3; start only with disk ≥ 8 GB, stop at < 5 GB. Only kill by PID (the coordinator
kills nothing). No data deletion (kq directories with clashing names are renamed to kq_cu/)."""
import glob, hashlib, json, math, os, re, shlex, subprocess, sys, time, importlib.util
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; BS8 = f"{TG}/bs1208"; O = f"{BS8}/hpr"; OH = f"{BS8}/hp"; E = f"{BS8}/e7"; L0 = f"{E}/lai"
PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python"); GPU = os.path.expanduser("~/Vision_team_data_189/sonhh20/chay_gpu.sh")
for d in ("kq", "log", "do", "xong", "loi", "pid", "dau", "kq_cu", "bang"): os.makedirs(f"{O}/{d}", exist_ok=True)
_sp = importlib.util.spec_from_file_location("hp_cu", f"{OH}/ma/hp.py"); _a = sys.argv; sys.argv = [_a[0], "khong"]; HP = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(HP); sys.argv = _a
assert hashlib.md5(open(f"{OH}/ma/hp.py", "rb").read()).hexdigest().startswith("10f91102"), "old hp.py changed"
TOTAL = 22; CPU_MAX = 3
P_RELOC, M_RELOC, C_RELOC = 0.02, 8, 20.0
HE_SO = 1 + P_RELOC * M_RELOC / 2 + 1 / C_RELOC
M3 = "bo_dung_chung/ma3"
CODE_R = {"e7": f"{M3}/botri_chung_v122u5g_e7lai_hpr.py", "n14": f"{M3}/botri_chung_v122u5n14_lai_hpr.py", "tv": f"{M3}/botri_chung_v123u5c_lai_hpr.py",
        "n14k": f"{M3}/botri_chung_v122u5n14_lai_k_hpr.py", "vm": f"{M3}/botri_chung_v122u5g_e7lai_log_vm_hpr.py"}
MD5_CODE = {"e7": "b927d70f", "n14": "bbc52138", "tv": "4e0b7874", "n14k": "7f82ddf2", "vm": "766f2626"}
for k_, p_ in CODE_R.items(): assert hashlib.md5(open(p_, "rb").read()).hexdigest().startswith(MD5_CODE[k_]), f"builder {p_} md5 changed"
CODE_SWAP = {"botri_chung_v122u5g_e7lai_log.py": CODE_R["e7"], "botri_chung_v122u5g_e7lai.py": CODE_R["e7"], "botri_chung_v122u5g_e7lai_nhay.py": CODE_R["e7"],
          "botri_chung_v122u5n14_lai.py": CODE_R["n14"], "botri_chung_v122u5n14_lai_nhay.py": CODE_R["n14"], "botri_chung_v123u5c_lai.py": CODE_R["tv"],
          "botri_chung_v123u5c_lai_nhay.py": CODE_R["tv"], "botri_chung_v122u5n14_lai_k.py": CODE_R["n14k"], "botri_chung_v122u5g_e7lai_log_vm.py": CODE_R["vm"]}
def dau(x): return os.path.exists(f"{O}/dau/{x}")
def dat_dau(x, nd=""):
    with open(f"{O}/dau/{x}", "w") as f: f.write(f"{time.strftime('%F %T')} {nd}\n")
def log(m):
    with open(f"{O}/nhat_ky.txt", "a") as f: f.write(f"{time.strftime('%F %T')} {m}\n")
doc = HP.doc
PROBE = [("n14", 593409), ("n14", 707681), ("k08", 6511), ("k08", 6512), ("ed", 8101), ("ed", 8102)]
GB = {"k08": 16, "ed": 9, "n14": 12, "tv": 6}; NL = {"k08": 4, "ed": 2, "n14": 4, "tv": 4}; TO = {"k08": 14400, "ed": 7200, "n14": 10800, "tv": 21600}
def hp_cu(sc, s):
    if sc == "k08" and s <= 6515: return f"{L0}/log/k08_lai_{s}.cmd", f"{L0}/kq/k08_lai_{s}"
    if sc == "ed" and s <= 8105: return f"{L0}/log/e7_lai_l1_{s}.cmd", f"{L0}/kq/e7_lai_l1_{s}"
    i = HP.chon({"k08": "k08_hp_{}", "ed": "ed_hp_{}", "n14": "n14_hp_{}", "tv": "tv_hp_{}"}[sc].format(s)); return f"{OH}/log/{i}.cmd", f"{OH}/kq/{i}"
def T_ref(sc, s): return {"k08": lambda: HP.T_cell("k08", s), "ed": lambda: HP.T_ed(s), "n14": lambda: HP.n14_T(s), "tv": lambda: HP.tv_T(s)}[sc]()
def lenh_tu(cmd_path, out, bat):
    """old HP command → HP-R command: switch the builder to _hpr, drop --conv_T (record only), change --out; bat ⇒ add 3 flags and R_nho = ceil(R_nho,HP / HE_SO)."""
    t = open(cmd_path).read().strip().split(); assert "--cach" in t and t[t.index("--cach") + 1] == "u_nhiet", cmd_path
    assert "--lai_buoc" in t and t[t.index("--lai_buoc") + 1] == "800" and "--u5" in t, (cmd_path, "khong phai lenh HP")
    assert "--un_p_nhay" not in t and "--un_p_reloc" not in t, cmd_path
    bd = [j for j, x in enumerate(t) if os.path.basename(x) in CODE_SWAP]; assert len(bd) == 1, (cmd_path, "bo dung")
    t[bd[0]] = CODE_SWAP[os.path.basename(t[bd[0]])]
    if "--hoi_tu_T" in t: j = t.index("--hoi_tu_T"); del t[j:j + 2]
    j = t.index("--out"); t[j + 1] = out
    if bat:
        k = t.index("--un_vong_nho"); t[k + 1] = str(math.ceil(int(t[k + 1]) / HE_SO))
        j = t.index("--out"); t[j:j] = ["--un_p_reloc", str(P_RELOC), "--un_reloc_M", str(M_RELOC), "--un_reloc_C", str(C_RELOC)]
    return " ".join(t)
class Job:
    def __init__(s, id, gb, nl, to, cmd, prio, mode="C"): s.id, s.gb, s.nl, s.to, s.cmd, s.prio, s.mode = id, gb, nl, to, cmd, prio, mode
def xong(i): return os.path.exists(f"{O}/xong/{i}")
def loi(i): return os.path.exists(f"{O}/loi/{i}")
def ket(i): return xong(i) or (loi(i) and os.path.exists(f"{O}/loi/{i}.lan1"))
def tt(i): return doc(f"{O}/kq/{i}/thong_tin.json")
song = HP.song; thu_zombie = HP.thu_zombie
def running(i):
    p = f"{O}/pid/{i}"
    if not os.path.exists(p): return False
    try: return song(int(open(p).read().split()[0]))
    except Exception: return False
def has_started(i):
    try: return "BAT_DAU_VIEC" in open(f"{O}/log/{i}.log").read(4000)
    except Exception: return False
def chon(i): return i + "_r2" if xong(i + "_r2") else i
def V_measure_ed(i, prio): return Job(f"do_{i}", 0, 1, 7200, f"BS={O} nice -n 19 taskset -c 24-31 env OMP_NUM_THREADS=2 PYTHONNOUSERSITE=1 {PY} {E}/dot1/do_e7.py {i} && test -s {O}/do/{i}.json && mkdir -p {O}/kq/do_{i} && echo '{{}}' > {O}/kq/do_{i}/thong_tin.json", prio, "CPU")
GATE = {"gid_k08_6511": ("k08", 6511), "gid_ed_8101": ("ed", 8101), "gid_n14_593409": ("n14", 593409)}
def runs():
    return [(f"hr_{sc}_{s}", sc, s, lenh_tu(hp_cu(sc, s)[0], f"{O}/kq/hr_{sc}_{s}", True)) for sc, s in PROBE]
def danh_sach():
    V = []
    if dau("DUNG") or not dau("GO_PROBE"): return V
    for g, (sc, s) in GATE.items(): V.append(Job(g, GB[sc], NL[sc], TO[sc], lenh_tu(hp_cu(sc, s)[0], f"{O}/kq/{g}", False), 1))
    if dau("DUNG_SMOKE") or any(dau(f"GATE_{g}_TRUOT") for g in GATE):
        for i, sc, s, c in runs():
            for i_ in (i, i + "_r2"):
                if os.path.exists(f"{O}/pid/{i_}"): V.append(Job(i_, GB[sc], NL[sc], TO[sc], "", 2, "X"))
        return V
    for i, sc, s, c in runs():
        v = Job(i, GB[sc], NL[sc], TO[sc], c, 2); V.append(v)
        if xong(i):
            r = tt(i)["bao_cao_bo_tri"]["danh_gia_phat"] / T_ref(sc, s)
            if not (0.95 <= r <= 1.10):
                A, B_ = HP.vong_tu_lenh(c); i2 = i + "_r2"
                V.append(Job(i2, v.gb, v.nl, v.to, c.replace(f"--un_vong_lon {A} --un_vong_nho {B_}", f"--un_vong_lon {math.ceil(A / r)} --un_vong_nho {math.ceil(B_ / r)}").replace(f"{O}/kq/{i}", f"{O}/kq/{i2}"), v.prio))
    for i, sc, s, c in runs():
        if sc == "ed" and xong(chon(i)) and not (os.path.exists(f"{O}/kq/{i}_r2") and not ket(i + "_r2")): V.append(V_measure_ed(chon(i), 5))
    return V
def lech(a, b): return abs(a - b) / max(abs(a), 1e-300)
def compare_gid(g):
    sc, s = GATE[g]; ref = hp_cu(sc, s)[1]; a, b = doc(f"{ref}/thong_tin.json"), tt(g); why = []
    if a is None or b is None: return False, "thieu thong_tin"
    ba, bb = a["bao_cao_bo_tri"], b["bao_cao_bo_tri"]
    pz = lambda d_: {n: (v_.get("khuon"), v_.get("t"), v_.get("s"), v_.get("R")) for n, v_ in d_["tu_the"].items()}
    if ba["cau_hinh_chon"] != bb["cau_hinh_chon"]: why.append("k chon")
    if pz(a) != pz(b): why.append("pose chon")
    if ba["danh_gia_phat"] != bb["danh_gia_phat"]: why.append(f"dgp {ba['danh_gia_phat']} {bb['danh_gia_phat']}")
    if lech(ba["phat_cung_day_du"], bb["phat_cung_day_du"]) > 1e-12: why.append("P")
    for x, y in zip(ba["lai"]["ghi"], bb["lai"]["ghi"]):
        if lech(x["P_sa"], y["P_sa"]) > 1e-12: why.append(f"P_sa k{x['k']}")
        if x["danh_gia_tinh"] != y["danh_gia_tinh"] or x["danh_gia_truoc_tinh"] != y["danh_gia_truoc_tinh"]: why.append(f"dem tinh k{x['k']}")
    import ast
    ca, cb = (ba.get("u5") or {}).get("cau_hinh"), (bb.get("u5") or {}).get("cau_hinh")
    ca = ast.literal_eval(ca) if isinstance(ca, str) else ca; cb = ast.literal_eval(cb) if isinstance(cb, str) else cb
    if len(ca or []) != len(cb or []): why.append("so cau hinh u5")
    for x, y in zip(ca or [], cb or []):
        if lech(x["P"], y["P"]) > 1e-12 or lech(x["G_du_bao"], y["G_du_bao"]) > 1e-12: why.append(f"P/G k{x['k']}")
    ka, kb = doc(f"{ref}/tu_the_cac_k.json"), doc(f"{O}/kq/{g}/tu_the_cac_k.json")
    if ka and kb:
        for k in ka["cac_k"]:
            for f in ("tu_the", "md5_rut"):
                if ka["cac_k"][k].get(f) != kb["cac_k"].get(k, {}).get(f): why.append(f"k{k}.{f}")
    elif ka or kb: why.append("tu_the_cac_k chi co o mot ben")
    ua, ub = ba.get("u_nhiet", []), bb.get("u_nhiet", [])
    if len(ua) != len(ub): why.append("so restart SA")
    for x, y in zip(ua, ub):
        for ch in ("lon", "nho"):
            if any(k_.startswith(("reloc", "nhay", "p_reloc")) for k_ in y[ch]): why.append(f"co khoa reloc/nhay khi co tat ({ch})")
            for f in ("de_xuat", "nhan", "vong"):
                if x[ch].get(f) != y[ch].get(f): why.append(f"{ch}.{f} k{x['k']}")
            for f in ("T0", "J_dau", "J_cuoi_mau_co_dinh"):
                if (x[ch].get(f) is None) != (y[ch].get(f) is None) or (x[ch].get(f) is not None and lech(x[ch][f], y[ch][f]) > 1e-12): why.append(f"{ch}.{f} k{x['k']}")
    return (not why), ("trung pose/k/dgp/md5_rut/dem SA; P, P_sa, P/G, T0/J <= 1e-12" if not why else "; ".join(why[:12]))
def check_launch(i):
    sc, s = i.split("_")[1], int(i.split("_")[2]); a, b = doc(f"{hp_cu(sc, s)[1]}/thong_tin.json")["bao_cao_bo_tri"]["u_nhiet"], tt(i)["bao_cao_bo_tri"]["u_nhiet"]; why = []
    for f in ("de_xuat", "nhan", "vong"):
        if a[0]["lon"].get(f) != b[0]["lon"].get(f): why.append(f"lon.{f} k0")
    for f in ("T0", "J_dau", "J_cuoi_mau_co_dinh"):
        x_, y_ = a[0]["lon"].get(f), b[0]["lon"].get(f)
        if (x_ is None) != (y_ is None) or (x_ is not None and lech(x_, y_) > 1e-12): why.append(f"lon.{f} k0")
    for f in ("T0", "J_dau"):
        if lech(a[0]["nho"][f], b[0]["nho"][f]) > 1e-12: why.append(f"nho.{f} k0")
    for u_ in b:
        n_ = u_["nho"]
        if not (n_.get("reloc_de_xuat", -1) >= 0 and n_.get("reloc_nhan", -1) >= 0 and n_.get("reloc_nhan", 0) <= n_["reloc_de_xuat"] and n_["reloc_de_xuat"] + n_.get("reloc_bo_xung_dot", -1) == n_.get("reloc_ung_vien")
                and n_.get("reloc_danh_gia_ung_vien") == M_RELOC * n_.get("reloc_ung_vien", -1) and n_.get("p_reloc") == P_RELOC and n_.get("reloc_M") == M_RELOC
                and n_.get("reloc_lam_moi_dhat", 0) >= 1): why.append(f"khoa reloc k{u_['k']}")
    return (not why), ("khoi dat" if not why else "; ".join(why))
def gpu_idle():
    if dau("GPU_RANH"): return
    dat_dau("GPU_RANH", "GPU rảnh, không còn việc xếp (probe HP-R)"); log("GPU_RANH: GPU idle, no more jobs queued")
def buoc():
    for g in GATE:
        if not (dau(f"GATE_{g}_OK") or dau(f"GATE_{g}_TRUOT")) and ket(g):
            ok, why = compare_gid(g) if xong(g) else (False, "luot hong"); dat_dau(f"GATE_{g}_" + ("OK" if ok else "TRUOT"), why); log(f"GATE {g} {'OK' if ok else 'TRUOT'} {why}")
            if not ok and not dau("DUNG_GATE"): dat_dau("DUNG_GATE", g); log("DUNG_GATE: not launching more probes; notify PI")
    if not (dau("KHOI_OK") or dau("DUNG_SMOKE")):
        d = sorted([(os.path.getmtime(f"{O}/xong/{i}"), i) for i in os.listdir(f"{O}/xong") if i.startswith("hr_")])
        if d:
            ok, why = check_launch(d[0][1]); dat_dau("KHOI_OK" if ok else "DUNG_SMOKE", f"{d[0][1]}: {why}"); log(f"KHOI {'OK' if ok else 'DUNG_SMOKE'} {d[0][1]} {why}")

tai_dat = HP.tai_dat; mem_trong = HP.mem_trong
def free_disk_gb(): s_ = os.statvfs(R); return s_.f_bavail * s_.f_frsize / 1e9
LO = {"i": 0}
def launch(v, g):
    nl = max(v.nl, 1)
    if v.mode == "CPU": cores = "24-31"
    else:
        if LO["i"] + nl > 24: LO["i"] = 0
        cores = f"{LO['i']}-{LO['i'] + nl - 1}"; LO["i"] += nl
    open(f"{O}/log/{v.id}.cmd", "w").write(v.cmd + "\n")
    if os.path.exists(f"{O}/kq/{v.id}") and not os.path.islink(f"{O}/kq/{v.id}"): os.rename(f"{O}/kq/{v.id}", f"{O}/kq_cu/{v.id}.cu_{int(time.time())}")
    thr = f"OMP_NUM_THREADS={nl} MKL_NUM_THREADS={nl} OPENBLAS_NUM_THREADS={nl} NUMBA_NUM_THREADS={nl} IGL_NUM_THREADS={nl}"
    inner = shlex.quote(f"echo BAT_DAU_VIEC $(date +%s); {v.cmd}")
    if v.mode == "CPU": run = f"timeout -k 60 {v.to} bash -c {inner}"
    else: run = f"CHUNG=1 {GPU} {g} {v.gb} timeout -k 60 {v.to} taskset -c {cores} env {thr} bash -c {inner}"
    w = (f"t0=$(date +%s); {run} > {O}/log/{v.id}.log 2>&1; rc=$?; "
         f"if [ $rc = 0 ] && ls {O}/kq/{v.id}/thong_tin*.json > /dev/null 2>&1; then touch {O}/xong/{v.id}; echo \"$(date '+%F %T') XONG {v.id} $(( $(date +%s) - t0 ))s\" >> {O}/nhat_ky.txt; "
         f"else echo rc=$rc > {O}/loi/{v.id}; echo \"$(date '+%F %T') LOI {v.id} rc=$rc\" >> {O}/nhat_ky.txt; fi")
    p = subprocess.Popen(["setsid", "bash", "-c", w], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, close_fds=True)
    open(f"{O}/pid/{v.id}", "w").write(f"{p.pid} {g if g is not None else -1} {v.mode} {int(time.time())}\n")
    log(f"BAT_DAU {v.id} mode {v.mode} gpu {g} {v.gb} GB error {cores}")
def retry_on_error(V):
    for v in V:
        if v.mode != "X" and loi(v.id) and not os.path.exists(f"{O}/loi/{v.id}.lan1"):
            os.rename(f"{O}/loi/{v.id}", f"{O}/loi/{v.id}.lan1"); log(f"THU_LAI {v.id}")
def main_round(V):
    retry_on_error(V)
    cho = [v for v in V if not ket(v.id) and not running(v.id) and not loi(v.id)]
    chay = [v for v in V if running(v.id)]
    waiting = [v for v in chay if v.mode != "CPU" and not has_started(v.id)]
    disk = free_disk_gb()
    if disk < 5:
        if not dau("DUNG_DIA"): dat_dau("DUNG_DIA", f"{disk:.1f} GB"); log(f"DUNG_DIA {disk:.1f} GB")
        return
    if dau("DUNG_DIA") and disk >= 8: os.rename(f"{O}/dau/DUNG_DIA", f"{O}/dau/DUNG_DIA.het_{int(time.time())}"); log("HET_DUNG_DIA")
    if disk < 8: return
    ncpu = sum(1 for v in chay if v.mode == "CPU")
    for v in sorted([v for v in cho if v.mode == "CPU"], key=lambda x: x.prio):
        if ncpu >= CPU_MAX: break
        launch(v, None); ncpu += 1
    if waiting: return
    giu = {0: 0, 1: 0}
    for v in sorted([v for v in cho if v.mode == "C"], key=lambda x: (x.prio, x.id)):
        cand = []
        for g in (0, 1):
            con = TOTAL - tai_dat(g) - giu[g]
            if con >= v.gb and mem_trong(g) >= v.gb: cand.append((con - v.gb, g))
        if cand: g = min(cand)[1]; launch(v, g); return
        if v.gb >= 12 and giu[0] == 0 and giu[1] == 0: g = min((0, 1), key=lambda g: tai_dat(g)); giu[g] = v.gb
def chay():
    import fcntl
    fk = open(f"{O}/dau/hpr.khoa", "w")
    try: fcntl.flock(fk, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError: print("hpr.py already running"); return
    open(f"{O}/dau/hpr.pid", "w").write(str(os.getpid())); md0 = hashlib.md5(open(__file__, "rb").read()).hexdigest()
    log(f"BAT_DAU hpr.py pid {os.getpid()} md5 {md0[:8]}")
    while True:
        if hashlib.md5(open(__file__, "rb").read()).hexdigest() != md0:
            log("hpr.py md5 changed — reloading"); fk.close(); os.execv(PY, [PY, __file__, "chay"])
        try:
            thu_zombie(); buoc(); V = danh_sach(); main_round(V)
            if dau("GO_PROBE") and V:
                con = [v for v in V if (v.mode == "X" and running(v.id)) or (v.mode != "X" and not ket(v.id))]
                gpu_con = [v for v in con if v.mode in ("C", "X")]
                if not gpu_con and not dau("GPU_PROBE_XONG"): dat_dau("GPU_PROBE_XONG"); log("GPU_PROBE_XONG"); gpu_idle()
                if not con and dau("GPU_PROBE_XONG") and not dau("PROBE_XONG"):
                    subprocess.run(f"nice -n 19 taskset -c 24-31 {PY} {O}/ma/bang_hpr.py > {O}/bang/bang_probe.log 2>&1", shell=True)
                    dat_dau("PROBE_XONG", "bang/BANG_PROBE_HPR.md; luat GO: dau/GO_DAT | GO_TRUOT | KET_QUA_KHONG_HOP_LE"); log("PROBE_XONG"); return
        except Exception as e:
            import traceback; log("LOI_DIEU_PHOI " + repr(e)); open(f"{O}/dau/loi_dieu_phoi.txt", "a").write(traceback.format_exc())
        time.sleep(20)

def lenh_day_du():
    """HP-R on all development scenes (FINAL seeds) + 25 held-out units: command = the HP command already run for that exact unit, with the builder switched to _hpr + 3 flags + R_nho/HE_SO.
    Extra flags-off identity gate for builders not yet used in the probe: TV (tv_hp_7311), n14_lai_k (pf hp_<first cell>), VM (vm_hp_8401), K09 (tbtong hp_6601, builder e7)."""
    L = []
    for sc, ss in (("k08", range(6511, 6517)), ("ed", range(8101, 8107)), ("n14", (593409, 707681, 798836, 989830, 997092)), ("tv", range(7311, 7316))):
        for s in ss:
            try: L.append((f"dd_{sc}_{s}", lenh_tu(hp_cu(sc, s)[0], f"{O}/kq_dd/dd_{sc}_{s}", True)))
            except Exception as e: L.append((f"dd_{sc}_{s}", f"THIEU: {e!r}"))
    for sc in ("k10", "d5"):
        for f in sorted(glob.glob(f"{OH}/log/{sc}_hp_*.cmd")):
            i = os.path.basename(f)[:-4]
            if i.endswith("_r2") or os.path.exists(f"{OH}/log/{i}_r2.cmd"): continue
            L.append((f"dd_{i}", lenh_tu(f, f"{O}/kq_dd/dd_{i}", True)))
    for d, pat in ((f"{BS8}/pf", "hp_*.cmd"), (f"{BS8}/vomay", "vm_hp_*.cmd"), (f"{BS8}/tbtong", "hp_*.cmd")):
        for f in sorted(glob.glob(f"{d}/log/{pat}")):
            i = os.path.basename(f)[:-4]; L.append((f"gr_{os.path.basename(d)}_{i}", lenh_tu(f, f"{O}/kq_dd/gr_{os.path.basename(d)}_{i}", True)))
    return L
if __name__ == "__main__":
    if sys.argv[1] == "chay": chay()
    elif sys.argv[1] == "lenh":
        for g, (sc, s) in GATE.items(): print(g, "|", lenh_tu(hp_cu(sc, s)[0], f"{O}/kq/{g}", False))
        for i, sc, s, c in runs(): print(i, "|", c)
    elif sys.argv[1] == "lenh_day_du":
        for i, c in lenh_day_du(): print(i, "|", c)
    elif sys.argv[1] == "xem":
        for v in sorted(danh_sach(), key=lambda x: (x.prio, x.id)):
            print(f"{v.prio:3} {v.mode:3} {v.gb:2} {'XONG' if xong(v.id) else ('LOI' if loi(v.id) else ('CHAY' if running(v.id) else 'cho'))} {v.id}")
