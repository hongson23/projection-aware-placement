"""dd_chung.py (16/12/2026) — shared part of the FULL HP-R PROGRAM (GhiTruoc_HP_R_DayDu_20261216.md): scenes, units, commands for all runs (B1–B4),
existing baseline paths, measure mapping. Definitions only; starts nothing, writes nothing (unless a write function is called). NOT YET cross-reviewed.
HP-R command = the HP command used in the table of the same unit (the _r2 version if the table uses _r2), via hpr.lenh_tu (switch to the _hpr builder, drop --conv_T, add
p = 0,02 / M = 8 / C = 20, R_nho = ceil(R_nho,HP / 1,13), --out) — exactly the probe rule. Only N1 (D4A2, D5 seeds 6201–6210, never had HP):
command built from the HP-R command of development D5 (same spec, same builder), number of rounds by the FINAL rule A = ⌈1102·T/E_SA⌉, B = ⌈3222·T/E_SA⌉ (T = dgp of
u5_c_U5b for the same cell/seed; E_SA = dgp of the calibration run --place_only 1102/3222: D5 = cal_d5_6511 of FINAL, D4A2 = new cal_d4a2_6201), HP-R: ⌈A/2⌉, ⌈⌈B/2⌉/1,13⌉."""
import os, sys, json, math, glob, hashlib, importlib.util
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; BS8 = f"{TG}/bs1208"; OR = f"{BS8}/hpr"; O = f"{OR}/dd"; OH = f"{BS8}/hp"; E = f"{BS8}/e7"
PF, VM, TB = f"{BS8}/pf", f"{BS8}/vomay", f"{BS8}/tbtong"; U5V2 = f"{TG}/u5v2"
PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python")
_a = sys.argv; sys.argv = [_a[0], "khong"]
_sp = importlib.util.spec_from_file_location("hpr", f"{OR}/ma/hpr.py"); H = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(H); sys.argv = _a
os.chdir(R)
assert hashlib.md5(open(f"{OR}/ma/hpr.py", "rb").read()).hexdigest().startswith("94042cd1"), "hpr.py changed"
HP = H.HP; doc = HP.doc
M3 = "bo_dung_chung/ma3"
CODE_A2 = {"e7": f"{M3}/botri_chung_v122u5g_e7lai_hpr_a2.py", "n14": f"{M3}/botri_chung_v122u5n14_lai_hpr_a2.py"}
MD5_A2 = {}
def _md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()

S_K08 = list(range(6511, 6517)); S_ED = list(range(8101, 8107)); S5 = list(range(6511, 6516)); N14C = list(HP.N14C); TVS = list(range(7311, 7316))
S_VM = list(range(8401, 8406)); S_K09 = list(range(6601, 6606)); S_N1 = list(range(6201, 6211))
ALLEN = sorted(int(os.path.basename(f)[3:-4]) for f in glob.glob(f"{PF}/log/hp_*.cmd") if os.path.basename(f)[3:-4].isdigit())
assert len(ALLEN) == 15, ALLEN
CANH = {
    "K08": (S_K08, "cell", "dev"), "Ed": (S_ED, "ed", "dev"), "K10": (S5, "cell", "dev"), "D5": (S5, "cell", "dev"), "N14": (N14C, "n14", "dev"),
    "TV": (TVS, "tv", "dev"), "VM": (S_VM, "vm", "giu"), "K09": (S_K09, "cell", "giu"), "Allen15": (ALLEN, "n14", "giu"),
    "D4A2_N1": (S_N1, "n1", "n1"), "D5_N1": (S_N1, "n1", "n1")}
PROBE = {("K08", 6511), ("K08", 6512), ("Ed", 8101), ("Ed", 8102), ("N14", 593409), ("N14", 707681)}
SC_H = {"K08": "k08", "Ed": "ed", "N14": "n14", "TV": "tv"}

def cell_done(base, i): return os.path.exists(f"{base}/xong/{i}")
def chon_o(base, i): return i + "_r2" if cell_done(base, i + "_r2") else i
def xong(i): return cell_done(O, i)
def chon(i): return chon_o(O, i)
def dgp(d):
    t = doc(f"{d}/thong_tin.json"); return None if t is None else t["bao_cao_bo_tri"]["danh_gia_phat"]

def nr_source(sc, u):
    if sc in SC_H: return H.hp_cu(SC_H[sc], u)
    if sc in ("K10", "D5"): i = HP.chon(f"{sc.lower()}_hp_{u}"); return f"{OH}/log/{i}.cmd", f"{OH}/kq/{i}"
    if sc == "VM": i = chon_o(VM, f"vm_hp_{u}"); return f"{VM}/log/{i}.cmd", f"{VM}/kq/{i}"
    if sc == "K09": i = chon_o(TB, f"hp_{u}"); return f"{TB}/log/{i}.cmd", f"{TB}/kq/{i}"
    if sc == "Allen15": i = chon_o(PF, f"hp_{u}"); return f"{PF}/log/{i}.cmd", f"{PF}/kq/{i}"
    raise KeyError(sc)
_TC = {}
def T_PA(sc, u):
    if (sc, u) not in _TC:
        v = _T_PA(sc, u)
        if v is None: return None
        _TC[(sc, u)] = v
    return _TC[(sc, u)]
def _T_PA(sc, u):
    if sc in SC_H: return H.T_ref(SC_H[sc], u)
    if sc in ("K10", "D5"): return HP.T_cell(sc.lower(), u)
    if sc == "VM": return dgp(f"{VM}/kq/vm_pa_{u}")
    if sc == "K09": return dgp(f"{TB}/kq/pa_{u}")
    if sc == "Allen15": return dgp(f"{PF}/kq/pa_{u}")
    if sc in ("D4A2_N1", "D5_N1"): return dgp(f"{TG}/kq/u5_c_U5b_{sc.split('_')[0]}_{u}")
    raise KeyError(sc)

E_SA_D5 = doc(f"{OH}/dau/VONG_D5.json")["E_SA"]
def E_SA_n1(o):
    if o == "D5": return E_SA_D5
    t = doc(f"{O}/kq/cal_d4a2_6201/thong_tin_dat.json")
    return None if t is None else t["bao_cao_bo_tri"]["danh_gia_phat"]
def rounds_n1(o, u):
    T, Es = T_PA(f"{o}_N1", u), E_SA_n1(o)
    if T is None or Es is None: return None
    A, B = math.ceil(1102 * T / Es), math.ceil(3222 * T / Es); return math.ceil(A / 2), math.ceil(math.ceil(B / 2) / H.HE_SO)

def _set_value(t, k, v):
    j = t.index(k); t[j + 1] = v
def cmd_dr(sc, u, out):
    """HP-R command for (scene, unit) with --out = out (directory)."""
    if sc in ("D4A2_N1", "D5_N1"):
        o = sc.split("_")[0]; v = rounds_n1(o, u)
        if v is None: return None
        t = H.lenh_tu(nr_source("D5", 6511)[0], out, True).split()
        _set_value(t, "--seed", str(u)); _set_value(t, "--un_vong_lon", str(v[0])); _set_value(t, "--un_vong_nho", str(v[1]))
        if o == "D4A2":
            _set_value(t, "--thu_vien", "A"); i1 = t.index("ti_the=600"); t[i1] = "ti_the=300"; i2 = t.index("lysosome=200"); t[i2] = "lysosome=100"
        return " ".join(t)
    return H.lenh_tu(nr_source(sc, u)[0], out, True)
def cmd_gate(sc, u, out):
    return H.lenh_tu(nr_source(sc, u)[0], out, False)
def cmd_a2(sc, u, out, bat=True):
    """A2: original HP-R command (not yet scaled by 1/r) of the same unit, builder → _hpr_a2; bat ⇒ --sa_reloc_weight phat (A2 has its own budget gate)."""
    c = cmd_dr(sc, u, out).split()
    j = [k for k, x in enumerate(c) if x.endswith("_hpr.py")]; assert len(j) == 1
    c[j[0]] = CODE_A2["n14" if sc == "N14" else "e7"]
    if bat: k = c.index("--out"); c[k:k] = ["--un_reloc_trong", "phat"]
    return " ".join(c)
def cmd_probe_old(sc, u, second_try=False):
    i = f"hr_{SC_H[sc]}_{u}" + ("_r2" if second_try else ""); return open(f"{OR}/log/{i}.cmd").read().strip(), f"{OR}/kq/{i}"
SA_D5 = open(f"{TG}/b2/SA_D5.txt").read().strip()
def cmd_sa(sc, u, out):
    """SA with the FINAL settings (as k10_sa of hp.py / sa_<c> of pf): builder e7lai_log, SA_D5, full A/B, --save_all_k --conv_T T_PA (logging only)."""
    if sc == "D5": v = doc(f"{OH}/dau/VONG_D5.json"); spec = "dac_ta/v12/dong_vat_v12.json"
    elif sc == "K09": v = doc(f"{TB}/dau/VONG.json"); spec = "dac_ta/v12/dong_vat_v12_khe0.9.json"
    else: raise KeyError(sc)
    return (f"{HP.ENV_C} {HP.MA_LOG} --dac_ta {spec} --N1 128 --K 4 --thu_vien T --so ti_the=600 --so lysosome=200 --tang2 --khong_tu_do --eval_dung_tu_dau --hd_truoc_sau "
            f"--seed {u} --cach u_nhiet --un_vong_lon {v['A']} --un_vong_nho {v['B']} {SA_D5} --luu_cac_k --hoi_tu_T {T_PA(sc, u)} --out {out}")
def cmd_p4_k09(u, out):
    t = open(f"{TB}/log/pa_{u}.cmd").read().strip()
    U = " --u5 --u5_lambda 1.0 --u5_kappa 0 --u5_chon gc --u5_er --u5_tam"; assert t.count(U) == 1 and "--cach tu_dong" in t
    t = t.replace(U, ""); j = t.index("--out "); return t[:j] + f"--out {out}"
def cmd_cal_d4a2(out):
    return (f"{HP.ENV_C} {HP.MA_LAI} --dac_ta dac_ta/v12/dong_vat_v12.json --N1 128 --K 4 --thu_vien A --so ti_the=300 --so lysosome=100 --tang2 --khong_tu_do "
            f"--eval_dung_tu_dau --hd_truoc_sau --seed 6201 --cach u_nhiet --un_vong_lon 1102 --un_vong_nho 3222 {SA_D5} --chi_dat --out {out}")

GATE_DD = {"gid_tv_7311": ("TV", 7311, "tv"), "gid_pf_303700": ("Allen15", 303700, "n14k"), "gid_vm_8401": ("VM", 8401, "vm"), "gid_k09_6601": ("K09", 6601, "e7log")}
GATE_A2 = {"ga2_k08_6511": ("K08", 6511, "a2e7"), "ga2_ed_8101": ("Ed", 8101, "a2e7"), "ga2_n14_593409": ("N14", 593409, "a2n14")}
def ho(sc, a2=False):
    if a2: return "a2n14" if sc == "N14" else "a2e7"
    return {"K08": "e7", "Ed": "e7", "N14": "n14", "TV": "tv", "Allen15": "n14k", "VM": "vm", "K09": "e7log", "K10": "e7log", "D5": "e7log", "D4A2_N1": "n1", "D5_N1": "n1"}[sc]
