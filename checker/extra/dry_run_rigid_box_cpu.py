"""kiem_e7l_cpu.py (18/12/2026) — CPU DRY CHECK for light E7 (bs1208/e7l) = kiem_sc3_cpu.py with directory/spec changed; lenh: every command has builder _e7l + --strip_prefix 100 + --compartment_assign_file (no longer compared with the old VM runs). Original: kiem_sc3_cpu.py (= kiem_sc2_cpu.py, directory changed, seeds 8406–8410 added, restart re-PROJECT jobs, reuse). Older: kiem_sc2_cpu.py (no GPU, no runs started). NOT YET cross-reviewed. Writes succhua2/KQ_KIEM_E7L_CPU.json.
 lenh     : every command has builder _sc2 + --strip_prefix 50 + --compartment_assign_file; the N = 50 commands (VONG_VM rounds), after dropping --compartment_assign_file/--strip_prefix and switching _sc2 → original,
            with --out masked, MATCH token by token the commands of the 25 old VM/HP-R/A2 runs (arm settings unchanged).
 hinh     : dry run of builder _sc2 (TL --K 1 --so_lo 1 --place_only, with assignment table) at every (N, seed 8001 + 8401–8405): assignment in vm_phan_mien = GAN_VUA 'mien',
            md5_rut matches, du_phong = 0; every part assigned to a COMPARTMENT has PASSED the shape fit check; reports (N, seed) with parts that do not fit the assigned region.
 mo_phong : coordinator in a mock directory (mock files), with failed calibration + a run failing twice + r outside the gate ⇒ GPU_RANH ⇒ table ⇒ XONG_SC, no deadlock."""
import hashlib, json, os, shutil, subprocess, sys, time
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
BS = "bo_dung_chung/tang_dg/bs1208"; O = f"{BS}/e7l"; PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python"); RESULTS_F = f"{O}/KQ_KIEM_E7L_CPU.json"
def ghi(k, v):
    d = json.load(open(RESULTS_F)) if os.path.exists(RESULTS_F) else {}; d[k] = v; d["luc_" + k] = time.strftime("%F %T")
    json.dump(d, open(RESULTS_F + ".tmp", "w"), ensure_ascii=False, indent=1); os.replace(RESULTS_F + ".tmp", RESULTS_F)
def check_cmd():
    sys.path.insert(0, f"{O}/ma"); import e7l as S
    v = {"T": 642000, "A": 3436, "B": 10045, "A2": 1718, "B2": 5023, "B2r": 4446}; why = []
    all_names = [S.lenh_cal(x, N, f"{x}_N{N}") for N in S.NS for x in ("cal_pa", "cal_sa", "cal_tl")] + [S.lenh(m, N, s, S.id_sc(m, N, s), v, {"S": 17, "T": 1}) for m, N, s in S.don_vi()]
    for c in all_names:
        if not (c.count("_e7l.py ") == 1 and c.count(f"--rut_tien_to 100 --gan_ngan_tep {S.GAN_TEP} ") == 1 and "dac_ta_e7l.json" in c): why.append("thieu co: " + c[:120])
    for m, N, s in S.don_vi():
        c = S.lenh(m, N, s, S.id_sc(m, N, s), v, {"S": 17, "T": 1})
        if m in ("a2", "hpr") and "--luu_cac_k" not in c: why.append(f"{m} thieu --luu_cac_k")
    out = {"so_lenh": len(all_names), "don_vi": len(S.don_vi()), "hieu_chinh": 3 * len(S.NS), "loi": why[:20], "dat": not why,
           "mau_N100_8101": {m: S.lenh(m, 100, 8101, S.id_sc(m, 100, 8101), v, {"S": 17, "T": 1}) for m in S.PP}}
    ghi("lenh", out); print(json.dumps({k: out[k] for k in ("so_lenh", "don_vi", "hieu_chinh", "loi", "dat")}, ensure_ascii=False))
def check_shape():
    sys.path.insert(0, f"{O}/ma"); import e7l as S
    GV = json.load(open(S.GAN_TEP)); D = f"{O}/thu_cpu/hinh2"; os.makedirs(D, exist_ok=True)
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1")
    viec = [(N, s) for N in S.NS for s in [8001] + S.SEEDS]; cho = list(viec); chay = []; lo = 0
    while cho or chay:
        while cho and len(chay) < 8:
            N, s = cho.pop(0); i = f"N{N}_{s}"
            if os.path.exists(f"{D}/{i}/tu_the_cac_k.json"): continue
            c = (["nice", "-n", "19", "taskset", "-c", str(24 + lo % 8), PY, f"{BS}/vomay/ma/chay_cpu_thu.py", S.MA["e7"]] + S.VM_C(N, 1).split()
                 + ["--seed", str(s), "--cach", "ngau_nhien", "--so_lo", "1", "--chi_dat", "--luu_cac_k"] + S.RT.split() + ["--out", f"{D}/{i}"]); lo += 1
            chay.append(subprocess.Popen(c, stdout=open(f"{D}/{i}.log", "w"), stderr=subprocess.STDOUT, env=env))
        time.sleep(2); chay = [p for p in chay if p.poll() is None]
    out = {"o": {}, "loi": []}
    for N, s in viec:
        i = f"N{N}_{s}"; b = GV["bang"][f"{s}_{N}"]
        try:
            vm = json.load(open(f"{D}/{i}/vm_phan_mien.json")); ck = json.load(open(f"{D}/{i}/tu_the_cac_k.json"))["cac_k"]["0"]
            mien = {k: int(v) for k, v in vm["phan_mien"]["0"]["mien"].items()}
            ok = (mien == {k: int(v) for k, v in b["mien"].items()} and ck["md5_rut"] == b["md5_rut"] and vm.get("du_phong", 0) == 0
                  and vm.get("gan_ngan_tep", {}).get("md5") == S.GAN_MD5)

            TMPL_PICK = json.load(open(f"{O}/cert/dau/CERT_KQ.json")); POSES = json.load(open(f"{O}/dau/TU_THE_VUA.json")); cmpt_ok = True
            import hashlib as _h
            for n_, q in mien.items():
                p_ = POSES.get(f"{s}|{n_}|{q}"); hk = _h.md5(json.dumps([p_["khuon"], p_["s"], p_["R"], p_["t"]]).encode()).hexdigest()[:12] if p_ else None
                cmpt_ok &= bool(p_) and TMPL_PICK.get(f"{s}|{n_}|{q}|{hk}", {}).get("dat") is True
            out["o"][i] = {"gan_dung_bang": ok, "ngan_deu_vua": cmpt_ok, "khong_vua_mien_gan": b["khong_vua_mien_gan"], "ngan_rong": b["ngan_rong"], "dem": b["dem"], "doi": len(b["doi"])}
            if not (ok and cmpt_ok): out["loi"].append(i)
        except Exception as e: out["loi"].append(f"{i} {e!r}")
    out["dat"] = not out["loi"]; ghi("hinh", out); print(json.dumps({"dat": out["dat"], "loi": out["loi"][:10]}, ensure_ascii=False))
    for N in S.NS: print(N, [(s, out["o"].get(f"N{N}_{s}", {}).get("dem"), out["o"].get(f"N{N}_{s}", {}).get("khong_vua_mien_gan")) for s in S.SEEDS])
def mo_phong():
    SB = f"{O}/thu_cpu/mo_phong_{int(time.time())}"; os.makedirs(f"{SB}/ma"); os.makedirs(f"{SB}/dau"); os.makedirs(f"{SB}/thu_cpu")
    for f in ("e7l.py", "bang_e7l.py"): shutil.copy(f"{O}/ma/{f}", f"{SB}/ma/{f}")
    shutil.copy(f"{O}/dau/GAN_VUA.json", f"{SB}/dau/GAN_VUA.json"); os.symlink(os.path.abspath(f"{O}/thu_cpu/kho"), f"{SB}/thu_cpu/kho")
    open(f"{SB}/dau/CHUNG_NHAN_OK", "w").write("mo phong GAN_VUA md5 " + hashlib.md5(open(f"{O}/dau/GAN_VUA.json", "rb").read()).hexdigest() + "\n"); open(f"{SB}/dau/BO_RESTART", "w").write("mo phong: bỏ PROJECT lại restart (cần tu_the_cac_k thật)\n")
    os.environ["SC_O"] = SB; sys.path.insert(0, f"{SB}/ma"); import e7l as S
    assert S.O == SB
    def mark_done(i, dgp, dat=False):
        os.makedirs(f"{SB}/kq/{i}", exist_ok=True); json.dump({"bao_cao_bo_tri": {"danh_gia_phat": dgp}}, open(f"{SB}/kq/{i}/thong_tin{'_dat' if dat else ''}.json", "w")); open(f"{SB}/xong/{i}", "w").close()
    def hong(i): open(f"{SB}/loi/{i}.lan1", "w").close(); open(f"{SB}/loi/{i}", "w").close()
    out = {}; assert S.danh_sach() == []
    S.dat_dau("GO_SC", "mo phong"); V = S.danh_sach(); out["vong0"] = len(V); assert V and all(v.prio == 2 for v in V), [v.id for v in V][:5]
    for v in V:
        if v.id in ("cal_sa_N40", "cal_tl_N60"): hong(v.id); continue
        mark_done(v.id, {"cal_pa": 6420 * v.N, "cal_sa": 7000 * v.N, "cal_tl": 4000 * v.N}[v.m], dat=True)
    V = S.danh_sach(); chinh = [v for v in V if v.id.startswith("sc_")]; out["n_luot_chinh_mo"] = len(chinh)
    for v in chinh:
        T = S.T_N(v.N); r = {"sa": 1.2, "a2": 0.9, "tl": 0.5 if v.sd == 8101 else (1.3 if v.sd == 8102 else 1.0)}.get(v.m, 1.0)
        if v.id == "sc_pa_N60_8103": hong(v.id); continue
        mark_done(v.id, int(T * r))
    for _ in range(6):
        V = S.danh_sach(); S.buoc()
        for v in V:
            if S.ket(v.id): continue
            if v.mode == "CPU": mark_done(v.id, 0)
            elif v.id.endswith("_r2"): mark_done(v.id, int(S.T_N(v.N)))
    V = S.danh_sach(); g = S.gpu_con(V); kt = S.ket_thuc(V)
    if not kt: V = S.danh_sach(); kt = S.ket_thuc(V)
    r2 = [x for x in os.listdir(f"{SB}/xong") if x.endswith("_r2") and not x.startswith("do_")]
    kv = sum(1 for (m, N, s) in S.don_vi() if not (N == 40 and m != "tl") and not (m == "tl" and N == 60))
    kr = {"sa": sum(1 for (m, N, s) in S.don_vi() if m == "sa" and N != 40), "a2": sum(1 for (m, N, s) in S.don_vi() if m == "a2" and N != 40),
          "tl": sum(1 for (m, N, s) in S.don_vi() if m == "tl" and N != 60 and s == 8102)}
    out.update({"ky_vong_luot_chinh": kv, "r2": {k: sum(1 for x in r2 if f"_{k}_" in x) for k in ("sa", "a2", "tl", "hpr")}, "ky_vong_r2": kr, "gpu_con_cuoi": g,
                "GPU_RANH": S.dau("GPU_RANH"), "XONG_SC": S.dau("XONG_SC"), "bang": os.path.exists(f"{SB}/bang/BANG_SC.md"), "thu_muc": SB})
    out["dat"] = (out["n_luot_chinh_mo"] == kv and out["XONG_SC"] and out["GPU_RANH"] and out["bang"] and not g and all(out["r2"][k] == kr[k] for k in kr) and out["r2"]["hpr"] == 0)
    ghi("mo_phong", out); print(json.dumps(out, ensure_ascii=False))
if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else "tat_ca"
    if a in ("lenh", "tat_ca"): check_cmd()
    if a in ("hinh", "tat_ca"): check_shape()
    if a in ("mo_phong", "tat_ca"): mo_phong()
