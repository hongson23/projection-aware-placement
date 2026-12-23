"""chung_nhan_e7l.py (18/12/2026) — END-TO-END CERTIFICATION for the light E7 scene (GhiTruoc_E7Nhe_20261218.md §2.4) = chung_nhan.py (succhua3) with: e7l spec, builder
_cert_e7l, assignment gan_e7l.py, job = BATCH in dau/LO_CHUNG_NHAN.json (each batch: parts of one region placed apart by box + parts of other regions),
cell N = 100 (assignment does not depend on N); scene kha_thi = false ⇒ parts that fail HD/loss on their own ⇒ fail, the remaining parts are re-certified ALONE in the next round. NOT YET cross-reviewed.
Original (chung_nhan.py):
Loop (≤ 8 rounds), runs on the server (setsid nohup), no Mac needed:
 1. gan_vua4.py in parallel per seed (cache), then merged ⇒ dau/GAN_VUA.json + dau/TU_THE_VUA.json (poses found, builder convention x = s·R·p + t).
 2. Every (seed, part, region) triple in the final assignment of EVERY cell (seed, N) with no certificate for exactly that pose ⇒ a certification job.
    One job = one cell (seed, N) (largest N with that assignment) + ≤ 1 part per region (N1, N2, N3, free space: separated by walls ⇒ no interaction).
 3. Job = REAL BUILDER (botri_chung_v122u5g_e7lai_log_vm_cert2.py = _sc2 + --keep_only, same PROJECT/measurement code as the runs) with
    --strip_prefix 100 (e7l) --compartment_assign_file dau/GAN_VUA.json --keep_only j… --pose_from <pose> --eval_fixed --hd_before_after (all scene obstacles kept),
    on GPU via chay_gpu.sh CHUNG=1 (7 GB, ≤ 3 jobs/GPU; measured peak 6,2 GB); then do_e7.py (1b08ad76) + do_vomay_them.py (773bd795).
 4. PASS (per part) ⇔ HD_mm ≤ 0,05 & %V lost ≤ 0,01 & mesh present & kha_thi (of the job) & correct compartment (not in the wrong-compartment list).
    Fail ⇒ the pair goes to dau/CERT_TRUOT.json (does not fit that region ⇒ reassigned in the next round).
 5. No jobs left and 100 % of assigned parts PASSED ⇒ dau/CHUNG_NHAN_OK (records md5 of GAN_VUA.json). More than 8 rounds, or a part that does not fit even the free space,
    or a job failing twice ⇒ dau/DUNG_CHUNG_NHAN (list) and stop; NO curve run is started.
Only kill by PID (nothing is killed); no deletion; disk < 5 GB ⇒ stop starting new jobs."""
import glob, hashlib, json, os, shlex, subprocess, sys, time
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
BS = "bo_dung_chung/tang_dg/bs1208"; O = os.environ.get("CN_O", f"{BS}/e7l"); C = f"{O}/cert"; PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python")
GPU = os.path.expanduser("~/Vision_team_data_189/sonhh20/chay_gpu.sh"); CODE_CERT = "bo_dung_chung/ma3/botri_chung_v122u5g_e7lai_log_vm_cert_e7l.py"
SPEC = "bo_dung_chung/e7mini/dac_ta_e7l.json"; GB = 14; TOTAL = 22; MAX_ROUNDS = 8; PER_GPU = 1; NMAX = 100
for d in ("kq", "do", "log", "xong", "loi", "tu_the", "dau"): os.makedirs(f"{C}/{d}", exist_ok=True)
SEEDS = [int(x) for x in os.environ["CN_SEEDS"].split(",")] if os.environ.get("CN_SEEDS") else [8001] + list(range(8101, 8111))
def log(m):
    with open(f"{C}/nhat_ky.txt", "a") as f: f.write(f"{time.strftime('%F %T')} {m}\n")
def doc(p, md=None):
    try: return json.load(open(p))
    except Exception: return md
def ghi(p, d): json.dump(d, open(p + ".tmp", "w"), ensure_ascii=False, indent=1); os.replace(p + ".tmp", p)
def free_disk(): s_ = os.statvfs(R); return s_.f_bavail * s_.f_frsize / 1e9
def song(pid):
    try: os.kill(pid, 0); return True
    except Exception: return False
def tai_dat(g):
    s_ = 0
    try:
        for ln in open(f"/tmp/gpu{g}.datcho"):
            p, gb = ln.split(); s_ += int(gb) if song(int(p)) else 0
    except Exception: pass
    return s_
def assign_fit():
    ps = []
    for i, s in enumerate(SEEDS):
        c0 = (i * 3) % 30 + 1
        ps.append(subprocess.Popen(f"E7L_O={O} SEEDS_CHI={s} NPROC=3 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 nice -n 10 taskset -c {c0}-{c0 + 2} {PY} {O}/ma/gan_e7l.py >> {C}/log/gan_vua_{s}.log 2>&1", shell=True))
    for p in ps: p.wait()
    gs = f"GOP_SEEDS={','.join(map(str, SEEDS))} " if os.environ.get("CN_SEEDS") else ""
    rc = subprocess.run(f"{gs}E7L_O={O} PYTHONDONTWRITEBYTECODE=1 nice -n 10 {PY} {O}/ma/gan_e7l.py >> {C}/log/gan_vua_gop.log 2>&1", shell=True).returncode
    return rc == 0
def ph(pose): return hashlib.md5(json.dumps([pose["khuon"], pose["s"], pose["R"], pose["t"]]).encode()).hexdigest()[:12]
def needed_jobs(GV, POSES, KQ):
    """[(cell, [(n, c, key, pose)])] per BATCH; only pairs whose pose is not yet certified; pairs in DON_LE become single jobs."""
    LO = doc(f"{O}/dau/LO_CHUNG_NHAN.json", {}); DL = set(doc(f"{C}/dau/DON_LE.json", [])); viec = []
    for sd, ds in LO.items():
        for b in ds:
            it = []
            for m, ns in b.items():
                for n in ns:
                    pk = f"{sd}|{n}|{m}"; pose = POSES[pk]; ck = f"{pk}|{ph(pose)}"
                    if ck in KQ: continue
                    if ck in DL: viec.append(((int(sd), NMAX), [(n, int(m), ck, pose)]))
                    else: it.append((n, int(m), ck, pose))
            if it: viec.append(((int(sd), NMAX), it))
    return viec
def cmd_job(vid, cell, ds, GV):
    sd, N = cell; b = GV["bang"][f"{sd}_{N}"]; idx = [b["chi_so"][n] for n, _, _, _ in ds]
    tu_the = {f"chi_tiet_{i + 1}": {"khuon": p["khuon"], "s": p["s"], "R": p["R"], "t": p["t"]} for i, (_, _, _, p) in enumerate(ds)}
    ghi(f"{C}/tu_the/{vid}.json", {"seed": sd, "cach": "tu_dong", "thu_vien": "T", "khoi_tao": "luat", "so_luong": {"chi_tiet": len(ds)}, "tu_the": tu_the,
                                    "bao_cao_bo_tri": {"cau_hinh_chon": 0, "phat_cung_day_du": 0.0}, "cert": {"cell": [sd, N], "cap": [[n, c, ck] for n, c, ck, _ in ds]}})
    env_ = "nice -n 19 taskset -c 24-31 env OMP_NUM_THREADS=2 PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES="
    return (f"GO_LOI=1 env LUU_PHI=1 PYTHONNOUSERSITE=1 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True {PY} {CODE_CERT} --dac_ta {SPEC} --K 1 --so chi_tiet={N} --thu_vien T "
            f"--khong_tu_do --hd_truoc_sau --rut_co_dinh --seed {sd} --cach tu_dong --rut_tien_to 100 --gan_ngan_tep {O}/dau/GAN_VUA.json --chi_giu {','.join(map(str, idx))} "
            f"--tu_the_tu {C}/tu_the/{vid}.json --eval_dung --out {C}/kq/{vid}"), \
           (f"BS={C} {env_} {PY} {BS}/e7/dot1/do_e7.py {vid} && test -s {C}/do/{vid}.json && BS_VM={C} {env_} {PY} {BS}/vomay/ma/do_vomay_them.py {vid} && test -s {C}/do/{vid}_vm.json")
def run_jobs(job_list):
    """dsv: [(vid, cmd_gpu, cmd_do)] — ≤ 3 jobs/GPU (7 GB, chay_gpu ledger), each job retried once. Returns {vid: rc}."""
    cho = list(job_list); chay = {}; rc = {}; lan = {}
    while cho or chay:
        for vid, (p, g) in list(chay.items()):
            if p.poll() is not None:
                ok = p.returncode == 0 and os.path.exists(f"{C}/do/{vid}_vm.json"); del chay[vid]
                if ok: rc[vid] = 0; open(f"{C}/xong/{vid}", "w").close(); log(f"XONG {vid}")
                elif lan.get(vid, 0) < 1:
                    lan[vid] = 1; log(f"THU_LAI {vid} rc={p.returncode}"); cho.insert(0, [x for x in job_list if x[0] == vid][0])
                else: rc[vid] = p.returncode or 1; open(f"{C}/loi/{vid}", "w").write(str(p.returncode)); log(f"LOI {vid}")
        if cho and free_disk() >= 5:
            dem = {0: 0, 1: 0}
            for _, g in chay.values(): dem[g] += 1
            for g in sorted((0, 1), key=lambda g_: dem[g_]):
                if not cho: break
                if dem[g] < PER_GPU and TOTAL - tai_dat(g) >= GB:
                    vid, cg, diag = cho.pop(0)
                    if os.path.exists(f"{C}/kq/{vid}"): os.rename(f"{C}/kq/{vid}", f"{C}/kq/{vid}.cu_{int(time.time())}")
                    open(f"{C}/log/{vid}.cmd", "w").write(cg + "\n" + diag + "\n")
                    w = f"CHUNG=1 {GPU} {g} {GB} timeout -k 60 3600 bash -c {shlex.quote(cg)} > {C}/log/{vid}.log 2>&1 && ({diag}) >> {C}/log/{vid}.log 2>&1"
                    chay[vid] = (subprocess.Popen(["setsid", "bash", "-c", w], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL), g)
                    dem[g] += 1; log(f"BAT_DAU {vid} gpu {g}"); time.sleep(4)
        ghi(f"{C}/dau/trang_thai.json", {"luc": time.strftime("%F %T"), "chay": list(chay), "cho": len(cho), "xong": len(rc)})
        time.sleep(10)
    return rc
def cham(vid, ds):
    d = doc(f"{C}/do/{vid}.json") or {}; v = doc(f"{C}/do/{vid}_vm.json") or {}
    sai = {x["bo_phan"] for x in (v.get("dung_ngan_sau") or {}).get("sai", [])}; kq = {}
    for i, (n, c, ck, _) in enumerate(ds):
        nm = f"chi_tiet_{i + 1}"; e = (d.get("chi_tiet") or {}).get(nm) or {}; Vv = e.get("V") or [None, None]
        lost = None if None in Vv or not Vv[0] else 100 * (Vv[0] - Vv[1]) / Vv[0]
        self_ok = e.get("HD_mm") is not None and e["HD_mm"] <= 0.05 and lost is not None and lost <= 0.01 and nm not in sai
        ok = self_ok and bool(d.get("kha_thi"))
        if self_ok and not d.get("kha_thi") and len(ds) > 1: kq[ck] = {"don_le": True, "viec": vid}; continue
        kq[ck] = {"dat": bool(ok), "viec": vid, "HD_mm": e.get("HD_mm"), "lost_pt": lost, "kha_thi": d.get("kha_thi"), "sai_ngan": nm in sai, "ten_trong_viec": nm}
    return kq
def main():
    import fcntl
    fk = open(f"{C}/dau/khoa", "w"); fcntl.flock(fk, fcntl.LOCK_EX | fcntl.LOCK_NB); open(f"{C}/dau/pid", "w").write(str(os.getpid()))
    KQ = doc(f"{C}/dau/CERT_KQ.json", {}); log(f"BAT_DAU chung_nhan pid {os.getpid()}")
    for vong in range(1, MAX_ROUNDS + 1):
        if not assign_fit(): open(f"{O}/dau/DUNG_CHUNG_NHAN", "w").write("gan_vua4 lỗi\n"); log("DUNG gan_vua4 loi"); return
        GV = doc(f"{O}/dau/GAN_VUA.json"); POSES = doc(f"{O}/dau/TU_THE_VUA.json")
        if GV["tom_tat"]["khong_vua"]:
            open(f"{O}/dau/DUNG_CHUNG_NHAN", "w").write(json.dumps({"khong_vua_ca_phan_trong": GV["tom_tat"]["khong_vua"]}, ensure_ascii=False)); log("DUNG khong_vua"); return
        V = needed_jobs(GV, POSES, KQ); log(f"VONG {vong}: {len(V)} jobs, {sum(len(x[1]) for x in V)} pairs")
        if not V:
            all_pass = all(KQ.get(f"{sd}|{n}|{c}|{ph(POSES[f'{sd}|{n}|{c}'])}", {}).get("dat") for k, b in GV["bang"].items() for sd in [int(k.split('_')[0])] for n, c in b["mien"].items())
            md = hashlib.md5(open(f"{O}/dau/GAN_VUA.json", "rb").read()).hexdigest()
            tk = {"vong": vong, "gan_vua_md5": md, "so_cap_chung_nhan": len(KQ), "so_cap_dat": sum(1 for x in KQ.values() if x["dat"]),
                  "so_cap_truot": sum(1 for x in KQ.values() if not x["dat"]), "cert_truot": GV["cert_truot"], "dat_het_cap_duoc_gan": all_pass}
            ghi(f"{C}/dau/TONG_KET.json", tk)
            if all_pass: open(f"{O}/dau/CHUNG_NHAN_OK", "w").write(f"{time.strftime('%F %T')} GAN_VUA md5 {md}\n"); log(f"CHUNG_NHAN_OK {md}")
            else: open(f"{O}/dau/DUNG_CHUNG_NHAN", "w").write("còn cặp được gán chưa đạt\n"); log("DUNG chua dat")
            return
        ds = []; meta = {}
        for j, (cell, items) in enumerate(V):
            vid = f"v{vong}_{cell[0]}_N{cell[1]}_{j}"; cg, diag = cmd_job(vid, cell, items, GV); ds.append((vid, cg, diag)); meta[vid] = items
        rc = run_jobs(ds)
        hong = [v for v, r in rc.items() if r != 0]
        if hong: open(f"{O}/dau/DUNG_CHUNG_NHAN", "w").write(json.dumps({"viec_hong": hong})); log(f"DUNG viec hong {hong}"); return
        truot = set(doc(f"{O}/dau/CERT_TRUOT.json", []))
        DL = set(doc(f"{C}/dau/DON_LE.json", []))
        for vid, items in meta.items():
            r = cham(vid, items)
            for ck, x in r.items():
                if x.get("don_le"): DL.add(ck); continue
                KQ[ck] = x
                if not x["dat"]:
                    sd, n, c, _ = ck.split("|"); truot.add(f"{sd}|{n}|{c}")
        ghi(f"{C}/dau/CERT_KQ.json", KQ); ghi(f"{O}/dau/CERT_TRUOT.json", sorted(truot)); ghi(f"{C}/dau/DON_LE.json", sorted(DL))
        log(f"VONG {vong} done: passed {sum(1 for x in KQ.values() if x['dat'])}, failed {sum(1 for x in KQ.values() if not x['dat'])}")
    open(f"{O}/dau/DUNG_CHUNG_NHAN", "w").write(f"quá {MAX_ROUNDS} vòng\n"); log("DUNG qua vong")
if __name__ == "__main__": main()
