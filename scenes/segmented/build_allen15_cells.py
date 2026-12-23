"""dung_n14_moi.py (13/12/2026) — PF step 1 (controller, CPU): builds the cells selected in pf/dau/CHON_TE_BAO_MOI.json with chuan_bi_n14_moi.py
(at most 3 processes, nice 19, cores 24–31, OMP 1); if a cell has a BROKEN mesh, the NEXT backup of the same stratum is taken (in order) until
N_MOI_TANG per stratum is reached. Then: writes n14_moi/CHON_MOI.json (FINAL list, by stratum then draw order), runs mat_do_n14_moi.py ⇒ pf/dau/MAT_DO_MOI.json,
and ve_te_bao_moi.py ⇒ pf/anh/. Existing files are not overwritten."""
import os, sys, json, subprocess, time, hashlib
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep/"); os.chdir(R)
O = "bo_dung_chung/tang_dg/bs1208/pf"; N_SURF = "bo_dung_chung/n14_moi"; PY = os.path.expanduser("~/miniforge3/envs/b2demo/bin/python")
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONNOUSERSITE="1")
C = json.load(open(f"{O}/dau/CHON_TE_BAO_MOI.json")); NT = C["N_MOI_TANG"]
assert os.path.exists(f"{N_SURF}/KIEM_TAI_LAP_QUA"), "reproducibility check not passed"
import csv
stratum_of = {r["CellId"]: int(r["tang"]) for r in csv.DictReader(open("bo_dung_chung/n14/chon_te_bao.csv")) if r["tang"] != ""}
hang = {int(i): [c for c in C["chon"] if stratum_of[c] == int(i)] + list(C["du_phong_theo_tang"][str(i)]) for i in C["bang_theo_tang"]}
assert all(stratum_of[c] == i for i, ds in hang.items() for c in ds)
def ok(c): return os.path.exists(f"{N_SURF}/te_bao/{c}/meta.json")
def hong(c): return os.path.exists(f"{N_SURF}/hong/{c}.json")
def build_batch(ds):
    ps = []
    for c in ds:
        if ok(c) or hong(c): continue
        while len([p for p in ps if p.poll() is None]) >= 3: time.sleep(5)
        lg = open(f"{O}/log/dung_{c}.log", "w")
        ps.append(subprocess.Popen(["nice", "-n", "19", "taskset", "-c", "24-31", PY, f"{O}/ma/chuan_bi_n14_moi.py", "dung", c], stdout=lg, stderr=subprocess.STDOUT, env=ENV))
    for p in ps: p.wait()
while True:
    can = []
    for i, ds in hang.items():
        total_ = [c for c in ds if ok(c)][:NT]; cho = [c for c in ds if not ok(c) and not hong(c)]
        if len(total_) < NT: can += cho[:NT - len(total_)]
    if not can: break
    build_batch(can)
cuoi = []
for i in sorted(hang):
    t_ = [c for c in hang[i] if ok(c)][:NT]; assert len(t_) == NT, (i, t_); cuoi += t_
ra = {"luc": time.strftime("%F %T"), "N_MOI_TANG": NT, "te_bao": cuoi, "tang": {c: stratum_of[c] for c in cuoi}, "hong": sorted(c for ds in hang.values() for c in ds if hong(c)),
      "nguon_chon": f"{O}/dau/CHON_TE_BAO_MOI.json", "md5_nguon_chon": hashlib.md5(open(f"{O}/dau/CHON_TE_BAO_MOI.json", "rb").read()).hexdigest(),
      "md5_meta": {c: hashlib.md5(open(f"{N_SURF}/te_bao/{c}/meta.json", "rb").read()).hexdigest() for c in cuoi},
      "md5_dac_ta": {c: hashlib.md5(open(f"{N_SURF}/dac_ta/dong_vat_n14_{c}.json", "rb").read()).hexdigest() for c in cuoi}}
assert not os.path.exists(f"{N_SURF}/CHON_MOI.json"); json.dump(ra, open(f"{N_SURF}/CHON_MOI.json", "w"), ensure_ascii=False, indent=1); print("CHON_MOI", cuoi, "hong", ra["hong"], flush=True)
subprocess.run(["nice", "-n", "19", "taskset", "-c", "24-31", PY, f"{O}/ma/mat_do_n14_moi.py", f"{O}/dau/MAT_DO_MOI.json"] + cuoi, env=dict(ENV, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2"), check=True)
subprocess.run(["nice", "-n", "19", "taskset", "-c", "24-31", PY, f"{O}/ma/ve_te_bao_moi.py", f"{O}/anh", f"{O}/dau/MAT_DO_MOI.json"], env=ENV, check=True)
print("XONG_DUNG_N14_MOI", flush=True)
