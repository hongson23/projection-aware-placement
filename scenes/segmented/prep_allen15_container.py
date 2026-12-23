"""chuan_bi_n14_moi.py (13/12/2026) — PF step 1b: builds REAL containers for the NEW Allen cells via EXACTLY the N14 path.
Build code = the single-cell block inside main() of bo_dung_chung/n14/chuan_bi_n14.py (md5 checked in MD5_CBN14), EXTRACTED VERBATIM from the source file
at run time and exec'd in that module's own namespace (same functions nap / lon_nhat / mesh_tu_mat_na / kiem_mesh / sdf_luoi / dac_ta,
same constants VX, H1, LE, SIGMA, T_MANG, D_ER, S_ROI, same V_kha_dung D4 = kd_D4()). Only the output directory changes: OUT = bo_dung_chung/n14_moi/.
Broken-mesh rule (as in N14): membrane/nucleus mesh not watertight or not consistently oriented ⇒ dropped, take the next BACKUP cell OF THE SAME STRATUM
(order in CHON_TE_BAO_MOI.json 'du_phong_theo_tang').
Reproducibility check (run FIRST, must pass): rebuild the old N14 cell 798836 into n14_moi/kiem_tai_lap/ ⇒ md5 of sdf.npz must MATCH the old meta,
mesh/gap/rho/nucleus template match, spec matches after replacing the path prefix. Fail ⇒ stop, no new cells built.
Run: nice 19, taskset 24-31, OMP_NUM_THREADS=1. Usage: python prep_allen15_container.py kiem | python prep_allen15_container.py dung <CellId>
Writes: n14_moi/te_bao/<CellId>/{mesh.npz, khuon_nhan.npz, sdf.npz, meta.json}, n14_moi/dac_ta/dong_vat_n14_<CellId>.json,
     n14_moi/hong/<CellId>.json (if broken). Existing files are not overwritten. bo_dung_chung/n14/ is not touched."""
import os, sys, json, csv, hashlib, importlib.util, textwrap, time
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep/"); SRC = R + "bo_dung_chung/n14/chuan_bi_n14.py"
MD5_CBN14 = hashlib.md5(open(SRC, "rb").read()).hexdigest()
OUT_NEW = R + "bo_dung_chung/n14_moi/"
spec = importlib.util.spec_from_file_location("cbn14", SRC); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
s = open(SRC, encoding="utf-8").read()
a = s.index("        t0 = time.time(); m = [x for x in mau if x[\"CellId\"] == cid][0]; nuc, mem = nap(m)")
b = s.index("        chon.append(meta); print(\"CHON\"", a)
BLOCK = s[a:b]
assert BLOCK.count("continue") == 1 and "OUT + f\"te_bao/{cid}/\"" in BLOCK and "OUT + f\"dac_ta/dong_vat_n14_{cid}.json\"" in BLOCK
FN = "def _dung_mot(cid):\n    for cid in [cid]:\n" + BLOCK + "        return meta\n    return None\n"

def env(out):
    ns = dict(M.__dict__)
    rows = list(csv.DictReader(open(R + "bo_dung_chung/n14/chon_te_bao.csv")))
    for r in rows: r["tang"] = int(r["tang"]) if r["tang"] != "" else ""
    SPEC0 = json.load(open(M.DT_GOC)); md5_spec = hashlib.md5(open(M.DT_GOC, "rb").read()).hexdigest()
    ns.update(OUT=out, mau=json.load(open(M.ALLEN + "mau.json")), bang=rows, KD4=M.kd_D4()[0], DT0=SPEC0, md5_dt=md5_spec, hong=[])
    exec(FN, ns); return ns

def dung(cid, out):
    os.makedirs(out + "te_bao", exist_ok=True); os.makedirs(out + "dac_ta", exist_ok=True); os.makedirs(out + "hong", exist_ok=True)
    for p in (out + f"te_bao/{cid}/meta.json", out + f"dac_ta/dong_vat_n14_{cid}.json", out + f"hong/{cid}.json"):
        assert not os.path.exists(p), f"already exists {p} — not overwriting"
    ns = env(out); t0 = time.time(); meta = ns["_dung_mot"](cid)
    if meta is None:
        json.dump({"CellId": cid, "hong": ns["hong"], "md5_chuan_bi_n14": MD5_CBN14}, open(out + f"hong/{cid}.json", "w"), ensure_ascii=False, indent=1)
        print("HONG", cid, ns["hong"], flush=True); return None
    print("DUNG", cid, "tang", meta["tang"], "nut", meta["so_nut"], "rho", round(meta["rho"], 4), "giay", round(time.time() - t0, 1), flush=True); return meta

def kiem():
    out = OUT_NEW + "kiem_tai_lap/"; cid = "798836"; cu = R + "bo_dung_chung/n14/"
    if not os.path.exists(out + f"te_bao/{cid}/meta.json"): dung(cid, out)
    m0 = json.load(open(cu + f"te_bao/{cid}/meta.json")); m1 = json.load(open(out + f"te_bao/{cid}/meta.json"))
    lech = {k: (m0[k], m1[k]) for k in m0 if k not in ("giay",) and m0[k] != m1[k]}
    md5_new = hashlib.md5(open(out + f"te_bao/{cid}/sdf.npz", "rb").read()).hexdigest()
    d0 = json.load(open(cu + f"dac_ta/dong_vat_n14_{cid}.json")); d1 = json.loads(open(out + f"dac_ta/dong_vat_n14_{cid}.json").read().replace(out, cu))
    ok = (not lech) and md5_new == m0["md5_sdf"] and d0 == d1
    kq = {"md5_chuan_bi_n14": MD5_CBN14, "te_bao": cid, "md5_sdf_cu": m0["md5_sdf"], "md5_sdf_moi": md5_new, "lech_meta": lech, "dac_ta_trung": d0 == d1, "qua": ok}
    json.dump(kq, open(OUT_NEW + "KIEM_TAI_LAP.json", "w"), ensure_ascii=False, indent=1); print("KIEM_TAI_LAP", "QUA" if ok else "TRUOT", json.dumps(kq, ensure_ascii=False)[:600], flush=True)
    if ok: open(OUT_NEW + "KIEM_TAI_LAP_QUA", "w").write(time.strftime("%F %T") + "\n")
    return ok

if __name__ == "__main__":
    os.makedirs(OUT_NEW, exist_ok=True)
    if sys.argv[1] == "kiem": sys.exit(0 if kiem() else 1)
    elif sys.argv[1] == "dung":
        assert os.path.exists(OUT_NEW + "KIEM_TAI_LAP_QUA"), "reproducibility check not passed"
        dung(sys.argv[2], OUT_NEW)
