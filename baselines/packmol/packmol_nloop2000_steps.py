"""packmol_nloop2000_steps.py (09/12/2026) — Python steps (CPU, light) of the condensed E6b (Packmol D5 nloop 2000). NOT YET cross-reviewed. Run from anywhere.
  k <seed>                          print the k selected in the N1 table (bs1208/dot2/pk2k_cau_hinh.json)
  chuan_bi --seed S --nl 500|2000   create ngoai_packmol/e6b_0912/thu/D5_<S>_k<k>_nl<nl>/: COPY (copy2) the 4 export files of the old configuration (dau_vao_cellpack.json,
                                    vo_chua.obj, vung_cam.obj, long_nhan.obj; the export step is NOT rerun), then change EXACTLY ONE element of dau_vao_cellpack.json:
                                    argv_bo_dung[--out] = bo_dung_chung/tang_dg/bs1208/kq/<import job id> (the bridge requires import argv == export argv ⇒ import writes directly
                                    into bs1208/kq/<id>, not into the old N1 directory). Check: re-dumping the old version is byte-identical; nothing differs except --out.
                                    Already present (chuan_bi.json) ⇒ re-check only, no writes.
  kiem_inp --seed S --nl N          new pk/pk.inp versus the old pk.inp.gz: line 1 (comment: path + export-file md5) may differ; all other lines IDENTICAL;
                                    nl 2000 ⇒ exactly one added line 'nloop 2000' right after the 'seed' line. pk_meta.json: mat (number of points, area, volume of each
                                    point file), thu_tu, so_nguyen_tu, seed_pk IDENTICAL to the old version. Prints KIEM_INP_DAT | KIEM_INP_TRUOT; exit 0/1.
  tom_tat --seed S --nl N           reads pk.log (f per round, best f, round reaching best f, convergence, constraint violation), thoi_gian_pk.txt (wall seconds,
                                    core-seconds = user + sys, RSS), tu_the_pk.json (remaining sphere overlap), md5 of pk_out.xyz; the same numbers for the old nloop 500 run;
                                    compares f over the first 500 rounds with the old run (diagnostic). Writes tom_tat.json; giay_dat_nhap = new Packmol seconds + block L seconds + old
                                    selection-scoring seconds (one configuration; NOT comparable with the Σ over 4 configurations of the N1 table)."""
import os, sys, json, re, gzip, hashlib, shutil, argparse
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
BS = "bo_dung_chung/tang_dg/bs1208"; D2 = os.environ.get("DOT2_D2", BS + "/dot2"); W2 = os.environ.get("DOT2_W2", "ngoai_packmol/e6b_0912")
FILES = ["dau_vao_cellpack.json", "vo_chua.obj", "vung_cam.obj", "long_nhan.obj"]
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def ch(s): return [x for x in json.load(open(f"{D2}/pk2k_cau_hinh.json")) if x["seed"] == s][0]
def trial(s, nl): c = ch(s); return f"{W2}/thu/D5_{s}_k{c['k']}_nl{nl}"
def qid(s, nl): return f"bs_pkg_D5_{s}" if nl == 500 else f"bs_pk2k_D5_{s}"
def read_log(p):
    t = open(p, errors="ignore").read() if os.path.exists(p) else ""
    f = [float(x) for x in re.findall(r"Function value from last loop: f = ([0-9.eE+-]+)", t)]
    best = re.findall(r"best f = ([0-9.eE+-]+)\)", t); rc = re.findall(r"^RC (\S+) GIAY (\S+)", t, re.M)
    viol = re.findall(r"Maximum violation of the constraints:\s+([0-9.eE+-]+)", t)
    hoi_tu = ("Success!" in t) or ("Packing converged" in t)
    i_best = min(range(len(f)), key=lambda i: f[i]) if f else None
    return {"so_vong_f": len(f), "f_theo_vong": f, "f_tot_nhat_log": float(best[-1]) if best else (min(f) if f else None),
            "vong_dat_f_tot_nhat": i_best, "f_vong_cuoi": f[-1] if f else None, "hoi_tu": hoi_tu,
            "vi_pham_rang_buoc_max_log": float(viol[-1]) if viol else None, "rc": int(rc[-1][0]) if rc else None, "giay_tuong": float(rc[-1][1]) if rc else None}

def chuan_bi(s, nl):
    c = ch(s); D = trial(s, nl); cu = c["thu_muc_cu"]; out_cu = os.path.join(R, cu, "bd"); out_moi = f"{BS}/kq/{qid(s, nl)}"
    goc = open(f"{cu}/dau_vao_cellpack.json", "rb").read(); dv = json.loads(goc)
    assert json.dumps(dv, ensure_ascii=False, indent=1).encode() == goc, "re-dumping the old export file is not byte-identical — cannot be fixed safely"
    a = dv["argv_bo_dung"]; i = a.index("--out"); assert a.count("--out") == 1 and a[i + 1] == out_cu, (a[i + 1], out_cu)
    assert a[-2:] == ["--cach", "ngau_nhien"] and dv["k"] == c["k"] and dv["seed"] == s
    moi = json.loads(goc); moi["argv_bo_dung"][i + 1] = out_moi
    b = json.dumps(moi, ensure_ascii=False, indent=1).encode()
    khac = [k for k in set(dv) | set(moi) if dv.get(k) != moi.get(k)]; assert khac == ["argv_bo_dung"], khac
    assert [j for j, (x, y) in enumerate(zip(a, moi["argv_bo_dung"])) if x != y] == [i + 1]
    if os.path.exists(f"{D}/chuan_bi.json"):
        assert open(f"{D}/dau_vao_cellpack.json", "rb").read() == b, "dau_vao_cellpack.json already exists and differs from the expected version"
        for t in FILES[1:]: assert md5(f"{D}/{t}") == md5(f"{cu}/{t}"), t
        print("CHUAN_BI_DA_CO", D); return
    os.makedirs(D, exist_ok=True)
    for t in FILES[1:]:
        assert not os.path.exists(f"{D}/{t}"), f"{D}/{t} already exists"; shutil.copy2(f"{cu}/{t}", f"{D}/{t}")
    open(f"{D}/dau_vao_cellpack.json", "wb").write(b)
    json.dump({"seed": s, "k": c["k"], "nloop": nl, "thu_muc_cu": cu, "id_nhap": qid(s, nl), "out_cu": out_cu, "out_moi": out_moi,
               "md5_dau_vao_cu": md5(f"{cu}/dau_vao_cellpack.json"), "md5_dau_vao_moi": md5(f"{D}/dau_vao_cellpack.json"),
               "md5_obj": {t: md5(f"{D}/{t}") for t in FILES[1:]}}, open(f"{D}/chuan_bi.json", "w"), ensure_ascii=False, indent=1)
    print("CHUAN_BI_XONG", D)

def kiem_inp(s, nl):
    c = ch(s); D = trial(s, nl); cu = c["thu_muc_cu"]; loi = []
    A = gzip.open(f"{cu}/pk/pk.inp.gz", "rt").read().split("\n"); B = open(f"{D}/pk/pk.inp").read().split("\n")
    if not (A[0].startswith("# sinh boi pk_dau_vao.py") and B[0].startswith("# sinh boi pk_dau_vao.py")): loi.append("dong 1")
    A, B = A[1:], B[1:]
    if nl == 2000:
        j = [i for i, l in enumerate(B) if l.startswith("seed ")]
        if len(j) != 1 or B[j[0] + 1] != "nloop 2000": loi.append("khong co dong 'nloop 2000' sau 'seed'")
        else: B = B[:j[0] + 1] + B[j[0] + 2:]
    elif any(l.startswith("nloop") for l in B): loi.append("nl 500 ma co dong nloop")
    if A != B: loi.append(f"than pk.inp khac ({sum(x != y for x, y in zip(A, B))} dong khac, do dai {len(A)}/{len(B)})")
    ma, mb = json.load(open(f"{cu}/pk/pk_meta.json")), json.load(open(f"{D}/pk/pk_meta.json"))
    for k in ("mat", "thu_tu", "so_nguyen_tu", "seed_pk", "U", "buoc_diem"):
        if ma[k] != mb[k]: loi.append(f"pk_meta.{k} khac")
    if mb["nloop"] != (2000 if nl == 2000 else "mac_dinh"): loi.append("pk_meta.nloop")
    print(("KIEM_INP_DAT " if not loi else "KIEM_INP_TRUOT ") + D + " | " + "; ".join(loi)); sys.exit(0 if not loi else 1)

def tom_tat(s, nl):
    c = ch(s); D = trial(s, nl); cu = c["thu_muc_cu"]
    m, o = read_log(f"{D}/pk/pk.log"), read_log(f"{cu}/pk/pk.log")
    tag = open(f"{D}/thoi_gian_pk.txt").read() if os.path.exists(f"{D}/thoi_gian_pk.txt") else ""
    x = re.search(r"THOI_GIAN (\S+) s (\S+) u (\S+) sys (\d+) KB", tag)
    tp, tpo = json.load(open(f"{D}/tu_the_pk.json"))["packmol"], json.load(open(f"{cu}/tu_the_pk.json"))["packmol"]
    n = min(len(o["f_theo_vong"]), len(m["f_theo_vong"]))
    kq = {"seed": s, "k": c["k"], "nloop": nl, "thu_muc": D, "md5_pk_out": md5(f"{D}/pk/pk_out.xyz"), "md5_pk_out_cu": c["md5_pk_out_cu"],
          "trung_md5_cu": md5(f"{D}/pk/pk_out.xyz") == c["md5_pk_out_cu"],
          "moi": {k: v for k, v in m.items() if k != "f_theo_vong"}, "cu": {k: v for k, v in o.items() if k != "f_theo_vong"},
          "f_trung_cac_vong_dau": {"so_vong_so": n, "trung": m["f_theo_vong"][:n] == o["f_theo_vong"][:n],
                                   "vong_khac_dau_tien": next((i for i in range(n) if m["f_theo_vong"][i] != o["f_theo_vong"][i]), None)},
          "loi_giay": {"tuong": float(x.group(1)), "user": float(x.group(2)), "sys": float(x.group(3)), "loi_giay": float(x.group(2)) + float(x.group(3)),
                       "rss_kb": int(x.group(4))} if x else None,
          "chong_cau_max_um": tp["chong_cau_max_um"], "so_cap_cau_chong_tren_0.01um": tp["so_cap_cau_chong_tren_0.01um"],
          "so_bo_phan_co_cau_chong_tren_0.01um": tp["so_bo_phan_co_cau_chong_tren_0.01um"], "hoi_tu_pk_doc": tp["hoi_tu"],
          "cu_chong_cau_max_um": tpo["chong_cau_max_um"], "cu_so_cap_cau_chong_tren_0.01um": tpo["so_cap_cau_chong_tren_0.01um"],
          "cu_so_bo_phan_co_cau_chong_tren_0.01um": tpo["so_bo_phan_co_cau_chong_tren_0.01um"],
          "giay_dat_nhap": round(m["giay_tuong"] + (c["giay_khoi_L"] or 0.0) + c["giay_cham_chon_cu"], 3)}
    json.dump(kq, open(f"{D}/tom_tat.json", "w"), ensure_ascii=False, indent=1)
    with open(f"{D}/f_theo_vong.tsv", "w") as fh:
        fh.write("vong\tf_moi\tf_cu\n")
        for i in range(max(len(m["f_theo_vong"]), len(o["f_theo_vong"]))):
            fh.write(f"{i}\t{m['f_theo_vong'][i] if i < len(m['f_theo_vong']) else ''}\t{o['f_theo_vong'][i] if i < len(o['f_theo_vong']) else ''}\n")
    print("TOM_TAT", s, nl, "hoi_tu", m["hoi_tu"], "f_best", m["f_tot_nhat_log"], "(cu", o["f_tot_nhat_log"], ") vong_best", m["vong_dat_f_tot_nhat"],
          "chong", round(tp["chong_cau_max_um"], 4), "loi_giay", kq["loi_giay"] and kq["loi_giay"]["loi_giay"])

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("lenh", choices=["k", "chuan_bi", "kiem_inp", "tom_tat", "thu_muc"]); ap.add_argument("s0", nargs="?", type=int)
    ap.add_argument("--seed", type=int); ap.add_argument("--nl", type=int, choices=[500, 2000]); a = ap.parse_args()
    if a.lenh == "k": print(ch(a.s0)["k"])
    elif a.lenh == "thu_muc": print(trial(a.seed, a.nl))
    else: {"chuan_bi": chuan_bi, "kiem_inp": kiem_inp, "tom_tat": tom_tat}[a.lenh](a.seed, a.nl)
