"""make_blind_copy.py — builds the BLIND COPY for scoring the main run (pre-registration v12.1 §9: "blind scoring on a copy with arm metadata removed;
score both before and after projection"; kc jobs are not scored).

Usage:  python make_blind_copy.py <thu_muc_kq> <thu_muc_ra> [--bo _kc_] [--vat dong_vat]
  <thu_muc_kq>  e.g. bo_dung_chung/v121/kq_chinh_dv (each subdirectory: mesh_vo_bao.npz [after projection], mesh_vo_bao_truoc.npz [before projection],
                thong_tin.json)
  <thu_muc_ra>  e.g. bo_kiem_v3/cham_chinh_dv → creates
     mu_sau/<ID>/   mesh_vo_bao.npz  = HARD LINK to mesh_vo_bao.npz (no disk cost, no path leak)
                    thong_tin.json   = ONLY the "tu_the" field (for G_c); every other field (arm, seed, cell, time, budget…) is dropped
     mu_truoc/<ID>/ same as above with mesh_vo_bao_truoc.npz
     ds_sau.txt, ds_truoc.txt  — lists for cham_lo.sh, in RANDOMLY SHUFFLED order
     khoa/KHOA_MU.json (chmod 600) — ID → {source, version}; opened ONLY for the analysis after scoring is complete.
ID = 12 random hex characters (secrets), unique per (cell, version). An existing output directory is not overwritten."""
import os, sys, json, secrets, random, argparse, shutil

ap = argparse.ArgumentParser()
ap.add_argument("kq"); ap.add_argument("ra"); ap.add_argument("--bo", default="_kc_"); ap.add_argument("--vat", default="dong_vat")
a = ap.parse_args()
kq = os.path.abspath(a.kq); ra = os.path.abspath(a.ra)
if os.path.exists(ra):
    sys.exit("output directory already exists: %s (not overwriting)" % ra)
te_bao = sorted(d for d in os.listdir(kq) if os.path.isdir(os.path.join(kq, d)))
bo = [d for d in te_bao if a.bo and a.bo in d]; te_bao = [d for d in te_bao if d not in bo]
khoa = {}; ds = {"sau": [], "truoc": []}; thieu = []
for ban, tep in (("sau", "mesh_vo_bao.npz"), ("truoc", "mesh_vo_bao_truoc.npz")):
    os.makedirs(os.path.join(ra, "mu_" + ban))
    for d in te_bao:
        src = os.path.join(kq, d, tep); tt = os.path.join(kq, d, "thong_tin.json")
        if not os.path.exists(src):
            thieu.append([d, ban]); continue
        i = secrets.token_hex(6)
        while i in khoa: i = secrets.token_hex(6)
        o = os.path.join(ra, "mu_" + ban, i); os.makedirs(o)
        try:
            os.link(src, os.path.join(o, "mesh_vo_bao.npz"))
        except OSError:
            shutil.copy2(src, os.path.join(o, "mesh_vo_bao.npz"))
        if os.path.exists(tt):
            t = json.load(open(tt))
            if "tu_the" in t:
                json.dump({"tu_the": t["tu_the"]}, open(os.path.join(o, "thong_tin.json"), "w"), ensure_ascii=False)
        khoa[i] = {"nguon": d, "ban": ban}
        ds[ban].append(o)
os.makedirs(os.path.join(ra, "khoa"))
kf = os.path.join(ra, "khoa", "KHOA_MU.json")
json.dump({"kq": kq, "bo_qua": bo, "thieu": thieu, "id": khoa}, open(kf, "w"), ensure_ascii=False, indent=1)
os.chmod(kf, 0o600)
for ban in ("sau", "truoc"):
    xs = ds[ban][:]; random.SystemRandom().shuffle(xs)
    with open(os.path.join(ra, "ds_%s.txt" % ban), "w") as f:
        f.write("# ban sao mu (%s chieu), %d te bao, tao boi tao_ban_mu.py\n" % (ban, len(xs)))
        for o in xs:
            f.write("%s %s\n" % (o, a.vat))
print("cells: %d (dropped %d: %s); after %d, before %d; missing %s; key: %s" % (len(te_bao), len(bo), a.bo, len(ds["sau"]), len(ds["truoc"]), thieu, kf))
