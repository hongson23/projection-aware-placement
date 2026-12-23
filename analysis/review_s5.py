import os, sys, json, csv, glob, hashlib, collections
import numpy as np
from scipy.stats import wilcoxon
O = "bo_dung_chung/tang_dg"; BS = O + "/bs1208"; OUT_DIR = BS + "/ra_soat_0812"; CHECKER_V3 = "bo_kiem_v3"; H = 0.1796875
sys.path.insert(0, O); import phan_tich_tdg as AEXT
EV = range(6511, 6521)
def blind_map(score_dir):
    k = json.load(open(f"{score_dir}/khoa/KHOA_MU.json"))["id"]; return {os.path.basename(v["nguon"].rstrip("/")): m for m, v in k.items() if v["ban"] == "sau"}
LO = {"bsk10p4": BS + "/cham_bsk10p4", "bsk10p8": BS + "/cham_bsk10p8", "bsk10u5b": BS + "/cham_bsk10u5b", "bspr": BS + "/cham_bspr", "bsL10": BS + "/cham_bsL10", "u5": O + "/u5v2/cham_u5"}
BLIND = {lo: blind_map(d) for lo, d in LO.items() if os.path.exists(f"{d}/khoa/KHOA_MU.json")}
def kiem3(id_):
    for lo, d in BLIND.items():
        if id_ in d: return f"{CHECKER_V3}/cham_ra/vstdg{lo}_mu_sau__{d[id_]}/kiem3.csv", lo
    return None, None
def ban(id_):
    kq = BS + "/kq" if id_.startswith("bs_") else O + "/kq"; t = json.load(open(f"{kq}/{id_}/thong_tin.json"))
    hd_ba = t["ban_u5b"]["hd_truoc_sau"]; tu = t["tu_the"]
    allv = [max(v) for k, v in hd_ba.items() if not k.startswith("_") and v]
    posed_vals = [max(v) for k, v in hd_ba.items() if not k.startswith("_") and v and k in tu]
    er = hd_ba.get("luoi_noi_chat"); HER = max(er) if er else None
    vol = t["the_tich_truoc_sau"]; V0 = sum(a for a, b in vol.values()); VL = sum(max(a - b, 0) for a, b in vol.values())
    r = {"HDmax": max(allv), "HDp95": float(np.percentile(posed_vals, 95)), "HDER": HER, "Vlost": 100 * VL / V0, "half": len(t["con_lai_duoi_50pt"]),
         "giay": t["giay_tong"], "k": t["bao_cao_bo_tri"]["cau_hinh_chon"], "tu_the": tu, "so_luong": t["so_luong"], "dac_ta": t["dac_ta"]}
    p, lo = kiem3(id_)
    if p and os.path.exists(p):
        rs = list(csv.DictReader(open(p, encoding="utf-8"))); g = AEXT.gc_K_kiem(rs, tu)
        r.update({"Gc_K": g["Gc_K"], "Gc_K_ER": g["Gc_K"] + max(HER - H, 0), "V_test_g": g["V_test"], "n_mat_g": g["n_mat_K"], "lo": lo,
                  "luat_set": sorted(set(x["luat"] for x in rs if x["phan_quyet"] == "su_that")), "md5_kiem3": p})

        r43 = [x for x in rs if x["luat"] == "4.3b" and x["phan_quyet"] == "su_that"]; r["n43b"] = sum(int(x["so_ca_truot"]) for x in r43)
    dl = (BS + "/doc_lap/" if id_.startswith("bs_") else O + "/u5v2/doc_lap/") + id_ + ".json"
    if os.path.exists(dl):
        d = json.load(open(dl)); r.update({"V_test_dl": d["V_test"], "V_test_tru43": d["V_test_tru_43b_duoi_luoi"], "n_mat_dl": d["n_mat_kiem"], "Gc_K_dl": d.get("Gc_K"), "Gc_csv": d.get("Gc_K_csv")})
    return r
ARMS = {"K10 PA-PLACE": "bs_k10_U5b_", "K10 P4": "bs_k10_P4_", "K10 P8": "bs_k10_P8_", "K08 PA-PLACE": "u5_r_U5b_k08_", "K08 P4": "u5_r_P4_k08_",
      "K08 pa-penrank": "bs_pr_k08_", "K08 L10": "bs_L10_k08_", "K08 P8": "u5_r_P8_k08_"}
B = {n: {s: ban(p + str(s)) for s in EV} for n, p in ARMS.items()}
TH = ["HDmax", "HDp95", "HDER", "Vlost", "Gc_K_ER", "V_test_g", "V_test_tru43", "giay"]
out = {"tom": {}, "cap": {}, "kiem": {}}
for n, d in B.items():
    o = {}
    for m in TH:
        xs = [d[s].get(m) for s in EV]; o[m] = None if None in xs else round(float(np.median(xs)), 4)
        if m.startswith("V_test") and None not in xs: o[m + "_tong"] = int(sum(xs))
    o["half_tong"] = sum(d[s]["half"] for s in EV); xs = [d[s].get("n_mat_g") for s in EV]; o["mat_tong"] = None if None in xs else sum(xs)
    o["n43b_tong"] = sum(d[s].get("n43b") or 0 for s in EV)
    out["tom"][n] = o
    out["kiem"][n] = {"V_test_g==dl": all(d[s].get("V_test_g") == d[s].get("V_test_dl") for s in EV), "n_mat_g==dl": all(d[s].get("n_mat_g") == d[s].get("n_mat_dl") for s in EV),
                      "Gc_K_dl": [d[s].get("Gc_K_dl") for s in EV][:2], "Gc_K==Gc_csv_khi_khong_mat": all(abs(d[s]["Gc_K"] - d[s]["Gc_csv"]) < 1e-9 for s in EV if d[s].get("n_mat_g") == 0 and d[s].get("Gc_csv") is not None),
                      "lo": sorted(set(str(d[s].get("lo")) for s in EV)), "dac_ta": sorted(set(d[s]["dac_ta"] for s in EV)), "so_luong": d[6511]["so_luong"]}
for a, b in [("K10 PA-PLACE", "K10 P4"), ("K10 PA-PLACE", "K10 P8"), ("K08 PA-PLACE", "K08 pa-penrank"), ("K08 pa-penrank", "K08 P4"), ("K08 PA-PLACE", "K08 P8")]:
    res = {}
    for m in TH[:-1]:
        x = [B[a][s].get(m) for s in EV]; y = [B[b][s].get(m) for s in EV]
        if None in x or None in y: continue
        into = np.array(x) - np.array(y); nz = into[np.abs(into) > 1e-12]
        p = float(wilcoxon(nz, method="exact").pvalue) if len(nz) else None
        res[m] = {"thang": int((into < -1e-12).sum()), "thua": int((into > 1e-12).sum()), "hoa": int((np.abs(into) <= 1e-12).sum()), "p_exact_bo_hoa": None if p is None else round(p, 4)}
    out["cap"][f"{a}|{b}"] = res
out["pr_trung"] = {s: {"k_U5b": B["K08 PA-PLACE"][s]["k"], "k_pr": B["K08 pa-penrank"][s]["k"], "pose": B["K08 PA-PLACE"][s]["tu_the"] == B["K08 pa-penrank"][s]["tu_the"]} for s in EV}
out["luat_set_giong"] = {n: B[n][6511].get("luat_set") == B["K08 PA-PLACE"][6511].get("luat_set") for n in B}
out["theo_seed_Vtest"] = {n: [(B[n][s].get("V_test_g"), B[n][s].get("V_test_tru43"), B[n][s].get("n43b")) for s in EV] for n in ("K10 PA-PLACE", "K10 P8", "K10 P4")}
for n in B:
    for s in EV: B[n][s].pop("tu_the"); B[n][s].pop("luat_set", None)
json.dump({**out, "theo_seed": B}, open(f"{OUT_DIR}/rs_s5.json", "w"), indent=1, ensure_ascii=False, default=str)
print(json.dumps(out, indent=0, ensure_ascii=False, default=str))
