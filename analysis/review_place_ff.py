import json, os, hashlib
import numpy as np
O = "bo_dung_chung/tang_dg"; BS = O + "/bs1208"; OUT_DIR = BS + "/ra_soat_0812"
SEED = {"D1": [7311, 7312, 7313], "D5": list(range(7311, 7317)), "real": list(range(7311, 7317))}
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
out = {}
for mu, ss in SEED.items():
    for s in ss:
        ff = json.load(open(f"{BS}/kq/bs_ff_{mu}_{s}/thong_tin.json")); td = json.load(open(f"{O}/kq/u5_tv_c_{mu}_td_{s}/thong_tin.json"))
        bf, bt = ff["bao_cao_bo_tri"], td["bao_cao_bo_tri"]; kt = bf.get("ktt") or {}
        kh = kt.get("kha_thi_cau_hinh") or []; ck = kt.get("chon_khoa") or []
        argminL = min(kh, key=lambda x: x[2])[0] if kh else None
        feas = [x[0] for x in kh if x[1]]
        def hdmax(t):
            h = [max(v) for k, v in t["ban_u5b"]["hd_truoc_sau"].items() if not k.startswith("_") and v]
            hv = [max(e["hd"]) for k, e in (t["ban_u5b"].get("hd_vung_truoc") or {}).items() if not k.startswith("_") and isinstance(e, dict) and e.get("hd")]
            return max(h + hv)
        n2u = f"{O}/kq/u5_tv_c_{mu}_u5ktt_{s}/n2.json"; n2t = f"{O}/kq/u5_tv_c_{mu}_td_{s}/n2.json"; n2f = f"{BS}/phan_tich/n2_ff/bs_ff_{mu}_{s}.json"
        J = lambda p: json.load(open(p)) if os.path.exists(p) else None
        u, t_, f_ = J(n2u), J(n2t), J(n2f)
        out[f"{mu}_{s}"] = {"co": bf.get("v123u5"), "k_ff": bf["cau_hinh_chon"], "k_td": bt["cau_hinh_chon"], "P_ff": bf["phat_cung_day_du"], "P_td": bt["phat_cung_day_du"],
            "kha_thi": kh, "chon_khoa": ck, "argminL": argminL, "k_kha_thi": feas, "tu_the_trung": ff["tu_the"] == td["tu_the"],
            "mesh_trung": md5(f"{BS}/kq/bs_ff_{mu}_{s}/mesh_vo_bao.npz") == md5(f"{O}/kq/u5_tv_c_{mu}_td_{s}/mesh_vo_bao.npz"),
            "hdmax_bd_ff": hdmax(ff), "hdmax_bd_td": hdmax(td),
            "n2_ff": f_ and (f_["hd_max_tat_ca"], f_["mat"]), "n2_td": t_ and (t_["hd_max_tat_ca"], t_["mat"]), "n2_u5ktt": u and (u["hd_max_tat_ca"], u["mat"])}
json.dump(out, open(f"{OUT_DIR}/rs_ff.json", "w"), indent=1, ensure_ascii=False, default=str)
for k, v in out.items():
    print(k, v["co"], "k", v["k_ff"], v["k_td"], "argminL", v["argminL"], "kt", v["k_kha_thi"], "pose", v["tu_the_trung"], "mesh", v["mesh_trung"],
          "P", round(v["P_ff"], 4), round(v["P_td"], 4), "HD", round(v["hdmax_bd_ff"], 4), round(v["hdmax_bd_td"], 4), v["n2_ff"], v["n2_td"], v["n2_u5ktt"])
    print("    ", v["kha_thi"], v["chon_khoa"][:4])
for mu, ss in SEED.items():
    a = [out[f"{mu}_{s}"]["n2_ff"][0] for s in ss]; b = [out[f"{mu}_{s}"]["n2_u5ktt"][0] for s in ss]; c = [out[f"{mu}_{s}"]["n2_td"][0] for s in ss]
    d = np.array(a) - np.array(b)
    print(mu, "median FF/PAF/PLACE", np.median(a), np.median(b), np.median(c), "FF win/loss/tie vs PA-PLACE+F", (d < -1e-4).sum(), (d > 1e-4).sum(), (abs(d) <= 1e-4).sum())
