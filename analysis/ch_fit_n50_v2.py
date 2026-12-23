import os, sys, json, time, numpy as np
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
sys.path.insert(0, "bo_dung_chung/tang_dg/bs1208/succhua3/ma"); os.environ.setdefault("NPROC", "6")
import vua_ngan as VN
import trimesh
BETA = 0.08660254037844387; VN.T_KHE = 0.3 + BETA
BS = "bo_dung_chung/tang_dg/bs1208/"
AI = VN.SPEC["thu_vien"]["T"]["ai"]
def mesh(kh, s):
    z = np.load(AI["thu_muc"] + "/" + kh[len(AI["tien_to"]):] + ".npz", allow_pickle=True); V = z["v"].astype(float); V = V - (V.max(0) + V.min(0)) / 2
    ext = np.ptp(V, axis=0); V = V[:, np.argsort(-ext)]; ext = np.ptp(V, axis=0); V = V * 2.0 / ext.max()
    m = trimesh.Trimesh(V, np.asarray(z["f"], np.int64), process=True)
    if m.volume < 0: m.invert()
    return np.asarray(m.vertices, np.float64) * s, np.asarray(m.faces, np.int64)
kq_cu = json.load(open("/tmp/cd_sc/kq_all.json"))
viec = [("8403","chi_tiet_23",2),("8404","chi_tiet_34",2),("8405","chi_tiet_24",2),("8405","chi_tiet_29",2)]
levels = [200, 3000, 20000]; ntops = [6, 16, 40]
PH = {n: VN.phu(n, seed=n) for n in levels}
out = "/tmp/vm_vua50_1219/kq_v2.json"; kq = json.load(open(out)) if os.path.exists(out) else {}
canh = {}
for sd, ct, q in viec:
    key = f"{sd}|{ct}|{q}"
    if key in kq: continue
    t0 = time.time()
    tt = json.load(open(f"{BS}vomay/kq/vm_pa_{sd}/tu_the_cac_k.json"))["cac_k"]["0"]["tu_the"][ct]
    V, F = mesh(tt["khuon"], tt["s"]); c = VN.ChiTiet(V, F)
    if q not in canh: canh[q] = VN.Canh(q, pad=0.0)
    cn = canh[q]; old = kq_cu[key]
    r = dict(vol_cm3=c.vol, seed=sd, ct=ct, q=q, khuon=tt["khuon"], s=tt["s"], rmax_mm=c.rmax*10, rmax_cu_mm=old["rmax_mm"], r_in_mm=c.r_in*10, r_in_cu_mm=old["r_in_ct_mm"], pen_cu_3mm=old["pen_tot_nhat_mm"], cac_muc=[])
    for n, nt in zip(levels, ntops):
        Rs, thmax, th99 = PH[n]; m = VN.danh_gia(c, cn, q, Rs, thmax, th99, nt); r["cac_muc"].append({k: v for k, v in m.items() if k != "ung_vien"})
        print(key, n, "pen(3,866) %.3f lb %.3f (%.0fs)" % (m["pen_tot_nhat_mm"], m["lb_mm_neu_xoay_du"], time.time()-t0), flush=True)
    r["pen_tot_nhat_mm"] = min(m["pen_tot_nhat_mm"] for m in r["cac_muc"]); r["giay"] = time.time()-t0
    kq[key] = r; json.dump(kq, open(out, "w"), indent=1)
print("XONG", flush=True); open("/tmp/vm_vua50_1219/XONG_V2","w").write("ok")
