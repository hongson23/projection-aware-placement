import json, glob, os, collections
import numpy as np
from scipy.stats import spearmanr
O = "bo_dung_chung/tang_dg"; BS = O + "/bs1208"; OUT_DIR = BS + "/ra_soat_0812"
R = collections.defaultdict(list); EX = collections.defaultdict(list)
for f in sorted(glob.glob(f"{BS}/kq/bs_e2_*/thong_tin_dubao.json")):
    id_ = os.path.basename(os.path.dirname(f)); d = json.load(open(f)); g = id_.rsplit("_", 1)[0]; hd = d["hd_truoc_sau_nguon"]; h = d["h1"]
    for q, (D, m, lt) in d["ket_qua"]["M4096"]["bo_phan"].items():
        v = hd.get(q); H = max(v) if v else (0.0 if "_tv_" in id_ else None)
        if H is None: continue
        R[g].append((D, H, m))
        if H > D + h: EX[g].append({"seed": d["seed"], "q": q, "loai": d["loai"].get(q), "D": D, "HD": H, "m": m, "lt": lt})
out = {}
for g, v in sorted(R.items()):
    a = np.array(v); D, H, M = a[:, 0], a[:, 1], a[:, 2]; nz = ~((D == 0) & (H == 0))
    out[g] = {"n": len(a), "n_hai_so_0": int((~nz).sum()), "rho_bo_cap_0_0": round(float(spearmanr(D[nz], H[nz])[0]), 3), "n_con": int(nz.sum()),
              "rho_tong": round(float(spearmanr(D, H)[0]), 3), "pt_D0_H_gt0": round(100 * float(((D == 0) & (H > 0)).mean()), 1),
              "HD_gt0_D0_HD_p95": round(float(np.percentile(H[(D == 0) & (H > 0)], 95)), 4) if ((D == 0) & (H > 0)).any() else None}
out["vuot"] = EX
json.dump(out, open(f"{OUT_DIR}/rs_e2a_b.json", "w"), indent=1, ensure_ascii=False)
for g in R: print(g, out[g])
for g, v in EX.items():
    print(g, len(v), collections.Counter(x["m"] for x in v), collections.Counter(x["lt"] for x in v), collections.Counter(x["loai"] for x in v))
    for x in v[:8]: print("   ", x)
