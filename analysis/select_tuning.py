"""chon_tune.py (08/12/2026) — parameter selector on DEVELOPMENT seeds 6501–6505 (evaluation seeds are not read).
Advisor's rule (E1): pick the configuration with the smallest MEDIAN HD max (HD_max_tat_ca, ER included); ties (exactly equal) are broken by the median
lost volume (Vmat_tat_ca_pt); remaining ties go to the configuration listed first in the grid (stated explicitly). Same rule for γ of PLACE-infl (default, reported to the advisor).
Selects only when ALL runs of the grid are present (missing ⇒ exit 3, nothing written). Output: BS/chon/<ten>.json.
Usage: python select_tuning.py a1rt | gamma"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import measures_batch1 as TB
DEV = range(6501, 6506)
def tag(x): return {0.05: "005", 0.1: "01", 0.2: "02", 0.3: "03", 0.4: "04", 1.0: "1", 3.0: "3"}[x]
GRID = {"a1rt": [((lc, lp), f"bs_e1t_c{tag(lc)}_p{tag(lp)}") for lc in (0.3, 1.0, 3.0) for lp in (0.3, 1.0, 3.0)],
        "gamma": [(g, f"bs_inft_g{tag(g)}") for g in (0.05, 0.1, 0.2, 0.4)]}
if __name__ == "__main__":
    ten = sys.argv[1]; bang = []; thieu = []
    for ch, tien_to in GRID[ten]:
        rs = {s: TB.record(f"{tien_to}_{s}") for s in DEV}
        thieu += [f"{tien_to}_{s}" for s, r in rs.items() if r is None]
        hd = {s: TB.gia_tri(r, "HD_max_tat_ca") for s, r in rs.items()}; vm = {s: TB.gia_tri(r, "Vmat_tat_ca_pt") for s, r in rs.items()}
        thieu += [f"{tien_to}_{s}:HD" for s, r in rs.items() if r is not None and hd[s] is None]
        thieu += [f"{tien_to}_{s}:Vmat" for s, r in rs.items() if r is not None and vm[s] is None]
        for s, r in rs.items():
            if r is None: continue
            u = r.get("u5g") or {}
            if ten == "a1rt": ok = [float(x) for x in (u.get("u5_rowtype") or [])] == [float(ch[0]), float(ch[1])]
            else: ok = float(u.get("infl_gamma") or 0) == float(ch) and bool(u.get("infl_long"))
            if not ok: thieu.append(f"{tien_to}_{s}:u5g_sai {json.dumps(u)[:200]}")
        bang.append({"cau_hinh": ch, "tien_to": tien_to, "HD_max": hd, "Vmat_pt": vm, "tv_HD_max": TB.trung_vi(hd.values()), "tv_Vmat_pt": TB.trung_vi(vm.values()),
                     "danh_gia_phat": {s: (r or {}).get("danh_gia_phat") for s, r in rs.items()}})
    if thieu: print("CHUA_DU", thieu[:10], len(thieu)); sys.exit(3)
    xep = sorted(range(len(bang)), key=lambda i: (bang[i]["tv_HD_max"], bang[i]["tv_Vmat_pt"], i))
    tot = bang[xep[0]]; ties_HD = [bang[i]["cau_hinh"] for i in xep if bang[i]["tv_HD_max"] == tot["tv_HD_max"]]
    os.makedirs(TB.BS + "/chon", exist_ok=True)
    json.dump({"ten": ten, "chon": tot["cau_hinh"], "quy_tac": "min trung vị HD_max_tat_ca trên 6501–6505; hoà ⇒ min trung vị Vmat_tat_ca_pt; hoà ⇒ thứ tự lưới",
               "hoa_HD_max": ties_HD, "xep_hang": [bang[i]["cau_hinh"] for i in xep], "bang": bang, "trang_thai": "CHƯA rà soát chéo"},
              open(f"{TB.BS}/chon/{ten}.json", "w"), indent=1, ensure_ascii=False, default=str)
    print("CHON", ten, tot["cau_hinh"], "median HD max", tot["tv_HD_max"], "median Vmat", tot["tv_Vmat_pt"])
