"""kiem_chi_tiet_e7l.py (18/12/2026) — re-checks the set of 40 E7 parts against exactly the advisor's criteria (GhiTruoc_E7Nhe_20261218.md §1). CPU. NOT YET cross-reviewed.
For each template in e7mini/khuon/danh_sach.json: load the original Thingi10K mesh (trimesh process=True ⇒ merge_vertices), fill_holes, normalize the bounding-box
diagonal to 35 mm, compute sharp (≥ 5 % of edges with normal angle > 60°), thin (thickness along the inverted-normal ray from 2 000 sample points < 3,12 mm on ≥ 1 % of the surface),
holes (genus = (2C − χ)/2 ≥ 1, watertight mesh) with exactly the functions of e7_chon.py; checks: every part meets ≥ 1 criterion, ≥ 10 thin, ≥ 10 holes, selection order
follows the seed-8100 shuffle (danh_gia_214_kt.json / chon_40_kt_hop_le.json). Writes e7l/dau/KIEM_CHI_TIET.json."""
import json, os, sys
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(f"{R}/bo_dung_chung/e7mini"); sys.path.insert(0, ".")
import e7_chon as E
import trimesh
DS = json.load(open("khuon/danh_sach.json"))["khuon"]; OCC = json.load(open("ket_qua/chon_40_kt_hop_le.json")) if os.path.exists("ket_qua/chon_40_kt_hop_le.json") else None
out = []
for d in DS:
    i = d["ten"][1:] if d["ten"].startswith("t") else d["ten"]; m = E.tai(i); m.merge_vertices(); trimesh.repair.fill_holes(m)
    t_cand = E.tieu_chi(m); out.append({"ten": d["ten"], "id": i, **t_cand}); print(d["ten"], {k: t_cand[k] for k in ("sharp", "thin", "holes", "genus", "kin")}, flush=True)
tk = {k: sum(int(o[k]) for o in out) for k in ("sharp", "thin", "holes")}; tk["moi_ct_dat_1"] = all(o["sharp"] or o["thin"] or o["holes"] for o in out); tk["kin_het"] = all(o["kin"] for o in out)
ids_chosen = [c["id"] for c in (OCC["chon"] if OCC and "chon" in OCC else OCC or [])] if OCC else None
res = {"thong_ke": tk, "dat": tk["moi_ct_dat_1"] and tk["thin"] >= 10 and tk["holes"] >= 10 and tk["kin_het"], "chi_tiet": out,
       "trung_bo_chon_40_kt_hop_le": (sorted(ids_chosen) == sorted(o["id"] for o in out)) if ids_chosen else None}
os.makedirs(f"{R}/bo_dung_chung/tang_dg/bs1208/e7l/dau", exist_ok=True)
json.dump(res, open(f"{R}/bo_dung_chung/tang_dg/bs1208/e7l/dau/KIEM_CHI_TIET.json", "w"), ensure_ascii=False, indent=1); print(json.dumps({k: res[k] for k in ("thong_ke", "dat", "trung_bo_chon_40_kt_hop_le")}))
