"""chuan_bi_kiem_1219.py (19/12/2026) — prepares bosung1219/kiem/: kq/<id> = link to the counted A2 run directory (dir field of KQ_A2X.json,
key "HP-R" = A2), cham_ds/<nhom>.txt. Group v1219 = baseline run u5_r_P4_k08_6511 (already has raw GPU doc_lap + repaired) for the CPU equivalence check."""
import json, os
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; O = f"{TG}/bs1208/bosung1219/kiem"; KQ = json.load(open(f"{TG}/bs1208/hpr/a2x/bang/KQ_A2X.json"))
ARMS = {"K08": "a2k08", "K10": "a2k10", "D5": "a2d5", "N14": "a2n14", "D4A2_N1": "a2d4n1", "D5_N1": "a2d5n1", "TV": "a2tv", "K09": "a2k09", "Allen15": "a2al"}
os.makedirs(f"{O}/kq", exist_ok=True); os.makedirs(f"{O}/cham_ds", exist_ok=True); bang = {}
def lk(d):
    i = os.path.basename(d); p = f"{O}/kq/{i}"
    if not os.path.lexists(p): os.symlink(os.path.abspath(d), p)
    assert os.path.realpath(p) == os.path.realpath(d), p; return i
for c, nh in ARMS.items():
    ids = [lk(x["dir"]) for x in KQ["canh"][c]["theo_don_vi"]["HP-R"]]; assert len(ids) == len(set(ids)) == len(KQ["canh"][c]["don_vi"])
    open(f"{O}/cham_ds/{nh}.txt", "w").write("\n".join(ids) + "\n"); bang[nh] = {"canh": c, "ids": ids, "don_vi": KQ["canh"][c]["don_vi"]}
ids = [lk(f"{TG}/kq/u5_r_P4_k08_6511")]; open(f"{O}/cham_ds/v1219.txt", "w").write("\n".join(ids) + "\n"); bang["v1219"] = {"canh": "K08", "ids": ids}
json.dump(bang, open(f"{O}/NHOM.json", "w"), ensure_ascii=False, indent=1); print({k: len(v["ids"]) for k, v in bang.items()})
