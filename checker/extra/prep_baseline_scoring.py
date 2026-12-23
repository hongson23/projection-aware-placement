"""chuan_bi_dc_1219.py (19/12/2026) — make-up scoring of baselines with the same checker (review RaSoat_KetQua_BoSung_A2 S3; coordinator request 17:05):
kiem/kq/<id> = link to the counted baseline run directory (dir field of KQ_A2X.json), kiem/cham_ds/dc_<canh>_<pp>.txt."""
import json, os
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; O = f"{TG}/bs1208/bosung1219/kiem"; KQ = json.load(open(f"{TG}/bs1208/hpr/a2x/bang/KQ_A2X.json"))
ARMS = {"dcalsa": ("Allen15", "SA"), "dcalp4": ("Allen15", "PLACE/P4"), "dck09sa": ("K09", "SA"), "dck09p4": ("K09", "PLACE/P4"), "dcd5sa": ("D5", "SA")}
out = {}
for nh, (c, m) in ARMS.items():
    ids = []
    for x in KQ["canh"][c]["theo_don_vi"][m]:
        d = x["dir"]; i = os.path.basename(d); p = f"{O}/kq/{i}"
        if not os.path.lexists(p): os.symlink(os.path.abspath(d), p)
        assert os.path.realpath(p) == os.path.realpath(d), p; ids.append(i)
    open(f"{O}/cham_ds/{nh}.txt", "w").write("\n".join(ids) + "\n"); out[nh] = {"canh": c, "pp": m, "ids": ids}
json.dump(out, open(f"{O}/NHOM_DC.json", "w"), ensure_ascii=False, indent=1); print({k: len(v["ids"]) for k, v in out.items()})
