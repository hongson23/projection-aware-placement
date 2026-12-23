"""tao_dac_ta_e7l.py (18/12/2026) — spec of the LIGHT E7 scene (GhiTruoc_E7Nhe_20261218.md §2). CPU, no GPU. NOT YET cross-reviewed.
Base: bo_dung_chung/e7mini/dac_ta_e7mini.json (the advisor's FULL-size E7: inner box 200×150×100 mm, 4 floor ribs 2×20 mm along the long side at y = ±15, ±45 mm
(evenly spaced 30 mm), 4 screw bosses r 4 mm, height 30 mm at the four corners (center 4 mm from the wall); part–shell gap 3 mm, part–part 2 mm; local grid h = 0,5 mm;
40 Thingi10K templates, size uniform in diagonal [20, 50] mm (rut_co_deu); no soft rules). Unit 1 = 10 mm.
ADDS 2 COMPARTMENTS (closed hollow boxes, outer 80×60×60 mm, wall 3 mm ⇒ cavity 74×54×54 mm) at FIXED POSITIONS (rule): each compartment against an end wall (x = ±100 mm),
centered in y (y ∈ [−30, 30] mm), bottom resting on top of the floor ribs (z ∈ [−30, 30] mm; ribs 20 mm high from floor z = −50 mm). C1 at −x, C2 at +x.
Partition walls = 6 solid boxes 3 mm thick (all 6 faces) in vo.gan with key 'bot_khe' = 0,1 ⇒ the builder's containment row (φ_vo ≤ −t, t = 0,3) becomes
'distance to partition walls ≥ 0,2' (2 mm) for parts INSIDE and OUTSIDE the compartments (light-E7 rule: part inside compartment 2 mm, part–compartment 2 mm),
while shell/ribs/bosses stay at 3 mm. (φ_vo = max(sd_box, −sd_rib − bot_khe, −sd_boss): an exact 0,1 offset ⇒ exact gap, no approximation.)
vo.ngan_con (cavity, outer) for region labels; vo.phan_mien only so that the builder runs (the actual assignment comes from the --compartment_assign_file table, gan_e7l.py)."""
import json, os, sys, hashlib
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
SRC = "bo_dung_chung/e7mini/dac_ta_e7mini.json"; DST = "bo_dung_chung/e7mini/dac_ta_e7l.json"
W = 0.3; BOT = 0.1
COMPARTMENTS = [{"ten": "C1", "ngoai": [[-10.0, -2.0], [-3.0, 3.0], [-3.0, 3.0]], "mo_ta": "áp thành −x, giữa y, trên đỉnh gân"},
        {"ten": "C2", "ngoai": [[2.0, 10.0], [-3.0, 3.0], [-3.0, 3.0]], "mo_ta": "áp thành +x, giữa y, trên đỉnh gân"}]
def vach(cmpt):
    lo = [a for a, _ in cmpt["ngoai"]]; hi = [b for _, b in cmpt["ngoai"]]; out = []
    for ax in range(3):
        for side in (0, 1):
            a = list(lo); b = list(hi)
            if side == 0: b[ax] = lo[ax] + W
            else: a[ax] = hi[ax] - W
            out.append({"tam": [round((a[i] + b[i]) / 2, 6) for i in range(3)], "nua": [round((b[i] - a[i]) / 2, 6) for i in range(3)], "bot_khe": BOT, "ngan": cmpt["ten"]})
    return out
d = json.load(open(SRC)); vo = d["vo"]; n0 = len(vo["gan"]); md = []
for cmpt in COMPARTMENTS:
    i0 = len(vo["gan"]); vo["gan"] += vach(cmpt)
    md.append({**cmpt, "khoang": [[a + W, b - W] for a, b in cmpt["ngoai"]], "chi_so_vach_trong_gan": list(range(i0, len(vo["gan"])))})
vo["ngan_con"] = md
vo["phan_mien"] = {"thu_tu": ["C1", "C2"], "ty_le": {"C1": 0.25, "C2": 0.25}, "khoa_co": "RB_khuon * s", "luat": "chỉ để bộ dựng chạy; gán thật: bảng GAN_VUA.json (gan_e7l.py)", "nguon": "GhiTruoc_E7Nhe_20261218.md §2"}
vo["nguon"] += " + E7 nhẹ (18/12/2026): 2 ngăn kín 80×60×60 mm vách 3 mm, vị trí cố định (áp thành ±x, giữa y, trên đỉnh gân); vách ngăn bot_khe 0,1 (khe 2 mm); vo.gan[0:%d] là gân" % n0
d["phien_ban"] = "e7l-20261218"; d["sinh_boi"] = "bs1208/e7l/ma/tao_dac_ta_e7l.py"
d["pham_vi"] = "E7 nhẹ: chi tiết cơ khí trong vỏ hộp 200×150×100 mm (gân, trụ) có 2 ngăn kín cố định; khe vỏ/gân/trụ 3 mm, vách ngăn 2 mm, chi tiết–chi tiết 2 mm"
s = json.dumps(d, ensure_ascii=False, indent=1)
if os.path.exists(DST) and open(DST).read() != s: raise SystemExit(f"{DST} already exists and differs — not overwriting")
if not os.path.exists(DST): open(DST, "w").write(s)
print(DST, hashlib.md5(s.encode()).hexdigest(), "gan", len(vo["gan"]), "ngan", [(m["ten"], m["khoang"]) for m in md])
