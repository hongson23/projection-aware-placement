"""bang_ab22_tebao.py (22/12/2026) — HP0 table on K09 and Allen15 (GhiTruoc_Ablation_HP0_E7_20261222.md §6.1). CPU, read-only.
Uses the EXACT code of the ablation table in the paper: the definitions part of bs1208/hpr/a2x/ma/bang_a2x.py (52b2aef5; cut at the line 'KQ = {', writes nothing):
measures m_cell (K09) / m_n14 (Allen15) of ketqua_haipha.py (b1b240bd), A2 = a2(), HP = ABL['HP'], win/loss/tie rule kq1/tong
(%V tie ⇔ |Δ| ≤ 0,01 or 1e-9 relative; HD tie ⇔ 1e-9; A2 missing ⇒ loss; baseline missing ⇒ pair dropped), r = dgp / dgp(PA same unit).
HP0 = abl22/kq/hp0_<k09|allen15>_<u> (version _r2 if present). Reports: A2 vs HP0 and HP vs HP0 (%V, HD), medians of %V/HD/r, the HP vs HP0 group
by the group rule pre-registered in §6.1 (≥ 80 % of non-tied pairs in the same direction ⇒ 'higher'/'lower'; no non-tied pair ⇒ 'floor'; otherwise 'mixed').
AB_KIEM=1: replaces HP0 with HP-R (hr_*) to check reproduction of the paper's existing numbers (B31, B34). NOT cross-reviewed."""
import hashlib, json, os, sys
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TBL_A2X = "bo_dung_chung/tang_dg/bs1208/hpr/a2x/ma/bang_a2x.py"; src = open(TBL_A2X).read(); assert hashlib.md5(src.encode()).hexdigest().startswith("52b2aef5"), "bang_a2x changed"
AB = os.environ.get("AB_O", "bo_dung_chung/tang_dg/bs1208/abl22"); KIEM = os.environ.get("AB_KIEM") == "1"
ns = {"__name__": "bx", "__file__": TBL_A2X}; _a = sys.argv; sys.argv = [_a[0]]; exec(compile(src.split("\nKQ = {")[0], TBL_A2X, "exec"), ns); sys.argv = _a; os.chdir(R)
C, ma, a2, ABL, tong, tv = ns["C"], ns["ma"], ns["a2"], ns["ABL"], ns["tong"], ns["tv"]
def hp0(sc, u):
    if KIEM: return ABL["HP-R"][sc](u)
    i = C.chon_o(AB, f"hp0_{sc.lower()}_{u}"); m = ma(sc, AB, i, u)
    if m: m["id"] = i
    return m
def nhom(s):
    n_ = s["T"] + s["L"]
    if n_ == 0: return "floor"
    if s["T"] >= 0.8 * n_: return "higher"
    if s["L"] >= 0.8 * n_: return "lower"
    return "mixed"
KQ = {"trang_thai": "CHUA ra soat cheo", "kiem": KIEM, "canh": {}}
MD = [f"# HP0 ở K09 và Allen15 {'(KIỂM: HP0 := HP-R)' if KIEM else ''} — bảng tự sinh, CHƯA rà soát chéo", ""]
f_ = lambda x: "—" if x is None else (f"{x:.4g}" if isinstance(x, float) else str(x))
for sc in ("K09", "Allen15"):
    US = C.CANH[sc][0]; D = {"A2": [a2(sc, u) for u in US], "HP": [ABL["HP"][sc](u) for u in US], "HP0": [hp0(sc, u) for u in US]}
    so = {"A2_vs_HP0": {m: tong(D["A2"], D["HP0"], m) for m in ("lost", "HD")}, "HP_vs_HP0": {m: tong(D["HP"], D["HP0"], m) for m in ("lost", "HD")},
          "A2_vs_HP": {m: tong(D["A2"], D["HP"], m) for m in ("lost", "HD")}}
    KQ["canh"][sc] = {"don_vi": US, "so": so, "nhom_HP_vs_HP0": nhom(so["HP_vs_HP0"]["lost"]),
                      "trung_vi": {b: {"lost": tv(D[b], "lost"), "HD": tv(D[b], "HD"), "r": tv(D[b], "r")} for b in D},
                      "thieu": {b: [u for u, x in zip(US, D[b]) if x is None] for b in D}, "theo_don_vi": D}
    MD += [f"## {sc} (n = {len(US)}); nhóm HP vs HP0 (%V): **{KQ['canh'][sc]['nhom_HP_vs_HP0']}**", "", "| nhánh | trung vị %V | trung vị HD | trung vị r | thiếu |", "|---|---|---|---|---|"]
    for b in D: t = KQ["canh"][sc]["trung_vi"][b]; MD.append(f"| {b} | {f_(t['lost'])} | {f_(t['HD'])} | {f_(t['r'])} | {len(KQ['canh'][sc]['thieu'][b])} |")
    MD += ["", "| so sánh | %V T/L/H (n) | HD T/L/H (n) |", "|---|---|---|"]
    for k, s_ in so.items(): MD.append(f"| {k} | {s_['lost']['T']}/{s_['lost']['L']}/{s_['lost']['H']} ({s_['lost']['n']}) | {s_['HD']['T']}/{s_['HD']['L']}/{s_['HD']['H']} ({s_['HD']['n']}) |")
    MD += ["", "| đơn vị | A2 %V / HD | HP %V / HD | HP0 %V / HD | r HP0 |", "|---|---|---|---|---|"]
    for j, u in enumerate(US): MD.append(f"| {u} | " + " | ".join(f_((D[b][j] or {}).get("lost")) + " / " + f_((D[b][j] or {}).get("HD")) for b in D) + f" | {f_((D['HP0'][j] or {}).get('r'))} |")
    MD.append("")
os.makedirs(f"{AB}/bang", exist_ok=True); ten = "KQ_AB22_TEBAO_KIEM" if KIEM else "KQ_AB22_TEBAO"
json.dump(KQ, open(f"{AB}/bang/{ten}.json", "w"), ensure_ascii=False, indent=1, default=str)
open(f"{AB}/bang/{ten.replace('KQ_', 'BANG_')}.md", "w").write("\n".join(MD) + "\n"); print("\n".join(MD))
