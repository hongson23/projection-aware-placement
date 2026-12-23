"""bang_kiem_1219.py (19/12/2026) — FEASIBILITY + RULE table of the independent checker for A2 vs baselines (task (1), supplement 19/12). READ-ONLY; CPU. NOT cross-reviewed.
Measures (exactly as in the FINAL program, hp/ketqua/ma/ketqua_haipha.py m_cell/m_ed/m_tv + hp2/ma/bang_hp2.py):
  - kha_thi, vp_con (= diem_vi_pham_con_lai): BUILDER flags after PROJECT (thong_tin.json of each run, all methods; as in m_cell/m_tv).
  - Animal cells (K08, K10, D5, K09, N14, Allen15, D4A2_N1, D5_N1): R = V_test_tru_43b_duoi_luoi of checker v3 (doc_lap raw / doc_lap_sb with repair);
    plus V_test, n_mat_kiem, |con_lai_duoi_50pt|, Gc_K, the failing rules. N14/Allen15 add the rulesB rules (luat_n14 of bang_hp2.py, copied verbatim).
  - TV (plant): that_truot, Gc_h, tl_2.7b/2.7f/M.d (tv_luat of bang_hp2.py, copied verbatim; raw and with repair); TV baselines from u5tv/KET_QUA_DAY_DU.json (raw only).
  - Housings Ed/VM and E7 light: no cell rule checker; the independent measure do_e7.py is used (do/<id>.json: kha_thi, vp_con, n_duoi50_vox, n_mat_han,
    HD.n_thieu_mesh, topology change) + do_vomay_them.py (_vm.json: n_sai_ngan) — for A2 and the baselines.
Baselines: existing doc_lap records (no new scoring); name = basename of the run folder or 'ref_'+basename; source verified via KHOA_MU when available.
CPU equivalence check (group v1219): compares the doc_lap fields of u5_r_P4_k08_6511 rescored on CPU with the old GPU version.
Output: bosung1219/kiem/BANG_KIEM_A2.md + KQ_KIEM_A2.json."""
import json, os, glob, gzip, csv, math, hashlib, statistics as st
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
TG = "bo_dung_chung/tang_dg"; BS = f"{TG}/bs1208"; O = f"{BS}/bosung1219/kiem"; CR = f"{R}/bo_kiem_v3/cham_ra"
KQ = json.load(open(f"{BS}/hpr/a2x/bang/KQ_A2X.json")); GROUPS = json.load(open(f"{O}/NHOM.json"))
def doc(p):
    try: return json.load(open(p))
    except Exception: return None

TBL_NR2 = f"{BS}/hp2/ma/bang_hp2.py"; sh = open(TBL_NR2).read(); MD5_BH = hashlib.md5(sh.encode()).hexdigest()
ns = {"os": os, "json": json, "glob": glob, "gzip": gzip, "csv": csv, "math": math, "CR": CR, "doc": doc, "O2": O}
exec(compile(sh[sh.index("MEM = {"):sh.index("# ---- luật thực vật")], TBL_NR2, "exec"), ns)
exec(compile(sh[sh.index("def tv_luat("):sh.index("# ---- truy cập HP2")], TBL_NR2, "exec"), ns)
luat_n14, tv_luat = ns["luat_n14"], ns["tv_luat"]
INDEP_RAW = [f"{O}/doc_lap", f"{BS}/hp/doc_lap", f"{TG}/u5v2/doc_lap", f"{BS}/doc_lap", f"{BS}/hp2/doc_lap"]
INDEP_SB = [f"{O}/doc_lap_sb", f"{BS}/hp/doc_lap_sb", f"{BS}/doc_lap_sb_k08goc", f"{BS}/phan_tich/bo_sung_1210/doc_lap_sb_p8k08/doc_lap_sb", f"{BS}/doc_lap_sb", f"{TG}/u5v2/doc_lap_sb", f"{BS}/hp2/doc_lap_sb"]
def find_indep(d, nguon):
    b = os.path.basename(d.rstrip("/"))
    for p in nguon:
        for ten in (b, "ref_" + b):
            r = doc(f"{p}/{ten}.json")
            if r: r["_tep"] = f"{p}/{ten}.json"; r["_xac_minh"] = xac_minh(p, r, d); return r
    return None
def xac_minh(p, r, d):
    lo = r.get("lo_cham"); base = os.path.dirname(p)
    if not lo: return None
    k = doc(f"{base}/cham_{lo}/khoa/KHOA_MU.json")
    if not k or r.get("mu") not in k.get("id", {}): return None
    cmpt = k["id"][r["mu"]]["nguon"]; p_ = cmpt if os.path.isabs(cmpt) else f"{base}/cham_nguon_{lo}/{cmpt}"
    return os.path.realpath(p_) == os.path.realpath(d)
def tv(v):
    v = [x for x in v if x is not None and not (isinstance(x, float) and math.isnan(x))]
    if not v: return None
    v = sorted(v); n = len(v); return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2
def tong(v): v = [x for x in v if x is not None]; return sum(v) if v else None
ANIMAL = {"K08", "K10", "D5", "K09", "N14", "Allen15", "D4A2_N1", "D5_N1"}; REAL_CELLS = {"N14", "Allen15"}
OUT = {"trang_thai": "CHUA ra soat cheo", "md5_bang_hp2": MD5_BH, "canh": {}}
def arms_of(c): return [m for m in KQ["canh"][c]["theo_don_vi"] if not m.startswith("abl:")]
def arm_name(m): return "A2" if m == "HP-R" else m
for c in ["K08", "K10", "D5", "N14", "TV", "K09", "Allen15", "D4A2_N1", "D5_N1"]:
    C = KQ["canh"][c]; res = {}
    for m in arms_of(c):
        units = []
        for u, x in zip(C["don_vi"], C["theo_don_vi"][m]):
            d = x["dir"]; t_ = doc(f"{d}/thong_tin.json") or {}
            e = {"u": u, "dir": d, "kha_thi": t_.get("kha_thi"), "vp_con": t_.get("diem_vi_pham_con_lai"), "u50_dung": len(t_.get("con_lai_duoi_50pt") or []), "mat_dung": len(t_.get("mat_bo_phan") or [])}
            if c in ANIMAL:
                r = find_indep(d, INDEP_RAW); s = find_indep(d, INDEP_SB)
                e.update({"R_tho": r.get("V_test_tru_43b_duoi_luoi") if r else None, "R_sb": s.get("V_test_tru_43b_duoi_luoi") if s else None,
                          "V_test": r.get("V_test") if r else None, "mat_kiem": r.get("n_mat_kiem") if r else None,
                          "u50_kiem": len(r.get("con_lai_duoi_50pt") or []) if r else None, "Gc": r.get("Gc_K") if r else None, "Gc_sb": s.get("Gc_K") if s else None,
                          "luat_truot": sorted(k for k, v in (r.get("luat_truot") or {}).items() if v.get("trang_thai") == "TRUOT") if r else None,
                          "tep_tho": r and r["_tep"], "tep_sb": s and s["_tep"], "xm_tho": r and r["_xac_minh"], "xm_sb": s and s["_xac_minh"]})
                if c in REAL_CELLS: e.update({"rulesB_tho": luat_n14(r, d) if r else None, "rulesB_sb": luat_n14(s, d) if s else None})
            else:
                if m == "HP-R":
                    a = tv_luat("a2tv", os.path.basename(d), False); b = tv_luat("a2tv", os.path.basename(d), True)
                    e.update({"that_tho": a["that_truot"], "that_sb": b["that_truot"], "Gc_h": a["Gc_h"], "Gc_h_sb": b["Gc_h"], **{f"{k}_tho": a[k] for k in ("tl_2.7b", "tl_2.7f", "tl_M.d")}})
                else:
                    k = (doc(f"{TG}/u5tv/KET_QUA_DAY_DU.json") or {}).get(os.path.basename(d)) or {}
                    e.update({"that_tho": k.get("that_truot"), "that_sb": None, "Gc_h": k.get("Gc_h"), "Gc_h_sb": None, **{f"{q}_tho": k.get(q) for q in ("tl_2.7b", "tl_2.7f", "tl_M.d")}})
            units.append(e)
        res[arm_name(m)] = units
    OUT["canh"][c] = res

def read_measure(d):
    base, i = d.rsplit("/kq/", 1); x = doc(f"{base}/do/{i}.json"); v = doc(f"{base}/do/{i}_vm.json")
    if not x: return {"dir": d, "thieu_do": True}
    return {"dir": d, "kha_thi": x.get("kha_thi"), "vp_con": x.get("diem_vi_pham_con_lai"), "u50": x.get("n_duoi50_vox"), "mat_han": x.get("n_mat_han"),
            "thieu_mesh": (x.get("HD") or {}).get("n_thieu_mesh"), "doi_topo": (x.get("topo_vox") or {}).get("n_doi_b0_hoac_b1"), "sai_ngan": (v or {}).get("n_sai_ngan")}
for c in ["Ed", "VM"]:
    C = KQ["canh"][c]; OUT["canh"][c] = {arm_name(m): [dict(u=u, **read_measure(x["dir"])) for u, x in zip(C["don_vi"], C["theo_don_vi"][m])] for m in arms_of(c)}
E7 = {}
for pp in ("a2", "hpr", "sa", "pa", "p4"):
    for N in (20, 40, 60, 80, 100):
        for s in range(8101, 8107):
            i0 = f"{BS}/e7l/kq/sc_{pp}_N{N}_{s}"; d = i0 + "_r2" if os.path.exists(i0 + "_r2/thong_tin.json") else i0
            E7.setdefault(pp, {}).setdefault(N, []).append(dict(u=s, **read_measure(d)))
OUT["E7l"] = E7

a = doc(f"{O}/doc_lap/u5_r_P4_k08_6511.json"); b = doc(f"{TG}/u5v2/doc_lap/u5_r_P4_k08_6511.json")
a2 = doc(f"{O}/doc_lap_sb/u5_r_P4_k08_6511.json"); b2 = doc(f"{BS}/doc_lap_sb_k08goc/u5_r_P4_k08_6511.json")
FIELDS = ("V_test", "V_test_tru_43b_duoi_luoi", "n_mat_kiem", "Gc_K", "luat_truot", "con_lai_duoi_50pt", "mat_kiem", "theo_loai", "doi_tat_ca")
OUT["tuong_duong_cpu"] = {"tho": {k: (a or {}).get(k) == (b or {}).get(k) for k in FIELDS} if a and b else "thieu",
                          "sb": {k: (a2 or {}).get(k) == (b2 or {}).get(k) for k in FIELDS} if a2 and b2 else "thieu"}
json.dump(OUT, open(f"{O}/KQ_KIEM_A2.json", "w"), ensure_ascii=False, indent=1, default=str)

def f(x, n=2):
    if x is None: return "—"
    if isinstance(x, float): return f"{x:.{n}g}" if abs(x) < 1e4 else f"{x:.0f}"
    return str(x)
def kn(v, ok=lambda x: x is True): w = [x for x in v if x is not None]; return f"{sum(1 for x in w if ok(x))}/{len(w)}" if w else "—"
L = ["# Bộ kiểm luật độc lập trên A2 so với đối chứng (bổ sung 19/12) — tự sinh bởi bang_kiem_1219.py, CHƯA rà soát chéo", "",
     f"Tương đương CPU (chấm lại u5_r_P4_k08_6511 trên CPU so bản GPU cũ): thô {OUT['tuong_duong_cpu']['tho']}; có sửa {OUT['tuong_duong_cpu']['sb']}", "",
     "Ô: trung vị [tổng] qua đơn vị; k/n = số đơn vị thoả / số đơn vị có số. R = V_test_tru_43b_duoi_luoi (luật cứng trượt trừ 4.3b dưới lưới, + phạt bộ phận mất). "
     "kha_thi, vp_con = cờ bộ dựng sau PROJECT. '—' = không có bản ghi (đối chứng chưa từng chấm).", ""]
for c in ["K08", "K10", "D5", "N14", "K09", "Allen15", "D4A2_N1", "D5_N1"]:
    L += [f"## {c}", "", "| nhánh | n | kha_thi | vp_con TV | R thô | R thô = 0 | R có sửa | R sửa = 0 | V_test thô | mất (bộ kiểm) Σ | <50 % (bộ kiểm) Σ | G_c TV | rulesB thô / sửa | luật trượt (thô, hợp) | nguồn xác minh |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for m, us in OUT["canh"][c].items():
        Rt = [u["R_tho"] for u in us]; Rs = [u["R_sb"] for u in us]; lt = sorted(set(sum([u["luat_truot"] or [] for u in us], [])))
        rb = f"{f(tv([u.get('rulesB_tho') for u in us]))} / {f(tv([u.get('rulesB_sb') for u in us]))}" if c in REAL_CELLS else ""
        L.append(f"| {m} | {len(us)} | {kn([u['kha_thi'] for u in us])} | {f(tv([u['vp_con'] for u in us]))} | {f(tv(Rt))} [{f(tong(Rt))}] | {kn(Rt, lambda x: x == 0)} | "
                 f"{f(tv(Rs))} [{f(tong(Rs))}] | {kn(Rs, lambda x: x == 0)} | {f(tv([u['V_test'] for u in us]))} | {f(tong([u['mat_kiem'] for u in us]))} | "
                 f"{f(tong([u['u50_kiem'] for u in us]))} | {f(tv([u['Gc'] for u in us]))} | {rb} | {', '.join(lt) if lt else ('—' if all(u['luat_truot'] is None for u in us) else 'không')} | "
                 f"{kn([u['xm_tho'] for u in us])} |")
    L.append("")
L += ["## TV (thực vật)", "", "| nhánh | n | kha_thi | luật thật trượt thô TV [Σ] | có sửa TV [Σ] | G_c^K h TV | tl 2.7b / 2.7f / M.d TV (thô) |", "|---|---|---|---|---|---|---|"]
for m, us in OUT["canh"]["TV"].items():
    L.append(f"| {m} | {len(us)} | {kn([u['kha_thi'] for u in us])} | {f(tv([u['that_tho'] for u in us]))} [{f(tong([u['that_tho'] for u in us]))}] | "
             f"{f(tv([u['that_sb'] for u in us]))} [{f(tong([u['that_sb'] for u in us]))}] | {f(tv([u['Gc_h'] for u in us]))} | "
             f"{f(tv([u['tl_2.7b_tho'] for u in us]))} / {f(tv([u['tl_2.7f_tho'] for u in us]))} / {f(tv([u['tl_M.d_tho'] for u in us]))} |")
L.append("")
for c in ["Ed", "VM"]:
    L += [f"## {c} (thước do_e7, không có bộ kiểm luật tế bào)", "", "| nhánh | n | kha_thi | vp_con TV | <50 % Σ | mất hẳn Σ | thiếu mesh Σ | đổi topo TV | sai ngăn Σ |", "|---|---|---|---|---|---|---|---|---|"]
    for m, us in OUT["canh"][c].items():
        L.append(f"| {m} | {len(us)} | {kn([u.get('kha_thi') for u in us])} | {f(tv([u.get('vp_con') for u in us]))} | {f(tong([u.get('u50') for u in us]))} | {f(tong([u.get('mat_han') for u in us]))} | "
                 f"{f(tong([u.get('thieu_mesh') for u in us]))} | {f(tv([u.get('doi_topo') for u in us]))} | {f(tong([u.get('sai_ngan') for u in us]))} |")
    L.append("")
L += ["## E7 nhẹ (6 seed mỗi ô; lượt _r2 nếu có; thước do_e7 + _vm.json)", "", "| nhánh | N | kha_thi | vp_con TV | <50 % Σ | mất hẳn Σ | thiếu mesh Σ | sai ngăn Σ |", "|---|---|---|---|---|---|---|---|"]
for pp, byN in E7.items():
    for N, us in byN.items():
        L.append(f"| {pp} | {N} | {kn([u.get('kha_thi') for u in us])} | {f(tv([u.get('vp_con') for u in us]))} | {f(tong([u.get('u50') for u in us]))} | {f(tong([u.get('mat_han') for u in us]))} | {f(tong([u.get('thieu_mesh') for u in us]))} | {f(tong([u.get('sai_ngan') for u in us]))} |")
open(f"{O}/BANG_KIEM_A2.md", "w").write("\n".join(L) + "\n"); print("BANG_KIEM_A2 written")
