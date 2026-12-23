"""tao_dac_ta_bs.py (08/12/2026, Batch 0 supplement of Paper 1): generates 3 specs by in-place TEXT replacement (format preserved), then checks semantics.
  K10  : dac_ta/v12/dong_vat_v12_khe1.0.json      = dong_vat_v12.json (D5)        with S_roi 0,3 → 1,0 (as K08 did 0,3 → 0,8)
  L300 : dac_ta/v12/dong_vat_v12_khe0.8_L300.json = dong_vat_v12_khe0.8.json (K08) with trong_so_cung 100 → 300
  L1000: dac_ta/v12/dong_vat_v12_khe0.8_L1000.json = K08 with trong_so_cung 100 → 1000
Each file: 1 number changed + phien_ban + do_nhay added. Existing files are not overwritten (stops if present and different). Run from the ch3_tebao_dep directory."""
import json, os, sys

def replace_block(txt, khoa, cu, moi, do_nhay, block_end):
    i = txt.index(f'  "{khoa}": {{\n'); j = txt.index("\n  },\n", i)
    launch = txt[i:j]
    assert launch.count(f'   "gia_tri": {cu},\n') == 1, (khoa, "gia_tri cu")
    k2 = launch.replace(f'   "gia_tri": {cu},\n', f'   "gia_tri": {moi},\n')
    assert k2.endswith(block_end), (khoa, "cuoi khoi", k2[-80:])
    k2 = k2[: -len(block_end)] + block_end + f',\n   "do_nhay": "{do_nhay}"'
    return txt[:i] + k2 + txt[j:]

def replace_pb(txt, cu, moi):
    a = f' "phien_ban": "{cu}",\n'; assert txt.count(a) == 1; return txt.replace(a, f' "phien_ban": "{moi}",\n')

D5 = "dac_ta/v12/dong_vat_v12.json"; K08 = "dac_ta/v12/dong_vat_v12_khe0.8.json"
t5 = open(D5, encoding="utf-8").read(); t8 = open(K08, encoding="utf-8").read()
ra = {}
t = replace_pb(t5, "v12-dong_vat-20261111", "v12-dong_vat-khe1.0-20261208")
ra["dac_ta/v12/dong_vat_v12_khe1.0.json"] = replace_block(t, "S_roi", "0.3", "1.0",
    "đổi từ 0,3 sang 1,0 (K10 held-out, thí nghiệm bổ sung 08/12/2026; như K08 0,3 → 0,8)", '"id_v12_trung": "chung.khe_roi.theo_cap.dv.mac_dinh"')
for L in (300, 1000):
    t = replace_pb(t8, "v12-dong_vat-khe0.8-20261119", f"v12-dong_vat-khe0.8-L{L}-20261208")
    ra[f"dac_ta/v12/dong_vat_v12_khe0.8_L{L}.json"] = replace_block(t, "trong_so_cung", "100", str(L),
        f"đổi từ 100 sang {L} (E1 L{L // 100 if L == 300 else 10}: P4 với Λ = {L}, thí nghiệm bổ sung 08/12/2026)", '"nhan": "so_hoc"')

def phang(d, p=""):
    o = {}
    if isinstance(d, dict):
        for k, v in d.items(): o.update(phang(v, f"{p}/{k}"))
    elif isinstance(d, list):
        for i, v in enumerate(d): o.update(phang(v, f"{p}[{i}]"))
    else: o[p] = d
    return o
def khac(a, b):
    fa, fb = phang(a), phang(b); return sorted(k for k in set(fa) | set(fb) if fa.get(k, "<thieu>") != fb.get(k, "<thieu>"))

j5, j8 = json.loads(t5), json.loads(t8)
SR = ("phien_ban", "S_roi/gia_tri", "S_roi/do_nhay"); SW = ("phien_ban", "trong_so_cung/gia_tri", "trong_so_cung/do_nhay")
thin = {"dac_ta/v12/dong_vat_v12_khe1.0.json": (j5, SR), "dac_ta/v12/dong_vat_v12_khe0.8_L300.json": (j8, SW), "dac_ta/v12/dong_vat_v12_khe0.8_L1000.json": (j8, SW)}
ok = True
for f, txt in ra.items():
    jn = json.loads(txt); goc, slack = thin[f]; d = khac(goc, jn); print(f, "KHAC (so voi goc):", d)
    if len(d) != 3 or not all(x.endswith(slack) for x in d): ok = False; print("  SAI: khac ngoai du kien")
    if "khe1.0" in f:
        d8 = khac(j8, jn); print("  vs K08:", d8)
        if len(d8) != 3 or not all(x.endswith(SR) for x in d8): ok = False; print("  SAI: K10 khac K08 ngoai S_roi")
if not ok: sys.exit(2)
for f, txt in ra.items():
    if os.path.exists(f):
        if open(f, encoding="utf-8").read() != txt: print("DA CO VA KHAC:", f); sys.exit(3)
        print("already exists, identical:", f); continue
    open(f, "w", encoding="utf-8").write(txt); print("GHI", f)
print("OK")
