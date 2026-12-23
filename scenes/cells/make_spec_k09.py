"""tao_dac_ta_k09.py (14/12/2026, held-out SYNTHETIC CELL set): generates spec K09 by in-place TEXT replacement (as tao_dac_ta_bs.py generated K10).
  K09 : dac_ta/v12/dong_vat_v12_khe0.9.json = dong_vat_v12.json (D5) with S_roi 0,3 → 0,9
        (level between K08 = 0,8 and K10 = 1,0; selection rule recorded in GhiTruoc_GiuRieng_TeBaoTongHop_20261214.md §2).
Changes exactly 1 number + phien_ban + adds do_nhay. Semantic check: compared with D5, K08, K10 only phien_ban, S_roi/gia_tri, S_roi/do_nhay differ.
Existing files are not overwritten (stops if present and different). Run from the ch3_tebao_dep directory."""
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

D5 = "dac_ta/v12/dong_vat_v12.json"; K08 = "dac_ta/v12/dong_vat_v12_khe0.8.json"; K10 = "dac_ta/v12/dong_vat_v12_khe1.0.json"
F = "dac_ta/v12/dong_vat_v12_khe0.9.json"
t5 = open(D5, encoding="utf-8").read()
t = replace_pb(t5, "v12-dong_vat-20261111", "v12-dong_vat-khe0.9-20261214")
t = replace_block(t, "S_roi", "0.3", "0.9",
              "đổi từ 0,3 sang 0,9 (K09 giữ riêng tế bào tổng hợp 14/12/2026; mức giữa K08 0,8 và K10 1,0)", '"id_v12_trung": "chung.khe_roi.theo_cap.dv.mac_dinh"')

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

jn = json.loads(t); SR = ("/phien_ban", "/S_roi/gia_tri", "/S_roi/do_nhay"); ok = True
for ten, f in (("D5", D5), ("K08", K08), ("K10", K10)):
    d = khac(json.load(open(f, encoding="utf-8")), jn); print(f"vs {ten}:", d)
    if ten == "D5": ok &= len(d) == 3 and all(x.endswith(SR) for x in d)
    else: ok &= len(d) == 3 and all(x.endswith(SR) for x in d)
print("S_roi K09 =", jn["S_roi"]["gia_tri"] if "S_roi" in jn else [v for k, v in phang(jn).items() if k.endswith("S_roi/gia_tri")])
if not ok: print("SAI: khac ngoai du kien"); sys.exit(2)
if os.path.exists(F):
    if open(F, encoding="utf-8").read() != t: print("DA CO VA KHAC:", F); sys.exit(3)
    print("already exists, identical:", F)
else:
    open(F, "w", encoding="utf-8").write(t); print("GHI", F)
print("OK")
