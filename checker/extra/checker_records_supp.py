"""doc_lap_bs.py <nhom> [sb] (08/12/2026; 09/12: preloads phan_tich_tdg ⇒ Gc_K has a value; parameter sb = MESH-REPAIRED version) — "doc_lap" record (checker v3 measures: n_mat_kiem, G_c, rules…) for a bs1208 group scored with cham_bs.sh.
Uses the ORIGINAL function mot() of tang_dg/u5v2/phan_tich_doc_lap_u5.py (md5 a2cda467, assert), only changing the globals O (→ $BS), OUT (→ $BS/doc_lap)
and LO (→ bs<nhom>). Blind key: $BS/cham_bs<nhom>/khoa/KHOA_MU.json. Output: $BS/doc_lap/<id>.json (thuoc_bs.py reads DOC_LAP_BS = $BS/doc_lap). Reads scoring results only.
09/12: mot() does `sys.path.insert(0, O); import phan_tich_tdg` — since O was changed to $BS, the import failed and Gc_K = None (swallowed inside try).
  Fix: preload phan_tich_tdg from tang_dg (md5 4da888a3, assert) into sys.modules ⇒ EXACTLY the gc_K_kiem function of the old doc_lap.
  sb: LO = bs<nhom>s (scored by cham_bs_sb.sh via cham_lo_vsb.sh), OUT = $BS/doc_lap_sb — as in phan_tich_doc_lap_sb.py (e78ac103: = a2cda467, only OUT changed)."""
import hashlib, json, os, sys, time
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); BS = os.path.join(R, os.environ.get("BS", "bo_dung_chung/tang_dg/bs1208"))
SRC = R + "/bo_dung_chung/tang_dg/u5v2/phan_tich_doc_lap_u5.py"; s = open(SRC).read()
assert hashlib.md5(s.encode()).hexdigest().startswith("a2cda467"), "phan_tich_doc_lap_u5.py changed"
EVAL_TIER = R + "/bo_dung_chung/tang_dg"; assert hashlib.md5(open(EVAL_TIER + "/phan_tich_tdg.py", "rb").read()).hexdigest().startswith("4da888a3"), "phan_tich_tdg.py changed"
sys.path.insert(0, EVAL_TIER); import phan_tich_tdg
ns = {"__name__": "doc_lap_bs", "__file__": SRC}; exec(compile(s.split('\nif __name__ == "__main__":')[0], SRC, "exec"), ns)
nh = sys.argv[1]; SB = len(sys.argv) > 2 and sys.argv[2] == "sb"; E = os.environ.get
ns["O"] = E("DL_O", BS); ns["OUT"] = E("DL_OUT", BS + ("/doc_lap_sb" if SB else "/doc_lap")); ns["LO"] = E("DL_LO", "bs" + nh + ("s" if SB else "")); os.makedirs(ns["OUT"], exist_ok=True)
khoa = json.load(open(f"{ns['O']}/cham_{ns['LO']}/khoa/KHOA_MU.json"))["id"]
viec = sorted((v["nguon"], mu) for mu, v in khoa.items() if v["ban"] == "sau")
if E("DL_CHI"): viec = [x for x in viec if x[0] in E("DL_CHI").split(",")]
for id_, mu in viec:
    t0 = time.time(); r = ns["mot"](id_, mu, False); r["giay_phan_tich"] = round(time.time() - t0, 1); r["lo_cham"] = ns["LO"]
    json.dump(r, open(f"{ns['OUT']}/{id_}.json", "w"), ensure_ascii=False, indent=1); print("xong", id_, flush=True)
print("DOC_LAP", nh, len(viec))
