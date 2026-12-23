"""kiem_bs2.py <id> (08/12/2026, v2 of kiem_bs.py; fixes C3 of the Batch 1 code review): checks the output of one run. Prints 1 line "DAT ..." / "TRUOT ..."; exit 0/1.
Batch 0 groups (L3 L10 k10 pr ff): ORIGINAL logic of kiem_bs.py (md5 cc0d9c94, false-gate fix 08/12). Batch 1 groups (g e2 e1t inft mp fd a1rt inf): general sanity checks —
result file of the right kind (thong_tin.json | thong_tin_dat.json | thong_tin_P.json | thong_tin_dubao.json), seed, u5g block matching the flags in the command,
full runs have mesh + hd_truoc_sau + 805 tu_the; the real gates are scored by kiem_cong.py. Run from ch3_tebao_dep (BS = queue directory). Read-only."""
import json, os, sys, math, re
O = os.environ.get("BS", "bo_dung_chung/tang_dg/bs1208"); ROOT = "bo_dung_chung/tang_dg/kq"
id_ = sys.argv[1]; d = f"{O}/kq/{id_}"; loi = []; ghi = []
def can(c, m):
    if not c: loi.append(m)
nhom = id_.split("_")[1]
if nhom in ("g1", "g2", "g3", "g4", "g5", "g7", "g8", "g9", "e2", "e1t", "inft", "mp", "fd", "a1rt", "inf"):
    lenh = open(f"{O}/log/{id_}.cmd").read() if os.path.exists(f"{O}/log/{id_}.cmd") else ""
    tep = "thong_tin_dubao.json" if "--chi_du_bao" in lenh else "thong_tin_P.json" if "--chi_P" in lenh else "thong_tin_dat.json" if "--chi_dat" in lenh else "thong_tin.json"
    try: j = json.load(open(f"{d}/{tep}"))
    except Exception as e: print(f"TRUOT {id_} | unreadable {tep}: {e}"); sys.exit(1)
    m = re.search(r"--seed (\d+)", lenh); can(m and j.get("seed") == int(m.group(1)), "seed")
    if tep in ("thong_tin.json", "thong_tin_dat.json"):
        b = j.get("bao_cao_bo_tri", {}); u = b.get("u5g") or {}; can(bool(u), "thieu khoi u5g")
        m = re.search(r"--u5_rowtype (\S+) (\S+)", lenh)
        if m: can([float(x) for x in (u.get("u5_rowtype") or [])] == [float(m.group(1)), float(m.group(2))], "u5g.u5_rowtype khac lenh")
        m = re.search(r"--infl_gamma (\S+)", lenh)
        if m: can(float(u.get("infl_gamma") or 0) == float(m.group(1)) and bool(u.get("infl_long")) == ("--infl_long" in lenh), "u5g.infl khac lenh")
        can(bool(u.get("u5_maxpen")) == ("--u5_maxpen" in lenh) and bool(u.get("rut_co_dinh")) == ("--rut_co_dinh" in lenh), "u5g maxpen/rut khac lenh")
        if "--luu_cac_k" in lenh: can(os.path.exists(f"{d}/tu_the_cac_k.json"), "thieu tu_the_cac_k.json")
        ghi.append(f"giay_dat {b.get('giay_dat')} danh_gia {b.get('danh_gia_phat')} k_chon {b.get('cau_hinh_chon')}")
    if tep == "thong_tin.json":
        can(isinstance(j.get("giay_tong"), (int, float)) and j["giay_tong"] > 0, "giay_tong")
        sl = j.get("so_luong") or {}
        can(sl.get("ti_the") == 600 and sl.get("lysosome") == 200 and len(j.get("tu_the", {})) == sum(sl.values()), f"so tu_the {len(j.get('tu_the', {}))} / so_luong {sl}")
        can(isinstance((j.get("ban_u5b") or {}).get("hd_truoc_sau"), dict), "hd_truoc_sau")
        can(os.path.exists(f"{d}/mesh_vo_bao.npz") and os.path.exists(f"{d}/mesh_vo_bao_truoc.npz"), "mesh")
        ghi.append(f"giay {j.get('giay_tong')} gb {j.get('bo_nho_gb')} kha_thi {j.get('kha_thi')}")
    if tep == "thong_tin_dubao.json": ghi.append("cong " + json.dumps(j.get("cong"), ensure_ascii=False)[:300])
    print(("DAT " if not loi else "TRUOT ") + id_ + " | " + "; ".join(loi + ghi)); sys.exit(0 if not loi else 1)
try: j = json.load(open(f"{d}/thong_tin.json"))
except Exception as e: print("TRUOT khong doc duoc thong_tin.json:", e); sys.exit(1)
b = j.get("bao_cao_bo_tri", {}); seed = int(id_.rsplit("_", 1)[1]); can(j.get("seed") == seed, "seed")
can(isinstance(j.get("giay_tong"), (int, float)) and j["giay_tong"] > 0, "giay_tong")
can(isinstance(j.get("tu_the"), dict) and len(j["tu_the"]) > 0, "tu_the")
hd = (j.get("ban_u5b") or {}).get("hd_truoc_sau"); can(isinstance(hd, dict) and len(hd) > 0, "hd_truoc_sau")
can(os.path.exists(f"{d}/mesh_vo_bao.npz"), "mesh_vo_bao.npz")
can(bool((j.get("ban_e3") or {}).get("eval_dung_tu_dau")), "eval_dung_tu_dau")
ghi.append(f"giay {j.get('giay_tong')} bo_tri {j.get('giay_bo_tri')} chieu {j.get('giay_chieu')} gb {j.get('bo_nho_gb')} kha_thi {j.get('kha_thi')} danh_gia {b.get('danh_gia_phat')}")
nhom = id_.split("_")[1]
if nhom == "ff":

    lv = id_.split("_")[2]; g0 = json.load(open(f"{ROOT}/u5_tv_c_{lv}_td_{seed}/thong_tin.json"))
    can(j.get("ban") == g0.get("ban"), f"ban {j.get('ban')} != goc {g0.get('ban')}")
    can(j.get("so_luong") == g0.get("so_luong"), f"so_luong {j.get('so_luong')} != goc {g0.get('so_luong')}")
    v = b.get("v123u5") or {}; can(v.get("khoa_kt") and v.get("chon_mem") and v.get("s_co_hat"), "co khoa_kt/chon_mem/s_co_hat")
    can("u5" not in b, "khong duoc co u5")
    ck = (b.get("ktt") or {}).get("chon_khoa"); can(isinstance(ck, list) and len(ck) == 4, "chon_khoa 4 restart")
    if isinstance(ck, list) and ck:
        kmin = min(ck, key=lambda r: tuple(r[1:-1]))[0]; can(kmin == b.get("cau_hinh_chon"), f"cau_hinh_chon {b.get('cau_hinh_chon')} != argmin khoa {kmin}")
        ghi.append("khoa " + " ".join(f"k{r[0]}:{tuple(round(x, 5) if isinstance(x, float) else x for x in r[1:-1])}" for r in ck))
else:

    t_cand = f"{ROOT}/u5_r_P4_k08_{seed}/thong_tin.json"
    if nhom == "k10" and "_P4_" not in id_ and os.path.exists(f"{O}/kq/bs_k10_P4_{seed}/thong_tin.json") and os.path.exists(f"{O}/xong/bs_k10_P4_{seed}"): t_cand = f"{O}/kq/bs_k10_P4_{seed}/thong_tin.json"
    jt = json.load(open(t_cand)); ghi.append(f"tham_chieu_so_luong {t_cand.split('/')[-2]}")
    can(j.get("so_luong") == jt.get("so_luong") and j.get("so_luong", {}).get("ti_the") == 600 and j.get("so_luong", {}).get("lysosome") == 200, f"so_luong {j.get('so_luong')} != tham chieu {jt.get('so_luong')}")
    can(os.path.exists(f"{d}/mesh_vo_bao_truoc.npz"), "mesh_vo_bao_truoc.npz")
    can(len(j.get("tu_the", {})) == len(jt.get("tu_the", {})), f"so tu_the {len(j.get('tu_the', {}))} != tham chieu {len(jt.get('tu_the', {}))}")
    K = 8 if "_P8_" in id_ else 4; can((b.get("ngan_sach_nhanh") or {}).get("K") == K, "K")
    J = b.get("J_truoc_chieu") or {}; P_ = b.get("phat_cung_day_du")
    Lam = J.get("Lambda_x_phat_cung", 0) / P_ if P_ else None
    Lm = {"L3": 300, "L10": 1000}.get(nhom, 100)
    if Lam is not None: can(abs(Lam - Lm) < 1e-6 * Lm, f"Lambda {Lam} != {Lm}")
    ghi.append(f"Lambda {Lam}")
    pb = {"L3": "v12-dong_vat-khe0.8-L300-20261208", "L10": "v12-dong_vat-khe0.8-L1000-20261208", "k10": "v12-dong_vat-khe1.0-20261208", "pr": "v12-dong_vat-khe0.8-20261119"}[nhom]
    can(j.get("phien_ban_dac_ta") == pb, f"phien_ban {j.get('phien_ban_dac_ta')}")
    u5 = b.get("u5")
    if nhom == "pr" or "_U5b_" in id_:
        can(isinstance(u5, dict) and len(u5.get("cau_hinh", [])) == K, "u5.cau_hinh")
        can(u5 and u5.get("chon") == ("P" if nhom == "pr" else "gc") and u5.get("u5_er") and u5.get("tam") and u5.get("lambda") == 1.0 and u5.get("kappa") == 0, "co u5")
    else: can(u5 is None, "P4/P8 khong duoc co u5")
    if nhom == "pr" and isinstance(u5, dict):

        g = json.load(open(f"{ROOT}/u5_r_U5b_k08_{seed}/thong_tin.json")); cg = g["bao_cao_bo_tri"]["u5"]["cau_hinh"]; cn = u5["cau_hinh"]
        dP = max(abs(a["P"] - c["P"]) / max(abs(a["P"]), 1e-300) for a, c in zip(cg, cn))
        dG = max(abs(a["G_du_bao"] - c["G_du_bao"]) for a, c in zip(cg, cn))
        can(dP <= 1e-12 and dG <= 1e-12, f"log restart khac U5b goc: dP_tuong_doi {dP:.2e} dG {dG:.2e}")
        kp = min(range(K), key=lambda k: (cn[k]["P"], cn[k]["G_du_bao"])); can(b.get("cau_hinh_chon") == kp, "cau_hinh_chon != argmin (P, G)")
        kg = g["bao_cao_bo_tri"]["cau_hinh_chon"]
        if kp == kg:
            tag, tn = g["tu_the"], j["tu_the"]; can(set(tag) == set(tn), "tap ten tu_the")
            dmax = 0.0
            for k_ in tag:
                for f in ("t", "R", "s"):
                    a, c = tag[k_][f], tn[k_][f]
                    fa = [a] if not isinstance(a, list) else (sum(a, []) if a and isinstance(a[0], list) else a)
                    fc = [c] if not isinstance(c, list) else (sum(c, []) if c and isinstance(c[0], list) else c)
                    dmax = max([dmax] + [abs(x - y) for x, y in zip(fa, fc)])
            can(dmax <= 1e-12, f"tu_the khac U5b goc (max |d| {dmax:.2e})")
            ghi.append(f"CONG_PR cung restart k{kp} voi U5b: tu_the max|d| {dmax:.1e} ({'trung tuyet doi' if dmax == 0 else 'lech'})")
        else: ghi.append(f"CONG_PR restart k{kp} (U5b giu k{kg}): log P/G trung dP {dP:.1e} dG {dG:.1e}")
print(("DAT " if not loi else "TRUOT ") + id_ + " | " + "; ".join(loi + ghi)); sys.exit(0 if not loi else 1)
