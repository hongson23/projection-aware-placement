"""kiem_te_bao_da_dung.py (13/12/2026) — PF (danh mục khởi động) bước 1a: KIỂM TOÁN tế bào Allen đã dùng + CHỌN tế bào mới theo luật ghi trước.
Chạy trên server (CPU, nice 19, ionice -c3, taskset 24-31, một tiến trình; chỉ đọc). KHÔNG đọc kết quả đặt nào (chỉ tên tệp/đường dẫn và chữ trong tệp nhỏ).

LUẬT CHỌN (cố định TRƯỚC khi chạy bất kỳ lượt nào trên tế bào mới; không nhìn kết quả đặt):
  Tập gốc và thứ tự = ĐÚNG thứ tự rút của N14 (bo_dung_chung/n14/chuan_bi_n14.py §LUAT_CHON bước (4)): 172 tế bào đạt (1)–(3),
  5 tầng theo thể tích màng, một hoán vị default_rng(20261119) mỗi tầng (cột 'tang', 'thu_tu_rut' của n14/chon_te_bao.csv).
  Mỗi tầng i = 0..4 (nhỏ → lớn): đi theo thu_tu_rut tăng dần, BỎ tế bào N14 đã chọn của tầng và mọi tế bào 'đã dùng' (dưới đây);
  lấy N_MOI_TANG = 3 tế bào ĐẦU TIÊN còn lại ⇒ 15 tế bào mới, ba mỗi tầng cỡ (cùng thiết kế phân tầng của N14; 15 = cận trên đích 10–15 của PI,
  cân bằng theo tầng, vừa một đêm 2 GPU theo nhịp đo N14 — xem GhiTruoc_DanhMuc_KhoiDong_20261213.md §2).
  Nếu tế bào đó dựng mesh hỏng (không kín nước / không nhất quán chiều — đúng kiểm của chuan_bi_n14) thì lấy tế bào kế tiếp CỦA TẦNG ĐÓ
  (chuan_bi_n14_moi.py thực hiện; danh sách dự phòng ghi ở đây: các tế bào kế tiếp mỗi tầng, theo đúng thứ tự).
'ĐÃ DÙNG' = CellId (ranh giới: không dính chữ, số, dấu chấm) hoặc 16 ký tự đầu băm crop_seg xuất hiện trong TÊN hoặc NỘI DUNG (tệp chữ ≤ 2 MB: json/txt/cmd/csv/py/sh/md/log)
  của mọi cây thí nghiệm dưới GOC_QUET, TRỪ các tệp sàng lọc/liệt kê toàn bộ ứng viên (DS_SANG_LOC: bảng đủ điều kiện, thứ tự rút, metadata,
  cổng 26/10 đo cả 200 tế bào). Tệp sàng lọc chỉ được báo riêng (không tính là 'đã dùng'). Thư mục dữ liệu thô Allen (b2demo/allen*) chỉ
  quét TÊN để biết đã tải ảnh nào (không tính là 'đã dùng' vì tải ≠ thí nghiệm) — báo riêng.
  Luật bảo thủ: MỌI lần khớp (kể cả trùng ngẫu nhiên với một số 6 chữ số trong log) đều loại tế bào; không xét tay từng lần khớp.
Ra: <OUT>/CHON_TE_BAO_MOI.json (+ in tóm tắt). Dùng: python kiem_te_bao_da_dung.py <OUT>"""
import os, sys, re, json, csv, time, hashlib
G = os.path.expanduser("~/Vision_team_data_189/sonhh20/"); R = G + "ch3_tebao_dep/"; N14 = R + "bo_dung_chung/n14/"
OUT = sys.argv[1] if len(sys.argv) > 1 else R + "bo_dung_chung/tang_dg/bs1208/pf/dau"
N_MOI_TANG = 3
SCAN_ROOT = [R, G + "b2demo/ch3", G + "b2demo/ch3b", G + "b2demo/ch3_tebao", G + "ch3_nguon", G + "cellpack_ngoai"]
NAME_ROOTS = [G + "b2demo/allen", G + "b2demo/allen_vk"]
SCREEN_LIST = [N14 + "chon_te_bao.csv", N14 + "chon.json", N14 + "ban1/chon_te_bao.csv", N14 + "ban1/chon.json",
               G + "b2demo/ch3_tebao/mau.json", G + "b2demo/ch3_tebao/meta_head.csv", G + "b2demo/ch3_tebao/ket_qua/te_bao.csv",
               G + "b2demo/ch3_tebao/ket_qua/tom_tat.json", G + "b2demo/ch3_tebao/chuoi.log", G + "b2demo/ch3_tebao/do.log",
               R + "bo_dung_chung/tang_dg/bs1208/pf/dau/CHON_TE_BAO_MOI.json",

               N14 + "ra_soat/rs1_chon.json", N14 + "ra_soat/rs1_chon.out", N14 + "ra_soat/rs7_v2.out", N14 + "ra_soat/RA_SOAT.md",
               R + "bo_dung_chung/tang_dg/bs1208/pf/dau/CHON_TE_BAO_MOI_lan1.json"]
SCREEN_DIRS = [G + "b2demo/ch3_tebao/crops"]
EXTS = (".json", ".txt", ".cmd", ".csv", ".py", ".sh", ".md", ".log", ".out")
MAX_B = 2_000_000
rows = list(csv.DictReader(open(N14 + "chon_te_bao.csv")))
mau = {m["CellId"]: m for m in json.load(open(G + "b2demo/ch3_tebao/mau.json"))}
ID = sorted(mau); HASHES = {c: os.path.basename(mau[c]["crop_seg"])[:16] for c in ID}
SID = set(ID); hash2id = {v: k for k, v in HASHES.items()}
re_num = re.compile(r"(?<![0-9A-Za-z.])([0-9]{6,7})(?![0-9A-Za-z])")
re_hex = re.compile(r"[0-9a-f]{16,}")
hit = {c: set() for c in ID}; hit_sl = {c: set() for c in ID}; hit_raw = {c: set() for c in ID}; n_tep = n_read = 0; t0 = time.time()
def ghi(c, p, sl):
    (hit_sl if sl else hit)[c].add(p)
def scan_text(s, p, sl):
    for x in set(re_num.findall(s)) & SID: ghi(x, p, sl)
    for x in set(h[:16] for h in re_hex.findall(s)) & hash2id.keys(): ghi(hash2id[x], p, sl)
for goc in SCAN_ROOT:
    if not os.path.exists(goc): continue
    for d, ds, fs in os.walk(goc):
        ds[:] = [x for x in ds if not x.startswith(".") and x not in ("__pycache__",) and os.path.join(d, x) != R + "bo_dung_chung/tang_dg/bs1208/pf"]
        screened_dir = any(d.startswith(x) for x in SCREEN_DIRS)
        scan_text(os.path.basename(d), d, screened_dir)
        for f in fs:
            p = os.path.join(d, f); n_tep += 1; sl = screened_dir or p in SCREEN_LIST
            scan_text(f, p, sl)
            if f.endswith(EXTS):
                try:
                    if os.path.getsize(p) <= MAX_B:
                        scan_text(open(p, errors="ignore").read(), p, sl); n_read += 1
                except OSError: pass
for goc in NAME_ROOTS:
    if not os.path.exists(goc): continue
    for d, ds, fs in os.walk(goc):
        for f in fs:
            for x in set(re_num.findall(f)) & SID: hit_raw[x].add(os.path.join(d, f))
            for x in set(h[:16] for h in re_hex.findall(f)) & hash2id.keys(): hit_raw[hash2id[x]].add(os.path.join(d, f))

n14_chon = {c["CellId"]: c["tang"] for c in json.load(open(N14 + "chon.json"))["chon"]}
tang = {}
for r in rows:
    if r["tang"] != "": tang.setdefault(int(r["tang"]), []).append((int(r["thu_tu_rut"]), r["CellId"]))
chon, du_phong, bang = [], {}, {}
for i in sorted(tang):
    trial = [c for _, c in sorted(tang[i])]
    assert sum(1 for c in trial if c in n14_chon) == 1 and n14_chon[[c for c in trial if c in n14_chon][0]] == i
    con = [c for c in trial if c not in n14_chon and not hit[c]]
    bang[i] = [{"CellId": c, "thu_tu_rut": j, "n14": c in n14_chon, "da_dung": sorted(hit[c])[:20], "n_da_dung": len(hit[c])} for j, c in enumerate(trial[:12])]
    chon += con[:N_MOI_TANG]; du_phong[i] = con[N_MOI_TANG:N_MOI_TANG + 6]
kq = {"ma": os.path.abspath(__file__), "md5_ma": hashlib.md5(open(__file__, "rb").read()).hexdigest(), "luc": time.strftime("%F %T"),
      "luat": __doc__, "goc_quet": SCAN_ROOT, "ds_sang_loc": SCREEN_LIST + SCREEN_DIRS, "n_tep": n_tep, "n_tep_doc_noi_dung": n_read, "giay": round(time.time() - t0, 1),
      "da_dung": {c: sorted(v) for c, v in hit.items() if v}, "chi_sang_loc": sorted(c for c in ID if hit_sl[c] and not hit[c]),
      "da_tai_anh_tho": {c: len(v) for c, v in hit_raw.items() if v},
      "n14_chon": n14_chon, "bang_theo_tang": bang, "N_MOI_TANG": N_MOI_TANG, "chon": chon, "du_phong_theo_tang": du_phong}
os.makedirs(OUT, exist_ok=True)
p = OUT + "/CHON_TE_BAO_MOI.json"
assert not os.path.exists(p), "CHON_TE_BAO_MOI.json already exists — not overwriting"
json.dump(kq, open(p, "w"), ensure_ascii=False, indent=1)
print("tep", n_tep, "doc", n_read, "giay", kq["giay"]); print("built", len(kq["da_dung"]), sorted(kq["da_dung"]))
for i in sorted(bang): print("tang", i, [(x["CellId"], x["n14"], x["n_da_dung"]) for x in bang[i][:6]])
print("CHON", chon); print("DU_PHONG", du_phong)
