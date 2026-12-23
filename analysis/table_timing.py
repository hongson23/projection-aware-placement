"""bang_dogio.py (19/12/2026) — EXCLUSIVE-GPU timing table (GhiTruoc_DoGio_DocQuyen_20261219.md §5). READ-ONLY; CPU. NOT cross-reviewed.
Per job: wall = t1 − t0 (measured under the GPU lock), giay_dat / giay_du_bao (restart ranking) / giay_chieu / giay_tong of the builder (thong_tin.json),
danh_gia_phat (dgp); vs the original run: dgp, P (phat_cung_day_du), pose (max |Δt|, |ΔR| over all parts) ⇒ reproduction check (reported, not a gate).
A2/X ratio per unit (same GPU) for wall time, placement time, total time; no hypothesis test. Output: dogio/BANG_DOGIO.md + KQ_DOGIO.json."""
import json, os, math
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
B = "bo_dung_chung/tang_dg/bs1208/bosung1219"; O = f"{B}/dogio"
V = json.load(open(f"{O}/VIEC.json")) + (json.load(open(f"{O}/VIEC_LAP.json")) if os.path.exists(f"{O}/VIEC_LAP.json") else [])
T_CORE_SWITCH = 1797649153
CPU = []
for ln in open(f"{O}/dau/cpu_nhom.log") if os.path.exists(f"{O}/dau/cpu_nhom.log") else []:
    p = ln.split()
    if len(p) > 1: CPU.append((float(p[0]), {a.split("=")[0]: float(a.split("=")[1]) for a in p[1:] if "=" in a}))
def cpu_cs(t0, t1, g):
    w = [c for ts, c in CPU if t0 <= ts <= t1]
    if not w: return None
    sib, ccd = ("c16_19", "c20_23") if g == 0 else ("c20_23", "c16_19")
    return {"anh_em_smt": round(sum(c.get(sib, 0) for c in w) / len(w), 1), "ccd_khac": round(sum(c.get(ccd, 0) for c in w) / len(w), 1),
            "ccd1_24_31": round(sum(c.get("c24_31", 0) for c in w) / len(w), 1), "n_mau": len(w)}
def doc(p):
    try: return json.load(open(p))
    except Exception: return None
def lech_pose(a, b):
    if not a or not b or set(a) != set(b): return None
    m = 0.0
    for k in a:
        for f in ("t", "R"):
            x, y = a[k].get(f), b[k].get(f)
            if x is None or y is None: continue
            fx = sum(x, []) if isinstance(x[0], list) else x; fy = sum(y, []) if isinstance(y[0], list) else y
            m = max(m, max(abs(p - q) for p, q in zip(fx, fy)))
    return m
rows = []
for v in V:
    d = doc(f"{O}/dau/{v['id']}.json"); t = doc(f"{O}/kq/{v['id']}/thong_tin.json"); g = doc(f"{v['nguon']}/thong_tin.json")
    r = {"id": v["id"], "gpu": v["gpu"], "canh": v["canh"], "u": v["u"], "pp": v["pp"], "nguon": v["nguon"], "xong": bool(d and t)}
    if d and t:
        b = t["bao_cao_bo_tri"]; bg = g["bao_cao_bo_tri"]
        r.update({"lan": d["lan"], "nhiem": d["nhiem"], "tuong": float(d["t1"]) - float(d["t0"]), "dat": b.get("giay_dat"), "xep": (b.get("u5") or {}).get("giay_du_bao"),
                  "chieu": t.get("giay_chieu"), "tong": t.get("giay_tong"), "dgp": b.get("danh_gia_phat"),
                  "goc_dat": bg.get("giay_dat"), "goc_chieu": g.get("giay_chieu"), "goc_tong": g.get("giay_tong"), "goc_dgp": bg.get("danh_gia_phat"),
                  "dgp_trung": b.get("danh_gia_phat") == bg.get("danh_gia_phat"), "P": b.get("phat_cung_day_du"), "P_goc": bg.get("phat_cung_day_du"),
                  "lech_pose": lech_pose(t.get("tu_the"), g.get("tu_the")), "bo_nho_gb": t.get("bo_nho_gb"),
                  "lap": "lap_cua" in v, "loi": v["loi"], "loi_cu": v["gpu"] == 1 and float(d["t0"]) < T_CORE_SWITCH, "cpu": cpu_cs(float(d["t0"]), float(d["t1"]), v["gpu"])})
        r["tuong_tru_tong"] = r["tuong"] - r["tong"] if r.get("tong") else None
    rows.append(r)
def f(x, n=1): return "—" if x is None else (f"{x:.{n}f}" if isinstance(x, float) else str(x))
L = ["# Bảng giờ độc quyền GPU (bổ sung A2, 19/12/2026) — tự sinh bởi bang_dogio.py, CHƯA rà soát chéo", "",
     "Giờ: giây. tường = t1 − t0 đo trong khoá độc quyền GPU; đặt/xếp/chiếu/tổng = trường của bộ dựng. dgp = danh_gia_phat. "
     "Tái lập: dgp trùng lượt gốc, lệch pose = max |Δt|,|ΔR| (đơn vị bộ dựng). nhiễm = số mẫu tiến trình GPU lạ trong cửa sổ.", "",
     "| việc | GPU | lần | nhiễm GPU | lõi cũ 8–11 | CPU anh em SMT % | tường | tường − tổng | đặt | xếp | chiếu | tổng | dgp | dgp trùng gốc | lệch pose | đặt gốc (không ĐQ) | tổng gốc (không ĐQ) |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    if not r["xong"]: L.append(f"| {r['id']} | {r['gpu']} | THIẾU ||||||||||||||"); continue
    L.append(f"| {r['id']} | {r['gpu']} | {r['lan']} | {r['nhiem']} | {'CÓ' if r['loi_cu'] else ''} | {(r['cpu'] or {}).get('anh_em_smt', '—')} | {f(r['tuong'])} | {f(r['tuong_tru_tong'])} | {f(r['dat'])} | {f(r['xep'])} | {f(r['chieu'])} | {f(r['tong'])} | {r['dgp']} | {r['dgp_trung']} | {f(r['lech_pose'], 3) if r['lech_pose'] is not None else '—'} | {f(r['goc_dat'])} | {f(r['goc_tong'])} |")
L += ["", "## Tỉ số A2 / X theo đơn vị (cùng GPU)", "", "| cảnh | đơn vị | A2 (lượt) | X | tường A2/X | đặt A2/X | tổng A2/X | dgp A2/X | cờ |", "|---|---|---|---|---|---|---|---|---|"]
PARAMS = []
for (c, u) in sorted({(r["canh"], r["u"]) for r in rows}):
    for a in [r for r in rows if r["canh"] == c and r["u"] == u and r["pp"] == "A2" and r["xong"]]:
        for r in rows:
            if r["canh"] != c or r["u"] != u or r["pp"] == "A2" or not r["xong"]: continue
            q = lambda k: (a[k] / r[k]) if (a.get(k) and r.get(k)) else None
            co = ",".join(x for x, y in (("nhiem", a["nhiem"] or r["nhiem"]), ("loi_cu", a["loi_cu"] or r["loi_cu"])) if y)
            PARAMS.append({"canh": c, "u": u, "A2": a["id"], "X": r["id"], "tuong": q("tuong"), "dat": q("dat"), "tong": q("tong"), "dgp": q("dgp"), "co": co})
            L.append(f"| {c} | {u} | {a['id']} | {r['id']} | {f(q('tuong'), 2)} | {f(q('dat'), 2)} | {f(q('tong'), 2)} | {f(q('dgp'), 3)} | {co} |")
json.dump({"trang_thai": "CHUA ra soat cheo", "viec": rows, "ti_so": PARAMS}, open(f"{O}/KQ_DOGIO.json", "w"), ensure_ascii=False, indent=1)
open(f"{O}/BANG_DOGIO.md", "w").write("\n".join(L) + "\n"); print("BANG_DOGIO", sum(r["xong"] for r in rows), "/", len(rows))
