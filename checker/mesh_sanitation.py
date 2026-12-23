"""ve_sinh_luoi.py — MESH SANITATION, the preprocessing step before scoring (PI 16/11 §16 item 1; based on chan_doan_cd/a8_sua_luoi.py).

Usage:  python mesh_sanitation.py <vao.npz> <ra.npz> [--log <ra.json>] [--compress lzma|deflate]

For EACH part <ten> (array pair <ten>__v, <ten>__f in the npz), exactly three operations, in order:
  1) merge vertices with IDENTICAL coordinates, compared on the stored values (float32; tolerance 0; only -0.0 and +0.0 are identified);
     the kept vertex is the FIRST occurrence, vertex order preserved;
  2) drop faces with repeated vertex indices (after step 1), preserving the order of the remaining faces and the vertex order within each face;
  3) drop vertices no longer used by any face, order preserved.
NOTHING else: no removal of duplicate / back-to-back faces, no face flipping, no component splitting, no dtype change.
Check: the relative change of each part's signed volume (float64) ≤ 1e-9, otherwise exit with code 2 and NO output written.
Every change is recorded in the JSON log (per part: merged vertices, dropped faces, dropped unused vertices, volume before/after,
boundary edges / edges used by > 2 faces / duplicate faces before and after).
Unchanged parts: their arrays are copied BYTE FOR BYTE (read raw from the zip). If NO part changes: <ra.npz> is a hard link
to <vao.npz> (copied across filesystems), i.e. byte-identical. With changes: a new npz is written (zip, lzma compression by default — np.load reads
it as usual), zip members in the original order.
The input file is not modified. Atomic write (temp file + os.replace)."""
import os, sys, json, io, zipfile, argparse, hashlib, shutil
import numpy as np

THR_ANIMAL = 1e-9

def the_tich(V, F):
    if len(F) == 0:
        return 0.0
    P = np.asarray(V, np.float64)[np.asarray(F, np.int64)]
    return float(np.einsum("ij,ij->i", P[:, 0], np.cross(P[:, 1], P[:, 2])).sum() / 6.0)

def count_edges(F):
    """(number of boundary edges, number of edges shared by > 2 faces, number of faces with duplicate vertex sets) — undirected edges."""
    F = np.asarray(F, np.int64)
    if len(F) == 0:
        return 0, 0, 0
    n = int(F.max()) + 1
    E = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    _, c = np.unique(E[:, 0] * n + E[:, 1], return_counts=True)
    S = np.sort(F, axis=1); S = S[np.lexsort((S[:, 2], S[:, 1], S[:, 0]))]
    trung = int((S[1:] == S[:-1]).all(axis=1).sum())
    return int((c == 1).sum()), int((c > 2).sum()), trung

def sanitize(V, F):
    """Returns (V2, F2, thong_ke) — V2/F2 are V/F THEMSELVES if nothing changed."""
    if not np.isfinite(V).all():
        raise ValueError("non-finite coordinates")
    n = len(V)
    khoa = np.ascontiguousarray(V + V.dtype.type(0))
    khoa = khoa.view(np.dtype((np.void, khoa.dtype.itemsize * khoa.shape[1]))).ravel()
    _, idx_first, inv = np.unique(khoa, return_index=True, return_inverse=True)
    inv = inv.ravel()

    thu_tu = np.argsort(idx_first, kind="stable"); hang = np.empty_like(thu_tu); hang[thu_tu] = np.arange(len(thu_tu))
    map1 = hang[inv]
    kept_vertices1 = np.sort(idx_first)
    n_merged = n - len(kept_vertices1)
    F1 = map1[np.asarray(F, np.int64)]
    lap = (F1[:, 0] == F1[:, 1]) | (F1[:, 1] == F1[:, 2]) | (F1[:, 0] == F1[:, 2])
    F1 = F1[~lap]
    dung = np.zeros(len(kept_vertices1), bool); dung[F1.ravel()] = True
    map2 = np.cumsum(dung) - 1
    F2 = map2[F1]
    kept_vertices = kept_vertices1[dung]
    tk = {"dinh_gop": int(n_merged), "mat_chi_so_lap_bo": int(lap.sum()), "dinh_thua_bo": int((~dung).sum())}
    if n_merged == 0 and not lap.any() and dung.all():
        return V, F, tk
    return V[kept_vertices], F2.astype(F.dtype), tk

def read_raw(zf):
    return [(i, zf.read(i.filename)) for i in zf.infolist()]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("in_path"); ap.add_argument("ra"); ap.add_argument("--log", default=None)
    ap.add_argument("--compress", default="lzma", choices=["lzma", "deflate"])
    a = ap.parse_args()
    in_path, ra = os.path.abspath(a.in_path), os.path.abspath(a.ra)
    if os.path.lexists(ra):
        sys.exit("output already exists: %s (not overwriting)" % ra)
    zf = zipfile.ZipFile(in_path)
    tho = read_raw(zf)
    comp_names = [i.filename for i, _ in tho]
    assert all(t.endswith(".npy") for t in comp_names), "component is not .npy"
    khoa = [t[:-4] for t in comp_names]
    bo_phan = sorted(set(k.rsplit("__", 1)[0] for k in khoa if k.endswith("__v") or k.endswith("__f")))
    z = np.load(in_path, allow_pickle=False)
    nk = {"vao": in_path, "ra": ra, "md5_ma": hashlib.md5(open(os.path.abspath(__file__), "rb").read()).hexdigest(),
          "md5_vao": hashlib.md5(open(in_path, "rb").read()).hexdigest(), "nguong_dV_tuong_doi": THR_ANIMAL,
          "so_bo_phan": len(bo_phan), "bo_phan_doi": {}, "khong_kin_sau": {}}
    moi = {}
    for b in bo_phan:
        if b + "__v" not in khoa or b + "__f" not in khoa:
            raise SystemExit("part missing __v or __f: %s" % b)
        V = z[b + "__v"]; F = z[b + "__f"]
        V2, F2, tk = sanitize(V, F)
        boundary0, nonmanifold0, dup0 = count_edges(F)
        if V2 is V and F2 is F:
            if boundary0 or nonmanifold0:
                nk["khong_kin_sau"][b] = {"canh_bien": boundary0, "canh_hon_2_mat": nonmanifold0, "mat_trung": dup0, "doi": False}
            continue
        v0, v1 = the_tich(V, F), the_tich(V2, F2)
        dv = abs(v1 - v0) / max(abs(v0), 1e-300) if v0 != 0 else abs(v1 - v0)
        boundary1, nonmanifold1, dup1 = count_edges(F2)
        tk.update({"so_dinh": [int(len(V)), int(len(V2))], "so_mat": [int(len(F)), int(len(F2))], "V_truoc": v0, "V_sau": v1,
                   "dV_tuong_doi": dv, "canh_bien": [boundary0, boundary1], "canh_hon_2_mat": [nonmanifold0, nonmanifold1], "mat_trung": [dup0, dup1]})
        nk["bo_phan_doi"][b] = tk
        if boundary1 or nonmanifold1:
            nk["khong_kin_sau"][b] = {"canh_bien": boundary1, "canh_hon_2_mat": nonmanifold1, "mat_trung": dup1, "doi": True}
        if not dv <= THR_ANIMAL:
            print("LOI: %s dV tuong doi %.3e > %g — khong ghi" % (b, dv, THR_ANIMAL)); sys.exit(2)
        moi[b + "__v"] = V2; moi[b + "__f"] = F2
    nk["so_bo_phan_doi"] = len(nk["bo_phan_doi"])
    nk["dV_lon_nhat"] = max([x["dV_tuong_doi"] for x in nk["bo_phan_doi"].values()] or [0.0])
    tam = os.path.join(os.path.dirname(ra), ".tam_%d_%s" % (os.getpid(), os.path.basename(ra)))
    if not moi:
        try:
            os.link(in_path, tam); nk["cach_ghi"] = "lien_ket_cung (khong doi gi)"
        except OSError:
            shutil.copy2(in_path, tam); nk["cach_ghi"] = "chep (khong doi gi)"
    else:
        kieu = zipfile.ZIP_LZMA if a.compress == "lzma" else zipfile.ZIP_DEFLATED
        with zipfile.ZipFile(tam, "w", kieu, allowZip64=True) as o:
            for (i, data), k in zip(tho, khoa):
                if k in moi:
                    buf = io.BytesIO(); np.lib.format.write_array(buf, np.ascontiguousarray(moi[k]), allow_pickle=False)
                    o.writestr(i.filename, buf.getvalue())
                else:
                    o.writestr(i.filename, data)
        nk["cach_ghi"] = "npz moi (%s)" % a.compress

        z2 = zipfile.ZipFile(tam)
        assert [i.filename for i in z2.infolist()] == comp_names
        for (i, data), k in zip(tho, khoa):
            d2 = z2.read(i.filename)
            if k in moi:
                x = np.load(io.BytesIO(d2), allow_pickle=False)
                assert x.dtype == moi[k].dtype and x.shape == moi[k].shape and x.tobytes() == np.ascontiguousarray(moi[k]).tobytes(), k
            else:
                assert d2 == data, k
    os.replace(tam, ra)
    nk["md5_ra"] = hashlib.md5(open(ra, "rb").read()).hexdigest()
    if a.log:
        json.dump(nk, open(a.log, "w"), ensure_ascii=False, indent=1)
    print("%s: parts changed %d/%d, dV max %.2e, not watertight after: %s, %s" % (os.path.basename(os.path.dirname(ra)) or ra, nk["so_bo_phan_doi"], len(bo_phan),
          nk["dV_lon_nhat"], {k: (v["canh_bien"], v["canh_hon_2_mat"]) for k, v in nk["khong_kin_sau"].items()}, nk["cach_ghi"]))

if __name__ == "__main__":
    main()
