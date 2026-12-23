"""hd_bs.py id1 id2 … (09/12/2026) — runs tang_dg/u5v2/hd_e3b.py VERBATIM (md5 1e386682, assert) for jobs in the bs1208 queue: only replaces
'O = os.path.dirname(U)' (directory containing kq/) with the queue directory (BS); DOC_LAP (must be set) = bs1208/doc_lap or bs1208/doc_lap_sb.
As cham_n1.sh / cham_n1_sb.sh run hd_e3b.py for the Packmol arm (builder v122e3 has no --hd_before_after). NOT YET cross-reviewed."""
import os, sys, hashlib
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); BS = os.path.join(R, os.environ.get("BS", "bo_dung_chung/tang_dg/bs1208"))
SRC = R + "/bo_dung_chung/tang_dg/u5v2/hd_e3b.py"; s = open(SRC).read()
assert hashlib.md5(s.encode()).hexdigest().startswith("1e386682"), "hd_e3b.py changed"
assert os.environ.get("DOC_LAP", "").startswith(BS + "/doc_lap"), "DOC_LAP must be set = <BS>/doc_lap[_sb] (absolute path)"
assert s.count("O = os.path.dirname(U)") == 1; s = s.replace("O = os.path.dirname(U)", f"O = {BS!r}")
sys.argv = [SRC] + sys.argv[1:]
exec(compile(s, SRC, "exec"), {"__name__": "__main__", "__file__": SRC})
