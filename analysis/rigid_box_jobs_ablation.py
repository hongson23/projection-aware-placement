"""e7l_ab22.py (22/12/2026) — thin layer to run the light-E7 capacity table (bang_e7l.py 0cb482b5, 2-line patch = bang_e7l_ab22.py) on a VIEW DIRECTORY
abl22/e7v: links (symlinks, read-only) to the a2/hpr/sa/pa/p4 runs of bs1208/e7l and the hp/hp0 runs of bs1208/abl22. All functions (chon, T_pa, chan, doc, …)
are those of e7l.py (dca8b7b0) with O = view directory; only PP changes (hp, hp0 added; tl dropped since e7l has dau/BO_TL — no TL runs). NOT YET cross-reviewed."""
import os, sys
R = os.path.expanduser("~/Vision_team_data_189/sonhh20/ch3_tebao_dep"); os.chdir(R)
os.environ["SC_O"] = os.environ.get("AB_VIEW", "bo_dung_chung/tang_dg/bs1208/abl22/e7v")
sys.path.insert(0, os.path.join(R, "bo_dung_chung/tang_dg/bs1208/e7l/ma"))
import hashlib
assert hashlib.md5(open(os.path.join(R, "bo_dung_chung/tang_dg/bs1208/e7l/ma/e7l.py"), "rb").read()).hexdigest().startswith("dca8b7b0"), "e7l.py changed"
import e7l as _E
from e7l import *
PP = ["a2", "hpr", "sa", "pa", "p4", "hp", "hp0"]
HO = dict(_E.HO, hp="ab", hp0="ab")
