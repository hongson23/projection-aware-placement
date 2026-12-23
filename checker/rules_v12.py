"""luat_v12.py — loads the FACT rule set v1.2 (frozen 11/11/2026) and the CONVENTION PARAMETER file v1.2 for bo_kiem_v3.

INDEPENDENT of the builder: reads only the fields id, lop, luat_cung, nhan, phat_bieu, so_trong_van_ban,
khong_the_hien_co_chu_dich of the rule file (does NOT read `may`, `may_goc`, `quy_uoc_may`), and the parameter file.
All fact thresholds are PARSED FROM THE TEXT in so_trong_van_ban (KHOANG/CAN_DUOI/SO) — changing the rule file changes the thresholds;
if a string is not found an error is raised (old numbers are never silently reused).
"""
import os, re, json

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.join(HERE, "rules_v12")
FILES = {"dv": "fact_rules_animal_v1_2_20261111.json", "tv": "fact_rules_plant_v1_2_20261111.json",
       "tham_so": "convention_params_v1_2_20261111.json"}
FIELDS_READ = ("id", "lop", "luat_cung", "nhan", "phat_bieu", "so_trong_van_ban", "khong_the_hien_co_chu_dich")

def _read_rules(vat):
    d = json.load(open(os.path.join(FOLDER, FILES[vat])))
    luat = [{k: r.get(k) for k in FIELDS_READ} for r in d["luat"]]
    return {"phien_ban": d.get("phien_ban"), "nghia_dau_sao": d.get("nghia_dau_sao"), "luat": luat}

RULES = {v: _read_rules(v) for v in ("dv", "tv")}
_PARAMS_RAW = json.load(open(os.path.join(FOLDER, FILES["tham_so"])))
PARAMS = {p["id"]: p["gia_tri"] for p in _PARAMS_RAW["tham_so"]}
VERSION = {"dv": RULES["dv"]["phien_ban"], "tv": RULES["tv"]["phien_ban"], "tham_so": _PARAMS_RAW.get("phien_ban")}

def P(pid):
    """parameter value (error if missing)"""
    if pid not in PARAMS:
        raise KeyError("missing parameter %s in %s" % (pid, FILES["tham_so"]))
    return PARAMS[pid]

def luat(vat, rid):
    for r in RULES[vat]["luat"]:
        if r["id"] == rid:
            return r
    raise KeyError("no rule %s/%s" % (vat, rid))

_NUM_RE = r"(\d+(?:[.,]\d+)?)"

def _f(s):
    return float(s.replace(",", "."))

def _rule_snippet(vat, rid, khoa):
    for s in luat(vat, rid)["so_trong_van_ban"]:
        if khoa in s:
            return s
    raise KeyError("rule %s/%s: no so_trong_van_ban containing '%s' found" % (vat, rid, khoa))

def RANGE(vat, rid, khoa, chi_so=0):
    """range 'a–b' number chi_so in the string so_trong_van_ban containing `khoa` → (a, b, string)."""
    s = _rule_snippet(vat, rid, khoa)
    m = re.findall(_NUM_RE + r"\s*[–-]\s*" + _NUM_RE, s)
    if len(m) <= chi_so:
        raise ValueError("rule %s/%s: string '%s' has no range number %d" % (vat, rid, s, chi_so))
    return _f(m[chi_so][0]), _f(m[chi_so][1]), s

def LOWER_BOUND(vat, rid, khoa):
    """'≥ a' in a string containing `khoa` → (a, string)."""
    s = _rule_snippet(vat, rid, khoa)
    m = re.search(r"≥\s*" + _NUM_RE, s)
    if not m:
        raise ValueError("rule %s/%s: string '%s' has no '≥ number'" % (vat, rid, s))
    return _f(m.group(1)), s

def COUNT(vat, rid, khoa):
    """leading integer of the string (e.g. '1 cell membrane', '2 centrioles', '0 centrosomes') → (n, string)."""
    s = _rule_snippet(vat, rid, khoa)
    m = re.match(r"\s*" + _NUM_RE, s)
    if not m:
        raise ValueError("rule %s/%s: string '%s' does not start with a number" % (vat, rid, s))
    return _f(m.group(1)), s

def STRING_PARAMS(vat, rid, khoa):
    """parameter ids mentioned in the string so_trong_van_ban (e.g. 'nucleus–membrane gap ≤ parameter tv.gan_nhan_mang_toi_da')."""
    s = _rule_snippet(vat, rid, khoa)
    m = re.search(r"((?:chung|dv|tv|kiem)\.[A-Za-z0-9_.]+)", s)
    if not m:
        raise ValueError("rule %s/%s: string '%s' does not mention a parameter" % (vat, rid, s))
    pid = m.group(1).rstrip(".")
    return pid, P(pid), s
