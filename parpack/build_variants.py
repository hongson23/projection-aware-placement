#!/usr/bin/env python3
"""Rebuild the builder variants from the four base builders and their patches.

Usage:  python3 build_variants.py          # writes every variant next to this file
        python3 build_variants.py --check  # rebuilds in memory and only checks md5
Each variant is byte-identical to the released file it stands for (md5 below); the md5 of the file that was run is in CODE_EQUIVALENCE.tsv.
"""
import hashlib, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
VARIANTS = {
    'builder_animal_log': ('parpack_animal', '83ad0e716e75bcc79cde2d7b7b78cf43'),
    'builder_ch': ('parpack_animal', '9728e2cd11b42e81dbd2718c0d5c2be9'),
    'builder_n14': ('parpack_n14', 'c00d8aab46e4b545e0cef90a424ca398'),
    'builder_n1_v122e3': ('place_animal_v122u5e', '185e6dca70e584c9e0cfa2b1fee079b2'),
    'builder_plant': ('parpack_plant', '852697e1b9e2f8ea6da2b8f161df11e5'),
    'builder_rigid_box': ('parpack_animal', '3432f78482c899318a3ea018e33a7ff3'),
    'builder_rigid_box_cert': ('parpack_animal', '6defa9ca3214a4f947f3d738df4c0bdf'),
    'cx_animal': ('place_animal_v122u5e', 'bd60d667ffb4638dc4191afd29122663'),
    'dhat_calib_plant': ('parpack_plant', '6b5348b933eebc833fe35eab93b0d970'),
    'dhat_calib_plant_parpack': ('parpack_plant', '8aa796f9ccfbec04c45acb32a1ce2f4e'),
    'dp_animal': ('parpack_animal', '18c100d5174ae6a07ebfe5e38678ca50'),
    'dr_allen15': ('parpack_n14', 'bd4b7841516531454aee9eb1ce798676'),
    'dr_animal': ('parpack_animal', '742a70d8a21038daeafa47a0084657f2'),
    'dr_ch': ('parpack_animal', '95a2447900f6a1e8e3f08b8dba5f9ca3'),
    'dr_n14': ('parpack_n14', '9564cdcbf7f9793ffe023219c54156d3'),
    'dr_plant': ('parpack_plant', 'a001b2736f6b61be041fb48eab80d1cc'),
    'dr_rigid_box': ('parpack_animal', '6eaf1410ee7a849e99b7f958639b1d92'),
    'nr_allen15': ('parpack_n14', 'c2908fa9819d194d942d471d554ed4ca'),
    'nr_animal': ('parpack_animal', '65841ca508cd43280b49ef3a64727687'),
    'nr_n14': ('parpack_n14', '596e513f4290189295d5687118f75b66'),
    'nr_plant': ('parpack_plant', '854416d0d1965ae71e4ffba8d0f4a017'),
    'parpack_allen15': ('parpack_n14', '20bd5302065b15a9a062789f0672a2ac'),
    'parpack_animal_dhat_calib': ('parpack_animal', '0d96cede826e4e6bd26e85aa940fd634'),
    'parpack_ch': ('parpack_animal', '98479b6b3e9609a3af65795ce5b00b29'),
    'parpack_rigid_box': ('parpack_animal', '76cd67f261f72a1527caf046c467246c'),
    'place_animal_v122u5f': ('place_animal_v122u5e', '90892dcb72ccd4ab3fdf37e72ce6c771'),
    'place_animal_v122u5g': ('parpack_animal', 'f21d4d0a4d4f8648a207aaaae63827d2'),
    'place_ribbed': ('parpack_animal', '4e397e4a039151631fc08817d6315a69'),
    'sa_ribbed': ('parpack_animal', '9f0d65984ec3e5d7694f0a905affb749'),
}


def apply_patch(base_lines, patch_text):
    out, i = [], 0
    lines = patch_text.splitlines(keepends=True)
    k = 0
    while k < len(lines) and not lines[k].startswith("@@"):
        k += 1
    while k < len(lines):
        m = re.match(r"@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@", lines[k])
        if not m:
            raise ValueError("bad hunk header: " + lines[k])
        start = int(m.group(1)) - (0 if m.group(2) == "0" else 1)
        out.extend(base_lines[i:start])
        i = start
        k += 1
        while k < len(lines) and not lines[k].startswith("@@"):
            tag, body = lines[k][:1], lines[k][1:]
            if tag == " ":
                if base_lines[i] != body:
                    raise ValueError(f"context mismatch at base line {i + 1}")
                out.append(body); i += 1
            elif tag == "-":
                if base_lines[i] != body:
                    raise ValueError(f"removed line mismatch at base line {i + 1}")
                i += 1
            elif tag == "+":
                out.append(body)
            elif tag == "\\":
                if out:
                    out[-1] = out[-1].rstrip("\n")
            k += 1
    out.extend(base_lines[i:])
    return "".join(out)


def main():
    check_only = "--check" in sys.argv
    bad = 0
    for name, (base, md5) in sorted(VARIANTS.items()):
        base_lines = open(os.path.join(HERE, base + ".py"), encoding="utf-8").read().splitlines(keepends=True)
        patch = open(os.path.join(HERE, "variants", name + ".patch"), encoding="utf-8").read()
        text = apply_patch(base_lines, patch)
        ok = hashlib.md5(text.encode("utf-8")).hexdigest() == md5
        bad += not ok
        print(("ok   " if ok else "FAIL ") + name + ".py")
        if ok and not check_only:
            open(os.path.join(HERE, name + ".py"), "w", encoding="utf-8").write(text)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
