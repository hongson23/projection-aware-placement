#!/bin/bash
# Released as run (comments, messages, interpreter and project root only): it imports exports written by the run version, so it calls the RUN bridge
#   ngoai_packmol/cau_noi_pk_e3.py and builder of the server tree, and checks MD5_DOT2.txt there (the released bridge expects
#   the released builder options; to use it, export again with queue_packmol_n1.sh of this repository).
# Reduced E6b, GPU part (run by the bs1208 queue with CHUNG set to 1 for the GPU wrapper): step N of the server Packmol queue for one configuration:
#   cau_noi_pk_e3.py nhap (run builder, --eval_dung_tu_dau: block L, Packmol poses, PROJECT + mesh + thong_tin.json) writing directly
#   to bs1208/kq/<id>, then the pose check KHOP_TU_THE.json (tu_the vs tu_the_pk.json <= 1e-6) and NHAN_PACKMOL.
# Usage: import_packmol_nloop2000.sh <pkg|pk2k> <seed>   (pkg = nloop 500 reproduction of seed 6201, pk2k = nloop 2000)
set -u
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
BS=bo_dung_chung/tang_dg/bs1208; D2=$BS/dot2; P=${PYTHON:-python3}
NH=$1; s=$2; case $NH in pkg) nl=500; id=bs_pkg_D5_$s;; pk2k) nl=2000; id=bs_pk2k_D5_$s;; *) echo "wrong group"; exit 2;; esac
md5sum -c --quiet $D2/MD5_DOT2.txt > /dev/null 2>&1 || { echo "MD5_DOT2 lech"; exit 3; }
D=$($P $D2/pk2k_buoc.py thu_muc --seed $s --nl $nl); k=$($P $D2/pk2k_buoc.py k $s)
[ -e $D/XONG_CPU ] && [ -s $D/tom_tat.json ] && [ -s $D/tu_the_pk.json ] || { echo "CPU part not finished: $D"; exit 3; }
gd=$($P -c "import json;print(json.load(open('$D/tom_tat.json'))['giay_dat_nhap'])")
argv=$($P -c "
import json; a = json.load(open('$D/dau_vao_cellpack.json'))['argv_bo_dung']
assert a[-2:] == ['--cach', 'ngau_nhien'] and a[a.index('--out') + 1] == '$BS/kq/$id', a
print(' '.join(a[:-2]))") || exit 3
echo "NHAP $id thu_muc $D k $k giay_dat $gd"
env PYTHONNOUSERSITE=1 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True $P ngoai_packmol/cau_noi_pk_e3.py nhap \
    --thu_muc $R/$D --k $k --ket_qua_cp $R/$D/tu_the_pk.json --thiet_bi cuda --giay_dat $gd -- $argv; rc=$?
O=$BS/kq/$id
[ $rc = 0 ] && [ -s $O/thong_tin.json ] || { echo "NHAP_LOI rc=$rc"; exit 1; }
echo "k$k nl$nl $D" > $O/NHAN_PACKMOL
$P - $O/thong_tin.json $D/tu_the_pk.json > $O/KHOP_TU_THE.json <<'PY'
import json, sys, numpy as np
tt = json.load(open(sys.argv[1]))["tu_the"]; kq = json.load(open(sys.argv[2]))["dat"]; lech = 0.0; sai = []
for ten, v in kq.items():
    u = tt.get(ten)
    if u is None or u.get("t") is None: sai.append(ten); continue
    lech = max(lech, float(np.abs(np.array(u["t"]) - np.array(v["t"])).max()), float(np.abs(np.array(u["R"]) - np.array(v["R"])).max()))
print(json.dumps({"dat": lech <= 1e-6 and not sai, "lech_max": lech, "so_sai": len(sai), "sai": sai[:20], "so_bo_phan_packmol": len(kq)}))
PY
grep -q '"dat": true' $O/KHOP_TU_THE.json || { echo "KHOP_TU_THE failed: $(cat $O/KHOP_TU_THE.json | cut -c1-200)"; exit 1; }
echo "NHAP_PK_XONG $id $(cut -c1-80 $O/KHOP_TU_THE.json)"
