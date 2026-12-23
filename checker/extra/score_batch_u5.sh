#!/bin/bash
# Score one batch of u5 jobs through the frozen scoring path: blind copy (make_blind_copy.py) -> mesh sanitation -> score_batch.sh
#   (score_batch_sanitized.sh). 2 workers x 4 cores 8-15; serialised with other batches through cham.khoa.
# Usage: score_batch_u5.sh <batch> <id_list.txt>; done => u5v2/XONG_CHAM_<batch>.
# CHECKER_DIR: checker directory (code, and its cham_ra/ where score_one.py writes; default: checker/ of this repository).
#   The released checker_records_*.py read cham_ra/ inside <data root>/bo_kiem_v3: for the record step to see these scores, use
#   CHECKER_DIR=<data root>/bo_kiem_v3 holding the released checker/.
set -u
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4 IGL_NUM_THREADS=4
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
O=bo_dung_chung/tang_dg; K=${CHECKER_DIR:-$REPO/checker}; P=${PYTHON:-python3}; NK=$O/nhat_ky.txt
LO=$1; DSI=$(readlink -f $2); log() { echo "$(date '+%F %T') [score $LO] $*" >> $NK; }
exec 6>$O/cham.khoa; flock 6
N=$O/cham_nguon_$LO; C=$O/cham_$LO; rm -rf $N $C; mkdir -p $N
while read -r id; do d=$O/kq/$id; [ -f $d/mesh_vo_bao.npz ] && [ -f $d/thong_tin.json ] && ln -s $(readlink -f $d) $N/$id; done < $DSI
taskset -c 8-15 $P $K/make_blind_copy.py $N $C --vat dong_vat >> $O/u5v2/cham_$LO.log 2>&1 || { log "TAO_BAN_MU LOI"; touch $O/u5v2/LOI_CHAM_$LO; exit 1; }
log "TAO_BAN_MU $(grep -vc '^#' $C/ds_sau.txt) te bao"
DS=$(readlink -f $C/ds_sau.txt); VS=$(readlink -m $C/vs)
( exec 6>&-; TIEN_TO=vstdg${LO}_ GPU_CHAM=auto LOI_DAU=8 VS_LOI=8-15 CHO_BO_DUNG=0 DIA_MIN=6 bash $K/score_batch_sanitized.sh $DS $VS 2 2 >> $O/u5v2/cham_$LO.log 2>&1 )
nx=$(ls $VS/ds_sau.txt.ket_qua/xong 2>/dev/null | grep -vc '[.]loi$'); nd=$(grep -vc '^#' $VS/ds_sau.txt 2>/dev/null)
log "XONG $nx/$nd"; touch $O/u5v2/XONG_CHAM_$LO
