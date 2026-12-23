#!/bin/bash
# Score one group of the supplementary runs (bs1208) through the frozen checker v3: blind copy (make_blind_copy.py) ->
#   score_batch_sanitized.sh (frozen section-A md5 check, sanitation, score_batch.sh) -> kiem3.csv per cell -> checker_records_supp.py (run version dot1/doc_lap_bs.py of the server tree).
# Usage: score_supp.sh <group> <id_list.txt>; BS = group directory relative to the data root (default bo_dung_chung/tang_dg/bs1208).
# Cores 24-31; nothing is deleted (existing directory => stop); serialised through $BS/cham.khoa.
# Done => $BS/cham/XONG_CHAM_<group> (nx/nd); failure => $BS/cham/LOI_CHAM_<group>.
# CHECKER_DIR: checker directory (code, and its cham_ra/ where score_one.py writes; default: checker/ of this repository).
#   The released checker_records_*.py read cham_ra/ inside <data root>/bo_kiem_v3: for the record step to see these scores, use
#   CHECKER_DIR=<data root>/bo_kiem_v3 holding the released checker/.
set -u
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4 IGL_NUM_THREADS=4
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
O=${BS:-bo_dung_chung/tang_dg/bs1208}; K=${CHECKER_DIR:-$REPO/checker}; P=${PYTHON:-python3}; NK=$O/nhat_ky_cham.txt
NH=$1; LO=bs$NH; DSI=$(readlink -f $2); log() { echo "$(date '+%F %T') [score $LO] $*" >> $NK; }
mkdir -p $O/cham; exec 6>$O/cham.khoa; flock 6
N=$O/cham_nguon_$LO; C=$O/cham_$LO
if [ -e $N ] || [ -e $C ]; then log "DA_CO $N hoac $C — khong ghi de"; echo "already exists" > $O/cham/LOI_CHAM_$NH; exit 1; fi
mkdir -p $N
while read -r id; do d=$O/kq/$id; [ -f $d/mesh_vo_bao.npz ] && [ -f $d/thong_tin.json ] && ln -s $(readlink -f $d) $N/$id; done < $DSI
log "NGUON $(ls $N | wc -l) te bao"
taskset -c 24-31 $P $K/make_blind_copy.py $N $C --vat dong_vat >> $O/cham/cham_$LO.log 2>&1 || { log "TAO_BAN_MU LOI"; echo "blind copy failed" > $O/cham/LOI_CHAM_$NH; exit 1; }
DS=$(readlink -f $C/ds_sau.txt); VS=$(readlink -m $C/vs)
( exec 6>&-; TIEN_TO=vstdg${LO}_ GPU_CHAM=auto LOI_DAU=24 VS_LOI=24-31 CHO_BO_DUNG=0 DIA_MIN=6 bash $K/score_batch_sanitized.sh $DS $VS 2 2 >> $O/cham/cham_$LO.log 2>&1 )
nx=$(ls $VS/ds_sau.txt.ket_qua/xong 2>/dev/null | grep -vc '[.]loi$'); nd=$(grep -vc '^#' $VS/ds_sau.txt 2>/dev/null)
if [ -e $VS/LOI_VE_SINH ] || [ "${nx:-0}" != "${nd:-x}" ]; then log "LOI $nx/$nd"; echo "$nx/$nd" > $O/cham/LOI_CHAM_$NH; exit 1; fi
taskset -c 24-31 $P $O/dot1/doc_lap_bs.py $NH >> $O/cham/cham_$LO.log 2>&1 || { log "DOC_LAP LOI"; echo "doc_lap loi" > $O/cham/LOI_CHAM_$NH; exit 1; }
log "XONG $nx/$nd"; echo "$nx/$nd $(date '+%F %T')" > $O/cham/XONG_CHAM_$NH
