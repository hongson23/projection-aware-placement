#!/bin/bash
# Score WITHOUT mesh repair the Packmol imports of the bs1208 queue: blind copy (make_blind_copy.py) -> score the 'truoc' and then the
#   'sau' version through score_batch_sanitized.sh (frozen sanitation -> score_batch.sh; up to 3 attempts) -> checker_records_supp.py
#   -> hausdorff_supp.py (run versions dot1/doc_lap_bs.py and dot2/hd_bs.py of the server tree). Cores 24-31, 2 workers; nothing is deleted (existing directory => stop); serialised through bs1208/cham.khoa.
# Usage: score_packmol.sh <pkg|pk2k> <id_list.txt>; done => bs1208/cham/XONG_CHAM_<group>; failure => LOI_CHAM_<group>.
# CHECKER_DIR: checker directory (code, and its cham_ra/ where score_one.py writes; default: checker/ of this repository).
#   The released checker_records_*.py read cham_ra/ inside <data root>/bo_kiem_v3: for the record step to see these scores, use
#   CHECKER_DIR=<data root>/bo_kiem_v3 holding the released checker/.
set -u
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4 IGL_NUM_THREADS=4
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
O=bo_dung_chung/tang_dg/bs1208; K=${CHECKER_DIR:-$REPO/checker}; P=${PYTHON:-python3}; NK=$O/nhat_ky_cham.txt
NH=$1; LO=bs$NH; DSI=$(readlink -f $2); log() { echo "$(date '+%F %T') [score_pk $LO] $*" >> $NK; }
[ -e $O/cham/XONG_CHAM_$NH ] && exit 0
mkdir -p $O/cham; exec 6>$O/cham.khoa; flock 6
N=$O/cham_nguon_$LO; B=$R/$O/cham_$LO
if [ -e $N ] || [ -e $B ]; then log "DA_CO $N hoac $B — khong ghi de"; echo "already exists" > $O/cham/LOI_CHAM_$NH; exit 1; fi
mkdir -p $N
while read -r id; do d=$O/kq/$id; [ -f $d/mesh_vo_bao.npz ] && [ -f $d/mesh_vo_bao_truoc.npz ] && [ -f $d/thong_tin.json ] && ln -s $(readlink -f $d) $N/$id || log "THIEU $id"; done < $DSI
taskset -c 24-31 nice -n 19 $P $K/make_blind_copy.py $N $B --vat dong_vat >> $O/cham/cham_$LO.log 2>&1 || { log "TAO_BAN_MU LOI"; echo "blind copy failed" > $O/cham/LOI_CHAM_$NH; exit 1; }
log "TAO_BAN_MU sau $(grep -vc '^#' $B/ds_sau.txt) truoc $(grep -vc '^#' $B/ds_truoc.txt)"
cham_ban() { local b=$1 lan nx nd; unset CHAY_LAI_LOI
  for lan in 1 2 3; do
    ( exec 6>&-; TIEN_TO=vstdg${LO}_ GPU_CHAM=auto LOI_DAU=24 VS_LOI=24-31 CHO_BO_DUNG=0 DIA_MIN=6 nice -n 19 bash $K/score_batch_sanitized.sh $B/ds_$b.txt $B/vs_$b 2 2 >> $O/cham/cham_${LO}_$b.log 2>&1 )
    nx=$(ls $B/vs_$b/ds_$b.txt.ket_qua/xong 2>/dev/null | grep -vc '[.]loi$'); nd=$(grep -vc '^#' $B/ds_$b.txt)
    [ -e $B/vs_$b/LOI_VE_SINH ] && mv $B/vs_$b/LOI_VE_SINH $B/vs_$b/LOI_VE_SINH.lan$lan
    log "XONG cham $b lan $lan $nx/$nd"; [ "$nx" -ge "$nd" ] && return 0; export CHAY_LAI_LOI=1; done
  log "THIEU cham $b sau 3 lan"; return 1; }
cham_ban truoc || { echo "incomplete truoc" > $O/cham/LOI_CHAM_$NH; exit 1; }
cham_ban sau || { echo "incomplete sau" > $O/cham/LOI_CHAM_$NH; exit 1; }
taskset -c 24-31 nice -n 19 $P $O/dot1/doc_lap_bs.py $NH >> $O/cham/cham_$LO.log 2>&1 || { log "DOC_LAP LOI"; echo "doc_lap loi" > $O/cham/LOI_CHAM_$NH; exit 1; }
ids=$(grep -v '^#' $DSI | tr '\n' ' ')
DOC_LAP=$R/$O/doc_lap taskset -c 24-31 nice -n 19 $P $O/dot2/hd_bs.py $ids >> $O/cham/cham_$LO.log 2>&1 || { log "HD LOI"; echo "hd loi" > $O/cham/LOI_CHAM_$NH; exit 1; }
log "XONG doc_lap + hd: $(echo $ids | wc -w)"; echo "$(echo $ids | wc -w) $(date '+%F %T')" > $O/cham/XONG_CHAM_$NH
