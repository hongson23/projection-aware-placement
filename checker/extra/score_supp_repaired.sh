#!/bin/bash
# Score one bs1208 group WITH uniform mesh repair: blind copy (make_blind_copy.py) -> score_batch_repaired.sh (frozen sanitation ->
#   mesh_repair.py -> score_batch.sh), CPU (KIEM_GPU=0), 2 workers, nice 10, up to 3 attempts; then checker_records_supp.py <group> sb (run version dot1/doc_lap_bs.py of the server tree).
# Usage: score_supp_repaired.sh <group> <id_list.txt>; BS as in score_supp.sh. Nothing is deleted (old failure markers are renamed).
# Done => cham/XONG_CHAM_SB_<group> (nx/nd + repair status counts); failure => cham/LOI_CHAM_SB_<group>.
# Summary markers: $BS/XONG_SB_<group> (raw and repaired records for every id), $BS/XONG_SB_DOT0 (the 6 animal groups of batch 0).
# CHECKER_DIR: checker directory (code, and its cham_ra/ where score_one.py writes; default: checker/ of this repository).
#   The released checker_records_*.py read cham_ra/ inside <data root>/bo_kiem_v3: for the record step to see these scores, use
#   CHECKER_DIR=<data root>/bo_kiem_v3 holding the released checker/.
set -u
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
O=${BS:-bo_dung_chung/tang_dg/bs1208}; K=${CHECKER_DIR:-$REPO/checker}; P=${PYTHON:-python3}; NK=$O/nhat_ky_cham.txt
NH=$1; LO=bs${NH}s; DSI=$(readlink -f $2); log() { echo "$(date '+%F %T') [score_sb $LO] $*" >> $NK; }
mkdir -p $O/cham; exec 6>$O/cham.khoa; flock 6
[ -e $O/cham/XONG_CHAM_SB_$NH ] && exit 0
N=$O/cham_nguon_$LO; B=$R/$O/cham_$LO
if [ ! -e $B/khoa/KHOA_MU.json ]; then
  if [ -e $N ] || [ -e $B ]; then log "DA_CO $N/$B ma chua co khoa — khong ghi de"; echo "already exists" > $O/cham/LOI_CHAM_SB_$NH; exit 1; fi
  mkdir -p $N
  while read -r id; do d=$O/kq/$id; [ -f $d/mesh_vo_bao.npz ] && [ -f $d/thong_tin.json ] && ln -s $(readlink -f $d) $N/$id; done < $DSI
  taskset -c 24-31 nice -n 10 $P $K/make_blind_copy.py $N $B --vat dong_vat >> $O/cham/cham_$LO.log 2>&1 || { log "TAO_BAN_MU LOI"; echo "blind copy failed" > $O/cham/LOI_CHAM_SB_$NH; exit 1; }
  log "TAO_BAN_MU sau $(grep -vc '^#' $B/ds_sau.txt)"
fi
nd=$(grep -vc '^#' $B/ds_sau.txt); nx=0
for lan in 1 2 3; do
  log "scoring sau (repaired) attempt $lan"
  ( exec 6>&-; TIEN_TO=vstdg${LO}_ KIEM_GPU=0 GPU_CHAM=auto LOI_DAU=24 VS_LOI=24-31 CHO_BO_DUNG=0 DIA_MIN=6 nice -n 10 \
      bash $K/score_batch_repaired.sh $B/ds_sau.txt $B/vs_sau 2 1 >> $O/cham/cham_$LO.log 2>&1 )
  nx=$(ls $B/vs_sau/sb/ds_sau.txt.ket_qua/xong 2>/dev/null | grep -vc '[.]loi$'); log "XONG cham $nx/$nd"
  [ "$nx" -ge "$nd" ] && break; export CHAY_LAI_LOI=1
  for f in $B/vs_sau/LOI_SUA_MESH $B/vs_sau/vs/LOI_VE_SINH; do [ -e $f ] && mv $f $f.lan$lan; done; done
[ "$nx" -ge "$nd" ] || { log "THIEU cham sau 3 lan"; echo "$nx/$nd" > $O/cham/LOI_CHAM_SB_$NH; exit 1; }
taskset -c 24-31 nice -n 10 $P $O/dot1/doc_lap_bs.py $NH sb >> $O/cham/cham_$LO.log 2>&1 || { log "DOC_LAP_SB LOI"; echo "doc_lap loi" > $O/cham/LOI_CHAM_SB_$NH; exit 1; }
tt=$(cut -f4 $B/vs_sau/sb/trang_thai_sua.tsv 2>/dev/null | sort | uniq -c | tr '\n' ' ')
log "XONG $nx/$nd; trang thai sua: $tt"; echo "$nx/$nd $(date '+%F %T') | $tt" > $O/cham/XONG_CHAM_SB_$NH
for g in L3 L10 k10p4 k10p8 k10u5b pr mp fd a1rt inf; do
  [ -e $O/XONG_SB_$g ] && continue; [ -e $O/cham/XONG_CHAM_$g ] && [ -e $O/cham/XONG_CHAM_SB_$g ] && [ -s $O/cham/ds_$g.txt ] || continue
  du=1; while read -r id; do [ -s $O/doc_lap/$id.json ] && [ -s $O/doc_lap_sb/$id.json ] || du=0; done < $O/cham/ds_$g.txt
  [ $du = 1 ] && { echo "$(wc -l < $O/cham/ds_$g.txt) id $(date '+%F %T')" > $O/XONG_SB_$g; log "XONG_SB_$g"; }; done
t0=1; for g in L3 L10 k10p4 k10p8 k10u5b pr; do [ -e $O/XONG_SB_$g ] || t0=0; done
[ $t0 = 1 ] && [ ! -e $O/XONG_SB_DOT0 ] && { echo "$(date '+%F %T') 6 groups of batch 0: raw and mesh-repaired scoring complete" > $O/XONG_SB_DOT0; log "XONG_SB_DOT0"; }
