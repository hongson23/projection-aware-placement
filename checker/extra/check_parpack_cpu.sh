#!/bin/bash
# Independent rule checker (frozen checker v3) on the A2 runs, CPU only (cores 24-31, nice 19), raw and with uniform mesh repair.
# Same path as score_supp.sh (raw) and score_supp_repaired.sh (repaired): make_blind_copy.py, score_batch_sanitized.sh /
#   score_batch_repaired.sh (CHI_VE_SINH=1 / CHI_SUA=1), score_one.py, checker_records_supp.py (run version dot1/doc_lap_bs.py of the server tree). Only the scoring call differs:
#   instead of score_batch.sh (run_gpu.sh), an equivalent worker loop (SO_CN workers, default 6) with KIEM_GPU=0 and CUDA_VISIBLE_DEVICES="".
# Groups: kiem/cham_ds/<group>.txt (kq/<id> = links to the counted A2 runs); NHOM_DS = list of <group>:<dong_vat|thuc_vat>.
# Nothing is deleted; existing directories are continued. Disk < 6 GB => DUNG_DIA. Done => kiem/XONG_KIEM.
# CHECKER_DIR: checker directory (code, and its cham_ra/ where score_one.py writes; default: checker/ of this repository).
#   The released checker_records_*.py read cham_ra/ inside <data root>/bo_kiem_v3: for the record step to see these scores, use
#   CHECKER_DIR=<data root>/bo_kiem_v3 holding the released checker/.
set -u
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
O=bo_dung_chung/tang_dg/bs1208/bosung1219/kiem; K=${CHECKER_DIR:-$REPO/checker}; KA=$K; P=${PYTHON:-python3}; NK=$O/nhat_ky_kiem.txt
export BS=$O
mkdir -p $O/dau; echo $$ > $O/dau/pid_kiem
log() { echo "$(date '+%F %T') $*" >> $NK; }
dia() { local c=$(df -BG --output=avail $R | tail -1 | tr -dc 0-9); [ "${c:-0}" -ge 6 ] || { log "DUNG_DIA ${c}G"; touch $O/DUNG_DIA; exit 1; }; }
cham_ds() {
  local DS=$1 X=$1.ket_qua; mkdir -p $X/khoa $X/xong $X/loi $X/log
  w() {
    local loi=$1 d v l k rc
    while read -r d v l; do
      [ -z "${d:-}" ] && continue; [[ "$d" == \#* ]] && continue
      k=$(echo "$d" | md5sum | cut -c1-12); [ -e $X/xong/$k ] && continue
      mkdir $X/khoa/$k 2>/dev/null || continue
      dia
      ( cd $KA && env OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4 IGL_NUM_THREADS=4 PYTHONNOUSERSITE=1 KIEM_GPU=0 CUDA_VISIBLE_DEVICES= \
          nice -n 19 /usr/bin/time -v taskset -c $loi $P score_one.py "$d" --vat ${v:-dong_vat} ${l:+--lop $l} ) > $X/log/$k.log 2>&1
      rc=$?
      if [ $rc = 0 ]; then touch $X/xong/$k; else touch $X/loi/$k.$(date +%s); rmdir $X/khoa/$k; fi
      echo "$(date +%T) $loi XONG $d rc=$rc" >> $X/nhat_ky.txt
    done < $DS
  }
  local i; for i in $(seq 1 ${SO_CN:-6}); do if [ $((i % 2)) = 1 ]; then w 24-27 & else w 28-31 & fi; done; wait
}
dem() { local X=$1.ket_qua; echo "$(ls $X/xong 2>/dev/null | wc -l) $(grep -vc '^#' $1)"; }
mot_nhom() {
  local NH=$1 VAT=$2 LO=bs$1 DSI=$(readlink -f $O/cham_ds/$1.txt)
  if [ ! -e $O/dau/XONG_$NH ]; then
    local N=$O/cham_nguon_$LO C=$O/cham_$LO
    if [ ! -e $C/khoa/KHOA_MU.json ]; then
      if [ -e $N ] || [ -e $C ]; then log "[$LO] DA_CO $N/$C ma chua co khoa — bo nhom"; touch $O/dau/LOI_$NH; return; fi
      mkdir -p $N; while read -r id; do d=$O/kq/$id; [ -f $d/mesh_vo_bao.npz ] && [ -f $d/thong_tin.json ] && ln -s $(readlink -f $d) $N/$id; done < $DSI
      taskset -c 24-31 nice -n 19 $P $K/make_blind_copy.py $N $C --vat $VAT >> $O/dau/cham_$LO.log 2>&1 || { log "[$LO] TAO_BAN_MU LOI"; touch $O/dau/LOI_$NH; return; }
      log "[$LO] NGUON $(ls $N | wc -l)"
    fi
    local DS=$(readlink -f $C/ds_sau.txt) VS=$(readlink -m $C/vs)
    [ -e $VS/XONG_VE_SINH ] || CHI_VE_SINH=1 TIEN_TO=vstdg${LO}_ VS_LOI=24-31 nice -n 19 bash $K/score_batch_sanitized.sh $DS $VS 2 2 >> $O/dau/cham_$LO.log 2>&1
    [ -e $VS/XONG_VE_SINH ] && [ ! -e $VS/LOI_VE_SINH ] || { log "[$LO] LOI_VE_SINH"; touch $O/dau/LOI_$NH; return; }
    for lan in 1 2 3; do cham_ds $VS/ds_sau.txt; set -- $(dem $VS/ds_sau.txt); [ "$1" -ge "$2" ] && break; done
    set -- $(dem $VS/ds_sau.txt); log "[$LO] CHAM_THO $1/$2"
    [ "$1" -ge "$2" ] || { touch $O/dau/LOI_$NH; return; }
    if [ $VAT = dong_vat ]; then taskset -c 24-31 nice -n 19 $P bo_dung_chung/tang_dg/bs1208/dot1/doc_lap_bs.py $NH >> $O/dau/cham_$LO.log 2>&1 || { log "[$LO] DOC_LAP LOI"; touch $O/dau/LOI_$NH; return; }; fi
    echo "$1/$2 $(date '+%F %T')" > $O/dau/XONG_$NH; log "[$LO] XONG_THO"
  fi
  if [ ! -e $O/dau/XONG_SB_$NH ]; then
    LO=bs${NH}s; local N=$O/cham_nguon_$LO B=$R/$O/cham_$LO
    if [ ! -e $B/khoa/KHOA_MU.json ]; then
      if [ -e $N ] || [ -e $B ]; then log "[$LO] DA_CO ma chua co khoa — bo"; touch $O/dau/LOI_SB_$NH; return; fi
      mkdir -p $N; while read -r id; do d=$O/kq/$id; [ -f $d/mesh_vo_bao.npz ] && [ -f $d/thong_tin.json ] && ln -s $(readlink -f $d) $N/$id; done < $DSI
      taskset -c 24-31 nice -n 19 $P $K/make_blind_copy.py $N $B --vat $VAT >> $O/dau/cham_$LO.log 2>&1 || { log "[$LO] TAO_BAN_MU LOI"; touch $O/dau/LOI_SB_$NH; return; }
    fi
    [ -e $B/vs_sau/XONG_SUA_MESH ] || TIEN_TO=vstdg${LO}_ CHI_SUA=1 VS_LOI=24-31 nice -n 19 bash $K/score_batch_repaired.sh $B/ds_sau.txt $B/vs_sau 2 1 >> $O/dau/cham_$LO.log 2>&1
    [ -e $B/vs_sau/XONG_SUA_MESH ] && [ ! -e $B/vs_sau/LOI_SUA_MESH ] || { log "[$LO] LOI_SUA_MESH"; touch $O/dau/LOI_SB_$NH; return; }
    for lan in 1 2 3; do cham_ds $B/vs_sau/sb/ds_sau.txt; set -- $(dem $B/vs_sau/sb/ds_sau.txt); [ "$1" -ge "$2" ] && break; done
    set -- $(dem $B/vs_sau/sb/ds_sau.txt); log "[$LO] CHAM_SB $1/$2"
    [ "$1" -ge "$2" ] || { touch $O/dau/LOI_SB_$NH; return; }
    if [ $VAT = dong_vat ]; then taskset -c 24-31 nice -n 19 $P bo_dung_chung/tang_dg/bs1208/dot1/doc_lap_bs.py $NH sb >> $O/dau/cham_$LO.log 2>&1 || { log "[$LO] DOC_LAP_SB LOI"; touch $O/dau/LOI_SB_$NH; return; }; fi
    tt=$(cut -f4 $B/vs_sau/sb/trang_thai_sua.tsv 2>/dev/null | sort | uniq -c | tr '\n' ' ')
    echo "$1/$2 $(date '+%F %T') | $tt" > $O/dau/XONG_SB_$NH; log "[$LO] XONG_SB; trang thai sua: $tt"
  fi
}
log "BAT_DAU"
for x in ${NHOM_DS:-v1219:dong_vat a2k08:dong_vat a2k10:dong_vat a2d5:dong_vat a2n14:dong_vat a2d4n1:dong_vat a2d5n1:dong_vat a2tv:thuc_vat a2k09:dong_vat a2al:dong_vat}; do
  dia; mot_nhom ${x%%:*} ${x##*:}
done
log "XONG_KIEM"; echo "$(date '+%F %T') $(ls $O/dau | grep -c '^XONG_')" > $O/XONG_KIEM
