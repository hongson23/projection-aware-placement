#!/bin/bash
# Reduced E6b, CPU part: Packmol at D5 with nloop 2000 (4x the default 500), every other setting as in table N1 (Packmol 100.0.0,
#   -t 1 deterministic, seed_pk = 10*seed + k, no -FORCED), for the 10 retained configurations of table N1 (seeds 6201-6210, chosen k).
# Usage: run_packmol_nloop2000.sh khoi_dong | cong_nhan <core>
#   khoi_dong: checks MD5_BATCH2.txt (code, from the repository root; it lists built builder variants, so run python3 parpack/build_variants.py first) and MD5_PACKMOL_BINARY.txt (from the data root), then gate P0 = rerun nloop 500 of seed 6201: the body of pk.inp and the md5 of pk_out.xyz must equal
#          the old run (=> $W2/PK_P0_DAT; otherwise $W2/DUNG_PK2K and nothing else runs); then starts the workers.
#   cong_nhan: seeds 6201-6210 (mkdir locks): chuan_bi -> write_packmol_input.py --nloop 2000 -> kiem_inp -> packmol -t 1 -> read -> md5 -> summary
#          => XONG_CPU. The GPU part (import + PROJECT) is import_packmol_nloop2000.sh.
# Cores PK_LOI (12-21, fixed), nice 19, one thread; a seed is taken only with >= 40 GB of available RAM and >= 11 GB of disk. Nothing is deleted.
set -u
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
BS=bo_dung_chung/tang_dg/bs1208; D2=$BS/dot2; PK=ngoai_packmol; W2=$PK/e6b_0912; P=${PYTHON:-python3}
PKB=$R/$PK/cai/packmol-100.0.0-linux-x86_64/bin/packmol; PK_LOI="12 13 14 15 16 17 18 19 20 21"; TO_P0=36000; TO_2K=72000
ENV1="OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONNOUSERSITE=1"
mkdir -p $W2/thu $W2/khoa $W2/xong $W2/hong $W2/log
log() { echo "$(date '+%F %T') $*" >> $W2/nhat_ky.txt; }
bao() { echo "$(date '+%F %T') [dot2/pk2k] $*" >> $BS/BAO_MOI.txt; log "BAO $*"; }
md5_dung() { { ( cd $REPO && md5sum -c --quiet $HERE/MD5_BATCH2.txt ) && md5sum -c --quiet $HERE/MD5_PACKMOL_BINARY.txt; } > /dev/null 2>&1; }
du_tai_nguyen() { [ $(df -BG --output=avail $R | tail -1 | tr -dc 0-9) -ge 11 ] && [ $(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo) -ge 40 ]; }
pk_song_trong() { local p; for p in $(pgrep -f "packmol -t 1 pk.inp"); do [ "$(readlink -f /proc/$p/cwd 2>/dev/null)" = "$(readlink -f $1/pk)" ] && return 0; done; return 1; }
mot() {
  local s=$1 nl=$2 cpu=$3 k D to n_ gp rc t0 t1
  k=$($P $HERE/packmol_nloop2000_steps.py k $s) || return 1; D=$W2/thu/D5_${s}_k${k}_nl$nl
  [ -e $D/XONG_CPU ] && return 0
  taskset -c $cpu nice -n 19 env $ENV1 $P $HERE/packmol_nloop2000_steps.py chuan_bi --seed $s --nl $nl >> $D.chuan_bi.log 2>&1 || { log "CHUAN_BI_LOI $s nl$nl"; return 2; }
  if [ ! -s $D/pk/pk_out.xyz ] || ! grep -q '^RC ' $D/pk/pk.log 2>/dev/null; then
    pk_song_trong $D && { log "PK_DANG_CHAY $D (tien trinh khac) — bo qua"; return 1; }
    [ -e $D/pk ] && { mv $D/pk $D/pk.hong_$(date +%s); log "DOI_TEN $D/pk (lan truoc do dang)"; }
    n_=0; [ $nl = 2000 ] && n_=2000
    ( taskset -c $cpu nice -n 19 env $ENV1 $P $HERE/write_packmol_input.py --thu_muc $R/$D --seed_pk $((10 * s + k)) --nloop $n_ > $D/dich.log 2>&1 ) || { log "DICH_LOI $s nl$nl"; return 1; }
    grep -aq PK_DAU_VAO_XONG $D/dich.log || return 1
    $P $HERE/packmol_nloop2000_steps.py kiem_inp --seed $s --nl $nl > $D/kiem_inp.txt 2>&1 || { log "KIEM_INP_TRUOT $s nl$nl: $(tail -1 $D/kiem_inp.txt)"; return 2; }
    to=$TO_2K; [ $nl = 500 ] && to=$TO_P0
    log "PACKMOL_BAT_DAU $s k$k nl$nl loi $cpu"; t0=$(date +%s.%N)
    ( cd $D/pk && env $ENV1 /usr/bin/time -f "THOI_GIAN %e s %U u %S sys %M KB" -o ../thoi_gian_pk.txt \
        taskset -c $cpu nice -n 19 timeout -k 60 $to $PKB -t 1 pk.inp > pk.log 2>&1 ); rc=$?
    t1=$(date +%s.%N); gp=$(awk "BEGIN{printf \"%.2f\", $t1 - $t0}"); echo "RC $rc GIAY $gp" >> $D/pk/pk.log
    [ -s $D/pk/pk_out.xyz ] || { log "PK_KHONG_RA $s nl$nl rc=$rc (ha tang)"; return 1; }
    [ $rc = 124 ] && log "PK_HET_GIO $s nl$nl (dung pk_out.xyz tot nhat da ghi)"
  fi
  gp=$(grep '^RC ' $D/pk/pk.log | tail -1 | awk '{print $4}')
  ( taskset -c $cpu nice -n 19 env $ENV1 $P $HERE/read_packmol_output.py --thu_muc $R/$D --pk_sec $gp > $D/doc.log 2>&1 ) || return 1
  grep -aq PK_DOC_XONG $D/doc.log || return 1
  md5sum $D/pk/pk_out.xyz > $D/pk/MD5_PK_OUT
  $P $HERE/packmol_nloop2000_steps.py tom_tat --seed $s --nl $nl > $D/tom_tat.log 2>&1 || return 1
  touch $D/XONG_CPU; log "XONG_CPU $s nl$nl $(tail -1 $D/tom_tat.log)"; return 0; }
cong_nhan() { local c=$1 s r n con
  while true; do
    [ -e $W2/DUNG_PK2K ] && { log "W$c stops (DUNG_PK2K)"; exit 0; }
    md5_dung || { bao "SU_CO MD5_DOT2 lech — cong nhan $c dung"; exit 1; }
    con=0; r=9
    for s in $(seq 6201 6210); do
      [ -e $W2/xong/$s ] && continue; [ $(cat $W2/hong/$s 2>/dev/null || echo 0) -ge 2 ] && continue
      if ! mkdir $W2/khoa/$s 2>/dev/null; then op=$(cat $W2/khoa/$s/pid 2>/dev/null)
        if [ -n "$op" ] && ! kill -0 $op 2>/dev/null; then log "W$c takes over the lock of $s (pid $op dead)"; echo $$ > $W2/khoa/$s/pid; else con=1; continue; fi
      else echo $$ > $W2/khoa/$s/pid; fi
      du_tai_nguyen || { rm -f $W2/khoa/$s/pid; rmdir $W2/khoa/$s; con=1; log "W$c waiting for resources (disk/RAM)"; break; }
      mot $s 2000 $c; r=$?
      if [ $r = 0 ]; then touch $W2/xong/$s
      elif [ $r = 2 ]; then echo 2 > $W2/hong/$s; bao "SU_CO pk2k seed $s hong han (xem $W2/nhat_ky.txt)"
      else n=$(( $(cat $W2/hong/$s 2>/dev/null || echo 0) + 1 )); echo $n > $W2/hong/$s; log "W$c HONG $s lan $n"; fi
      rm -f $W2/khoa/$s/pid; rmdir $W2/khoa/$s; break
    done
    if [ $r = 9 ]; then
      if [ $con = 0 ]; then touch $W2/W_${c}_HET; log "W$c HET_VIEC"
        local nx=$(ls $W2/xong | wc -l) nh=0; for s in $(seq 6201 6210); do [ $(cat $W2/hong/$s 2>/dev/null || echo 0) -ge 2 ] && nh=$((nh + 1)); done
        if [ $((nx + nh)) -ge 10 ] && [ -z "$(ls $W2/khoa)" ] && [ ! -e $W2/XONG_PK2K_CPU ]; then
          echo "$(date '+%F %T') done $nx failed $nh" > $W2/XONG_PK2K_CPU; bao "XONG_PK2K_CPU: Packmol nloop 2000 done $nx/10, failed $nh"; fi
        exit 0; fi
      sleep 120; fi
  done; }
case ${1:-} in
  khoi_dong)
    exec 9>$W2/khoi_dong.khoa; flock -n 9 || { echo "another khoi_dong is already running"; exit 0; }
    md5_dung || { bao "SU_CO MD5_DOT2 lech — khong chay E6b"; exit 1; }
    set -- $PK_LOI; c0=$1
    if [ ! -e $W2/PK_P0_DAT ] && [ ! -e $W2/DUNG_PK2K ]; then
      log "CONG_P0 bat dau (seed 6201 nl500, loi $c0)"; mot 6201 500 $c0; r=$?
      [ $r = 1 ] && { log "CONG_P0 ha tang loi, thu lai 1 lan"; mot 6201 500 $c0; r=$?; }
      D=$($P $HERE/packmol_nloop2000_steps.py thu_muc --seed 6201 --nl 500)
      if [ $r = 0 ] && [ "$(awk '{print $1}' $D/pk/MD5_PK_OUT)" = "$($P -c "import json;print([x for x in json.load(open('$HERE/pk2k_config.json')) if x['seed']==6201][0]['md5_pk_out_cu'])")" ]; then
        echo "$(date '+%F %T') md5 $(awk '{print $1}' $D/pk/MD5_PK_OUT) $(tail -1 $D/kiem_inp.txt | cut -c1-60)" > $W2/PK_P0_DAT; bao "CONG_P0 DAT: Packmol nloop 500 seed 6201 tai lap dung md5 pk_out.xyz cu"
      else echo "$(date '+%F %T') r=$r md5_new $(awk '{print $1}' $D/pk/MD5_PK_OUT 2>/dev/null)" > $W2/DUNG_PK2K; bao "SU_CO CONG_P0 TRUOT (r=$r) — khong chay nloop 2000; xem $W2/DUNG_PK2K"; exit 1; fi
    fi
    [ -e $W2/DUNG_PK2K ] && exit 1
    for c in $PK_LOI; do [ -e $W2/W_${c}_HET ] && continue; [ -e $W2/cn_$c.pid ] && kill -0 $(cat $W2/cn_$c.pid) 2>/dev/null && continue
      (exec 9>&-; setsid nohup taskset -c $c nice -n 19 bash $0 cong_nhan $c > $W2/log/cn_$c.out 2>&1 < /dev/null & echo $! > $W2/cn_$c.pid); log "KHOI cong nhan loi $c"; done;;
  cong_nhan) cong_nhan $2;;
  *) echo "usage: $0 khoi_dong | cong_nhan <core>"; exit 1;;
esac
