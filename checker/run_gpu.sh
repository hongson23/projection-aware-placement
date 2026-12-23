#!/bin/bash
# Shared GPU scheduler for every heavy job (prevents out-of-memory errors).
# Usage: run_gpu.sh <gpu: 0|1|auto> <GB_needed> <command...>
#  - default EXCLUSIVE: holds the write lock /tmp/gpu<N>.khoa (flock -x) while the command runs; waits until the GPU has >= GB_needed free.
#  - CHUNG=1: several jobs share one GPU through the reservation book /tmp/gpu<N>.datcho ("pid GB"); holds the read lock (flock -s),
#    so it never runs alongside an exclusive job; starts only when reservations + GB_needed <= 22 GB and free memory >= GB_needed.
G=$1; CAN=$2; shift 2; LOG=~/Vision_team_data_189/sonhh20/chay_gpu.log; TONG=22
exec 8>/tmp/gpu0.khoa 9>/tmp/gpu1.khoa
if [ "${CHUNG:-0}" = 1 ]; then
  while true; do
    for g in $( [ "$G" = auto ] && echo 0 1 || echo $G ); do
      fd=$((8 + g)); flock -n -s $fd || continue
      exec 7>/tmp/gpu$g.so; flock 7
      dat=0; : > /tmp/gpu$g.datcho.moi
      [ -f /tmp/gpu$g.datcho ] && while read -r p gb; do kill -0 $p 2>/dev/null && { dat=$((dat + gb)); echo "$p $gb" >> /tmp/gpu$g.datcho.moi; }; done < /tmp/gpu$g.datcho
      mv /tmp/gpu$g.datcho.moi /tmp/gpu$g.datcho
      tr=$(( $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $g) / 1024 ))
      if [ $((dat + CAN)) -le $TONG ] && [ $tr -ge $CAN ]; then echo "$$ $CAN" >> /tmp/gpu$g.datcho; flock -u 7; exec 7>&-; break 2; fi
      flock -u 7; exec 7>&-; flock -u $fd
    done
    sleep 10
  done
  [ $g = 0 ] && exec 9>&- || exec 8>&-
  echo "$(date +%H:%M:%S) GPU$g CHUNG ($CAN GB, already reserved $dat) $*" >> $LOG
  echo "$(date +%H:%M:%S) BAT_DAU_GPU$g"
  CUDA_VISIBLE_DEVICES=$g "$@"; rc=$?; exit $rc
fi
if [ "$G" = auto ]; then
  while true; do
    if flock -n 8; then g=0; break; fi
    if flock -n 9; then g=1; break; fi
    sleep 10
  done
else g=$G; flock $((8 + g)); fi
[ $g = 0 ] && exec 9>&- || exec 8>&-
while true; do tr=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $g); [ $((tr/1024)) -ge $CAN ] && break; sleep 15; done
echo "$(date +%H:%M:%S) GPU$g ($CAN GB) $*" >> $LOG
CUDA_VISIBLE_DEVICES=$g "$@"
