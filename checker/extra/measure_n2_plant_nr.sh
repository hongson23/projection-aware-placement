#!/bin/bash
# Plant N2 measure (measure_n2_plant.py, unchanged) for the NR+F / NR0+F runs in the real plant cell (version _r2 when present), so that
#   HD max (incl. ER, vacuole) and %V lost use the same measure as the other arms. CPU, nice 19, cores 24-31, sequential;
#   writes only n2.json into the run directories of hp/kq. Usage: measure_n2_plant_nr.sh
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R || exit 1
O=bo_dung_chung/tang_dg/bs1208/hp; P=${PYTHON:-python3}
export OMP_NUM_THREADS=2 PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=
for a in hp hp0; do for s in 7311 7312 7313 7314 7315; do
  i=tv_${a}_$s; [ -e $O/xong/${i}_r2 ] && i=${i}_r2
  for j in tv_${a}_$s ${i}; do
    [ -s $O/kq/$j/n2.json ] && continue; [ -e $O/kq/$j/mesh_truoc_giu.npz ] || continue
    nice -n 19 taskset -c 24-31 $P $HERE/measure_n2_plant.py $O/kq/$j >> $O/ketqua/n2_tv_hp.log 2>&1 || echo "LOI $j" >> $O/ketqua/n2_tv_hp.log
  done
done; done
touch $O/ketqua/XONG_N2_TV
