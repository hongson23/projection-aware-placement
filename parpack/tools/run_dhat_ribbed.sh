#!/bin/bash
# Diagnosis for the ribbed housing (E7 Ed): recompute G-hat / D-hat on the CPU at the restart pose of the u5 and p4 runs.
#   Reads kq/, writes chan_doan/db/. Usage: run_dhat_ribbed.sh <arm> <seed> <k> <core>
#   Needs parpack/place_ribbed.py (python3 parpack/build_variants.py). Paths after cd are server data relative to the data root.
HERE=$(dirname "$(readlink -f "$0")"); REPO=$(dirname "$(dirname "$HERE")")
R=${PARPACK_ROOT:-$HOME/Vision_team_data_189/sonhh20/ch3_tebao_dep}; cd $R
E=bo_dung_chung/tang_dg/bs1208/e7
a=$1; s=$2; k=$3; c=$4
O=$E/chan_doan/db/${a}_${s}_k${k}; mkdir -p $O
[ -f $O/thong_tin_dubao.json ] && exit 0
env CUDA_VISIBLE_DEVICES= PYTHONNOUSERSITE=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 nice -n 19 taskset -c $c ${PYTHON:-python3} $REPO/parpack/cpu_runner.py $REPO/parpack/place_ribbed.py --dac_ta bo_dung_chung/e7mini/dac_ta_e7mini_tl0.65.json --seed $s --K 4 --method tu_dong --u5 --u5_lambda 1.0 --u5_kappa 0 --u5_select gc --u5_tam --so chi_tiet=60 --thu_vien T --no_self_measure --eval_fixed --hd_before_after --draw_fixed --pose_from $E/kq/e7_ed_${a}_${s}/tu_the_cac_k.json --k_load $k --predict_only --out $O > $O/log.txt 2>&1
