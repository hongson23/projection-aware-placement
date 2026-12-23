#!/bin/bash
# Score through the pre-registered mesh sanitation step, then the frozen score_batch.sh (no frozen file is modified):
#   (1) md5 of the 16 section-A files of FROZEN_CHECKER_V3.txt and of mesh_sanitation.py (MESH_SANITATION_MD5.txt); mismatch => stop;
#   (2) every list line (format of score_batch.sh), for every arm alike: mesh_sanitation.py on <dir>/mesh_vo_bao.npz,
#       copy in <out_dir>/<TIEN_TO><parent>/<ID>/ (+ thong_tin.json, + ve_sinh.json = change record);
#   (3) writes <out_dir>/<list name> and runs score_batch.sh on it (skipped with CHI_VE_SINH=1).
# Usage: score_batch_sanitized.sh <list.txt> <out_dir> [workers=4] [GB_per_job=6]
# Environment: TIEN_TO (default vs_), VS_LOI (CPU cores), VS_NEN=lzma|deflate, CHI_VE_SINH=1; score_batch.sh variables pass through.
# Any failure => <out_dir>/LOI_VE_SINH and nothing is scored.
set -u
DS=$(readlink -f "$1"); VS=$(readlink -m "$2"); N=${3:-4}; GB=${4:-6}
K=$(dirname "$(readlink -f "$0")"); D=$(dirname "$K"); P=${PYTHON:-python3}
TT=${TIEN_TO:-vs_}; NEN=${VS_NEN:-lzma}
mkdir -p "$VS"; NK=$VS/nhat_ky_ve_sinh.txt
echo "$(date '+%F %T') BAT_DAU ds=$DS vs=$VS tien_to=$TT nen=$NEN" >> $NK
( cd $D && awk '/^## A\./{a=1;next} /^## /{a=0} a && /^[0-9a-f]{32}  /' $K/FROZEN_CHECKER_V3.txt | md5sum -c --quiet ) >> $NK 2>&1 \
  || { echo "MD5 of section A differs from the frozen list: stop" >> $NK; touch $VS/LOI_VE_SINH; exit 1; }
[ "$(awk '/^## A\./{a=1;next} /^## /{a=0} a && /^[0-9a-f]{32}  /' $K/FROZEN_CHECKER_V3.txt | wc -l)" = 16 ] || { echo "section A does not have 16 md5 lines: stop" >> $NK; touch $VS/LOI_VE_SINH; exit 1; }
( cd $K && md5sum -c --quiet MESH_SANITATION_MD5.txt ) >> $NK 2>&1 || { echo "MD5 of mesh_sanitation.py differs: stop" >> $NK; touch $VS/LOI_VE_SINH; exit 1; }
md5sum $K/mesh_sanitation.py $K/score_batch_sanitized.sh $K/score_batch.sh >> $NK
DS2=$VS/$(basename "$DS"); TAM=$DS2.tam; : > $TAM
while read -r d v l; do
  if [ -z "${d:-}" ] || [[ "$d" == \#* ]]; then echo "${d:-} ${v:-} ${l:-}" >> $TAM; continue; fi
  [ -f "$d/mesh_vo_bao.npz" ] || { echo "missing $d/mesh_vo_bao.npz" >> $NK; touch $VS/LOI_VE_SINH; exit 1; }
  cha=$TT$(basename "$(dirname "$d")"); id=$(basename "$d"); o=$VS/$cha/$id
  cr=$K/cham_ra/${cha}__$id
  if [ -e "$cr/mesh.npz" ] && [ "$(readlink -f "$cr/mesh.npz")" != "$(readlink -f "$o/mesh_vo_bao.npz")" ]; then
    echo "cham_ra/${cha}__$id already exists and points elsewhere: stop" >> $NK; touch $VS/LOI_VE_SINH; exit 1; fi
  if [ ! -e "$o/XONG_VE_SINH" ]; then
    rm -rf "$o"; mkdir -p "$o"
    ${VS_LOI:+taskset -c $VS_LOI} env OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1 $P $K/mesh_sanitation.py "$d/mesh_vo_bao.npz" "$o/mesh_vo_bao.npz" \
       --log "$o/ve_sinh.json" --compress $NEN >> $NK 2>&1 || { echo "LOI ve sinh $d (rc=$?)" >> $NK; touch $VS/LOI_VE_SINH; exit 1; }
    [ -f "$d/thong_tin.json" ] && cp -p "$d/thong_tin.json" "$o/thong_tin.json"
    touch "$o/XONG_VE_SINH"
  fi
  echo "$o ${v:-dong_vat} ${l:-}" >> $TAM
done < "$DS"
mv $TAM $DS2; echo "$(date '+%F %T') XONG_VE_SINH $(grep -vc '^#' $DS2) dong -> $DS2" >> $NK; touch $VS/XONG_VE_SINH
[ "${CHI_VE_SINH:-0}" = 1 ] && exit 0
exec bash $K/score_batch.sh "$DS2" "$N" "$GB"
