#!/bin/bash
# Score through two pre-registered preprocessing steps, then the frozen score_batch.sh (no frozen file is modified):
#   (0) md5 of mesh_repair.py and of this script (MESH_REPAIR_MD5.txt); mismatch => LOI_SUA_MESH, nothing is done;
#   (1) sanitation: the frozen score_batch_sanitized.sh with CHI_VE_SINH=1 => <out_dir>/vs/;
#   (2) uniform mesh repair: mesh_repair.py on every line, for every arm alike (the dong_vat|thuc_vat column selects the pair table)
#       => <out_dir>/sb/<TIEN_TO><parent>/<ID>/; the status of every pair is appended to <out_dir>/sb/trang_thai_sua.tsv;
#   (3) writes <out_dir>/sb/<list name> and runs score_batch.sh on it (skipped with CHI_SUA=1).
# Usage: score_batch_repaired.sh <list.txt> <out_dir> [workers=4] [GB_per_job=6]
# Environment: TIEN_TO (default vsb_; must differ from every prefix already used), VS_LOI, VS_NEN, CHI_SUA=1;
#   score_batch.sh variables pass through. Step 2 stops only when mesh_repair.py exits with an error.
set -u
DS=$(readlink -f "$1"); VSB=$(readlink -m "$2"); N=${3:-4}; GB=${4:-6}
K=$(dirname "$(readlink -f "$0")"); P=${PYTHON:-python3}
TT=${TIEN_TO:-vsb_}; NEN=${VS_NEN:-lzma}
mkdir -p "$VSB"; NK=$VSB/nhat_ky_sua_mesh.txt
echo "$(date '+%F %T') BAT_DAU ds=$DS vsb=$VSB tien_to=$TT" >> $NK
( cd $K && md5sum -c --quiet MESH_REPAIR_MD5.txt ) >> $NK 2>&1 || { echo "MD5 of mesh_repair.py differs: stop" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
md5sum $K/mesh_repair.py $K/score_batch_repaired.sh >> $NK
if [ ! -e "$VSB/vs/XONG_VE_SINH" ]; then
  CHI_VE_SINH=1 TIEN_TO=$TT bash $K/score_batch_sanitized.sh "$DS" "$VSB/vs" "$N" "$GB" || { echo "score_batch_sanitized.sh failed (rc=$?)" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
fi
[ -e "$VSB/vs/XONG_VE_SINH" ] && [ ! -e "$VSB/vs/LOI_VE_SINH" ] || { echo "sanitation not finished or failed" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
DSV=$VSB/vs/$(basename "$DS")
D=$(dirname "$K")
( cd $D && awk '/^## A\./{a=1;next} /^## /{a=0} a && /^[0-9a-f]{32}  /' $K/FROZEN_CHECKER_V3.txt | md5sum -c --quiet ) >> $NK 2>&1 \
  || { echo "MD5 of section A differs from the frozen list: stop" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
[ "$(awk '/^## A\./{a=1;next} /^## /{a=0} a && /^[0-9a-f]{32}  /' $K/FROZEN_CHECKER_V3.txt | wc -l)" = 16 ] || { echo "section A does not have 16 md5 lines: stop" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
( cd $K && md5sum -c --quiet MESH_SANITATION_MD5.txt && md5sum -c --quiet MESH_REPAIR_MD5.txt ) >> $NK 2>&1 || { echo "MD5 of mesh_sanitation.py/mesh_repair.py differs: stop" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
DS2=$VSB/sb/$(basename "$DS"); mkdir -p "$VSB/sb"; TAM=$DS2.tam; : > $TAM
while read -r d v l; do
  if [ -z "${d:-}" ] || [[ "$d" == \#* ]]; then echo "${d:-} ${v:-} ${l:-}" >> $TAM; continue; fi
  [ -f "$d/mesh_vo_bao.npz" ] || { echo "missing $d/mesh_vo_bao.npz" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
  cha=$(basename "$(dirname "$d")"); id=$(basename "$d"); o=$VSB/sb/$cha/$id
  cr=$K/cham_ra/${cha}__$id
  if [ -e "$cr/mesh.npz" ] && [ "$(readlink -f "$cr/mesh.npz")" != "$(readlink -f "$o/mesh_vo_bao.npz")" ]; then
    echo "cham_ra/${cha}__$id already exists and points elsewhere: stop" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; fi
  if [ ! -e "$o/XONG_SUA_MESH" ]; then
    rm -rf "$o"; mkdir -p "$o"
    ${VS_LOI:+taskset -c $VS_LOI} env OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1 $P $K/mesh_repair.py "$d/mesh_vo_bao.npz" "$o/mesh_vo_bao.npz" \
       --vat "${v:-dong_vat}" --log "$o/sua_mesh.json" --compress $NEN --bang "$VSB/sb/trang_thai_sua.tsv" >> $NK 2>&1 || { echo "LOI sua_mesh $d (rc=$?)" >> $NK; touch $VSB/LOI_SUA_MESH; exit 1; }
    [ -f "$d/thong_tin.json" ] && cp -p "$d/thong_tin.json" "$o/thong_tin.json"
    touch "$o/XONG_SUA_MESH"
  fi
  echo "$o ${v:-dong_vat} ${l:-}" >> $TAM
done < "$DSV"
mv $TAM $DS2; echo "$(date '+%F %T') XONG_SUA_MESH $(grep -vc '^#' $DS2) dong -> $DS2" >> $NK; touch $VSB/XONG_SUA_MESH
[ "${CHI_SUA:-0}" = 1 ] && exit 0
exec bash $K/score_batch.sh "$DS2" "$N" "$GB"
