#!/bin/bash
# 2026-12-23 (user): both-directions byte check of the HYD_PHYDRO_DZ default flip 0 -> 1. -O0, 1 thread.
# old = 3b1f891 (default 0), new = 3b1f891 + flip. a-d shallow nm 20, e-h deep nm 2, i-l deep with the pcbz knobs.
# new clean = old DZ=1; new DZ=0 = old clean; controls new clean vs old clean must differ.
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp; F="HYD_PROJ_CELL_CORR=1 HYD_VW_BOTTOM_ZG=1 HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_SEAM_WATER_AVG=1 HYD_SAL_SURF_FADE=500"
N=../cli/pdzf_new_hyd; O=../cli/pdzf_old_hyd
[ -s $W ] && [ -x $N ] && [ -x $O ] || { echo "missing wind file or binary"; exit 1; }
for t in a b c d e f g h i j k l; do t=vpdzf_$t; for f in output_$t config_$t.xml $t.log; do [ -e $f ] && { echo "$f exists"; exit 1; }; done; done
mk(){ t=vpdzf_$1; mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_$2/#output_$t/#" config_$2.xml > config_$t.xml; grep -q "output_$t/" config_$t.xml || exit 1; }
for x in a b c d; do mk $x vta_old; done; for x in e f g h i j k l; do mk $x thc_smoke; done
four(){ # $1..$4 tags, rest = common knobs: new clean, old DZ=1, new DZ=0, old clean
  local a=$1 b=$2 c=$3 d=$4; shift 4
  arm vpdzf_$a $N config_vpdzf_$a.xml "$@"; arm vpdzf_$b $O config_vpdzf_$b.xml "$@" HYD_PHYDRO_DZ=1
  arm vpdzf_$c $N config_vpdzf_$c.xml "$@" HYD_PHYDRO_DZ=0; arm vpdzf_$d $O config_vpdzf_$d.xml "$@"; }
four a b c d; four e f g h; four i j k l $F
wait_arms || echo "ARM FAILED"
for s in "a b c d shallow" "e f g h deep" "i j k l deep+pcbz-knobs"; do set -- $s
  cmp_dirs vpdzf_$1 vpdzf_$2 "$5: new clean = old DZ=1"; cmp_dirs vpdzf_$3 vpdzf_$4 "$5: new DZ=0 = old clean"
  want_differ vpdzf_$1 vpdzf_$4 "$5: control new clean vs old clean"; done
echo "wind file missing in: $(grep -l 'transfer file not found' vpdzf_?.log | tr '\n' ' ')"
echo "banner: $(grep -ho ' PHYDRO_DZ=[^ ]*' vpdzf_[abcd].log | tr '\n' ' ')"
