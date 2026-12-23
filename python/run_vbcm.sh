#!/bin/bash
# 2026-12-23 (user, THC-DECAY): byte check of HYD_BCL_COAST_MEAN (default 0) and of the taper moved into HydBclMean.h. -O0, 1 thread.
# old = 834fc65, new = + knob. a/b shallow nm 4 (checkpoint 2), c/d deep nm 2, e/f deep + pcbz knobs, g/h shallow + density pair: new = old.
# i deep pcbz knobs + coast mean 1 vs e, j shallow pair + coast mean 1 vs g: must differ. nm 4 not 20: the loop repeats every 2 iterations.
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp; Q="HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0"
F="$Q HYD_PROJ_CELL_CORR=1 HYD_VW_BOTTOM_ZG=1 HYD_SEAM_WATER_AVG=1 HYD_SAL_SURF_FADE=500"; N=../cli/bcm_new_hyd; O=../cli/bcm_old_hyd
[ -s $W ] && [ -x $N ] && [ -x $O ] || { echo "missing input"; exit 1; }
for t in a b c d e f g h i j; do for f in output_vbcm_$t config_vbcm_$t.xml vbcm_$t.log; do [ -e $f ] && { echo "$f exists"; exit 1; }; done; done
mk(){ t=vbcm_$1; mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_$2/#output_$t/#" config_$2.xml > config_$t.xml
  [ $2 = vta_old ] && sed -i -E 's#<nm>20<#<nm>4<#; s#<checkpoint>10<#<checkpoint>2<#; s#<panorama_print>20<#<panorama_print>4<#; s#<checkpoint_save_iter>20<#<checkpoint_save_iter>4<#' config_$t.xml
  grep -q "output_$t/" config_$t.xml || exit 1; }
for x in a b g h j; do mk $x vta_old; done; for x in c d e f i; do mk $x thc_smoke; done
arm vbcm_a $N config_vbcm_a.xml; arm vbcm_b $O config_vbcm_b.xml; arm vbcm_c $N config_vbcm_c.xml; arm vbcm_d $O config_vbcm_d.xml
arm vbcm_e $N config_vbcm_e.xml $F; arm vbcm_f $O config_vbcm_f.xml $F; arm vbcm_g $N config_vbcm_g.xml $Q; arm vbcm_h $O config_vbcm_h.xml $Q
arm vbcm_i $N config_vbcm_i.xml $F HYD_BCL_COAST_MEAN=1; arm vbcm_j $N config_vbcm_j.xml $Q HYD_BCL_COAST_MEAN=1
wait_arms || echo "ARM FAIL"
cmp_dirs vbcm_a vbcm_b "shallow defaults"; cmp_dirs vbcm_c vbcm_d "deep defaults"; cmp_dirs vbcm_e vbcm_f "deep pcbz knobs"; cmp_dirs vbcm_g vbcm_h "shallow density pair"
want_differ vbcm_i vbcm_e "control deep coast mean 1"; want_differ vbcm_j vbcm_g "control shallow coast mean 1"
echo "wind file missing in: $(grep -l 'transfer file not found' vbcm_?.log | tr '\n' ' ')"
