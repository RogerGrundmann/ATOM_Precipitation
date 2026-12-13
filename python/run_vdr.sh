#!/bin/bash
# 2026-12-13 byte check for HYD_THC_IC_DEEP_RETURN. -O0 both sides: cli/vpf_new_hyd = 2e90c0a + HYD_KE_ATTRIB_BOX
# + HYD_POLAR_FILTER_LAT (working tree before this switch), cli/vdr_new_hyd = working tree. 1 thread.
#   dr_old / dr_new      shallow default, nm 20 from scratch                                 -> identical
#   drd_old / drd_new    deep THC_IC=1 SMOOTH=8 DEEP_BOTTOM=1 THC_BT=1, nm 2, switch unset    -> identical
#   drd_0                explicit HYD_THC_IC_DEEP_RETURN=0                                     -> identical
#   drd_1                HYD_THC_IC_DEEP_RETURN=1                                              -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in dr_old dr_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in drd_old drd_new drd_0 drd_1; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17 HYD_THC_IC_DEEP_BOTTOM=1 HYD_THC_BT=1"
arm dr_old  ../cli/vpf_new_hyd config_dr_old.xml
arm dr_new  ../cli/vdr_new_hyd config_dr_new.xml
arm drd_old ../cli/vpf_new_hyd config_drd_old.xml $D
arm drd_new ../cli/vdr_new_hyd config_drd_new.xml $D
arm drd_0   ../cli/vdr_new_hyd config_drd_0.xml   $D HYD_THC_IC_DEEP_RETURN=0
arm drd_1   ../cli/vdr_new_hyd config_drd_1.xml   $D HYD_THC_IC_DEEP_RETURN=1
wait_arms
cmp_dirs    dr_old  dr_new  "shallow default, old vs new"
cmp_dirs    drd_old drd_new "deep, switch unset: old vs new"
cmp_dirs    drd_old drd_0   "explicit HYD_THC_IC_DEEP_RETURN=0"
want_differ drd_new drd_1   "control: HYD_THC_IC_DEEP_RETURN=1 fires"
