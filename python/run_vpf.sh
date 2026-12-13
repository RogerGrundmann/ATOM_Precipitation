#!/bin/bash
# 2026-12-13 byte check for HYD_POLAR_FILTER_LAT. -O0 both sides: cli/vpf_old_hyd = 2e90c0a + HYD_KE_ATTRIB_BOX
# (working tree before this switch), cli/vpf_new_hyd = working tree. 1 thread.
#   pf_old / pf_new      shallow default, nm 20 from scratch                                   -> identical
#   pfd_old / pfd_new    deep THC_IC=1 SMOOTH=8 DEEP_BOTTOM=1 THC_BT=1, nm 2, switch unset      -> identical
#   pfd_30               explicit HYD_POLAR_FILTER_LAT=30                                       -> identical
#   pfd_60               HYD_POLAR_FILTER_LAT=60                                                -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in pf_old pf_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in pfd_old pfd_new pfd_30 pfd_60; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17 HYD_THC_IC_DEEP_BOTTOM=1 HYD_THC_BT=1"
arm pf_old  ../cli/vpf_old_hyd config_pf_old.xml
arm pf_new  ../cli/vpf_new_hyd config_pf_new.xml
arm pfd_old ../cli/vpf_old_hyd config_pfd_old.xml $D
arm pfd_new ../cli/vpf_new_hyd config_pfd_new.xml $D
arm pfd_30  ../cli/vpf_new_hyd config_pfd_30.xml  $D HYD_POLAR_FILTER_LAT=30
arm pfd_60  ../cli/vpf_new_hyd config_pfd_60.xml  $D HYD_POLAR_FILTER_LAT=60
wait_arms
cmp_dirs    pf_old  pf_new  "shallow default, old vs new"
cmp_dirs    pfd_old pfd_new "deep, switch unset: old vs new"
cmp_dirs    pfd_old pfd_30  "explicit HYD_POLAR_FILTER_LAT=30"
want_differ pfd_new pfd_60  "control: HYD_POLAR_FILTER_LAT=60 fires"
