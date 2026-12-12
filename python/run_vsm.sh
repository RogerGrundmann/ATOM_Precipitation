#!/bin/bash
# 2026-12-12 byte check for HYD_THC_IC_SMOOTH (and the restructure of applyThermohalineIC: the change is now formed
# on the design grid before the mapping). -O0 both sides: cli/vsm_old_hyd = 7ac5fcd, cli/vsm_new_hyd = working tree.
#   sm_old / sm_new      shallow default, nm 20 from scratch                       -> identical
#   smd_old / smd_new    deep, HYD_THC_IC=1, HYD_A_H_BIHARM=3.3e17, nm 2           -> identical (smoothing 0 = old code)
#   smd_s8               deep, as smd_new with HYD_THC_IC_SMOOTH=8                  -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in sm_old sm_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in smd_old smd_new smd_s8; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
arm sm_old  ../cli/vsm_old_hyd config_sm_old.xml
arm sm_new  ../cli/vsm_new_hyd config_sm_new.xml
arm smd_old ../cli/vsm_old_hyd config_smd_old.xml HYD_THC_IC=1 HYD_A_H_BIHARM=3.3e17
arm smd_new ../cli/vsm_new_hyd config_smd_new.xml HYD_THC_IC=1 HYD_A_H_BIHARM=3.3e17
arm smd_s8  ../cli/vsm_new_hyd config_smd_s8.xml  HYD_THC_IC=1 HYD_A_H_BIHARM=3.3e17 HYD_THC_IC_SMOOTH=8
wait_arms
cmp_dirs    sm_old  sm_new  "shallow default, old vs new"
cmp_dirs    smd_old smd_new "deep THC_IC=1, smoothing 0: old vs new"
want_differ smd_new smd_s8  "control: smoothing 8 fires"
