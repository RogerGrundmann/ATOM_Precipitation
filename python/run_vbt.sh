#!/bin/bash
# 2026-12-12 byte check for HYD_THC_BT. -O0 both sides: cli/vbt_old_hyd = eb0d6ef,
# cli/vbt_new_hyd = working tree. 1 thread.
#   bt_old / bt_new      shallow default, nm 20 from scratch                                         -> identical
#   btd_old / btd_new    deep, HYD_THC_IC=1 SMOOTH=8, BIHARM 3.3e17, nm 2 (new switches unset)        -> identical
#   btd_ke               as btd_new with HYD_KE_ATTRIB=1 (print-only)                                -> identical to btd_old
#   btd_tw               as btd_new with PHYDRO_SALT=1 BAROCLINIC_PGF=1 THC_TW=1                      -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in bt_old bt_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in btd_old btd_new btd_ke btd_tw; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17"
arm bt_old  ../cli/vbt_old_hyd config_bt_old.xml
arm bt_new  ../cli/vbt_new_hyd config_bt_new.xml
arm btd_old ../cli/vbt_old_hyd config_btd_old.xml $D
arm btd_new ../cli/vbt_new_hyd config_btd_new.xml $D
arm btd_ke  ../cli/vbt_new_hyd config_btd_ke.xml  $D HYD_THC_BT=0
arm btd_tw  ../cli/vbt_new_hyd config_btd_tw.xml  $D HYD_THC_BT=1
wait_arms
cmp_dirs    bt_old  bt_new  "shallow default, old vs new"
cmp_dirs    btd_old btd_new "deep THC_IC=1 SMOOTH=8, new switches unset: old vs new"
cmp_dirs    btd_old btd_ke  "explicit HYD_THC_BT=0"
want_differ btd_new btd_tw  "control: HYD_THC_BT=1 fires"

