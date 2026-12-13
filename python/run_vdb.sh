#!/bin/bash
# 2026-12-13 byte check for HYD_THC_IC_DEEP_BOTTOM. -O0 both sides: cli/vdb_old_hyd = 21cbf41,
# cli/vdb_new_hyd = working tree. 1 thread.
#   db_old / db_new      shallow default, nm 20 from scratch                                    -> identical
#   dbd_old / dbd_new    deep, HYD_THC_IC=1 SMOOTH=8, BIHARM 3.3e17, nm 2 (new switch unset)    -> identical
#   dbd_off              as dbd_new with explicit HYD_THC_IC_DEEP_BOTTOM=0                      -> identical to dbd_old
#   dbd_on               as dbd_new with HYD_THC_IC_DEEP_BOTTOM=1                               -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in db_old db_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in dbd_old dbd_new dbd_off dbd_on; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17"
arm db_old  ../cli/vdb_old_hyd config_db_old.xml
arm db_new  ../cli/vdb_new_hyd config_db_new.xml
arm dbd_old ../cli/vdb_old_hyd config_dbd_old.xml $D
arm dbd_new ../cli/vdb_new_hyd config_dbd_new.xml $D
arm dbd_off ../cli/vdb_new_hyd config_dbd_off.xml $D HYD_THC_IC_DEEP_BOTTOM=0
arm dbd_on  ../cli/vdb_new_hyd config_dbd_on.xml  $D HYD_THC_IC_DEEP_BOTTOM=1
wait_arms
cmp_dirs    db_old  db_new  "shallow default, old vs new"
cmp_dirs    dbd_old dbd_new "deep THC_IC=1 SMOOTH=8, new switch unset: old vs new"
cmp_dirs    dbd_old dbd_off "explicit HYD_THC_IC_DEEP_BOTTOM=0"
want_differ dbd_new dbd_on  "control: HYD_THC_IC_DEEP_BOTTOM=1 fires"
