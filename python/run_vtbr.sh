#!/bin/bash
# 2026-12-17 (user): byte check of the HYD_THC_BT restart fix (target = restored column mean in the conveyor columns).
# -O0, 1 thread. new = cli/thbr_new (working tree), old = cli/thbt_new (21d99cc).
# Restart arms resume from the 2-iteration deep checkpoints of run_vtbt.sh (tbt_g: conveyor, tbt_c: HYD_THC_IC=0), nm 2.
#   tbr_a new vs tbr_b old, shallow fresh nm 20                         -> identical
#   tbr_c new vs tbr_d old, deep fresh nm 2                             -> identical
#   tbr_e new vs tbr_f old, deep restart, HYD_THC_IC=0                  -> identical
#   tbr_g new vs tbr_h old, deep restart, conveyor, HYD_THC_BT=0        -> identical
#   control tbr_i new vs tbr_j old, deep restart, conveyor, default     -> must differ (the fix fires)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in tbr_a tbr_b; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in tbr_c tbr_d; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
for t in tbr_e tbr_f tbr_g tbr_h tbr_i tbr_j; do mkdir output_$t || exit 1; cp $W output_$t/
  case $t in tbr_e|tbr_f) cp output_tbt_c/hyd_restart_0Ma_2.bin output_$t/;; *) cp output_tbt_g/hyd_restart_0Ma_2.bin output_$t/;; esac
  sed -e "s#output_thc_smoke/#output_$t/#" -e "s#<restart_from_iter>-1<#<restart_from_iter>2<#" config_thc_smoke.xml > config_$t.xml
  grep -q "<restart_from_iter>2<" config_$t.xml || { echo "restart not set in $t"; exit 1; }; done
arm tbr_a ../cli/thbr_new_hyd config_tbr_a.xml
arm tbr_b ../cli/thbt_new_hyd config_tbr_b.xml
arm tbr_c ../cli/thbr_new_hyd config_tbr_c.xml
arm tbr_d ../cli/thbt_new_hyd config_tbr_d.xml
arm tbr_e ../cli/thbr_new_hyd config_tbr_e.xml HYD_THC_IC=0
arm tbr_f ../cli/thbt_new_hyd config_tbr_f.xml HYD_THC_IC=0
arm tbr_g ../cli/thbr_new_hyd config_tbr_g.xml HYD_THC_BT=0
arm tbr_h ../cli/thbt_new_hyd config_tbr_h.xml HYD_THC_BT=0
arm tbr_i ../cli/thbr_new_hyd config_tbr_i.xml
arm tbr_j ../cli/thbt_new_hyd config_tbr_j.xml
wait_arms
cmp_dirs    tbr_a tbr_b "fresh shallow, new vs old"
cmp_dirs    tbr_c tbr_d "fresh deep, new vs old"
cmp_dirs    tbr_e tbr_f "restart, no conveyor, new vs old"
cmp_dirs    tbr_g tbr_h "restart, conveyor, HYD_THC_BT=0, new vs old"
want_differ tbr_i tbr_j "control: restart, conveyor, default, new vs old"
grep -h "HYD_THC_BT  restart" tbr_i.log
grep -h "load\|restart" tbr_i.log | grep -iv "warn" | head -5
