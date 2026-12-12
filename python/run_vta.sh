#!/bin/bash
# 2026-12-12 byte check for HYD_T_ATTRIB (print-only probe). -O0 both sides (build_o0.sh HEAD vta_old / WORKTREE vta_new),
# 1 thread, shallow default config, nm 20 from scratch, checkpoint 10.
#   vta_old  old binary clean      vta_new  new binary clean      vta_on  new binary HYD_T_ATTRIB=1
# PASS: old == new (off branch), new == on (the probe writes nothing), and vta_on.log carries the [T ATTRIB] table.
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in vta_old vta_new vta_on; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed -e "s#output_s0_shal/#output_$t/#" -e 's#<nm>300</nm>#<nm>20</nm>#' -e 's#<checkpoint>100</checkpoint>#<checkpoint>10</checkpoint>#' \
      -e 's#<panorama_print>100</panorama_print>#<panorama_print>20</panorama_print>#' -e 's#<checkpoint_save_iter>300<#<checkpoint_save_iter>20<#' \
      config_s0_shal.xml > config_$t.xml
done
arm vta_old ../cli/vta_old_hyd config_vta_old.xml
arm vta_new ../cli/vta_new_hyd config_vta_new.xml
arm vta_on  ../cli/vta_new_hyd config_vta_on.xml HYD_T_ATTRIB=1
wait_arms
cmp_dirs vta_old vta_new "off branch, old vs new"
cmp_dirs vta_new vta_on  "probe on vs off (print-only)"
echo "T ATTRIB tables in vta_on.log: $(grep -c '\[T ATTRIB\] iter' vta_on.log)   in vta_new.log: $(grep -c '\[T ATTRIB\] iter' vta_new.log)"
