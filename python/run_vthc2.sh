#!/bin/bash
# 2026-12-14 the refined conveyor-belt IC as a whole: ThermoHalineConveyorBelt.h and its design grid removed; HYD_THC_EQ, _DEEP, _WBC, _ARCTIC, _ITF (default 1.0).
# -O0, 1 thread. old = cli/bdt_new_hyd (= f3c191a, the biharmonic commit), new = cli/rfn3_hyd (working tree, final: sort fix, Indian AABW 300 km, EUC total, HYD_THC_IC_DUMP).
# HYD_THC_IC defaults to 0, so the shipped branch must not move:
#   dp_a new clean vs dp_b old clean (shallow nm 20); dp_c new clean vs dp_d old clean (deep nm 2) -> identical except banner
#   control: dp_e new HYD_THC_IC=1 vs dp_f old HYD_THC_IC=1 (deep nm 2) must differ; dp_e's log prints each current's max speed
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in rfw_a rfw_b; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in rfw_c rfw_d rfw_e rfw_f; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm rfw_a ../cli/rfn3_hyd config_rfw_a.xml
arm rfw_b ../cli/bdt_new_hyd config_rfw_b.xml
arm rfw_c ../cli/rfn3_hyd config_rfw_c.xml
arm rfw_d ../cli/bdt_new_hyd config_rfw_d.xml
arm rfw_e ../cli/rfn3_hyd config_rfw_e.xml HYD_THC_IC=1
arm rfw_f ../cli/bdt_new_hyd config_rfw_f.xml HYD_THC_IC=1
wait_arms
cmp_dirs    rfw_a rfw_b "new vs old default (shallow)"
cmp_dirs    rfw_c rfw_d "new vs old default (deep, no THC IC)"
want_differ rfw_e rfw_f "control: THC IC now carries the the analytic conveyor-belt IC"
grep -E "HYD_THC_" rfw_e.log
