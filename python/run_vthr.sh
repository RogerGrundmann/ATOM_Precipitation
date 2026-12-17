#!/bin/bash
# 2026-12-17 (user: "bring my THC initial conditions back and put the new THC conditions behind a knob"): byte check of
# HYD_THC_IC default 0 -> 1 running the restored box routines, the analytic conveyor behind HYD_THC_ANALYTIC=1.
# -O0, 1 thread. new = cli/thcr_new (working tree), head = cli/thcr_head (7a346a3), box = cli/thcr_box (f3c191a = a84de98^).
#   thr_a new clean   vs thr_b head clean                          shallow nm 20   -> identical (conveyor is deep-only)
#   thr_c new IC=0    vs thr_d head clean                          deep nm 2       -> identical
#   thr_e new IC=1 ANALYTIC=1 vs thr_f head IC=1                   deep nm 2       -> identical
#   control thr_g new clean vs thr_d                               deep nm 2       -> must differ (the flip fires)
#   box     thr_g new clean vs thr_h box IC=1: the HYD_THC_IC print line must be identical (files differ: later fixes)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in thr_a thr_b; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in thr_c thr_d thr_e thr_f thr_g thr_h; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm thr_a ../cli/thcr_new_hyd  config_thr_a.xml
arm thr_b ../cli/thcr_head_hyd config_thr_b.xml
arm thr_c ../cli/thcr_new_hyd  config_thr_c.xml HYD_THC_IC=0
arm thr_d ../cli/thcr_head_hyd config_thr_d.xml
arm thr_e ../cli/thcr_new_hyd  config_thr_e.xml HYD_THC_IC=1 HYD_THC_ANALYTIC=1
arm thr_f ../cli/thcr_head_hyd config_thr_f.xml HYD_THC_IC=1
arm thr_g ../cli/thcr_new_hyd  config_thr_g.xml
arm thr_h ../cli/thcr_box_hyd  config_thr_h.xml HYD_THC_IC=1 HYD_BATHY_FILTER_FIX=1 HYD_CONV_ADJ=1 HYD_DAMP_T_MASS=1
wait_arms
cmp_dirs    thr_a thr_b "new default vs head (shallow)"
cmp_dirs    thr_c thr_d "new HYD_THC_IC=0 vs head default (deep)"
cmp_dirs    thr_e thr_f "new HYD_THC_ANALYTIC=1 vs head HYD_THC_IC=1 (deep)"
want_differ thr_g thr_d "control: new default differs from head default (deep)"
A=$(grep "ThermoHalineConveyorBelt v/w added" thr_g.log); B=$(grep "ThermoHalineConveyorBelt v/w added" thr_h.log)
echo "new: $A"; echo "box: $B"
[ -n "$A" ] && [ "$A" = "$B" ] && echo "box routines new vs a84de98^: PASS" || echo "box routines new vs a84de98^: FAIL"
