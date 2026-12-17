#!/bin/bash
# 2026-12-17 (user): byte check of HYD_THC_BT default 0 -> 1. -O0, 1 thread.
# new = cli/thbt_new (working tree), old = cli/thcr_new (f264022).
#   tbt_a new clean     vs tbt_b old clean                shallow nm 20 -> identical
#   tbt_c new IC=0      vs tbt_d old IC=0                 deep nm 2     -> identical (no conveyor, no effect)
#   tbt_e new THC_BT=0  vs tbt_f old clean                deep nm 2     -> identical (restores the old branch)
#   tbt_g new clean     vs tbt_h old THC_BT=1             deep nm 2     -> identical (the new default IS the old =1)
#   control tbt_g vs tbt_f                                deep nm 2     -> must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in tbt_a tbt_b; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in tbt_c tbt_d tbt_e tbt_f tbt_g tbt_h; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm tbt_a ../cli/thbt_new_hyd config_tbt_a.xml
arm tbt_b ../cli/thcr_new_hyd config_tbt_b.xml
arm tbt_c ../cli/thbt_new_hyd config_tbt_c.xml HYD_THC_IC=0
arm tbt_d ../cli/thcr_new_hyd config_tbt_d.xml HYD_THC_IC=0
arm tbt_e ../cli/thbt_new_hyd config_tbt_e.xml HYD_THC_BT=0
arm tbt_f ../cli/thcr_new_hyd config_tbt_f.xml
arm tbt_g ../cli/thbt_new_hyd config_tbt_g.xml
arm tbt_h ../cli/thcr_new_hyd config_tbt_h.xml HYD_THC_BT=1
wait_arms
cmp_dirs    tbt_a tbt_b "new default vs old (shallow)"
cmp_dirs    tbt_c tbt_d "no conveyor, new vs old (deep)"
cmp_dirs    tbt_e tbt_f "new HYD_THC_BT=0 vs old default (deep)"
cmp_dirs    tbt_g tbt_h "new default vs old HYD_THC_BT=1 (deep)"
want_differ tbt_g tbt_f "control: new default vs old default (deep)"
grep -h "HYD_THC_BT  conveyor column mean" tbt_g.log tbt_h.log
