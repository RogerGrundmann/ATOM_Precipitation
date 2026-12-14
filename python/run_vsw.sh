#!/bin/bash
# 2026-12-14 the four new switches, all default off: HYD_IC_STORE, HYD_BT_SPLIT_STRENGTH (1.0), HYD_BT_SPLIT_WEIGHTED,
# HYD_THC_WIDTH_MIN. -O0, 1 thread. old = cli/rfn3_hyd (= the committed a84de98/fa7ae9a code), new = cli/sw_hyd (working tree).
#   swv_a/b shallow nm 20 and swv_c/d deep nm 2: identical except the banner
#   control swv_e new with HYD_THC_IC=1 + all four switches set vs swv_f old HYD_THC_IC=1 (deep nm 2): must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in swv_a swv_b; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in swv_c swv_d swv_e swv_f; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm swv_a ../cli/sw_hyd config_swv_a.xml
arm swv_b ../cli/rfn3_hyd config_swv_b.xml
arm swv_c ../cli/sw_hyd config_swv_c.xml
arm swv_d ../cli/rfn3_hyd config_swv_d.xml
arm swv_e ../cli/sw_hyd config_swv_e.xml HYD_THC_IC=1 HYD_IC_STORE=1 HYD_BT_SPLIT_STRENGTH=0.5 HYD_BT_SPLIT_WEIGHTED=1 HYD_THC_WIDTH_MIN=300
arm swv_f ../cli/rfn3_hyd config_swv_f.xml HYD_THC_IC=1
wait_arms
cmp_dirs    swv_a swv_b "new vs old default (shallow)"
cmp_dirs    swv_c swv_d "new vs old default (deep, no THC IC)"
want_differ swv_e swv_f "control: the four switches set"
grep -E "HYD_IC_STORE|BT_SPLIT|WIDTH_MIN" swv_e.log | head -5
