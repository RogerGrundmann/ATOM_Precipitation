#!/bin/bash
# 2026-12-14 (user: "turn on both shallow-ocean switches"): HYD_CONV_ADJ and HYD_DAMP_T_MASS default 0 -> 1.
# -O0, 1 thread. old = cli/sw_hyd (5f7578e), new = cli/fl_hyd (flipped).
#   flv_a new clean       vs flv_b old with both = 1    (shallow nm 20)  -> identical
#   flv_c new with both 0 vs flv_d old clean            (shallow nm 20)  -> identical
#   flv_g new clean       vs flv_h old with both = 1    (deep nm 2)      -> identical
#   control flv_e new clean vs flv_f old clean          (shallow nm 20)  -> must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in flv_a flv_b flv_c flv_d flv_e flv_f; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in flv_g flv_h; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm flv_a ../cli/fl_hyd config_flv_a.xml
arm flv_b ../cli/sw_hyd config_flv_b.xml HYD_CONV_ADJ=1 HYD_DAMP_T_MASS=1
arm flv_c ../cli/fl_hyd config_flv_c.xml HYD_CONV_ADJ=0 HYD_DAMP_T_MASS=0
arm flv_d ../cli/sw_hyd config_flv_d.xml
arm flv_e ../cli/fl_hyd config_flv_e.xml
arm flv_f ../cli/sw_hyd config_flv_f.xml
arm flv_g ../cli/fl_hyd config_flv_g.xml
arm flv_h ../cli/sw_hyd config_flv_h.xml HYD_CONV_ADJ=1 HYD_DAMP_T_MASS=1
wait_arms
cmp_dirs    flv_a flv_b "new default vs old with both set (shallow)"
cmp_dirs    flv_c flv_d "new with both 0 vs old default (shallow)"
cmp_dirs    flv_g flv_h "new default vs old with both set (deep)"
want_differ flv_e flv_f "control: the flip fires"
