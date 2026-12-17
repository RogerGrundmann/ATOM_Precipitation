#!/bin/bash
# 2026-12-17 (user): byte check of HYD_PROJ_CELL_CORR (default 0). -O0, 1 thread, all arms at once.
# new = cli/pcc_new (HEAD cac6255 + the knob), old = cli/r40_new (cac6255). ATOM_RUN_DIR = the python/ with the data.
#   vpcc_a new vs vpcc_b old            shallow nm 20 -> identical
#   vpcc_c new vs vpcc_d old            deep nm 2     -> identical
#   vpcc_e new =1 vs vpcc_a / vpcc_f new =1 vs vpcc_c  -> must differ (controls)
set -u; H=$(cd "$(dirname "$0")" && pwd); cd "${ATOM_RUN_DIR:-$H}"; source "$H/verify_lib.sh"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in vpcc_a vpcc_b vpcc_e; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in vpcc_c vpcc_d vpcc_f; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm vpcc_a ../cli/pcc_new_hyd config_vpcc_a.xml
arm vpcc_b ../cli/r40_new_hyd config_vpcc_b.xml
arm vpcc_c ../cli/pcc_new_hyd config_vpcc_c.xml
arm vpcc_d ../cli/r40_new_hyd config_vpcc_d.xml
arm vpcc_e ../cli/pcc_new_hyd config_vpcc_e.xml HYD_PROJ_CELL_CORR=1
arm vpcc_f ../cli/pcc_new_hyd config_vpcc_f.xml HYD_PROJ_CELL_CORR=1
wait_arms
cmp_dirs    vpcc_a vpcc_b "knob off, new vs old (shallow)"
cmp_dirs    vpcc_c vpcc_d "knob off, new vs old (deep)"
want_differ vpcc_e vpcc_a "control: =1 vs =0 (shallow)"
want_differ vpcc_f vpcc_c "control: =1 vs =0 (deep)"
grep -L "transfer file not found" vpcc_?.log | wc -l
