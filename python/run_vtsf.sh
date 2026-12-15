#!/bin/bash
# 2026-12-15 (user: "reopen it and run the filter test"): byte check of HYD_THC_NO_SETUP_FILTER (default 0).
# -O0, 1 thread. old = cli/tvd_hyd (d23905d = code of HEAD 737fcd4), new = cli/tsf_hyd.
#   tsv_a new clean vs tsv_b old clean                        (shallow nm 20)          -> identical
#   tsv_c new THC_IC=1 vs tsv_d old THC_IC=1                  (deep nm 2)              -> identical
#   control tsv_e new THC_IC=1 + NO_SETUP_FILTER=1 vs tsv_d   (deep nm 2)              -> must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in tsv_a tsv_b; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in tsv_c tsv_d tsv_e; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm tsv_a ../cli/tsf_hyd config_tsv_a.xml
arm tsv_b ../cli/tvd_hyd config_tsv_b.xml
arm tsv_c ../cli/tsf_hyd config_tsv_c.xml HYD_THC_IC=1
arm tsv_d ../cli/tvd_hyd config_tsv_d.xml HYD_THC_IC=1
arm tsv_e ../cli/tsf_hyd config_tsv_e.xml HYD_THC_IC=1 HYD_THC_NO_SETUP_FILTER=1
wait_arms
cmp_dirs    tsv_a tsv_b "new default vs old (shallow)"
cmp_dirs    tsv_c tsv_d "new default vs old, conveyor IC (deep)"
want_differ tsv_e tsv_d "control: the knob fires (deep)"
