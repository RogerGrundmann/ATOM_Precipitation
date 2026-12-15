#!/bin/bash
# 2026-12-15: byte check of HYD_KE_JET_DIAG (print-only). -O0, 1 thread. old = cli/tsf_hyd (= code of c99d374), new = cli/kej_hyd.
#   kjv_a new clean vs kjv_b old clean (shallow nm 20); kjv_c new HYD_KE_JET_DIAG=1 + THC_IC vs kjv_d old THC_IC (deep nm 2)
#   -> both identical: the diagnostic must not change any output file even when on.
#   control kjv_e new THC_IC=1 HYD_THC_NO_SETUP_FILTER=1 vs kjv_d -> must differ (the check can see a change).
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in kjv_a kjv_b; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in kjv_c kjv_d kjv_e; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm kjv_a ../cli/kej_hyd config_kjv_a.xml
arm kjv_b ../cli/tsf_hyd config_kjv_b.xml
arm kjv_c ../cli/kej_hyd config_kjv_c.xml HYD_THC_IC=1 HYD_KE_JET_DIAG=1
arm kjv_d ../cli/tsf_hyd config_kjv_d.xml HYD_THC_IC=1
arm kjv_e ../cli/kej_hyd config_kjv_e.xml HYD_THC_IC=1 HYD_THC_NO_SETUP_FILTER=1
wait_arms
cmp_dirs    kjv_a kjv_b "new default vs old (shallow)"
cmp_dirs    kjv_c kjv_d "new with KE_JET_DIAG on vs old (deep, conveyor)"
want_differ kjv_e kjv_d "control"
grep -c "KE JET" kjv_c.log
