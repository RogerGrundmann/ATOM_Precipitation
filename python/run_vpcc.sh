#!/bin/bash
# V=vbzg N=bzg_new K=HYD_VW_BOTTOM_ZG = the bottom zero-gradient knob.
# V=vpcc2 N=pcc2_new = the repeat with the trench-cell repair. V = arm prefix, N = new binary.
# 2026-12-17 (user): byte check of HYD_PROJ_CELL_CORR (default 0). -O0, 1 thread, all arms at once.
# new = cli/pcc_new (HEAD cac6255 + the knob), old = cli/r40_new (cac6255). ATOM_RUN_DIR = the python/ with the data.
#   ${V}_a new vs ${V}_b old            shallow nm 20 -> identical
#   ${V}_c new vs ${V}_d old            deep nm 2     -> identical
#   ${V}_e new =1 vs ${V}_a / ${V}_f new =1 vs ${V}_c  -> must differ (controls)
set -u; V=${V:-vpcc}; N=${N:-pcc_new}; K=${K:-HYD_PROJ_CELL_CORR}; H=$(cd "$(dirname "$0")" && pwd); cd "${ATOM_RUN_DIR:-$H}"; source "$H/verify_lib.sh"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in ${V}_a ${V}_b ${V}_e; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in ${V}_c ${V}_d ${V}_f; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm ${V}_a ../cli/${N}_hyd config_${V}_a.xml
arm ${V}_b ../cli/r40_new_hyd config_${V}_b.xml
arm ${V}_c ../cli/${N}_hyd config_${V}_c.xml
arm ${V}_d ../cli/r40_new_hyd config_${V}_d.xml
arm ${V}_e ../cli/${N}_hyd config_${V}_e.xml $K=1
arm ${V}_f ../cli/${N}_hyd config_${V}_f.xml $K=1
wait_arms
cmp_dirs    ${V}_a ${V}_b "knob off, new vs old (shallow)"
cmp_dirs    ${V}_c ${V}_d "knob off, new vs old (deep)"
want_differ ${V}_e ${V}_a "control: =1 vs =0 (shallow)"
want_differ ${V}_f ${V}_c "control: =1 vs =0 (deep)"
grep -L "transfer file not found" ${V}_?.log | wc -l
