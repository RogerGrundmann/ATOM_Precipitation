#!/bin/bash
# 2026-12-15 (user: "run the HYD_TOP_VEL_BC byte check"): new knob HYD_TOP_VEL_BC, default 0 = shipped cubic lid value.
# -O0, 1 thread. old = cli/tzo_hyd (HEAD c55aa2f), new = cli/tzn_hyd (HEAD + BC_Hyd.h / Knobs.h diff).
#   tzv_a new clean vs tzv_b old clean                 (shallow nm 20) -> identical
#   tzv_c new clean vs tzv_d old clean                 (deep nm 2)     -> identical
#   control tzv_e new HYD_TOP_VEL_BC=1 vs tzv_b        (shallow nm 20) -> must differ
#   control tzv_f new HYD_TOP_VEL_BC=1 vs tzv_d        (deep nm 2)     -> must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in tzv_a tzv_b tzv_e; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in tzv_c tzv_d tzv_f; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm tzv_a ../cli/tzn_hyd config_tzv_a.xml
arm tzv_b ../cli/tzo_hyd config_tzv_b.xml
arm tzv_c ../cli/tzn_hyd config_tzv_c.xml
arm tzv_d ../cli/tzo_hyd config_tzv_d.xml
arm tzv_e ../cli/tzn_hyd config_tzv_e.xml HYD_TOP_VEL_BC=1
arm tzv_f ../cli/tzn_hyd config_tzv_f.xml HYD_TOP_VEL_BC=1
wait_arms
cmp_dirs    tzv_a tzv_b "new default vs old (shallow)"
cmp_dirs    tzv_c tzv_d "new default vs old (deep)"
want_differ tzv_e tzv_b "control: =1 fires (shallow)"
want_differ tzv_f tzv_d "control: =1 fires (deep)"
