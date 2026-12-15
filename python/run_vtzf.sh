#!/bin/bash
# 2026-12-15 (user: "commit and make it default 1"): HYD_TOP_VEL_BC default 0 -> 1.
# -O0, 1 thread. old = cli/tzn_hyd (8505357, default 0; its arms are run_vtz.sh's tzv_*), new = cli/tzf_hyd (flipped).
#   tzf_a new clean vs tzv_e old with =1   (shallow nm 20) -> identical
#   tzf_b new clean vs tzv_f old with =1   (deep nm 2)     -> identical
#   tzf_c new =0    vs tzv_a old clean     (shallow nm 20) -> identical
#   tzf_d new =0    vs tzv_c old clean     (deep nm 2)     -> identical
#   control tzf_a vs tzv_a (new clean vs old clean, shallow) -> must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in tzf_a tzf_c; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in tzf_b tzf_d; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm tzf_a ../cli/tzf_hyd config_tzf_a.xml
arm tzf_b ../cli/tzf_hyd config_tzf_b.xml
arm tzf_c ../cli/tzf_hyd config_tzf_c.xml HYD_TOP_VEL_BC=0
arm tzf_d ../cli/tzf_hyd config_tzf_d.xml HYD_TOP_VEL_BC=0
wait_arms
cmp_dirs    tzf_a tzv_e "new default vs old with =1 (shallow)"
cmp_dirs    tzf_b tzv_f "new default vs old with =1 (deep)"
cmp_dirs    tzf_c tzv_a "new with =0 vs old default (shallow)"
cmp_dirs    tzf_d tzv_c "new with =0 vs old default (deep)"
want_differ tzf_a tzv_a "control: the flip fires"
