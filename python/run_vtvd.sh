#!/bin/bash
# 2026-12-15 (user: "make the t filter pair the deep-mode default"): HYD_DAMP_T_VERT_STRENGTH default "mode" =
# 0.0333 in deep mode, 1.0 in shallow (HYD_DAMP_T_MASS is default 1 since 0cb07d3).
# -O0, 1 thread. old = cli/tzf_hyd (61a76d5 code = HEAD a56a276; its clean arms are run_vtzf.sh's tzf_a / tzf_b),
# new = cli/tvd_hyd.
#   tvd_a new clean          vs tzf_a old clean               (shallow nm 20) -> identical
#   tvd_b new clean          vs tvd_c old with =0.0333        (deep nm 2)     -> identical
#   tvd_d new with =1.0      vs tzf_b old clean               (deep nm 2)     -> identical
#   control tvd_b vs tzf_b (new clean vs old clean, deep)                     -> must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in tvd_a; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in tvd_b tvd_c tvd_d; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm tvd_a ../cli/tvd_hyd config_tvd_a.xml
arm tvd_b ../cli/tvd_hyd config_tvd_b.xml
arm tvd_c ../cli/tzf_hyd config_tvd_c.xml HYD_DAMP_T_VERT_STRENGTH=0.0333
arm tvd_d ../cli/tvd_hyd config_tvd_d.xml HYD_DAMP_T_VERT_STRENGTH=1.0
wait_arms
cmp_dirs    tvd_a tzf_a "new default vs old default (shallow)"
cmp_dirs    tvd_b tvd_c "new default vs old with 0.0333 (deep)"
cmp_dirs    tvd_d tzf_b "new with 1.0 vs old default (deep)"
want_differ tvd_b tzf_b "control: the flip fires (deep)"
grep -h "DAMP_T_VERT" tvd_a.log tvd_b.log | head -2
