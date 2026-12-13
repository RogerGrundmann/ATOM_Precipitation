#!/bin/bash
# 2026-12-13 flip HYD_BATHY_FILTER_FIX 0 -> 1, both directions. -O0: cli/vcq_new_hyd = 84badc7 (default 0),
# cli/vbf_new_hyd = working tree (default 1). 1 thread.
#   bf_a  new clean           vs bf_b  old with HYD_BATHY_FILTER_FIX=1   (shallow nm 20)  -> identical except banner
#   bf_c  new with =0         vs bf_d  old clean                         (shallow nm 20)  -> identical except banner
#   bf_e  deep new clean      vs bf_f  deep old with =1                  (deep nm 2)      -> identical except banner
#   control: bf_a vs bf_d must differ
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in bf_a bf_b bf_c bf_d; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in bf_e bf_f; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm bf_a ../cli/vbf_new_hyd config_bf_a.xml
arm bf_b ../cli/vcq_new_hyd config_bf_b.xml HYD_BATHY_FILTER_FIX=1
arm bf_c ../cli/vbf_new_hyd config_bf_c.xml HYD_BATHY_FILTER_FIX=0
arm bf_d ../cli/vcq_new_hyd config_bf_d.xml
arm bf_e ../cli/vbf_new_hyd config_bf_e.xml HYD_A_H_BIHARM=3.3e17
arm bf_f ../cli/vcq_new_hyd config_bf_f.xml HYD_A_H_BIHARM=3.3e17 HYD_BATHY_FILTER_FIX=1
wait_arms
cmp_dirs    bf_a bf_b "new default vs old with =1 (shallow)"
cmp_dirs    bf_c bf_d "new with =0 vs old default (shallow)"
cmp_dirs    bf_e bf_f "new default vs old with =1 (deep)"
want_differ bf_a bf_d "control: the flip changes the default"
