#!/bin/bash
# 2026-12-12 byte check for HYD_THC_IC_SALT + HYD_THC_TW + HYD_KE_ATTRIB. -O0 both sides: cli/vsa_old_hyd = e1b05c1,
# cli/vka_new_hyd = working tree. 1 thread.
#   ka_old / ka_new      shallow default, nm 20 from scratch                                         -> identical
#   kad_old / kad_new    deep, HYD_THC_IC=1 SMOOTH=8, BIHARM 3.3e17, nm 2 (new switches unset)        -> identical
#   kad_ke               as kad_new with HYD_KE_ATTRIB=1 (print-only)                                -> identical to kad_old
#   kad_tw               as kad_new with PHYDRO_SALT=1 BAROCLINIC_PGF=1 THC_TW=1                      -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in ka_old ka_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in kad_old kad_new kad_ke kad_tw; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17"
arm ka_old  ../cli/vsa_old_hyd config_ka_old.xml
arm ka_new  ../cli/vka_new_hyd config_ka_new.xml
arm kad_old ../cli/vsa_old_hyd config_kad_old.xml $D
arm kad_new ../cli/vka_new_hyd config_kad_new.xml $D
arm kad_ke  ../cli/vka_new_hyd config_kad_ke.xml  $D HYD_KE_ATTRIB=1
arm kad_tw  ../cli/vka_new_hyd config_kad_tw.xml  $D HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_TW=1
wait_arms
cmp_dirs    ka_old  ka_new  "shallow default, old vs new"
cmp_dirs    kad_old kad_new "deep THC_IC=1 SMOOTH=8, new switches unset: old vs new"
cmp_dirs    kad_old kad_ke  "HYD_KE_ATTRIB=1 is print-only"
want_differ kad_new kad_tw  "control: HYD_THC_TW=1 fires"
grep -c "KE ATTRIB" kad_ke.log 2>/dev/null || grep -rlc "KE ATTRIB" output_kad_ke 2>/dev/null | head -1
