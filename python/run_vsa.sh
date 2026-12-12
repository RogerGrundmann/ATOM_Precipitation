#!/bin/bash
# 2026-12-12 byte check for HYD_THC_IC_SALT. -O0 both sides: cli/vsa_old_hyd = e1b05c1, cli/vsa_new_hyd = working tree.
#   sa_old / sa_new     shallow default, nm 20 from scratch                                   -> identical
#   sad_old / sad_new   deep, HYD_THC_IC=1 SMOOTH=8, BIHARM 3.3e17, nm 2 (salinity switch 0)   -> identical
#   sad_s3              as sad_new with HYD_THC_IC_SALT=0.3                                    -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in sa_old sa_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in sad_old sad_new sad_s3; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17"
arm sa_old  ../cli/vsa_old_hyd config_sa_old.xml
arm sa_new  ../cli/vsa_new_hyd config_sa_new.xml
arm sad_old ../cli/vsa_old_hyd config_sad_old.xml $D
arm sad_new ../cli/vsa_new_hyd config_sad_new.xml $D
arm sad_s3  ../cli/vsa_new_hyd config_sad_s3.xml  $D HYD_THC_IC_SALT=0.3
wait_arms
cmp_dirs    sa_old  sa_new  "shallow default, old vs new"
cmp_dirs    sad_old sad_new "deep THC_IC=1 SMOOTH=8, salinity switch 0: old vs new"
want_differ sad_new sad_s3  "control: HYD_THC_IC_SALT=0.3 fires"
