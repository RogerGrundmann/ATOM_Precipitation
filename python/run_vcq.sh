#!/bin/bash
# 2026-12-13 byte check for HYD_CONV_ADJ_QMAX. -O0 both sides: cli/vcq_old_hyd = 158fadc, cli/vcq_new_hyd = working
# tree. 1 thread.
#   cq_old / cq_new      shallow default, nm 20 from scratch                                           -> identical
#   cqd_old / cqd_new    deep (BIHARM 3.3e17, BATHY_FILTER_FIX=1, CONV_ADJ=2), nm 2, QMAX unset          -> identical
#   cqd_0                explicit HYD_CONV_ADJ_QMAX=0                                                    -> identical
#   cqd_300              HYD_CONV_ADJ_QMAX=300                                                           -> must differ (control)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in cq_old cq_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in cqd_old cqd_new cqd_0 cqd_300; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_A_H_BIHARM=3.3e17 HYD_BATHY_FILTER_FIX=1 HYD_CONV_ADJ=2"
arm cq_old  ../cli/vcq_old_hyd config_cq_old.xml
arm cq_new  ../cli/vcq_new_hyd config_cq_new.xml
arm cqd_old ../cli/vcq_old_hyd config_cqd_old.xml $D
arm cqd_new ../cli/vcq_new_hyd config_cqd_new.xml $D
arm cqd_0   ../cli/vcq_new_hyd config_cqd_0.xml   $D HYD_CONV_ADJ_QMAX=0
arm cqd_300 ../cli/vcq_new_hyd config_cqd_300.xml $D HYD_CONV_ADJ_QMAX=300
wait_arms
cmp_dirs    cq_old  cq_new  "shallow default, old vs new"
cmp_dirs    cqd_old cqd_new "deep CONV_ADJ=2, QMAX unset: old vs new"
cmp_dirs    cqd_old cqd_0   "explicit HYD_CONV_ADJ_QMAX=0"
want_differ cqd_new cqd_300 "control: HYD_CONV_ADJ_QMAX=300 fires"
