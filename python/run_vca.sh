#!/bin/bash
# 2026-12-13 byte check for HYD_BATHY_FILTER_FIX and HYD_CONV_ADJ (both default 0). -O0 both sides:
# cli/vca_old_hyd = b4d5aee, cli/vca_new_hyd = working tree. 1 thread.
#   ca_old / ca_new        shallow default, nm 20 from scratch                        -> identical
#   cad_old / cad_new      deep (BIHARM 3.3e17), nm 2, switches unset                 -> identical
#   cad_0                  explicit HYD_BATHY_FILTER_FIX=0 HYD_CONV_ADJ=0             -> identical
#   cad_bf / cad_ca        HYD_BATHY_FILTER_FIX=1 / HYD_CONV_ADJ=1                    -> each must differ (controls)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in ca_old ca_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in cad_old cad_new cad_0 cad_bf cad_ca; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_A_H_BIHARM=3.3e17"
arm ca_old  ../cli/vca_old_hyd config_ca_old.xml
arm ca_new  ../cli/vca_new_hyd config_ca_new.xml
arm cad_old ../cli/vca_old_hyd config_cad_old.xml $D
arm cad_new ../cli/vca_new_hyd config_cad_new.xml $D
arm cad_0   ../cli/vca_new_hyd config_cad_0.xml   $D HYD_BATHY_FILTER_FIX=0 HYD_CONV_ADJ=0
arm cad_bf  ../cli/vca_new_hyd config_cad_bf.xml  $D HYD_BATHY_FILTER_FIX=1
arm cad_ca  ../cli/vca_new_hyd config_cad_ca.xml  $D HYD_CONV_ADJ=1
wait_arms
cmp_dirs    ca_old  ca_new  "shallow default, old vs new"
cmp_dirs    cad_old cad_new "deep, switches unset: old vs new"
cmp_dirs    cad_old cad_0   "explicit HYD_BATHY_FILTER_FIX=0 HYD_CONV_ADJ=0"
want_differ cad_new cad_bf  "control: HYD_BATHY_FILTER_FIX=1 fires"
want_differ cad_new cad_ca  "control: HYD_CONV_ADJ=1 fires"
