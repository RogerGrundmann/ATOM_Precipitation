#!/bin/bash
# 2026-12-12 byte check for HYD_DAMP_T_VERT_STRENGTH. -O0 both sides: cli/vdvs_old_hyd = c8f8ed7, cli/vdvs_new_hyd = working tree.
# 1 thread, shallow default, nm 20 from scratch.
#   vs_old old clean | vs_new new clean | vs_one new =1.0 explicit | vs_half new =0.5 (control: must differ)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in vs_old vs_new vs_one vs_half; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
arm vs_old  ../cli/vdvs_old_hyd config_vs_old.xml
arm vs_new  ../cli/vdvs_new_hyd config_vs_new.xml
arm vs_one  ../cli/vdvs_new_hyd config_vs_one.xml  HYD_DAMP_T_VERT_STRENGTH=1.0
arm vs_half ../cli/vdvs_new_hyd config_vs_half.xml HYD_DAMP_T_VERT_STRENGTH=0.5
wait_arms
cmp_dirs    vs_old vs_new  "off branch, old vs new"
cmp_dirs    vs_new vs_one  "explicit 1.0 = default"
want_differ vs_new vs_half "control: 0.5 fires"
