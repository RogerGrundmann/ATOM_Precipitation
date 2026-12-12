#!/bin/bash
# 2026-12-12 byte check for HYD_DAMP_T_VERT, HYD_DAMP_T_MASS, HYD_THC_IC (+ restored ThermoHalineConveyorBelt.h).
# -O0 both sides: cli/vdtm_old_hyd = e50fcd8, cli/vdtm_new_hyd = working tree. 1 thread, shallow default, nm 20 from scratch.
#   vd_old old clean | vd_new new clean | vd_thc new HYD_THC_IC=1 (shallow: must be ignored) | vd_vert new HYD_DAMP_T_VERT=0 | vd_mass new HYD_DAMP_T_MASS=1
# PASS: old == new == thc; vert and mass must DIFFER from new (the knobs fire at 20 iterations).
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in vd_old vd_new vd_thc vd_vert vd_mass; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
arm vd_old  ../cli/vdtm_old_hyd config_vd_old.xml
arm vd_new  ../cli/vdtm_new_hyd config_vd_new.xml
arm vd_thc  ../cli/vdtm_new_hyd config_vd_thc.xml  HYD_THC_IC=1
arm vd_vert ../cli/vdtm_new_hyd config_vd_vert.xml HYD_DAMP_T_VERT=0
arm vd_mass ../cli/vdtm_new_hyd config_vd_mass.xml HYD_DAMP_T_MASS=1
wait_arms
cmp_dirs    vd_old vd_new  "off branch, old vs new"
cmp_dirs    vd_new vd_thc  "HYD_THC_IC=1 in shallow mode is ignored"
want_differ vd_new vd_vert "control: HYD_DAMP_T_VERT=0 fires"
want_differ vd_new vd_mass "control: HYD_DAMP_T_MASS=1 fires"
grep -h "THC_IC=1 ignored" vd_thc.log | head -1
