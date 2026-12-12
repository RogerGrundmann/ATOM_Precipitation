#!/bin/bash
# 2026-12-12 byte check for the HYD_T_ATTRIB RK4 split (HydTAttrib.h, print-only). -O0 both sides:
# cli/vdvs_new_hyd (= c8f8ed7 + HYD_DAMP_T_VERT_STRENGTH, checked by run_vdvs.sh) against cli/vtas_new_hyd (working tree).
# 1 thread, shallow default, nm 20 from scratch.  ts_old / ts_new clean, ts_on new with HYD_T_ATTRIB=1.
# PASS: old == new == on; the RK4 split rows appear only in ts_on.log.
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in ts_old ts_new ts_on; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
arm ts_old ../cli/vdvs_new_hyd config_ts_old.xml
arm ts_new ../cli/vtas_new_hyd config_ts_new.xml
arm ts_on  ../cli/vtas_new_hyd config_ts_on.xml HYD_T_ATTRIB=1
wait_arms
cmp_dirs ts_old ts_new "off branch, old vs new"
cmp_dirs ts_new ts_on  "probe on vs off (print-only)"
echo "RK4 split rows: ts_on $(grep -c 'RK4: diffusion' ts_on.log)   ts_new $(grep -c 'RK4: diffusion' ts_new.log)"
