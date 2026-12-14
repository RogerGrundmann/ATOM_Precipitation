#!/bin/bash
# 2026-12-14 (user: "before you make long runs find if the THC initial condition do not decay"). Deep, 50 from scratch,
# panorama + checkpoint every 5, wind seeded and guarded, cli/hyd_ics (HYD_IC_STORE in it), 6 threads each.
#   dk_0  HYD_THC_IC=1 HYD_THC_BT=1      dk_s  + HYD_IC_STORE=1      dk_sp  + HYD_IC_STORE=1 HYD_POLAR_FILTER_LAT=89
# Measured: the draft's regional speeds per snapshot (thc3d_ic_add.py sampling) and HYD_KE_ATTRIB per stage.
set -u; cd "$(dirname "$0")"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in dk_0 dk_s dk_sp; do [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp $W output_$t/; done
echo "start $(date +%H:%M:%S) hyd_ics $(md5sum < ../cli/hyd_ics | cut -c1-8)"
B="HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1"
r(){ t=$1; shift; env OMP_NUM_THREADS=6 $B "$@" ../cli/hyd_ics config_$t.xml > $t.log 2>&1; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) wind-missing $(grep -c 'transfer file not found' $t.log) $(date +%H:%M:%S)"; }
r dk_0 & r dk_s HYD_IC_STORE=1 & r dk_sp HYD_IC_STORE=1 HYD_POLAR_FILTER_LAT=89 & wait
touch DK_DONE
