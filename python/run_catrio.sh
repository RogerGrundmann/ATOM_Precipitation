#!/bin/bash
# 2026-12-13 OCN-BATHY-FILTER / OCN-CONV-ADJ: three deep arms as thc_0 (deep, no conveyor, BIHARM 3.3e17,
# DAMP_T_MASS=1, DAMP_T_VERT_STRENGTH=1/30, 300 from scratch, checkpoint 50, all restarts kept, HYD_T_ATTRIB=1):
#   ca_bf  HYD_BATHY_FILTER_FIX=1                    (the filter fix alone; compare thc_0)
#   ca_m1  HYD_BATHY_FILTER_FIX=1 HYD_CONV_ADJ=1     (conserving adjustment)
#   ca_m2  HYD_BATHY_FILTER_FIX=1 HYD_CONV_ADJ=2     (+ dense surface water enters below the skin)
# cli/hyd_ca3 (-O2, working tree), 8 threads each, concurrent. Starts only after run_vca.sh passed all five checks.
# PRE-REGISTERED: all stable (exit 0, no NaN, surface rms < 10 cm/s, radial max < 10 mm/s); ca_bf: seafloor salinity
# stays ~34.7 (thc_0: 27.7); ca_m1: heat conserved by the adjustment (T ATTRIB row ~1e-12 K); ca_m2: colder/saltier water
# at 1-3 km in the deep-water formation regions (Nordic seas 65-80N 20W-10E, Weddell 60-75S 60W-0) than ca_m1.
set -u; cd "$(dirname "$0")"
until grep -q "HYD_CONV_ADJ=1 fires" run_vca.out 2>/dev/null; do sleep 20; done
if [ "$(grep -c -- '-> PASS' run_vca.out)" != 5 ]; then echo "byte check did not pass -- arms NOT started"; grep -- '->' run_vca.out; exit 1; fi
echo "start $(date +%H:%M:%S)  hyd_ca3 $(md5sum < ../cli/hyd_ca3 | cut -c1-8)"
C="HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_BATHY_FILTER_FIX=1"
( env OMP_NUM_THREADS=8 $C                ../cli/hyd_ca3 config_ca_bf.xml > ca_bf.log 2>&1; echo "ca_bf exit $?  NaN $(grep -c 'NaN/Inf DETECTED' ca_bf.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=8 $C HYD_CONV_ADJ=1 ../cli/hyd_ca3 config_ca_m1.xml > ca_m1.log 2>&1; echo "ca_m1 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' ca_m1.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=8 $C HYD_CONV_ADJ=2 ../cli/hyd_ca3 config_ca_m2.xml > ca_m2.log 2>&1; echo "ca_m2 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' ca_m2.log)  $(date +%H:%M:%S)" ) &
wait
