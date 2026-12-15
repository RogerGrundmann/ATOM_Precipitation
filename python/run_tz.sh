#!/bin/bash
# 2026-12-14 (user: "confirm the fix with a shallow pair and a 3000-iteration deep run"). cli/hyd_tz (9a3ab038: c55aa2f +
# HYD_TOP_VEL_BC), wind seeded and guarded, from scratch.
#   ts_c / ts_z  SHALLOW 1000, new defaults (CONV_ADJ=1, DAMP_T_MASS=1), HYD_TOP_VEL_BC=0 / 1, 6 threads each.
#                ts_c should reproduce scm_1w (same settings, older binary) to the thread noise.
#   dz_z         DEEP 3000 = dp_0w's settings (B 3.3e17 unscaled, DAMP_T_MASS, CONV_ADJ=0) + HYD_TOP_VEL_BC=1, 12 threads;
#                compared against dp_0w.
# PRE-REGISTERED: dz_z's mean KE levels off (KE drift falling, no acceleration) where dp_0w grows 3.07e-5 -> 1.10e-4;
# surface rms at 60S-30S stays near its iteration-500 value. ts_z vs ts_c: the surface layer is no longer faster than the
# one below; mean T within ~0.05 K; KE drift no larger. If the shallow KE or profile moves by more than a few per cent,
# the flip needs its own discussion.
set -u; cd "$(dirname "$0")"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in ts_c ts_z dz_z; do [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp $W output_$t/; done
echo "start $(date +%H:%M:%S) hyd_tz $(md5sum < ../cli/hyd_tz | cut -c1-8)"
r(){ t=$1 n=$2; shift 2; env OMP_NUM_THREADS=$n HYD_RESTART_KEEP=all "$@" ../cli/hyd_tz config_$t.xml > $t.log 2>&1 & p=$!
  until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
  if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; return; fi
  wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"; }
r ts_c 6 HYD_T_ATTRIB=1 HYD_TOP_VEL_BC=0 &
r ts_z 6 HYD_T_ATTRIB=1 HYD_TOP_VEL_BC=1 &
r dz_z 12 HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_A_H_BIHARM_DT_SCALE=0 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_CONV_ADJ=0 HYD_TOP_VEL_BC=1 &
wait
touch TZ_DONE
