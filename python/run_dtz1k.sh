#!/bin/bash
# 2026-12-15 (user: "run the deep 3000 pair again with HYD_TOP_VEL_BC on" -> "stop this run and run it again but with itermax=1000"). nm 1000; compare dp_ca / dp_pgf at iteration 1000. Repeats run_dpsc.sh's deep pair
# (dp_ca / dp_pgf, 12-13) with HYD_TOP_VEL_BC=1, which removed the deep surface KE growth both of them carried.
# cli/hyd_tz (9a3ab038, -O2, c55aa2f + the knob), same settings as dp_* (B 3.3e17 unscaled, DAMP_T_MASS, VERT 1/30,
# CONV_ADJ=1), wind seeded and guarded, 12 threads each, concurrent:
#   dc1k  adjustment only                         (compare dp_ca)
#   dg1k  + HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1 (compare dp_pgf)
# PRE-REGISTERED: both stable, surface rms stays near its iteration-500 value (dp_*: 2.4 -> 8.0 cm/s), KE drift falling.
# Question: does dp_pgf's deep gain over dp_ca (>3 km 0.741 vs 0.476 cm/s, +56 %; 1-3 km 1.144 vs 0.931) survive
# without the surface growth? If dg1k is within ~10 % of dc1k below 1 km, the earlier gain was carried by the growth.
set -u; cd "$(dirname "$0")"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in dc1k dg1k; do [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp $W output_$t/; done
echo "start $(date +%H:%M:%S) hyd_tz $(md5sum < ../cli/hyd_tz | cut -c1-8)"
D="HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_A_H_BIHARM_DT_SCALE=0 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_CONV_ADJ=1 HYD_TOP_VEL_BC=1"
r(){ t=$1; shift; env OMP_NUM_THREADS=12 $D "$@" ../cli/hyd_tz config_$t.xml > $t.log 2>&1 & p=$!
  until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
  if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; return; fi
  wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"; }
r dc1k &
r dg1k HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 &
wait
touch DTZ1K_DONE
