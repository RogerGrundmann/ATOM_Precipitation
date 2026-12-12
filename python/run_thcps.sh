#!/bin/bash
# 2026-12-12 the user's conveyor salinity as a marker anomaly (HYD_THC_IC_SALT=0.3 psu, user's choice) on top of
# thc_1s8p (deep, HYD_THC_IC=1, SMOOTH=8, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0, BIHARM 3.3e17, DAMP_T_MASS=1,
# DAMP_T_VERT_STRENGTH=1/30, T_ATTRIB=1, 300 from scratch, checkpoint 50, all restarts kept). One binary cli/hyd_salt2, 12 threads each.
#   thc_1s8ps  + HYD_THC_IC_SALT=0.3      thc_1s8p2  without (same binary; must reproduce thc_1s8p)
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s); "salinity helps hold the conveyor" = the 3-6 km band
# of thc_1s8ps loses clearly less than thc_1s8p2 between iterations 50 and 300 (thc_1s8p: -40 %).
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_salt2 $(md5sum < ../cli/hyd_salt2 | cut -c1-8)"
for a in "thc_1s8ps HYD_THC_IC_SALT=0.3" "thc_1s8p2 HYD_THC_IC_SALT=0"; do
  set -- $a; t=$1; shift
  ( env OMP_NUM_THREADS=12 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 \
        HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 "$@" \
        ../cli/hyd_salt2 config_$t.xml > $t.log 2>&1
    echo "$t exit $?  NaN $(grep -c 'NaN/Inf DETECTED' $t.log)  $(date +%H:%M)" ) &
done
wait
