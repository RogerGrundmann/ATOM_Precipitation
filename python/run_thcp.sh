#!/bin/bash
# 2026-12-12 does the density field start to hold the conveyor belt? Adds the salt-aware hydrostatic pressure and the
# horizontal baroclinic pressure gradient (HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0) to the deep THC setup.
# cli/hyd_thc1s8 (same binary as thc_1s8, e1b05c1 source, -O2), deep, BIHARM 3.3e17, DAMP_T_MASS=1,
# DAMP_T_VERT_STRENGTH=1/30, T_ATTRIB=1, 300 from scratch, checkpoint 50, all restarts kept, 12 threads each.
#   thc_1s8p  HYD_THC_IC=1 SMOOTH=8 + PGF   (control thc_1s8: 3.40 / 2.02 / 1.32 / 2.26 cm/s at 300, deep -40 % 50->300)
#   thc_0p    no THC IC + PGF               (control thc_0:   2.10 / 1.11 / 0.61 / 0.27)
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s); "holds" = the 3-6 km band of thc_1s8p loses
# clearly less than thc_1s8's 41 % between 50 and 300.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M)  hyd_thc1s8 $(md5sum < ../cli/hyd_thc1s8 | cut -c1-8)"
for a in "thc_1s8p HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8" "thc_0p HYD_THC_IC=0"; do
  set -- $a; t=$1; shift
  ( env OMP_NUM_THREADS=12 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 \
        HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 "$@" ../cli/hyd_thc1s8 config_$t.xml > $t.log 2>&1
    echo "$t exit $?  NaN $(grep -c 'NaN/Inf DETECTED' $t.log)  $(date +%H:%M)" ) &
done
wait
