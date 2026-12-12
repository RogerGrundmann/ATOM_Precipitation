#!/bin/bash
# 2026-12-12 test (a): heat-conserving t filter (HYD_DAMP_T_MASS=1) with a WEAKER radial pass in the deep ocean.
# One deep iteration is 2.5 s against 0.083 s shallow (30x), so strength 1/30 gives the shallow per-second
# vertical smoothing. cli/hyd_dvs (-O2), deep, HYD_A_H_BIHARM=3.3e17, HYD_T_ATTRIB=1, 300 from scratch, 12 threads.
#   dvs_30  HYD_DAMP_T_VERT_STRENGTH=0.0333      dvs_10  =0.1 (bracket)
# Controls: dtv_dc (shipped filter, +1.89 K, zigzag 0.059), dtv_d0 (radial pass off, +0.046 K, 0.152),
#           dtm_d (mass form at 1.0, +0.275 K, 0.082).
# PRE-REGISTERED for 1/30: mean-T change 25->300 < 0.1 K AND vertical zigzag share <= 0.08; exit 0, no NaN.
set -u; cd "$(dirname "$0")"; rm -f DVS_DONE
echo "start $(date +%H:%M)  hyd_dvs $(md5sum < ../cli/hyd_dvs | cut -c1-8)"
for a in "dvs_30 0.0333" "dvs_10 0.1"; do
  set -- $a
  ( env OMP_NUM_THREADS=12 HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_VERT_STRENGTH=$2 \
        ../cli/hyd_dvs config_$1.xml > $1.log 2>&1
    echo "$1 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' $1.log)  $(date +%H:%M)" ) &
done
wait; touch DVS_DONE
