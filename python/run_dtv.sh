#!/bin/bash
# 2026-12-12 option (1) of the deep-mode warming: HYD_DAMP_T_VERT=0 skips the radial pass of the in-loop
# Shapiro filter on t (index-space, not heat-conserving on the stretched grid; HYD_T_ATTRIB charged it with
# +0.32 of +0.33 K over 50 deep iterations). One binary cli/hyd_dtv (-O2), 300 from scratch, 6 threads each,
# four arms concurrent, HYD_T_ATTRIB=1 in all:
#   dtv_dc deep, BIHARM 3.3e17, VERT=1 (control; must reproduce s0_deepb 280.46 K at 300)   dtv_d0 same, VERT=0
#   dtv_sc shallow, VERT=1 (control; must reproduce s0_shal 290.35 K)                       dtv_s0 same, VERT=0
# PRE-REGISTERED: deep mean-T rise over 25 -> 300 falls from +1.9 K to < 0.1 K; exit 0, no NaN; max|u| stays
# within 2x of its control (no vertical checkerboard released). Shallow: small change, no instability.
set -u; cd "$(dirname "$0")"; rm -f DTV_DONE
echo "start $(date +%H:%M)  hyd_dtv $(md5sum < ../cli/hyd_dtv | cut -c1-8)"
for a in "dtv_dc HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_VERT=1" "dtv_d0 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_VERT=0" \
         "dtv_sc HYD_DAMP_T_VERT=1" "dtv_s0 HYD_DAMP_T_VERT=0"; do
  set -- $a; t=$1; shift
  ( env OMP_NUM_THREADS=6 HYD_T_ATTRIB=1 "$@" ../cli/hyd_dtv config_$t.xml > $t.log 2>&1
    echo "$t exit $?  NaN $(grep -c 'NaN/Inf DETECTED' $t.log)  $(date +%H:%M)" ) &
done
wait; touch DTV_DONE
