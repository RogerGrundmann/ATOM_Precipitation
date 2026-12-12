#!/bin/bash
# 2026-12-12 option (2) of the ocean-T filter: HYD_DAMP_T_MASS=1, the in-loop Shapiro filter on t in flux form
# weighted by cell volume (heat-conserving). cli/hyd_dtm (-O2), 300 from scratch, 8 threads, HYD_T_ATTRIB=1.
# Controls are dtv_dc / dtv_sc (run_dtv.sh, same configs; run_vdtm.sh shows the off branch is byte-identical).
#   dtm_d deep, HYD_A_H_BIHARM=3.3e17       dtm_s shallow
# PRE-REGISTERED: deep mean-T change 25->300 < 0.1 K (control +1.89); the filter's probe row ~0; vertical
# zigzag share stays near the control's (deep <= 0.08 vs 0.059, shallow <= 0.05 vs 0.033); shallow cools
# less than its control (-0.19 K); exit 0, no NaN.
set -u; cd "$(dirname "$0")"; rm -f DTM_DONE
echo "start $(date +%H:%M)  hyd_dtm $(md5sum < ../cli/hyd_dtm | cut -c1-8)"
( env OMP_NUM_THREADS=8 HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_A_H_BIHARM=3.3e17 ../cli/hyd_dtm config_dtm_d.xml > dtm_d.log 2>&1
  echo "dtm_d exit $?  NaN $(grep -c 'NaN/Inf DETECTED' dtm_d.log)  $(date +%H:%M)" ) &
( env OMP_NUM_THREADS=8 HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 ../cli/hyd_dtm config_dtm_s.xml > dtm_s.log 2>&1
  echo "dtm_s exit $?  NaN $(grep -c 'NaN/Inf DETECTED' dtm_s.log)  $(date +%H:%M)" ) &
wait; touch DTM_DONE
