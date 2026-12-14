#!/bin/bash
# 2026-12-14 (user: "run a deep pair with PHYDRO_SALT and BAROCLINIC_PGF"), both concurrent, cli/hyd_rf (-O2, working tree
# with the analytic conveyor-belt IC: HYD_THC_EQ/_DEEP/_WBC/_ARCTIC/_ITF = 1.0; biharmonic scaled by 200/L_hyd).
# DEEP PAIR, 3000 from scratch (2.1 h of model time), checkpoint 100, panorama every 500, 8 threads each:
#   thc_rf   HYD_THC_IC=1 HYD_THC_BT=1 (the deep conveyor and throughflow depth means kept in the split)
#   thc_rfp  + HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 (the horizontal pressure force from the salt-aware density)
# both: HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=1/30 (deep-mode heat-conserving t filter), no HYD_CONV_ADJ (dp_0 is
# still deciding whether it drives the surface growth), HYD_KE_ATTRIB=1.
# PRE-REGISTERED: both stable (no NaN, surface rms < 10 cm/s, radial max < 10 mm/s). thc_rfp keeps more of each prescribed
# current than thc_rf at 500 / 1500 / 3000, measured as the fastest speed in each current's region (the draft's table:
# Undercurrent 140W, Gulf Stream, Kuroshio, Agulhas, ITF, Drake, NADW 1944 m, Pacific bottom water); most for the
# deep currents, which have the largest density contrasts. If thc_rfp == thc_rf within ~10 %, the pressure route does
# not hold the currents within 3000 iterations.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_rf $(md5sum < ../cli/hyd_rf | cut -c1-8)"
D="HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1"
( env OMP_NUM_THREADS=8 $D ../cli/hyd_rf config_thc_rf.xml > thc_rf.log 2>&1; echo "thc_rf exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_rf.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=8 $D HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 ../cli/hyd_rf config_thc_rfp.xml > thc_rfp.log 2>&1; echo "thc_rfp exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_rfp.log)  $(date +%H:%M:%S)" ) &
wait
touch THCRF_DONE
