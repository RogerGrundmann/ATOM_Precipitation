#!/bin/bash
# 2026-12-14 (user: "yes, run thc_rfpt"). thc_rfp + HYD_THC_TW=1, 500 from scratch, cli/hyd_rf (23bc0162), 8 threads.
# Tests "nothing holds the currents": a temperature anomaly balancing the prescribed shear, with the pressure force on.
# PRE-REGISTERED: if the reading is right, the Undercurrent core at 175W (166 m, zonal_185 slice) decays clearly slower
# than thc_rfp's e-folding of ~100 iterations (37 -> 14 -> 3 cm/s at 0/100/200), and the draft regions at 500 keep more
# than thc_rfp's 5-18 %. If thc_rfpt == thc_rfp, the density balance is not the missing piece.
set -u; cd "$(dirname "$0")"
D="HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1"
env OMP_NUM_THREADS=8 $D HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_TW=1 ../cli/hyd_rf config_thc_rfpt.xml > thc_rfpt.log 2>&1
echo "thc_rfpt exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_rfpt.log)  $(date +%H:%M:%S)"
