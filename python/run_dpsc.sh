#!/bin/bash
# 2026-12-13, all four concurrent, cli/hyd_dp (38b3656, -O2; HYD_BATHY_FILTER_FIX=1 is the default now).
# DEEP PAIR, 3000 from scratch (2.1 h of model time), as thc_0 (deep, no conveyor, BIHARM 3.3e17, DAMP_T_MASS=1,
# DAMP_T_VERT_STRENGTH=1/30) + HYD_CONV_ADJ=1; checkpoint 100, restart every 500 (all kept), 8 threads each:
#   dp_ca   adjustment only (density changes, nothing in the momentum equations reads it)
#   dp_pgf  + HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 (the horizontal pressure force from the salt-aware density)
# PRE-REGISTERED: both stable to 3000 (no NaN, surface rms < 10 cm/s, radial max < 10 mm/s). dp_pgf develops deep
# currents (1-3 km, below 3 km) clearly above dp_ca's, organised along density gradients (formation regions,
# western boundaries), not grid noise. If dp_pgf == dp_ca within ~10 %, the pressure route does not act in 3000.
# SHALLOW PAIR, 1000 from scratch, config_oc_ctl.xml (shipped defaults), 4 threads each:
#   sc_0 control, sc_1 HYD_CONV_ADJ=1. PRE-REGISTERED: stable; heat conserved by the adjustment (T ATTRIB ~1e-12 K);
#   profile, noise, KE drift within a few per cent of sc_0 (a 200 m domain has little room for convection).
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_dp $(md5sum < ../cli/hyd_dp | cut -c1-8)"
D="HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_CONV_ADJ=1"
( env OMP_NUM_THREADS=8 $D ../cli/hyd_dp config_dp_ca.xml > dp_ca.log 2>&1; echo "dp_ca exit $?  NaN $(grep -c 'NaN/Inf DETECTED' dp_ca.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=8 $D HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 ../cli/hyd_dp config_dp_pgf.xml > dp_pgf.log 2>&1; echo "dp_pgf exit $?  NaN $(grep -c 'NaN/Inf DETECTED' dp_pgf.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=4 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 ../cli/hyd_dp config_sc_0.xml > sc_0.log 2>&1; echo "sc_0 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' sc_0.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=4 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_CONV_ADJ=1 ../cli/hyd_dp config_sc_1.xml > sc_1.log 2>&1; echo "sc_1 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' sc_1.log)  $(date +%H:%M:%S)" ) &
wait
