#!/bin/bash
# 2026-12-12 HYD_T_ATTRIB with the RK4 split (pressure work / advection / diffusion / dissipation heat).
# Deep, recommended filter setup: HYD_DAMP_T_MASS=1, HYD_DAMP_T_VERT_STRENGTH=0.0333, HYD_A_H_BIHARM=3.3e17.
# cli/hyd_tas (-O2), 50 from scratch, 16 threads. Question: which rhs_t term carries the residual deep warming
# (dvs_30: +0.047 K below 200 m over 300 iterations from RK4, present in every deep arm).
set -u; cd "$(dirname "$0")"
env OMP_NUM_THREADS=16 HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_A_H_BIHARM=3.3e17 \
    ../cli/hyd_tas config_tas.xml > tas.log 2>&1
echo "tas exit $?  NaN $(grep -c 'NaN/Inf DETECTED' tas.log)"
