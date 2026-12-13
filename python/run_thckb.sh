#!/bin/bash
# 2026-12-13 THC-DEEP-PLACE: which loop stage removes the seafloor-placed deep branch? As thc_db (deep, THC_IC=1
# SMOOTH=8 SALT=0.3, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0, BIHARM 3.3e17, DAMP_T_MASS=1, VERT_STRENGTH=1/30, THC_BT=1,
# DEEP_BOTTOM=1) for 50 iterations, checkpoint 10, with HYD_KE_ATTRIB=1 and the box 32,50,322,332,1500 (rows
# 58-40N, cols 38-28W, lowest 1500 m). cli/hyd_kb (-O2, working tree), 16 threads.
# Expected from thc_db: box mean 2.45 cm/s near the start -> ~1.2 at 50. The stage that carries most of the -1.2 cm/s is the answer.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_kb $(md5sum < ../cli/hyd_kb | cut -c1-8)"
env OMP_NUM_THREADS=16 HYD_KE_ATTRIB=1 HYD_KE_ATTRIB_BOX=32,50,322,332,1500 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 \
    HYD_THC_IC_DEEP_BOTTOM=1 ../cli/hyd_kb config_thc_kb.xml > thc_kb.log 2>&1
echo "thc_kb exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_kb.log)  $(date +%H:%M:%S)"
