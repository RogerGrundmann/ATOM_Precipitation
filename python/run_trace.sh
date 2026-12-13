#!/bin/bash
# 2026-12-13 THC-DEEP-PLACE trace: where is the seafloor-placed deep-water branch lost? As thc_db but nm = 1
# (the final restart is the field after the initial projection, the barotropic seed and one step);
# tr_s8 with HYD_THC_IC_SMOOTH=8 (as thc_db), tr_s0 unsmoothed. cli/hyd_db300, 8 threads each, concurrent.
# (checkpoint and panorama_print set to 1 in both configs so the iteration-1 restart is written)
set -u; cd "$(dirname "$0")"
C="HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 HYD_THC_IC_DEEP_BOTTOM=1"
env OMP_NUM_THREADS=8 $C HYD_THC_IC_SMOOTH=8 ../cli/hyd_db300 config_tr_s8.xml > tr_s8.log 2>&1 &
env OMP_NUM_THREADS=8 $C HYD_THC_IC_SMOOTH=0 ../cli/hyd_db300 config_tr_s0.xml > tr_s0.log 2>&1 &
wait; echo "done $(date +%H:%M:%S)  NaN $(cat tr_s8.log tr_s0.log | grep -c 'NaN/Inf DETECTED')"
