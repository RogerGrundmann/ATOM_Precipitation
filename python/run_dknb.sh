#!/bin/bash
# 2026-12-14 (user: "yes"). dk_s with the biharmonic off (HYD_A_H_BIHARM=0), cli/hyd_bts (a7ef2575), 12 threads.
# PRE-REGISTERED: if the biharmonic eats the sub-grid jets, the Gulf Stream / Agulhas / Kuroshio keep clearly more at
# 5-50 than dk_s (37/27/38 % at 5, 18/8/22 % at 50). A NaN early is possible (deep mode without viscosity).
set -u; cd "$(dirname "$0")"
[ -e output_dk_nb ] && { echo exists; exit 1; }; mkdir output_dk_nb; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_dk_nb/
echo "start $(date +%H:%M:%S) hyd_bts $(md5sum < ../cli/hyd_bts | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1 HYD_IC_STORE=1 HYD_A_H_BIHARM=0 ../cli/hyd_bts config_dk_nb.xml > dk_nb.log 2>&1
echo "dk_nb exit $? NaN $(grep -c 'NaN/Inf DETECTED' dk_nb.log) wind-missing $(grep -c 'transfer file not found' dk_nb.log) $(date +%H:%M:%S)"
python3 thc_decay.py output_dk_s output_dk_nb
