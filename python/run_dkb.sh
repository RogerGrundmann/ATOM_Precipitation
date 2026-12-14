#!/bin/bash
# 2026-12-14 (user: "yes" to the split probes). As run_dk.sh's dk_s (deep, 50 from scratch, wind, HYD_THC_IC=1
# HYD_THC_BT=1 HYD_IC_STORE=1, panorama every 5), cli/hyd_bts (a7ef2575), 8 threads each:
#   dk_b0  HYD_BT_SPLIT_STRENGTH=0      dk_bw  HYD_BT_SPLIT_WEIGHTED=1 (split and HYD_THC_BT on thickness-weighted means)
# PRE-REGISTERED: if the split is the decay, dk_b0 keeps clearly more of the boundary/deep currents at 50 than dk_s
# (Gulf Stream 18 %, Agulhas 8 %, NADW 20 %); if the level-counted mean is the defect, dk_bw does too.
set -u; cd "$(dirname "$0")"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in dk_b0 dk_bw; do [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp $W output_$t/; done
echo "start $(date +%H:%M:%S) hyd_bts $(md5sum < ../cli/hyd_bts | cut -c1-8)"
B="HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1 HYD_IC_STORE=1"
r(){ t=$1; shift; env OMP_NUM_THREADS=8 $B "$@" ../cli/hyd_bts config_$t.xml > $t.log 2>&1; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) wind-missing $(grep -c 'transfer file not found' $t.log) $(date +%H:%M:%S)"; }
r dk_b0 HYD_BT_SPLIT_STRENGTH=0 & r dk_bw HYD_BT_SPLIT_WEIGHTED=1 & wait
python3 thc_decay.py output_dk_s output_dk_b0 output_dk_bw
touch DKB_DONE
