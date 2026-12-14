#!/bin/bash
# 2026-12-14 (user: "widen artificially these narrow jets"). dk_s + HYD_THC_WIDTH_MIN=300 (boundary and deep western
# boundary currents at least 300 km e-folding width, transport unchanged), cli/hyd_wm, 12 threads, 50 iterations.
# PRE-REGISTERED: the boundary currents keep their (lower) prescribed peak much better than dk_s (Gulf Stream 18 %,
# Agulhas 8 %, Kuroshio 22 %, NADW 20 % at 50). If they still fall to ~20 %, the smearing is not a resolution effect.
set -u; cd "$(dirname "$0")"
[ -e output_dk_w300 ] && { echo exists; exit 1; }; mkdir output_dk_w300; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_dk_w300/
echo "start $(date +%H:%M:%S) hyd_wm $(md5sum < ../cli/hyd_wm | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1 HYD_IC_STORE=1 HYD_THC_WIDTH_MIN=300 ../cli/hyd_wm config_dk_w300.xml > dk_w300.log 2>&1
echo "dk_w300 exit $? NaN $(grep -c 'NaN/Inf DETECTED' dk_w300.log) wind-missing $(grep -c 'transfer file not found' dk_w300.log) $(date +%H:%M:%S)"
python3 thc_decay.py output_dk_s output_dk_w300
