#!/bin/bash
# 2026-12-15 (user: "both, start the conveyor run now"): the conveyor IC under the new lid BC, 1000 deep iterations.
# dk_tz's settings (HYD_THC_IC=1, HYD_THC_BT=1, HYD_IC_STORE=1, DAMP_T_MASS, VERT 1/30, TOP_VEL_BC=1) but on today's
# defaults (CONV_ADJ=1), nm 1000, checkpoint 50, panorama 250. cli/hyd_tz (9a3ab038, -O2), 12 threads, wind guarded.
# PRE-REGISTERED (dk_tz at 50: the lid fix did not change the decay): the conveyor decays as before -- Gulf Stream
# ~12 cm/s, NADW ~5 cm/s by iteration 50, and does not recover. Draft only if the currents hold (user).
set -u; cd "$(dirname "$0")"
t=cv1k; [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
echo "start $(date +%H:%M:%S) hyd_tz $(md5sum < ../cli/hyd_tz | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1 HYD_IC_STORE=1 HYD_CONV_ADJ=1 HYD_TOP_VEL_BC=1 ../cli/hyd_tz config_$t.xml > $t.log 2>&1 & p=$!
until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; exit 1; fi
wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"
touch CV1K_DONE
