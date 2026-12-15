#!/bin/bash
# 2026-12-15 (user: "start the dc 3000 counterpart too"): dc1k (run_dtz1k.sh) to 3000 deep iterations. cli/hyd_tz (9a3ab038,
# -O2), same settings: B 3.3e17 unscaled, DAMP_T_MASS, VERT 0.0333, CONV_ADJ=1, TOP_VEL_BC=1 (no pressure force);
# 12 threads, wind guarded. Counterpart of dg3k; compare dp_ca (cubic lid) at 3000.
# PRE-REGISTERED: stable (no NaN); surface rms levels off (growth per 500 falling, below ~10 %/500 by 3000);
# radial max stays < 10 mm/s. Read the pressure-force gain at 3000 as dg3k / dc3k per depth band.
set -u; cd "$(dirname "$0")"
t=dc3k; [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
echo "start $(date +%H:%M:%S) hyd_tz $(md5sum < ../cli/hyd_tz | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_A_H_BIHARM_DT_SCALE=0 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_CONV_ADJ=1 HYD_TOP_VEL_BC=1 ../cli/hyd_tz config_$t.xml > $t.log 2>&1 & p=$!
until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; exit 1; fi
wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"
touch DC3K_DONE
