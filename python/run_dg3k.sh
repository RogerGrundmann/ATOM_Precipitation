#!/bin/bash
# 2026-12-15 (user: "start the 3000 dg1k run"): dg1k (run_dtz1k.sh) to 3000 deep iterations. cli/hyd_tz (9a3ab038,
# -O2), same settings: B 3.3e17 unscaled, DAMP_T_MASS, VERT 0.0333, CONV_ADJ=1, TOP_VEL_BC=1, PHYDRO_SALT + BAROCLINIC_PGF;
# 12 threads, wind guarded. Compare dp_pgf (cubic lid) at 3000 and dg1k at 500/1000.
# PRE-REGISTERED: stable (no NaN); surface rms levels off (growth per 500 falling, below ~10 %/500 by 3000);
# radial max stays < 10 mm/s; deep (>3 km) rms keeps or exceeds dg1k's 0.49 cm/s.
set -u; cd "$(dirname "$0")"
t=dg3k; [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
echo "start $(date +%H:%M:%S) hyd_tz $(md5sum < ../cli/hyd_tz | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_A_H_BIHARM_DT_SCALE=0 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_CONV_ADJ=1 HYD_TOP_VEL_BC=1 HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 ../cli/hyd_tz config_$t.xml > $t.log 2>&1 & p=$!
until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; exit 1; fi
wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"
touch DG3K_DONE
