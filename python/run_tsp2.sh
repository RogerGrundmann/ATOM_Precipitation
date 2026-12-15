#!/bin/bash
# 2026-12-15 (user: "start the 50-iteration probe with the barotropic split off"). tsp_1's settings (cli/tsf_hyd, -O0,
# HYD_THC_NO_SETUP_FILTER=1, THC_IC, THC_BT, IC_STORE, KE_ATTRIB) + HYD_BT_SPLIT_STRENGTH=0; 12 threads (machine free).
# PRE-REGISTERED: KE ATTRIB in tsp_1 charges the split with -73 % of total KE by 50. If the currents still fade at
# tsp_1's rate (the 12-14 dk probe), another stage takes over and KE ATTRIB names it; if they hold, the split is the sink.
set -u; cd "$(dirname "$0")"
t=tsp_2; [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/; sed "s#output_dk_tz/#output_$t/#" config_dk_tz.xml > config_$t.xml
echo "start $(date +%H:%M:%S) tsf_hyd $(md5sum < ../cli/tsf_hyd | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_KE_ATTRIB=1 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1 HYD_IC_STORE=1 HYD_THC_NO_SETUP_FILTER=1 HYD_BT_SPLIT_STRENGTH=0 ../cli/tsf_hyd config_$t.xml > $t.log 2>&1 & p=$!
until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; exit 1; fi
wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"
python3 thc_decay.py output_tsp_1 output_tsp_2
grep "KE ATTRIB" $t.log | grep -A12 "iter 50 " | head -14
