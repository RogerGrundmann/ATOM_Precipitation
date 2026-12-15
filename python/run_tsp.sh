#!/bin/bash
# 2026-12-15 (user: "reopen it and run the filter test"): does the setup Shapiro filter on u, v, w eat the conveyor IC?
# cli/tsf_hyd (-O0: 737fcd4 + HYD_THC_NO_SETUP_FILTER; both arms the same binary), dk_tz's settings on today's defaults
# (THC_IC, THC_BT, IC_STORE, THC_IC_DUMP; CONV_ADJ, TOP_VEL_BC, DAMP_T_MASS, VERT 0.0333 are defaults now), deep nm 50,
# checkpoint / panorama 5, 4 threads each (the 3000 pair holds 24). tsp_0 = filter (shipped), tsp_1 = filter skipped.
# PRE-REGISTERED: if the filter is the early sink, tsp_1 keeps clearly more of each current at iterations 5-50
# (Gulf Stream, Agulhas, ITF well above tsp_0's); if tsp_1 = tsp_0 within a few points, the filter is cleared and the
# next step is a per-stage KE attribution of the first 10 iterations.
set -u; cd "$(dirname "$0")"
for t in tsp_0 tsp_1; do [ -e output_$t ] && { echo "output_$t exists"; exit 1; }; mkdir output_$t; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/; sed "s#output_dk_tz/#output_$t/#" config_dk_tz.xml > config_$t.xml; done
echo "start $(date +%H:%M:%S) tsf_hyd $(md5sum < ../cli/tsf_hyd | cut -c1-8)"
r(){ t=$1; shift; env OMP_NUM_THREADS=4 HYD_KE_ATTRIB=1 HYD_THC_IC=1 HYD_THC_BT=1 HYD_THC_IC_DUMP=1 HYD_IC_STORE=1 "$@" ../cli/tsf_hyd config_$t.xml > $t.log 2>&1 & p=$!
  until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
  if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; return; fi
  wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"; }
r tsp_0 &
r tsp_1 HYD_THC_NO_SETUP_FILTER=1 &
wait
python3 thc_decay.py output_tsp_0 output_tsp_1 output_dk_tz
