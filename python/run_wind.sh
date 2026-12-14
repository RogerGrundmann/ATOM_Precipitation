#!/bin/bash
# 2026-12-14 (user: "rerun with wind"). The six runs of run_cx.sh / run_thcrf.sh / run_thcrfpt.sh started WITHOUT the
# atmosphere transfer file (my error: fresh output dirs, file not copied; each log said "transfer file not found").
# Rerun with the file dp_ca / sc_0 / sc_1 had (output_twctl/..._Transfer_Atm_600.vwtp, md5 6d64cf98), same binaries and
# settings otherwise; pre-registered criteria as in those scripts. Threads lowered for 24 cores (6 runs at once).
#   dp_0w  scm_0w  scm_1w             cli/hyd_dp (f76f914c), = dp_0 / scm_0 / scm_1 of run_cx.sh
#   thc_rfw  thc_rfpw  thc_rfptw      cli/hyd_rf (23bc0162), = thc_rf / thc_rfp / thc_rfpt
# GUARD: every output dir is seeded and checked before ANY run starts; after setup each log is checked for the warning
# and the run is stopped if the file was not read.
set -u; cd "$(dirname "$0")"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp; WM=$(md5sum < $W | cut -c1-8)
[ "$WM" = 6d64cf98 ] || { echo "wind file md5 $WM unexpected"; exit 1; }
for t in dp_0w scm_0w scm_1w thc_rfw thc_rfpw thc_rfptw; do
  [ -e output_$t ] && { echo "output_$t exists, refusing"; exit 1; }
  mkdir output_$t && cp $W output_$t/ && [ "$(md5sum < output_$t/0Ma_smooth_Transfer_Atm_600.vwtp | cut -c1-8)" = $WM ] || { echo "seed failed $t"; exit 1; }
done
echo "start $(date +%H:%M:%S)  hyd_dp $(md5sum < ../cli/hyd_dp | cut -c1-8)  hyd_rf $(md5sum < ../cli/hyd_rf | cut -c1-8)  wind $WM"
TH="HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_BT=1"
arm(){ local t=$1 n=$2 b=$3; shift 3
  env OMP_NUM_THREADS=$n "$@" ../cli/$b config_$t.xml > $t.log 2>&1 & local p=$!
  until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
  if grep -q "transfer file not found" $t.log; then kill $p; echo "$t STOPPED: wind file not read"; return; fi
  wait $p; echo "$t exit $?  NaN $(grep -c 'NaN/Inf DETECTED' $t.log)  $(date +%H:%M:%S)"; }
arm dp_0w 6 hyd_dp HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 &
arm scm_0w 3 hyd_dp HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 &
arm scm_1w 3 hyd_dp HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_CONV_ADJ=1 &
arm thc_rfw 6 hyd_rf $TH &
arm thc_rfpw 6 hyd_rf $TH HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 &
arm thc_rfptw 4 hyd_rf $TH HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_TW=1 &
wait
touch WIND_DONE
