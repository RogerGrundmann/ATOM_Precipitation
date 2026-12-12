#!/bin/bash
# 2026-12-12 Stage 0 of the two-ocean proposal: does ocean_depth_mode=deep still run on today's defaults?
# Two arms, one binary cli/hyd_s0 (-O2, HEAD source), 300 from scratch, 8 threads each, concurrent, clean env,
# forcing output_twctl/..._Transfer_Atm_600.vwtp. s0_shal is the control (today's default mode).
# PRE-REGISTERED: deep exits 0, zero NaN, max|u| bounded, no seam extremum at k=0/1; if it fails, that is the first job.
set -u; cd "$(dirname "$0")"; rm -f S0_DONE
echo "start $(date +%H:%M)  hyd_s0 $(md5sum < ../cli/hyd_s0 | cut -c1-8)"
for a in s0_deep s0_shal; do
  ( env OMP_NUM_THREADS=8 ../cli/hyd_s0 config_$a.xml > $a.log 2>&1
    echo "$a exit $?  NaN $(grep -c 'NaN/Inf DETECTED' $a.log)  $(date +%H:%M)" ) &
done
wait; touch S0_DONE
