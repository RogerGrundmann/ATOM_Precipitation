#!/bin/bash
# 2026-12-13 OCN-BATHY-FILTER in the SHALLOW ocean (the shipped default): sb_0 shipped, sb_1 HYD_BATHY_FILTER_FIX=1.
# Setup of the OCN-METRIC runs (config_oc_ctl.xml, the 2026-09-21 ladder control: shallow, 1000 from scratch), today's defaults otherwise.
# cli/hyd_ca3 (158fadc source, -O2), 8 threads each, concurrent.
# PRE-REGISTERED: in shallow mode most columns are deeper than the 200 m domain (no rock below), so only shelf and
# coastal columns are touched; expect shelf-bottom salinity/temperature to change, the global profile, KE drift and
# grid noise (ocprofile.py) within a few per cent. A larger change, or any instability, is the finding.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_ca3 $(md5sum < ../cli/hyd_ca3 | cut -c1-8)"
( env OMP_NUM_THREADS=8 HYD_RESTART_KEEP=all ../cli/hyd_ca3 config_sb_0.xml > sb_0.log 2>&1; echo "sb_0 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' sb_0.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=8 HYD_RESTART_KEEP=all HYD_BATHY_FILTER_FIX=1 ../cli/hyd_ca3 config_sb_1.xml > sb_1.log 2>&1; echo "sb_1 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' sb_1.log)  $(date +%H:%M:%S)" ) &
wait
