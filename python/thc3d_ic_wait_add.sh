#!/bin/bash
# thc3d_ic_wait_add.sh <iter>: wait until thc_rf and thc_rfp are past <iter> (panorama complete), then add both snapshots
# to the "Conveyor belt initial condition in 3D" draft data (python/thc3d_ic/data.json).
set -u; cd "$(dirname "$0")"; it=$1
past(){ n=$(grep -o 'iter = [0-9]*' $1.log | tail -1 | grep -o '[0-9]*$'); [ -n "$n" ] && [ "$n" -ge $((it+3)) ]; }
until (past thc_rf && past thc_rfp) || [ -e THCRF_DONE ]; do sleep 30; done
for t in thc_rf thc_rfp; do f=output_$t/0Ma_smooth_Hyd_panorama_$it.vts; [ -e $f ] || { echo "missing $f"; exit 1; }; done
python3 thc3d_ic_add.py thc3d_ic/data.json rf$it  "Without pressure force, iteration $it" output_thc_rf/0Ma_smooth_Hyd_panorama_$it.vts
python3 thc3d_ic_add.py thc3d_ic/data.json rfp$it "With pressure force, iteration $it"    output_thc_rfp/0Ma_smooth_Hyd_panorama_$it.vts
