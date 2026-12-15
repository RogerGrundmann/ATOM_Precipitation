#!/bin/bash
# compare the HYD_TOP_VEL_BC confirmation runs (2026-12-14): convergence rows, surface profile and bands
cd "$(dirname "$0")"; K=/tmp/claude-1000/s/636508930848/scratchpad/kegrow.py
echo "== shallow, convergence (iter, mean T K, KE m2/s2, KE drift %)"
for t in scm_1w ts_c ts_z; do echo "-- $t"; grep -E "^(200|400|600|800|1000)," output_$t/convergence_hyd.csv | cut -d, -f1,2,5,6; done
echo "== deep, convergence"
for t in dp_0w dz_z; do echo "-- $t"; grep -E "^(500|1000|1500|2000|2500|3000)," output_$t/convergence_hyd.csv | cut -d, -f1,2,5,6; done
for t in ts_c ts_z; do echo "== $t profile / bands (columns = iterations 500, 1000)"; python3 $K output_$t 500 1000 | sed -n '1,5p;12,20p'; done
for t in dp_0w dz_z; do echo "== $t profile / bands (columns = iterations 500, 1500, 3000)"; python3 $K output_$t 500 1500 3000 | sed -n '1,5p;12,20p'; done
