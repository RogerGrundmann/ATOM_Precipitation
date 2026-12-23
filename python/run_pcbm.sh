#!/bin/bash
# 2026-12-23 (user, THC-DECAY): = pcbz1/2 (deep, box conveyor, density pair, 0->600->1000, 12 threads) + HYD_BCL_COAST_MEAN=1. cli/bcm1_hyd -O2 4aa16fe8.
# PRE-REGISTERED at 1000 vs pcbz2: no NaN; jets below 500 m at Congo / Amazon / Bengal each <= 0.6x (20 / 8 / 27 cm/s); NEAR-SURFACE GUARD: columns
# beside land (split weight 0), 0-500 m: rms and p99 speed <= 1.25x pcbz2; KE <= 4.49e-3 (pcbz2 4.406, +2 %); KE drift <= 0.77 %/25 it;
# notch 3-7N 0-3E < 50 cm/s; 60S surface eastward. Any miss = not accepted as it stands.
set -u; cd "$(dirname "$0")"; B=../cli/bcm1_hyd; W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in pcbm1 pcbm2; do for f in output_$t config_$t.xml $t.log; do [ -e $f ] && { echo "$f exists"; exit 1; }; done; done
[ "$(grep -c -- '-> PASS' vbcm.out)" = 6 ] && ! grep -q FAIL vbcm.out || { echo "byte check not passed, deep run not started"; exit 1; }
[ -s $W ] || { echo "no wind file"; exit 1; }
for leg in "1 600" "2 1000"; do set -- $leg; t=pcbm$1
  mkdir output_$t; cp $W output_$t/
  [ $1 = 2 ] && { cp output_pcbm1/hyd_restart_0Ma_600.bin output_$t/ || { echo "no restart"; exit 1; }; }
  sed "s#output_pcbz$1/#output_$t/#" config_pcbz$1.xml > config_$t.xml; grep -q "output_$t/" config_$t.xml || { echo "config edit failed"; exit 1; }
  echo "$t start $(date +%H:%M:%S)"
  env OMP_NUM_THREADS=12 HYD_PROJ_CELL_CORR=1 HYD_VW_BOTTOM_ZG=1 HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_SEAM_WATER_AVG=1 HYD_SAL_SURF_FADE=500 HYD_BCL_COAST_MEAN=1 $B config_$t.xml > $t.log 2>&1
  x=$?; nan=$(grep -c 'NaN/Inf DETECTED' $t.log); miss=$(grep -c 'transfer file not found' $t.log)
  echo "$t exit $x NaN $nan wind-missing $miss $(date +%H:%M:%S)"
  [ $x = 0 ] && [ $nan = 0 ] && [ $miss = 0 ] && [ -s output_$t/hyd_restart_0Ma_$2.bin ] || { echo "STOPPED at $t"; exit 1; }
done
echo "all ended $(date +%H:%M:%S)"
