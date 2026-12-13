#!/bin/bash
# 2026-12-13 byte check for the 0 Ma restriction of HYD_THC_IC. -O0 both sides: cli/vdr_new_hyd = 59e3cee,
# cli/v0ma_new_hyd = working tree. 1 thread.
#   ma_old / ma_new          shallow default, nm 20 from scratch                                         -> identical
#   mad_old / mad_new        0 Ma deep THC_IC=1 SMOOTH=8 DEEP_BOTTOM=1 DEEP_RETURN=1 THC_BT=1, nm 2        -> identical
#   m10_off / m10_on         10 Ma deep nm 2, new binary, without / with THC_IC=1 + THC_BT=1             -> identical (skipped)
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in ma_old ma_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in mad_old mad_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
for t in m10_off m10_on; do
  mkdir output_$t || exit 1
  sed -e "s#output_thc_smoke/#output_$t/#" -e 's#<time_start>0</time_start>#<time_start>10</time_start>#' -e 's#<time_end>0</time_end>#<time_end>10</time_end>#' config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17 HYD_THC_IC_DEEP_BOTTOM=1 HYD_THC_IC_DEEP_RETURN=1 HYD_THC_BT=1"
arm ma_old  ../cli/vdr_new_hyd  config_ma_old.xml
arm ma_new  ../cli/v0ma_new_hyd config_ma_new.xml
arm mad_old ../cli/vdr_new_hyd  config_mad_old.xml $D
arm mad_new ../cli/v0ma_new_hyd config_mad_new.xml $D
arm m10_off ../cli/v0ma_new_hyd config_m10_off.xml HYD_A_H_BIHARM=3.3e17
arm m10_on  ../cli/v0ma_new_hyd config_m10_on.xml  HYD_A_H_BIHARM=3.3e17 HYD_THC_IC=1 HYD_THC_BT=1
wait_arms
cmp_dirs    ma_old  ma_new  "shallow default, old vs new"
cmp_dirs    mad_old mad_new "0 Ma deep with the conveyor: old vs new"
cmp_dirs    m10_off m10_on  "10 Ma: conveyor requested = conveyor absent"
echo "10 Ma warning lines: m10_on $(grep -c 'ignored at 10 Ma' m10_on.log), m10_off $(grep -c 'ignored at 10 Ma' m10_off.log)"
