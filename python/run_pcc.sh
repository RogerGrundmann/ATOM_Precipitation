#!/bin/bash
# 2026-12-17 (user): does keeping the cell velocity in the projection (HYD_PROJ_CELL_CORR=1) hold the conveyor's
# currents, and does the deep blow-up cured by dd5f2eb (N Pole ~600, 52S ~1150) come back? Deep, -O2 cli/pcc_hyd,
# 12 threads, HYD_THC_ANALYTIC=1 = the IC of tb4a/tb4b, the knob-off control (300 / 600). Fresh 0 -> 1600.
# T=pcc2: the same run with the trench-cell repair (component with land on both sides = 0), cli/pcc2_hyd. EXPECTED:
# no flow into rock in those cells; shows how much of the deep rise and of the downward flow (pcc: 6.0 -> 7.8 mm/s
# over 600-1600) came from them. Boundary currents at 1600 about as pcc (Gulf Stream 42, Agulhas 40 %).
# T=pcc3 X=HYD_VW_BOTTOM_ZG=1: pcc2 + zero-gradient v, w at i = 0, cli/pcc3_hyd. EXPECTED: no runaway at level 0, KE
# drift keeps falling to 1600 (pcc2 turned up after 1100: 2.7 -> 5.4 %; pcc 1.4 %), boundary currents as pcc2; the
# deep-flow rise (3930 m 2.5 -> 3.8 cm/s) is NOT expected to go.
# T=pcc4 BIN=pcc3 NM=600 X="HYD_VW_BOTTOM_ZG=1 HYD_BT_SPLIT_STRENGTH=0": pcc3 with the barotropic split off. Does the
# split drive the deep-flow rise (pcc3, 3930 m: 2.5 cm/s at 300, 3.1 at 600; deviation energy below 3 km 2.1 -> 3.3)?
# YES if both stay flat or fall between 300 and 600; NO if they rise about as in pcc3. The column mean is then free.
# PRE-REGISTERED: (1) stable to 1600: no NaN, max |u| not growing after 600, KE drift falling;
#   (2) at 300 the Gulf Stream and Agulhas keep clearly more than the control's 16 / 6 % of prescribed. The
#   Undercurrent and Pacific bottom water are NOT expected to change (averaging alone does not touch them).
set -u; H=$(cd "$(dirname "$0")" && pwd); cd "${ATOM_RUN_DIR:-$H}"
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp; t=${T:-pcc}; B=../cli/${BIN:-${t}}_hyd; NM=${NM:-1600}
[ -e output_$t ] && { echo "output_$t exists"; exit 1; }
mkdir output_$t; cp $W output_$t/
sed -e "s#output_tb4a/#output_$t/#" -e "s#<nm>300<#<nm>$NM<#" -e "s#<checkpoint>50<#<checkpoint>100<#" config_tb4a.xml > config_$t.xml
grep -q "<nm>$NM<" config_$t.xml || { echo "config edit failed"; exit 1; }
echo "start $(date +%H:%M:%S) $(md5sum < $B | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_THC_ANALYTIC=1 HYD_PROJ_CELL_CORR=1 ${X:-} $B config_$t.xml > $t.log 2>&1 & p=$!
until grep -q -E "transfer file not found|HydrosphereDataTransfer ended" $t.log 2>/dev/null || ! kill -0 $p 2>/dev/null; do sleep 2; done
grep -q "transfer file not found" $t.log && { kill $p; echo "$t STOPPED: wind file not read"; exit 1; }
wait $p; echo "$t exit $? NaN $(grep -c 'NaN/Inf DETECTED' $t.log) $(date +%H:%M:%S)"
