#!/bin/bash
# 2026-12-17 (user): drop the ocean radial slice at im-2 (i=39), keep im-1. -O0, 1 thread, new = cli/r40_new
# (working tree), old = cli/thbr_new (3f8658f). Every file the new binary writes must be identical to the old one's,
# and the old must have exactly the radial_39 files in addition.
set -u; cd "$(dirname "$0")"; source verify_lib.sh
W=output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp
for t in r40_a r40_b; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in r40_c r40_d; do mkdir output_$t || exit 1; cp $W output_$t/; sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
arm r40_a ../cli/r40_new_hyd  config_r40_a.xml
arm r40_b ../cli/thbr_new_hyd config_r40_b.xml
arm r40_c ../cli/r40_new_hyd  config_r40_c.xml
arm r40_d ../cli/thbr_new_hyd config_r40_d.xml
wait_arms
cmp_dirs r40_a r40_b "shallow nm 20: every new file vs old"
cmp_dirs r40_c r40_d "deep nm 2: every new file vs old"
for p in "r40_a r40_b" "r40_c r40_d"; do set -- $p
  echo "only in old ($2): $(comm -13 <(ls output_$1) <(ls output_$2) | tr '\n' ' ')"
  echo "only in new ($1): $(comm -23 <(ls output_$1) <(ls output_$2) | tr '\n' ' ')"; done
