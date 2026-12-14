#!/bin/bash
# 2026-12-14 HYD_A_H_BIHARM_DT_SCALE (new, default 1 = B x 200/L_hyd), both directions. -O0: cli/bdt_old_hyd = HEAD 417d31f
# (no switch), cli/bdt_new_hyd = working tree. 1 thread.
#   bdt_a  new clean                    vs bdt_b  old clean                     (shallow nm 20) -> identical except banner (factor 1)
#   bdt_c  deep new DT_SCALE=0 B=3.3e17 vs bdt_d  deep old B=3.3e17             (deep nm 2)     -> identical except banner
#   control: bdt_e deep new clean (B_eff 3.33e17) vs bdt_d must differ
# plus a STABILITY screen at -O2 (cli/hyd, working tree): bdt_s deep, defaults, nm 60, 4 threads -- the shipped
# defaults NaN'd at iteration 19 in deep mode; PRE-REGISTERED: exit 0, no NaN, A_H_BIHARM printed as 3.33e17.
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in bdt_a bdt_b; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml; done
for t in bdt_c bdt_d bdt_e bdt_s; do mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml; done
sed -i 's#<nm>2</nm>#<nm>60</nm>#' config_bdt_s.xml
( env OMP_NUM_THREADS=4 ../cli/hyd config_bdt_s.xml > bdt_s.log 2>&1; echo "bdt_s exit $?  NaN $(grep -c 'NaN/Inf DETECTED' bdt_s.log)" > .bdt_s.done ) &
arm bdt_a ../cli/bdt_new_hyd config_bdt_a.xml
arm bdt_b ../cli/bdt_old_hyd config_bdt_b.xml
arm bdt_c ../cli/bdt_new_hyd config_bdt_c.xml HYD_A_H_BIHARM_DT_SCALE=0 HYD_A_H_BIHARM=3.3e17
arm bdt_d ../cli/bdt_old_hyd config_bdt_d.xml HYD_A_H_BIHARM=3.3e17
arm bdt_e ../cli/bdt_new_hyd config_bdt_e.xml
wait_arms
cmp_dirs    bdt_a bdt_b "new default vs old default (shallow)"
cmp_dirs    bdt_c bdt_d "new with =0 vs old, B 3.3e17 (deep)"
want_differ bdt_e bdt_d "control: deep default now scaled"
wait; cat .bdt_s.done
