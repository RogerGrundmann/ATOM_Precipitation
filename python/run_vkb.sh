#!/bin/bash
# 2026-12-13 byte check for HYD_KE_ATTRIB_BOX (print-only). -O0 both sides: cli/vkb_old_hyd = 73247ff,
# cli/vkb_new_hyd = working tree. 1 thread.
#   kb_old / kb_new      shallow default, nm 20 from scratch                                          -> identical
#   kbd_old / kbd_new    deep, THC_IC=1 SMOOTH=8 DEEP_BOTTOM=1 THC_BT=1 KE_ATTRIB=1, nm 2, box unset  -> identical
#   kbd_box              as kbd_new with HYD_KE_ATTRIB_BOX=32,50,322,332,1500 (print-only)              -> identical to kbd_old
set -u; cd "$(dirname "$0")"; source verify_lib.sh
for t in kb_old kb_new; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_vta_old/#output_$t/#" config_vta_old.xml > config_$t.xml
done
for t in kbd_old kbd_new kbd_box; do
  mkdir output_$t || exit 1; cp output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp output_$t/
  sed "s#output_thc_smoke/#output_$t/#" config_thc_smoke.xml > config_$t.xml
done
D="HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_A_H_BIHARM=3.3e17 HYD_THC_IC_DEEP_BOTTOM=1 HYD_THC_BT=1 HYD_KE_ATTRIB=1"
arm kb_old  ../cli/vkb_old_hyd config_kb_old.xml
arm kb_new  ../cli/vkb_new_hyd config_kb_new.xml
arm kbd_old ../cli/vkb_old_hyd config_kbd_old.xml $D
arm kbd_new ../cli/vkb_new_hyd config_kbd_new.xml $D
arm kbd_box ../cli/vkb_new_hyd config_kbd_box.xml $D HYD_KE_ATTRIB_BOX=32,50,322,332,1500
wait_arms
cmp_dirs    kb_old  kb_new  "shallow default, old vs new"
cmp_dirs    kbd_old kbd_new "deep, box unset: old vs new"
cmp_dirs    kbd_old kbd_box "deep, box set (print-only)"
echo "box lines printed: kbd_box $(grep -c 'KE ATTRIB\] box' kbd_box.log), kbd_new $(grep -c 'KE ATTRIB\] box' kbd_new.log)"
