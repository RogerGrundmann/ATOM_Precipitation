#!/bin/bash
# 2026-12-14, all three concurrent, cli/hyd_dp (38b3656 -O2, f76f914c; same binary as dp_ca / sc_0 / sc_1). OCN-CONV-ADJ next steps.
#   dp_0   DEEP 3000 from scratch = dp_ca WITHOUT HYD_CONV_ADJ, 8 threads. Question: is the surface growth
#          (rms 2.4 -> 8.0 cm/s in dp_ca AND dp_pgf, +27 %/500, accelerating) deep-mode spin-up or caused by the adjustment?
#          PRE-REGISTERED: if dp_0 grows like dp_ca (within ~20 %), the adjustment is exonerated and the growth is deep mode;
#          if dp_0 stays near 2-3 cm/s, CONV_ADJ (mode 1) drives it.
#   scm_0  SHALLOW 1000 = sc_0 + HYD_DAMP_T_MASS=1, 4 threads
#   scm_1  SHALLOW 1000 = sc_1 + HYD_DAMP_T_MASS=1 (CONV_ADJ=1), 4 threads
#          PRE-REGISTERED: scm_1 mean T within ~0.05 K of scm_0 (sc_1 was -0.44 K vs sc_0 through the t filter);
#          profile, noise, KE drift within a few per cent.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_dp $(md5sum < ../cli/hyd_dp | cut -c1-8)"
( env OMP_NUM_THREADS=8 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 ../cli/hyd_dp config_dp_0.xml > dp_0.log 2>&1; echo "dp_0 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' dp_0.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=4 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 ../cli/hyd_dp config_scm_0.xml > scm_0.log 2>&1; echo "scm_0 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' scm_0.log)  $(date +%H:%M:%S)" ) &
( env OMP_NUM_THREADS=4 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_DAMP_T_MASS=1 HYD_CONV_ADJ=1 ../cli/hyd_dp config_scm_1.xml > scm_1.log 2>&1; echo "scm_1 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' scm_1.log)  $(date +%H:%M:%S)" ) &
wait
touch CX_DONE
