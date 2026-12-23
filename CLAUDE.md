# ATOM_Precipitation — modern Earth, and the tree the family forked from

Coupled atmosphere + ocean on a spherical shell: finite-difference Navier-Stokes, RK4,
exponentially stretched vertical coordinate, optional k-eps / k-omega / k-omega-SST closures,
COSMO ice schemes and a saturation adjustment. Paleo time slices driven by Scotese
reconstructions. **This is the PARENT of ATHAD, ATHAD_COND and ATHAD_PERID** — class, file and
function names are deliberately identical across those forks so fixes cherry-pick in both
directions.

## Build, run

```bash
make atm            # -> cli/atm          make hyd -> cli/hyd
cd python && OMP_NUM_THREADS=8 ../cli/atm config_atm.xml
```

`make` regenerates the parameter bindings from `param.py` first. **Every object depends on the
`Makefile`**, deliberately — see the build hazard below.

**THE TREE IS -O2 SINCE 2026-09-27 (`OPT ?= -O2`); EVERY BINARY AND EVERY RUN BEFORE THAT WAS -O0.**
-O2 is 3.4-3.9x faster and reproduced `sgzb_ctl` at iteration 600 to the thread noise (precip +0.4 %,
r/sigma identical, 15-35 band +4 %; `run_o2val600.sh`). Consequences: `make OPT=-O0` for debugging;
**both sides of a byte check must share the same OPT** (the `cli/atm_*` copies from before 2026-09-27 are
-O0); -O0 and -O2 runs agree to the thread noise, not to the digit. The model is memory-bandwidth bound:
no gain past ~8 threads, and three concurrent 8-thread runs each slow ~2.2x (`python/run_scaling.out`).
**BYTE CHECKS ARE BUILT AT -O0, BOTH SIDES (decided 2026-09-27).** At -O2 with `-ffast-math` any edit to a physics
function may reorder its floating-point arithmetic: `ATM_PRECIP_UPWIND`, knob off, flipped 4 `S_r` cells between `-0`
and `0`. A strict byte check proves logic identity only at -O0. `python/build_o0.sh <rev|WORKTREE> <name>` builds
`cli/<name>_atm` / `_hyd` at -O0 in a throw-away worktree; science runs stay -O2.

## Environment knobs live in ONE place: `lib/Knobs.h` (since 2026-09-30)

Every `ATM_*` / `HYD_*` / `ATOM_*` switch is declared once in `lib/Knobs.h` (name, default, Result/Diag, class, note)
and read only through `knob::on / integer / real / text / is_set`. **Never add a `getenv` call**: add a row, read it
with the accessor, and it appears in the `[RUN CONFIG]` banner by itself. To flip a default, change its row --
nothing else holds a copy. Both banners are generated (every Result knob as `SHORT=value`, `*` = compiled-in; Diag
knobs only when set), and the atmosphere prints the values `ATM_WATER_CLOSURE` actually forces. Conversion verified
byte-identical at -O0 in both models, clean and with knobs set (`python/run_vknob.sh`).
**57 decided or refuted knobs were then RETIRED (KNOB-INV plan C, 2026-09-30): their switch and old branch are gone
from the source, 156 -> 99 knobs.** A retired knob in a run script or an older CLAUDE.md section is now silently ignored --
the model no longer reads it; the branch is in git history before the retirement commits (`786c042`..`bc4e63a`, list in
`docs/knob_inventory.md`). **Byte-check lesson:** when a retired switch fed arithmetic it becomes a literal, and
`-ffast-math` folds it (`a + 1.0*(b - a)` -> `b`) EVEN AT -O0, flipping last bits and signed zeros although the logic is
identical; a "fold test" (old code with only that literal changed) separates the two (`python/run_vfold*.sh`).
**Knobs can also be set in the XML config (plan D, 2026-09-30)**: `<atom><knobs><ATM_RH_STORM>1.15</ATM_RH_STORM></knobs></atom>`.
Precedence ENVIRONMENT > XML > compiled default; the banner marks the source (`*` default, `+` XML, none = environment).
An unknown or retired name in `<knobs>` stops the run; one in the ENVIRONMENT is ignored but named in a banner WARNING.
A knob must not be read before LoadConfig (the loader refuses `<knobs>` then) -- no namespace-scope or static-init reads.

## READ THIS BEFORE QUOTING ANY NUMBER FROM THIS TREE

**EVERY FIGURE RECORDED BEFORE 2026-08-26 CAME FROM A BINARY WITH THREE DATA RACES IN IT**, and
is not reproducible. Nothing is retracted — the races moved last digits — but the CURE moves
more than the races did, because red-black relaxation is a different sweep order from
lexicographic Gauss-Seidel: `residuum_atm` shifts 2.3e-6 while **`max u-component` moves
0.89 %** at four iterations. A figure quoted to better than ~1 % from before that date should be
re-measured rather than cited. See README, *Correctness fixes ported from ATHAD*.

**AND EVERY `Psi` NUMBER PREDATING THAT DATE IS A DIFFERENT QUANTITY.** The meridional
streamfunction applied one constant density — `r_air`, the SURFACE value — at every level of a
mass-flux integral, i.e. it labelled a volume flux kg/s. Corrected, `Psi_max` goes 851.68 ->
373.84 (1e9 kg/s): **2.28x overweight at the cell core**, location unmoved. This is the tree
that uses that diagnostic to judge cell strength (`24ff23a` "revive Hadley/Ferrel cells",
`1e59daa` jet spin-down).

## Constants that are THIS TREE'S and must not be copied from ATHAD

| | here | ATHAD ships |
|---|---|---|
| `zeta` (radial stretch) | 3.715 | 3.0 |
| `checkRadialMetric` spread | **23.21x** — the worst in the family | 11.8x |
| `ATM_GRID_PTOP` | **0.08538** | 1e-6 |
| `ATM_GRID_BETA` | **3.988** | 4.33 |
| shell / scale height | **2.01** | 5.06 |

**`ATM_GRID_PTOP = 1e-6` on Earth's column sits at 81.9 km.** Importing ATHAD's default would
not regrid this model, it would **extend the shell 5.1x** while looking like a grid option. The
same goes for `buildReferenceColumn`: ATHAD integrates a DRY ADIABAT because its column is one
by construction, and that law puts this tree's 16 km lid at 117 K.

## ⚠ `ATM_WATER_CLOSURE` IS DEFAULT OFF AGAIN SINCE 2026-09-25 (`1ce14d2`) — IT RAN AWAY AT 600

**The 600 from scratch on the 09-24 defaults (`python/output_def600`) climbed 860 -> 3295 mm/a over 40-600
iterations and was still rising; r 0.20, sigma 3.91, 65-90 deg 1871 mm/a, convection dead.** Bisected
(`run_bisect2.sh`, 100 from scratch, one 09-24 flip reverted per arm): the climb over 40-100 is 11.87 mm/a/iter
in the control and every other arm, 3.58 with this knob off alone. **Mechanism:** the closure forces the RK4
sync, which keeps the moisture Shapiro filter's VERTICAL pass (index-space 1-2-1 every 0.4 s, ~950 m2/s at the
ground, ~1.6e5 m2/s at 5 km) instead of discarding it; that pumps boundary-layer water aloft (+2.8e5 mm/a) and
the microphysics rains it out (1.7e3 -> 6.8e4 mm/a). The "evaporation sink" (-2.3e4 mm/a) is the level-0 skin
copy mirroring the filter-drained level 1. Test of the filter hypothesis: `ATM_DAMP_Q_VERT=0` (`run_qv100.sh`).

### The filter hypothesis is CONFIRMED BY REMOVAL — and the filter was also feeding the storm track (2026-09-26)

**THE CLOSURE HAS TWO ENGINES AND BOTH ARE THE SAME FILTER.** The vertical pass alone (`qv_on`) only halved the
climb (11.87 -> 5.44 mm/a/iter) and the polar band climbed FASTER. `ATM_CWB_BANDS` (`qvtb_on`) located the second
engine: the filter's MERIDIONAL pass, index-space 1-2-1 every 0.4 s = ~8e9 m2/s against ~1e6 for real eddy mixing,
moving -7.0e5 / -5.2e5 / +8.6e5 / **+5.0e5** mm/a into 0-15 / 15-35 / 35-65 / 65-90 deg -- the whole polar NET.
`ATM_DAMP_Q_HORIZ=<0|1>` (`bdd60c7`, default 1 = shipped, byte-identical 13 of 14, control 9 differ) switches it off;
with `ATM_DAMP_Q_VERT=0` the moisture filter is off entirely. 100 from scratch, `cli/atm_dqh`, 8 threads
(`run_qh100.sh`), both exit 0, zero NaN; high parity at iteration 100:

| arm | P | climb 40-100 | r | sigma | 0-15 / 15-35 / 35-65 / 65-90 | land / ocean |
|---|---|---|---|---|---|---|
| **`qh_on`** closure ON, filter fully OFF | 818 | **3.26** | 0.456 | **2.19** | 2997 / **116** / **92** / **2.9** | **774** / 836 |
| `qvtb_on` closure ON, vertical passes off | 998 | 5.25 | 0.285 | 2.49 | 2725 / 382 / 385 / 669 | 1054 / 975 |
| `bis_wc` closure OFF | 982 | 3.58 | 0.467 | 2.37 | 3384 / 217 / 192 / 16 | 856 / 1032 |
| `qh_off` closure OFF, filter fully OFF | 996 | 3.66 | 0.476 | 2.40 | 3439 / 217 / 192 / 17 | 870 / 1045 |
| *NASA* | *978* | | | *1.00* | *1487 / 761 / 981 / 364* | *782 / 1056* |

**THE RUNAWAY IS GONE.** The CWB `damp_wiggles(q)` bucket reads exactly 0 (the self-check), the polar band is flat
at 2.9, the climb is at or below the closure-off one, and max cloud water is 0.25 g/kg at 6.7 km in the tropics
(against `qvtb_on`'s 0.97 in a polar surface cell) -- no 2dt moisture mode appears without the filter in 100
iterations. **The water budget nearly closes: P 787 / E 757 mm/a**, where the shipped branch runs P/E ~1.9.
`qh_off` against `bis_wc` is a null, as it must be: on the shipped branch RK4 discards the filter.

**AND THE COST IS THE STORM TRACK.** 15-35 and 35-65 deg fall to **116 and 92**, HALF the closure-off 217 and 192.
So on the closure branch the ~8e9 m2/s meridional pass was not only flooding the poles, it was ALSO the whole
of the extratropical moisture supply -- the same missing eddy transport *The moisture transport, measured* reports
as 7 % of requirement, supplied by a numerical smoother. Global precip is still rising at 100 (ocean 836 climbing,
land flat at 774 against NASA 782). **Owed: a 600 of `qh_on`** -- do the extratropics recover or stay starved?
**Not flipped.** The record of the flip follows.

### (history) `ATM_WATER_CLOSURE` WAS DEFAULT ON 2026-09-24 — ON 20-ITERATION EVIDENCE ONLY

At the user's instruction. One switch for a four-way cancellation in the water budget: the `c_eq` evaporation
re-pin (~5e+06 mm/a), the RK4 discard of every pre-RK4 direct write (`leapfrog_reset`), the index-space
moisture filter (+2.4e+06), and the cold fade (-4e+04). =1 (default) forces `ATM_RK_SCALAR_SYNC=2`,
`ATM_DAMP_Q_MASS=1`, `ATM_SATADJ_FADE=2` (unless set), and makes E the bulk flux from the level-1 humidity into
levels 1..3. 20-iteration restart (`ATM_CWB_DIAG`): `leapfrog_reset` 0, SaturationAdjust 2e-10, every large
row gone; NET -1.9e+04 = orographic Shapiro -1.0e+04, the level-0 skin transient, the seam -2.5e+03.
**Precipitation 1030 -> 931 mm/a within 4 s as the surface air dries: NOT a climate; no 600-iteration arm has
been run.** The PTOP sweep of that day ran on the OLD default. `ATM_WATER_CLOSURE=0` restores all four pieces.

## ⭐ `ATM_HYDRO_SPLIT` IS DEFAULT 1.0 SINCE 2026-09-24 (B.2, at the user's instruction)

600 from scratch (`output_hsf_ctl`/`hsf_on`) and the 600 -> 1200 continuation (`output_hsf1200_*`): p05
geostrophic residual **0.055** against the control's 1.000, pressure opposing Coriolis in 96 %, and the
jet GENERATED for the first time -- `max|w|` 27.12 -> 27.70 m/s over 600 iterations where the control decays
26.47 -> 26.36. Climate null (1001.2 vs 1000.5 mm/a, bands identical). **Open at the flip:** non-hydrostatic
`p_dyn` still grows (0.192 -> 0.265, slowing -35 %, 11x below the 3.0 ceiling) and the jet has not
levelled off. Byte check both ways (13/14, banner token only). `ATM_HYDRO_SPLIT=0` restores the old branch.

## ⭐ THE OCEAN RUNS ON THE CORRECT HORIZONTAL METRIC SINCE 2026-09-30 (OCN-METRIC, at the user's instruction)

Four defaults together: `HYD_METRIC_RADIUS` 0 -> **6370**, `HYD_RUN_NEUMANN` 0 -> **1**, `HYD_A_H_BIHARM` 0 -> **1.0e19**,
`HYD_A_H_BIHARM_SCALED` 0 -> **1** (with `HYD_METRIC_SIN_FLOOR` 0.26, the default since 09-28). 1000 from scratch, -O2,
6 threads (`run_ombig.sh`, `ocprofile.py`), against the shipped metric (`om_ship`):

| arm | grid noise | rms radial u (nd) | KE drift | surface rms speed |
|---|---|---|---|---|
| shipped metric | 0.549 | 2.4e-02 | 1.10 % | 2.96 cm/s |
| B 3e18 scaled (`om_scl`) | 0.797 | 1.0e-05 | 1.60 % | 2.81 |
| **B 1e19 scaled (`om_b1e19`) = the new default** | **0.515** | **1.0e-05** | **1.59 %** | **2.70** |
| B 3e19 scaled (`om_b3e19`) | 0.416 | 1.7e-05 | **63.5 %** | **22.7 -- a surface runaway** |

**The spurious radial velocity falls 2400x and the grid noise ends below the shipped value.** What it does NOT cure is
the bottom-intensified velocity profile (rms 2.0 cm/s at -200 m against 1.0 shipped): that is OCN-PROF, the missing
deep momentum outlet at the 200 m truncation, structural. **Set all four back to 0 to restore the shipped branch.**
-O0 byte check both directions, 1 thread, restart 1000 -> 1020 from `oc_ctl` (`run_vomf.sh`): **17 of 17 identical
each way**, control 12 of 17 differ. The ocean sections below that say "`HYD_METRIC_RADIUS` stays 0" are the record
of the state before this flip.

## ⭐ THE OCEAN MIXES STATIC INSTABILITY AND FILTERS T HEAT-CONSERVING SINCE 2026-12-14 (`0cb07d3`, at the user's instruction)

`HYD_CONV_ADJ` and `HYD_DAMP_T_MASS` default 0 -> **1**, together. Shallow pair with wind, 1000 from scratch: the
adjustment moves the mean temperature **+0.005 K** through the heat-conserving filter (through the old volume-blind one
it was -0.44 K, and that filter alone cooled the ocean 0.5 K over 1000 iterations); KE identical. -O0 byte check both
directions 26/26 shallow, 19/19 deep (`run_vfl.sh`). Set either to 0 to restore.

## ⭐ DEEP MODE FILTERS t HEAT-CONSERVING AT 1/30 VERTICAL STRENGTH SINCE 2026-12-15 (user)

`HYD_DAMP_T_VERT_STRENGTH` default `"mode"`: **0.0333 in deep mode, 1.0 in shallow mode** (unchanged); with
`HYD_DAMP_T_MASS=1` (default since `0cb07d3`) this is the OCN-T-FILTER pair. The radial index-space pass at full strength
was a ~700 m2/s vertical diffusivity pumping the re-pinned SST down: deep mean T +1.89 K over 300 iterations shipped,
+0.056 K with the pair; 2dz wave amplitude median 0.018 / p99 1.0 K against 0.045 / 2.48 (the pre-registered zigzag
COUNT criterion, <= 0.08, was missed at 0.104 -- mK flips in isothermal deep water -- and the user accepted the
amplitude measure instead). 0.0333 is the value every deep arm since 2026-12-12 ran with. A number overrides the default
in both modes; `=1.0` restores the old deep branch. The banner prints `DAMP_T_VERT_STRENGTH=mode*`. -O0 byte check
(`run_vtvd.sh`): shallow new = old 26/26; deep new = old with 0.0333 19/19; new with 1.0 = old 19/19; control 9/19 differ.

## ⭐ THE OCEAN'S RIGID LID IS ZERO-GRADIENT FOR `v`, `w` SINCE 2026-12-15 (`HYD_TOP_VEL_BC` default 1, user)

`BC_Hyd` `bcRadius` set the lid value `v[im-1]`, `w[im-1]` by CUBIC extrapolation from the three levels below. Wherever
speed rises toward the surface that overshoots, and vertical diffusion pulls the top layer up toward the overshoot -- a
self-feeding loop (`dp_0w` budget, 50S, iteration 3000: diffusion at 83 m +0.004 cm/s per iteration). **It was the whole
of the deep-mode surface KE growth** (+27 % per 500 iterations, accelerating, identical with and without `HYD_CONV_ADJ`):
deep 3000 from scratch with wind, `dz_z` (=1) KE 3.84e-5 drift **0.31 % and falling** against `dp_0w` 1.10e-4 drift
**7.6 % and rising** (`run_tz.sh`, `tz_compare.sh`). Shallow mode unchanged (`ts_z` = `ts_c`: mean T 290.643 / 290.642,
KE drift 1.39 / 1.45 %); no effect on the conveyor decay (`dk_tz`). -O0 byte checks: knob default 0 against `c55aa2f`
26/26 shallow, 19/19 deep, =1 control 21 / 15 differ (`run_vtz.sh`); the flip both directions (`run_vtzf.sh`).
**Every deep-mode run before this date carries the growth**, including `dp_ca` / `dp_pgf` (the "deep sea after 3000"
draft) -- their surface rms 2.4 -> 8.0 cm/s is this artefact. `HYD_TOP_VEL_BC=0` restores the cubic.

## ⭐ THE OCEAN'S FILTERS SEE THE SEAFLOOR SINCE 2026-12-13 (`HYD_BATHY_FILTER_FIX` default 1, at the user's instruction)

`i_bathymetry` is the topmost ROCK cell (`init_bathymetry` marks land inclusive), but `damp_wiggles` and
`polar_zonal_filter` read their index as the first FLUID cell, so 15 ocean filter calls smoothed the rock under every
column into the water: seafloor salinity 34.7 -> ~27 psu at setup, bottom water pulled toward the rock's 0 C every
iteration, velocities toward 0. **Shallow pair, 1000 from scratch (`run_sb.sh`): shelf-bottom salinity 32.6 -> 34.7 psu
(< 33 psu 56.7 -> 13.1 %), bottom T 5.1 -> 5.9 C, grid noise 0.515 -> 0.468, radial u -17 %, KE drift 1.59 -> 1.45 %,
upper profile within 3 %.** Deep (`ca_bf`, 300): seafloor 28.6 -> 35.1 psu, statically unstable interfaces 30.5 -> 19.9 %.
-O0 byte check both directions (`run_vbf.sh`): 26/26 shallow each way, 19/19 deep, control 22 differ.
`HYD_BATHY_FILTER_FIX=0` restores the old branch. **Every ocean run before this date carries the artefact.**

## ⭐ THE OCEAN'S `p_hydro` USES THE REAL LAYER THICKNESS SINCE 2026-12-23 (`HYD_PHYDRO_DZ` default 1, user)

`ThermoHyd` integrated `p_hydro` with a uniform step `L_hyd/(im-1)` (150 m deep, 5 m shallow) on the sinh-stretched
grid, and gave the Gill density the matching uniform depth; the top deep layer is 82.75 m. Near-surface density steps
were over-weighted ~1.8x, and with `HYD_PHYDRO_SALT` + `HYD_BAROCLINIC_PGF` so was the force driving the coastal jets.
Deep, density pair on, 3000 from scratch (`pcbz4` against `pcbf4`): KE 4.662e-3 / 4.931e-3 (pair off 4.516), Congo jet
58 / 103 cm/s, Kuroshio 16.1 / 29.2 (pair off 16.0). **Not cured: the jets still grow ~19 cm/s per 1000 iterations**
(the flat-top / column-mean part of the force). The momentum equations read `p_hydro` only through
`HYD_BAROCLINIC_PGF` (default 0). `HYD_THC_TW`'s inversion still assumes the uniform step.
On the defaults only `p_hydro` changes (16 of 17 restart arrays bit-identical, velocities included).
-O0 byte check both directions (`run_vpdzf.sh`): shallow 23/23, deep 17/17, deep with the `pcbz` knobs 17/17, each way;
controls 12 / 9 / 13 differ. `HYD_PHYDRO_DZ=0` restores the uniform step.

## ⭐ DEEP MODE STARTS FROM THE USER'S CONVEYOR BELT AGAIN SINCE 2026-12-17 (`HYD_THC_IC` default 1, user)

At the user's instruction ("bring my THC initial conditions back and put the new THC conditions behind a knob"):
`hydrosphere/ThermoHalineConveyorBelt.h` and the box-routine `applyThermohalineIC` are restored unchanged from
`a84de98^` (`f3c191a`), with their knobs `HYD_THC_IC_SALT`, `_DEEP_BOTTOM`, `_DEEP_RETURN`, `_SMOOTH` (default off).
`HYD_THC_IC` defaults to **1**: at 0 Ma in deep mode the routines' v/w change, surface currents included, is added on
top of the SverdrupGyre wind IC (mode 2 keeps the upper 200 m wind-driven). Paleo slices and shallow mode skip it,
silently at the default and with a warning when set. The analytic field of `a84de98` (next section) is now
`applyThermohalineAnalyticIC`, selected by **`HYD_THC_ANALYTIC=1`**. `HYD_THC_IC=0` restores the pre-12-17 deep default.
Shallow mode is untouched. -O0 byte check `run_vthr.sh` (results in the commit message).
**`HYD_THC_BT` DEFAULT 1 SINCE 2026-12-17 (user), with it.** Without it the barotropic split pulls every column's depth
mean back to the wind-only target and subtracts the conveyor's column mean at EVERY level: the ACC box (j=147-152,
300 m and deeper only) left the surface at 60S westward, +0.6 -> -18.5 within 50 iterations (`output_thc_1`), while
with it (`output_thc_bt`) the surface stays eastward (+7.8 / +9.9 at 50 / 300). **On restarts** (fixed the same day): `v_bt`/`w_bt`
are not in the restart file and are rebuilt from the wind, so in the conveyor columns the target is now set to the
restored state's column mean (taken right after `load_state`, before the pre-loop projections). 2-iteration deep
restart: rms change 9.05 cm/s, max 95.2 against the fresh start's 9.65 / 95.3. -O0 byte check `run_vtbr.sh`: fresh
shallow 26/26, fresh deep 19/19, restart without conveyor 19/19, restart with `HYD_THC_BT=0` 19/19; control 11/19 differ.
Same mechanism as the 2026-12-12 chase (`21cbf41`, the split removing 66 % of the conveyor KE).
-O0 byte check `run_vtbt.sh`: shallow 26/26, deep without conveyor 19/19, `=0` = old default 19/19, new default =
old `=1` 19/19, control 11/19 differ.

## Deep mode: the biharmonic follows the time step, and the conveyor-belt IC is analytic (2026-12-14, user; behind `HYD_THC_ANALYTIC` since 12-17)

**`HYD_A_H_BIHARM_DT_SCALE` (default 1, `f3c191a`)** multiplies the biharmonic by `200/L_hyd`: 1e19 was sized for the
200 m grid (0.083 s/iter) and NaN'd the deep mode (2.5 s/iter) at iteration 19; deep now runs at 3.33e17. Shallow
byte-identical. **`HYD_THC_IC` is rebuilt (`a84de98`)**: the Open-University box routines and
`ThermoHalineConveyorBelt.h` are deleted (a deliberate departure from the family identical-files rule) and
`applyThermohalineIC` writes analytic fields by depth in metres -- `HYD_THC_EQ` (equatorial system), `HYD_THC_DEEP`
(NADW 18 Sv, AABW 4/10/16 Sv on basin floors deeper than 3000 m, ACC 150 Sv), `HYD_THC_WBC` (ten boundary currents on
the 1000 m slope + four jets, depth mean removed), `HYD_THC_ARCTIC` / `HYD_THC_ITF`. `HYD_THC_IC_DUMP=1` writes the
prescribed field. **The initial projection keeps only 41-71 % of each current** (Undercurrent 41 %, Agulhas 42 %,
Gulf Stream 55 %, NADW 68 %, Pacific bottom water 71 %); draft in `python/thc3d_ic/`. Open: East Australian and
Brazil Currents weak (0.1-0.2 m/s), no Weddell/Ross gyres; the 3000-iteration pair without/with
`HYD_PHYDRO_SALT` + `HYD_BAROCLINIC_PGF` is `run_thcrf.sh`. Mode 1 vs 2 of `HYD_THC_IC` no longer differ.

**THE MODEL FORGETS THE CONVEYOR IC WITHIN ~50 ITERATIONS, WHATEVER IT LOOKS LIKE** (`5f7578e`, deep 50-iteration probes
with wind, `run_dk*.sh`, `thc_decay.py`). The barotropic split takes 67 % of the KE but from the depth-mean flow: with
`HYD_BT_SPLIT_STRENGTH=0` the boundary currents fade identically. Neither `HYD_IC_STORE`, `HYD_BT_SPLIT_WEIGHTED`, the
biharmonic (off) nor the polar filter (89 deg) changes it. One-cell (80 km) jets smear over 3-4 cells in 5 iterations;
widened (`HYD_THC_WIDTH_MIN=300`) they keep a larger share but end at the SAME absolute speed (Gulf Stream 12 cm/s,
NADW 5 cm/s at 50 either way). Holding currents needs the model's own forcing and density, not an initial condition.
**THE NEW LID DOES NOT CHANGE THIS, AND THE CONVEYOR IS A STARTING GUESS ONLY (user decision 2026-12-15).** `cv1k`
(1000 deep, `HYD_THC_IC` + `_BT` + `HYD_IC_STORE` + `HYD_CONV_ADJ` + `HYD_TOP_VEL_BC=1`, `run_cv1k.sh`), % of prescribed
at 250 / 1000: Undercurrent 25 / 12, Gulf Stream 16 / 15, Kuroshio 34 / 36, Agulhas 6 / 6, ITF 27 / 26, NADW 22 / 22,
AABW Pacific 23 / 35, Drake ACC 112 / 114 -- after ~250 iterations the currents sit at the model's own level. No holding
mechanism is to be added. What does act at depth is the density route: with the new lid, `HYD_PHYDRO_SALT` +
`HYD_BAROCLINIC_PGF` add +49 % at 1-3 km and +58 % below 3 km in 1000 deep iterations (`dg1k` vs `dc1k`, `run_dtz1k.sh`;
surface 2.20 / 2.38 cm/s against the cubic lid's 3.11 / 3.30), large-scale below 3 km (88-91 % survives a 5x5 average),
only 44-64 % at 1-3 km.
**AND EVERY RUN OF 2026-12-14 MORNING (`dp_0`, `scm_0/1`, `thc_rf/rfp/rfpt`) HAD NO WIND FILE** (fresh output dirs,
file not copied; the logs said `transfer file not found`). Reruns with wind (`run_wind.sh`, guarded): `dp_0w` KE equals
`dp_ca` to 5 digits, so `HYD_CONV_ADJ` does NOT drive the deep surface growth; shallow with `HYD_DAMP_T_MASS`,
`CONV_ADJ` moves mean T 0.005 K (old filter -0.44 K). **Seed every new output dir with the transfer file.**

## The ported A/B knobs, and what each MEASURED here

All but `ATM_V_MASSBAL` default to what this tree has always done, and all are verified
bit-identical when unset. **`ATM_V_MASSBAL` BECAME THE DEFAULT ON 2026-08-28, SO EVERY OTHER ROW
IN THIS TABLE WAS MEASURED AGAINST AN INITIAL STATE THAT IS NO LONGER THE DEFAULT** — the arms
are being re-run against the new one; `ATM_V_MASSBAL=0` restores the old branch exactly.
**Every one behaved differently from ATHAD — porting its DEFAULTS would have been wrong four
times out of four.**

| knob | here | ATHAD |
|---|---|---|
| `ATM_PROJ_SWEEPS` | **inert**: -0.04 % at 10x, -0.07 % at 100x, cost 8x and 96x | -52.5 % |
| `ATM_METRIC_EXACT` | null on every INTEGRATED quantity — but see below | 2.8x worse |
| `ATM_BUOY_TREF` / `_CONSISTENT` | **`_CONSISTENT` WAS THE DEFAULT 2026-09-09 TO 2026-09-14 AND IS OFF AGAIN** — a factor of 5.0e5 on the body force; `ubud_buoy` x400 000, band p05 ageostrophic residual 0.996 -> 0.336, and a **390x RADIAL VELOCITY** it was never scored against. `_TREF` is off, was REACHABLE again on 2026-09-14, and is **MEASURED: +1.0 % on `ubud_buoy` and a null on everything else** | 5.49x at the surface |
| `ATM_GRID_PRESSURE` | ~1 %, and the sign is against it | +61 % on its free branch |
| `ATM_RAD_TOPO` | **DEFAULT ON SINCE 2026-09-24** (`rt600` vs `el2`, 600 from scratch: land-only; land/ocean precip ratio 0.614 -> 0.769 against NASA 0.741, 35-65 deg +11.6 %, global +5.5 %, OLR -2 W/m2, velocities identical; `ATM_RAD_TOPO=0` restores; byte check both ways, 13 of 14, banner only; `ATM_RH_MIN_PTOP` re-sweep running because of the +5.5 %). Was: **NEW HERE, AND STILL DEFAULT OFF** — this tree's defect, not ATHAD's. The two "flipped on" claims below are WRONG, corrected 2026-09-02: `MultiLayerRadiation.h:293` is `e && atoi(e) != 0`, and every run's own `[RUN CONFIG]` banner prints `RAD_TOPO=0*` | inapplicable — no topography |
| `ATM_RHIE_CHOW` | **null on `Psi(ground)`, +0.005 %** — see below | -2.55x on the zonal Nyquist |
| `ATM_V_MASSBAL` | **NEW HERE, AND DEFAULT ON SINCE 2026-08-28**: -94.8 % of `Psi(ground)` at init, -71.2 % at iter 100 | not ported yet |
| `ATM_CONV_ADJ` | **NEW HERE**: surface lapse -19.45 -> -9.76 K/km | ATHAD's own file, default off there too |
| `ATM_ANELASTIC` | ported, **null on `Psi(ground)` (-0.006 %)** — and the reason is structural, below | on by default there |
| `ATM_BUOY_MOIST` | **NEW HERE**: +4.9 % on `ubud_buoy`, but ONLY with `ATM_BUOY_CONSISTENT` | not ported |
| `ATM_PROJECT_IN_LOOP` | **NEW HERE**: null on `Psi(ground)` at 10 AND at 200 sweeps (-0.013 %) | no equivalent |

**`ATM_PROJECT_IN_LOOP=<sweeps>` HAS NOW BEEN RUN TO 200 SWEEPS (2026-08-28), AND SWEEPS ARE NOT
THE LEVER.**
Default 0 = off. It is a real velocity projection inside the time loop: seed `aux` from `u/v/w`,
relax the Poisson, apply `v <- v - grad(p)`, with `p_dyn` saved and restored around the call
because the loop's own pressure is live and read by the next RK4 stage.

**It is NOT "call `run()` and subtract the gradient", and that distinction is the useful part.**
In the time loop `aux_*` does not hold a velocity: `RHS_Atm_Turb.cpp:1140` sets
`aux_u = rhs_u + dpdr_exp`, a momentum TENDENCY. So the loop's `run()` computes the pressure that
makes the ACCELERATION divergence-free — a legitimate fractional-step variant, since if `div(u)`
starts at zero and every tendency is divergence-free then `div(u)` stays zero — and subtracting
THAT gradient from `u` would be wrong. **So "the velocity is never projected" is true but the
model is not simply omitting a step; it projects the tendency instead.**

Four arms at iteration 100, 24 threads:

| sweeps | `Psi(ground)` rms | vs off | `div(u)` at solve 25 | wall |
|---|---|---|---|---|
| off | 1.66571090e+11 | — | 1.766e-03 | 527 s |
| 10 | 1.66569245e+11 | -0.0011 % | 1.764e-03 | 556 s |
| 10 + anelastic | 1.66561990e+11 | -0.0055 % | — | 552 s |
| **200** | **1.66549029e+11** | **-0.0132 %** | **1.761e-03** | **1017 s** |

**THE 10-SWEEP NULL WAS DISCOUNTED FOR A REASON THAT NO LONGER HOLDS.** The first write-up said
the projection was "barely acting" because `project_initial_velocity` runs **200** passes and
this was given **10**, and red-black Jacobi converges the LARGEST scales slowest — error decaying
like `(1 - c/N^2)` per sweep, so a domain-scale mode on a 181x361 grid wants O(N^2), and
`Psi(ground)` is exactly such a mode. It has now had 200. **Twenty times the sweeps bought 2.5x
the `div(u)` reduction** (-0.28 % against -0.11 %) and left `Psi(ground)` where it was. That is
the same shape as `ATM_PROJ_SWEEPS` being bit-identical under 64x: **the solver converges to a
fixed point that is not divergence-free, and more relaxation converges to it harder.**

**THE COST ESTIMATE IN THE FIRST WRITE-UP WAS ALSO WRONG.** "~20x the solver cost per iteration"
is true per solve, but the solve is about a fifth of the runtime: 1017 s against 527 s, **1.93x
wall clock, 17 minutes.** The arm was deferred as expensive and was not.

**WHAT IT STILL DOES NOT SETTLE, AND THE MISSING INSTRUMENT IS ONE PRINT.** `div(u)` is only ever
reported AT THE PRESSURE SOLVE, never immediately after `project_velocity_in_loop`. So
"the projection zeroes `div(u)` and one time step puts all of it back" and "the projection never
reduces `div(u)` at all" have the IDENTICAL signature in this table, and they are different
defects. Do not read this null as either one.

**And the whole line may be chasing a quantity the model does not constrain**: `INT(v dz)` is
7.83e3 m^2/s, so `div(u)` was never zero to begin with, and `Psi(ground)` may be measuring
accumulated solver error rather than one defect. The volume-vs-mass explanation remains
**UNSUPPORTED** — neither confirmed nor refuted by anything run so far.

**`ATM_BUOY_CONSISTENT` IS NO LONGER UNMEASURED, AND THE ROW ABOVE SAYING "the budget says not
worth it" WAS WRONG ON ITS SECOND HALF** (2026-08-27). Measured: `ubud_buoy` **0.000003 ->
1.208688**, a factor of 400 000, which puts it **ninety-fold above `ubud_pgf`** (0.0135). ATHAD's
extra-`dt` defect (its items 34/42) is confirmed here at the same order of magnitude. What is
still true is that it does not move `Psi`: that force is RADIAL and `Psi` is meridional.

**⚠ REVERTED TO DEFAULT OFF ON 2026-09-14, AT THE USER'S INSTRUCTION, ON THE RADIAL VELOCITY —
READ THE REST OF THIS SUBSECTION AS THE RECORD OF THE FLIP, NOT AS THE CURRENT DEFAULT.** Nothing
in it is retracted: the balance gain is real and was measured. What was never measured is the
COST, because the acceptance below is judged on `max w_u`, precipitation, pattern `r` and the
ageostrophic residual, and **`max u-component` — the RADIAL velocity, the one component this term
accelerates — is not among them**. It runs away: see *The radial velocity runs away* below for the
51x, and *the vertical velocity is 390x what this model's own cells require* immediately after
this paragraph for the physical yardstick. `ATM_BUOY_CONSISTENT=1` restores the flipped branch and
the banner now prints `BUOY_CONSISTENT=0*`.

**AND THE PHYSICAL YARDSTICK, WHICH IS WHAT DECIDED IT** (2026-09-14, from output already on disk;
no run was made). Invert the model's OWN meridional streamfunction,
`w = -(1/(2*pi*a^2*cos(phi)*rho)) dPsi/dphi`, over `output_mt0/meridional_streamfunction_1220.csv`:

| z | 819 m | 2163 | **4988** | 7412 | 10927 m |
|---|---|---|---|---|---|
| **implied w, mm/s** | ±1.0 | ±2.7 | **±5.0** | ±5.3 | ±2.9 |

**1.19 mm/s rms, 5.3 mm/s peak, peaking in the MID-TROPOSPHERE** — which is the observed large
scale (ITCZ ascent 3-10 mm/s at ω ~ 20-60 hPa/day, subtropical subsidence 2-5). The `u` ARRAY of
that same file carries **0.58-0.84 m/s rms at every level, -2.07 m/s peak, bottom-heavy**, with the
extrema in near-surface coastal cells (78S 77W, 44N 124W, 21N 53E at 38-128 m). So the model is
internally inconsistent by ~500x: **the `Psi` is right and the `u` is not.** One variable, matched
iterations, rms `u` on the 87E section:

| 600 from scratch | iter 20 | iter 200 | **iter 600** |
|---|---|---|---|
| `bcs0` / `vw0`, **`=0`** | 0.0075 | 0.0039 | **0.0015 m/s** |
| `tr600d` / `pdc600`, `=1` | 0.0073 | 0.1436 | **0.5843 m/s** |

**The OFF branch DECAYS to 1.5 mm/s rms and 6.4 mm/s peak — the `Psi`-implied value to ~20 % — and
the ON branch grows 390x.** That is the runaway confirmed against a PHYSICAL requirement rather
than against its own earlier value, and it is why the revert is a measurement and not a
preference. 1-2 m/s occurs only inside deep-convective updraft cores a few km wide; a 1-degree cell
is 111 km, so even a grid-box mean over convection at 1-5 % area fraction is 2-10 cm/s.
*It is not a CFL hazard and never was* — 2 m/s across the 38.9 m bottom layer at `dt` = 0.2 s is a
Courant number of 0.01, which is why every one of these runs exits 0 with zero NaN.

**BOTH DIRECTIONS VERIFIED**, 1 thread, `nm` = 20 from scratch, `cli/atm` against
`cli/atm_bcflip_pre` (`python/run_verify_buoy.sh`): new binary CLEAN against old with
`ATM_BUOY_CONSISTENT=0`, and new binary with `=1` against old CLEAN.

**WHAT THE REVERT GIVES UP, STATED PLAINLY.** The band p05 ageostrophic residual goes back to
**0.996** — this model has no geostrophic balance again, and `ATM_BUOY_CONSISTENT` was the only one
of the three thermal-wind routes that reached momentum through the model's own elliptic pressure.
That is a real loss and it is the reason the flip was made. It is outweighed here because the
balance **bought no climate** (precipitation -0.3 %, every shape metric inside the parity noise,
the 35-65 deg band unmoved) while the cost is a prognostic field wrong by 390x — and because the
pressure answers only **24 %** of the force anyway, so 76 % of it was never producing balance at
all, it was accelerating `u`. **The right repair is a pressure that can answer a body force, not a
body force scaled to what the pressure can answer** — which is the standing item four independent
measurements now point at (*There is no thermal wind*, *The projection's shortfall is ADJOINTNESS*,
the cell budget's `pgf` = -2.4e-09 against `coriolis` = -4.2e-05, and the 24 % itself).

**CONSEQUENCE FOR THE ARMS OF 2026-09-09 TO 2026-09-14, AND IT IS NARROWER THAN IT LOOKS.** Every
from-scratch run in that window carried the runaway, so `output_tr600d`, `output_pdc600`,
`output_vw1200`, `output_dm1260`, `output_mt0` / `mt1` and their relatives hold a radial velocity
two to three orders too large past iteration ~60. **Nothing measured on them is retracted**: each
is a comparison at a fixed iteration count against a control at the same count on the same branch,
which is what makes those arms valid, and the quantities they report — `drag_conv` against
Coriolis, the `MC_t` cap census, the KE convergence, the cell decay — are not read off `u`. What
must NOT be quoted from them is anything about the VERTICAL velocity or its structure, including
`ATM_CELL_ROT_DIAG`'s rotation sense past iteration ~60. The `_VW=0` convergence result survives
independently, having been measured on BOTH branches (`output_vw0` at `=0` and `output_vw0pdc` at
`=1`, mean KE 36.369 against 36.434, `converged` = 1 in both).

**THE RECORD OF THE FLIP FOLLOWS. FLIPPED ON BY DEFAULT 2026-09-09, AT THE USER'S INSTRUCTION, AND
THE INSTABILITY THIS FILE PREDICTED IS REFUTED.** The code comment beside it said **EXPECT IT TO
BE UNSTABLE** — the largest coefficient ever run on this term in the family was an intermediate
336, which drove a polar vertical runaway, and the consistent value is **61.29 against a shipped 1.226e-4**. It is not
unstable. 600 iterations from `output_twctl/atm_restart_0Ma_600.bin` at full strength, 24 threads,
against its own control over the same window (`output_bconL` / `output_bctlL`, both exit 0, zero
NaN):

| iteration 1200 | control | **`ATM_BUOY_CONSISTENT=1`** | NASA |
|---|---|---|---|
| Precip mm/a | 1181.5 | **1177.8 (-0.3 %)** | 978.3 |
| pattern r | +0.453 | +0.451 | |
| centred RMS | 1652.2 | 1651.7 | |
| sigma | 2.66 | 2.66 | |
| 0-15 / 15-35 / 35-65 / 65-90 | 3896 / 483 / 156.3 / 7.3 | 3882 / 485 / 154.4 / 6.6 | 1487 / 761 / 981 / 364 |
| **`max w_u`** | **30.804076** | **30.804076** | *±100 clamp* |

**`max w_u` IS THE SAME VALUE TO SIX DECIMALS, SO THE CFL GUARD IS NOWHERE NEAR TOUCHED AT FULL
PHYSICAL STRENGTH.** And the +20 % in that column is the CONTROL's own drift, not the knob's — see
*The precipitation is NOT stable past iteration 600* below, which was measured off this very
control. **Reading the knob against a control at the same iteration count is the whole of the
attribution**; against the 600-iteration state it would have looked like a 20 % regression.

**WHAT IT BUYS IS BALANCE, NOT VELOCITY.** The extratropical band p05 ageostrophic residual goes
**0.996 -> 0.437 at 100 iterations and 0.336 at 600**, because the force reaches momentum through
the model's own elliptic pressure — the only one of the three thermal-wind routes that does. It
moves the precipitation **-0.3 %** and every shape metric by less than the parity noise, which is
what *no dynamical change can move a precipitation band in this tree* requires of it.

**AND IT FLIPS `ATM_BUOY_TREF`'s REPAIR ON WITH IT, BY CONSTRUCTION.** The consistent branch
divides by `t_buoy_ref` as well, because fixing the `dt` without the reference temperature just
rescales an incorrect force — so `ATM_BUOY_TREF=1` is now the unreachable middle arm rather than a
separate option — *and `ATM_BUOY_TREF` became REACHABLE AGAIN with the 2026-09-14 revert and was
run the same day; see the subsection below.* **`ATM_BUOY_CONSISTENT=0` restores the shipped branch exactly**, and
since 2026-09-14 that is the default: the `[RUN CONFIG]` banner prints `BUOY_CONSISTENT=0*`.

**`ATM_BUOY_MOIST`, and why it needs the row above.** The shipped buoyancy is
`(t - t_ref_level[i])`, TEMPERATURE ONLY. Water vapour is lighter than dry air, and the model
already computes the virtual temperature — `r_humid = p/((1 + R_W_R_A_m1*c - cloud - ice)*T)` —
uses it for density and the streamfunction, and the buoyancy discards it, because the Boussinesq
form takes a TEMPERATURE anomaly where a DENSITY anomaly belongs. The knob adds
`T_v = T(1 + 0.608 q_v - q_c - q_i)` at all four sites, with the 0.608 taken as
`R_WaterVapour/R_Air - 1` so it matches `r_humid` rather than being a second constant.
**The REFERENCE is virtual too** (`tv_ref_level`, built in the same sweep): `t_ref_level`'s whole
purpose is that the body force has zero mean at every height, so moistening the parcel alone
would have added a uniform updraft rather than a buoyancy.
**On the shipped branch it is a null in the 10th digit — because the buoyancy itself is inert.**
With `ATM_BUOY_CONSISTENT=1` it is **+4.9 %** on `ubud_buoy`. *Adding moisture to a force that is
not acting cannot show anything*, and that is the whole content of the first measurement.
**THAT CONDITION WAS MET BY DEFAULT FROM 2026-09-09 AND IS NOT MET AGAIN**: with the 2026-09-14
revert of `ATM_BUOY_CONSISTENT`, `ATM_BUOY_MOIST` is back to being a null in the 10th digit unless
BOTH are set. It stays default OFF, its +4.9 % was measured on a restart arm, and it was never
re-measured during the fifteen days in which it could have acted.

### `ATM_BUOY_TREF`: the middle arm, run at last — connected, 1.0 % on the term, null on the model

**AND IT IS NOT A "~5 % CORRECTION". THAT IS ITS SURFACE VALUE.** (2026-09-14; this file and the
README both carried the 5 % framing and both were wrong about its shape.) The knob multiplies the
buoyancy by `1/t_ref_level[i]` = `t_0/T_ref(i)`, and `t_0` = 273.15 K sits near this planet's
SURFACE temperature, so the factor crosses 1 in the middle of the troposphere:

| z | 0 m | 1368 | **3316** | 4988 | 7412 | 16023 m |
|---|---|---|---|---|---|---|
| `T_ref` | 285.9 K | 281.8 | 271.8 | 262.6 | 248.9 | 216.8 |
| **multiplier** | **0.955** | 0.969 | **1.005** | 1.040 | 1.097 | **1.260** |

**A 32 % HEIGHT-DEPENDENT DISTORTION THAT CHANGES SIGN AT 3.3 km** — weaker below, up to +26 %
stronger at the lid. Same shape as ATHAD's 5.49x-surface / 0.96x-top and opposite in sign, for the
stated reason: there `t_0` is far BELOW the surface temperature, here it is just under it.

**TWO PAIRS, ONE BINARY, 12 THREADS EACH AND BOTH ARMS OF A PAIR RUN CONCURRENTLY** — a restart
pair at FULL ramp and a from-scratch pair for the trajectory, because `buoyancy_ramp` =
`min(1, iter/300)` is the reason the first 4-iteration A/B of this knob measured nothing (ramp
0.013 there). Seeded from `output_vw0/atm_restart_0Ma_600.bin` (md5 `b0b7f85f`), a 600-from-scratch
run whose banner matches the post-revert defaults on every knob. All four arms exit 0, zero NaN.

| | restart 600 -> 700, **ramp 1.0** | from scratch 0 -> 100, ramp 0 -> 0.33 |
|---|---|---|
| **rms `ubud_buoy`, control** | 7.6830e-06 | 2.3050e-06 |
| **rms `ubud_buoy`, `_TREF=1`** | **7.7620e-06 (+1.03 %)** | **2.3290e-06 (+1.04 %)** |
| rms `ubud_pgf` | 2.8930e-04 both | 1.0190e-04 both |
| corr(pgf, buoy) | -0.4468 / -0.4400 | -0.2430 / -0.2338 |
| rms NET `rhs_u` | 2.8630e-04 both | 1.0220e-04 both |
| `max\|u\|`, every checkpoint | **identical to 6 digits** | **identical to 6 digits** |
| Precip / `r` / cRMS / sigma | 953.3 / +0.459 / 1417.6 / 2.31, both | 929.8 / +0.456 / 1379.6 / 2.25, both |
| 35-65 / 65-90 | 159.8 / 10.1 both | 160.3 / 10.2 both |
| **six cell amplitudes at iter 100** | — | **ratio 1.00000000 at ALL SIX latitudes** |

**THE +1.0 % IS PREDICTED BY THE FIELD, WHICH IS WHAT MAKES THIS A CONNECTION TEST RATHER THAN A
SWEEP.** The rms-weighted mean of the multiplier over the model's own temperature field gives
**+1.25 %** against a measured **+1.03 %**, on a one-longitude proxy for a global mean.
**AND THE PREDICTION'S SIGN WAS WRONG BEFORE IT WAS CHECKED**, recorded because this file records
those: the expectation written into `run_btref.sh` was that the term would go DOWN, on the
assumption that the temperature anomaly is largest near the ground. **46 % of the anomaly variance
sits ABOVE 3.3 km**, where the multiplier exceeds 1 — the rms anomaly peaks at 0.083 at 5 km, set
by the mid-tropospheric meridional gradient, against 0.097 in the single surface level. The
weighting lands on the half of the column the knob strengthens.

**THE RATIO IS RAMP-INVARIANT, WHICH IS WHY THE TWO PAIRS AGREE TO 0.01 POINTS** across a 6x
difference in `buoyancy_ramp`: the ramp multiplies both arms of a pair equally and cancels. So the
from-scratch pair is NOT under-powered for the ratio — only for the question of whether the larger
force changes the dynamics, and the restart pair answers that at full strength, with a null.

**WHAT IT MEANS. THIS IS THE CORRECT PHYSICS AND IT DOES NOT MATTER**, for the reason everything
else in this tree does not matter: the force is inert. The buoyancy is **2.7 % of the pressure
gradient by rms** on this branch, so a 1 % correction to it moves `rhs_u` by 0.03 %, and nothing
downstream moves at all. `ATM_BUOY_TREF` is verified connected, correctly sized, byte-clean and
stable; it stays **default OFF**, and flipping it would be a correctness change with a measured
null — the `ATM_METRIC_SIN_FLOOR` situation, which this tree did flip, on instruction.

**AND TWO STANDING FIGURES IN THIS FILE NEEDED CORRECTING TO GET HERE.**
1. **`ubud_buoy` is 2.7 % of `ubud_pgf`, not 0.03 %.** The 0.03 % (2.46e-05 against 8.23e-02,
   *"a factor of 3346"*, in *There is no thermal wind*) is a ratio of MAXIMA on `output_pmf_ctl`,
   a different configuration. By rms on the current default it is ninety times larger a fraction.
   Both are true of different statistics; quote which.
2. **`corr(pgf, buoy)` on the `=0` branch is NOT degenerate.** *The mechanism: the pressure opposes
   only 24 %* marks corr, slope and cancellation as meaningless there because they divide by the
   variance of a 7.7e-06 field. That rms is reproduced here exactly — good cross-validation — but a
   CORRELATION is scale-invariant, and over ~2.35e+06 cells it reads **-0.4468**, a real number:
   the pressure anti-correlates with the buoyancy on the shipped branch too, it is just opposing a
   force 37x smaller than itself. **Only the SLOPE is scale-sensitive.** The retracted word is
   "degenerate" as applied to `corr`.

### The revert is confirmed from scratch: `u` DECAYS and the cells are untouched

**THE QUESTION WAS PUT BY THE USER — *run it from scratch so I can see whether `u` is still growing
and disturbing the cells*. It is not, on either count** (2026-09-14, `output_bs_ctl`, the control
arm of the pair above, `nm` = 100 from scratch on the post-revert default, `checkpoint` = 10):

| iteration | 10 | 20 | 40 | 60 | 80 | **100** |
|---|---|---|---|---|---|---|
| **`max u-component`** | 0.1033 | 0.0748 | 0.0595 | 0.0544 | 0.0502 | **0.0466** |

**MONOTONE DECAY, HALVED OVER NINETY ITERATIONS**, against the `=1` branch's +2.79e-03 per
iteration. That is the 2026-09-11 `=0` trajectory (0.0595 -> 0.0253 over iterations 60-620)
reproduced from scratch on the current defaults.

**AND THE CELLS ARE NOT BEING DISTURBED, BY THREE INDEPENDENT READS.** (i) `ATM_CELL_ROT_DIAG`
prints the polar ascent/descent boundary at **every** checkpoint, stable at **76.6 N / 76.8 S**,
with **ZERO** occurrences of *"zonal-mean u does not change sign between 60 and 90 deg"* — the
message that appeared 56 times in a 600-iteration run under the runaway. (ii) The cell amplitudes
move -0.3 % (Hadley), -2.0 / +0.2 % (Ferrel) and -4.4 / -8.0 % (polar) over iterations 20 -> 100.
(iii) **The `Psi` peak height is IDENTICAL at every latitude at 20 and at 100** — 3316 / 4510 /
4988 / 4988 / 4075 / 4988 m — so there is none of the downward migration the runaway produced.
Closure is 0.0003 to 0.0048 throughout. **So the vertical structure the runaway destroyed by
iteration ~60 is intact at 100.**

**AND SURFACE EVAPORATION THEREFORE CANNOT DRIVE CONVECTION.** It moistens levels 0-3 and reaches
the momentum equation through nothing on the shipped branch. It also **never writes `t`**, so it
removes no latent heat and cannot cool the surface into stability either — the same shape as
`Q_Sensible`, which is written and read by nothing. Both halves of the surface energy exchange
are open, in opposite directions.

**THE VOLUME-VS-MASS EXPLANATION IS NOW MEASURED: REAL IN DIRECTION, FAR TOO SMALL TO BE THE
CAUSE** (2026-08-28). The arm that was said to be unreachable was reachable all along -- the TIME
LOOP never applies the pressure to the velocity, but `project_initial_velocity` DOES, and
`ATM_PSI_PROJ_DUMP=1` writes `Psi` either side of it. Measured across the initial projection with
`ATM_V_MASSBAL` on, so all arms start from `Psi(ground)` = 8.0210e+09:

| projection enforces | relaxations | after | change |
|---|---|---|---|
| `div(u)` — volume | 200 | 8.0038e+09 | -0.215 % |
| `div(rho u)` — MASS | 200 | 7.9860e+09 | **-0.436 %** |
| `div(rho u)` — MASS | 4 000 | 7.8258e+09 | -2.434 % |
| `div(rho u)` — MASS | 12 000 | 7.7834e+09 | -2.962 % |
| `div(rho u)` — MASS | 40 000 | 7.7671e+09 | **-3.166 %** |
| `div(u)` — volume | 40 000 | 7.8873e+09 | **-1.667 %** |

**MASS BEATS VOLUME BY 1.9x AT CONVERGENCE** (2.03x at 200 relaxations, 1.90x at 40 000), so the
explanation in `PressureSolverAtm.h:129` is confirmed in DIRECTION. **AND IT ACCOUNTS FOR 1.5
PERCENTAGE POINTS OF A 100 % NON-CLOSURE.** Even the mass projection, fully converged, leaves
96.8 % of `Psi(ground)` standing. Volume-vs-mass is a real contributor and NOT the cause.

**THE PROJECTION IS CONVERGED, AND THE MIDDLE OF THAT CURVE LIES.** Increments are +2.00, +0.53,
+0.20 points for 200 -> 4 000 -> 12 000 -> 40 000. Read at 4 000 alone it looks convergence-limited
and this file briefly said so; the plateau near -3.2 % is unambiguous by 40 000. **So item 72's
reading stands: the solver converges to a fixed point that is not divergence-free**, and ~97 % of
the non-closure is structural, outside any projection's reach. 40 000 relaxations is O(N^2) on a
181x361 grid, so this is not a sweep-count question.

**WHY `ATM_ANELASTIC` IS A NULL ON A FULL RUN, AND WHY THAT IS NOT A RESULT ABOUT CONTINUITY.** The port is
faithful — source `div(u*) + u*_r dln(rho_bar)/dr`, the matching operator term folded into the
existing `num_a` off-diagonal, base state built in `densities()` at line 514 and so available to
`project_initial_velocity` at line 554. It moves `Psi(ground)` **-0.006 %**. The reason is the
structural gap recorded above: in the time loop `PressureSolverAtm::run()` computes `p_dyn` and
**never applies `v <- v - grad(p)`**, so changing which continuity the PRESSURE solves for cannot
change the VELOCITY during a run. **Consequence for the volume-vs-mass diagnosis: it is
UNSUPPORTED, not confirmed.** The two-integrals measurement stands on its own, but the arm that
would have tested the explanation could not reach the velocity. Testing it needs the velocity
projected INSIDE the time loop — a change to how the model steps, not a knob.

`ATM_RHIE_CHOW` being a null on `Psi(ground)` is STRUCTURAL, not a failure to tune: `D4`
annihilates smooth fields by construction — that is the property that makes the knob safe — and
`Psi(ground)` is a domain-scale quantity. **So the collocated-grid checkerboard and the
streamfunction non-closure are NOT the same defect**, despite both having been attributed to
div/grad non-adjointness. At smooth scales the 2*dr and compact operators agree to O(dx^2), which
cannot produce a 40 % error.

`ATM_PRESS_SWEEPS` exists too and is deliberately separate from `ATM_PROJ_SWEEPS`: this
projection calls the solver 200 times, so one knob would make "10 sweeps in the time loop" also
mean 2000 relaxations at startup, and any comparison would differ in its INITIAL STATE as well
as in the quantity under test. ATHAD lost an attribution exactly that way.

## ⚠ ZeroCat, OneCat AND ThreeCat WERE DROPPED FROM THE SOURCE ON 2026-09-27 — ONLY TwoCat REMAINS

At the user's instruction: `CategoryIceScheme` accepts only 2 (TwoCat, the default) or -1 (none); any
other value is refused at config load and at setup with exit status 1. OneCat's precipitation went NaN in
~6 % of columns (the ocean evaporation re-pin then copied it into level-0 vapour, where no NaN detector
looks); ThreeCat's precipitation was a clamp residual (below); ZeroCat was unused. `ATM_ICE_RAW_FLUX`,
`ATM_ICE_LIMITERS`, `ATM_SS_DIAG` and `ATM_ONECAT_CLOUD_LIMIT` went with them. **This departs from the family
rule of identical files across the ATHAD forks, deliberately** — a fork keeps its own copies; the three
headers are in git history before the commit that removed them. The ThreeCat record below is kept as the
evidence the decision rests on; it describes code that is no longer in this tree.

## The ice scheme was ThreeCat for one day, and is TwoCat again since 2026-09-01

**`CategoryIceScheme` = 2 (TwoCat) IS THE DEFAULT AGAIN**, in `param.py` and in all four tracked
configs, at the user's instruction on 2026-09-01 and for the reason in the subsection at the end
of this section: **ThreeCat's precipitation is a clamp residual, not a sum of rates.** Set 3 to
get ThreeCat back; its three repairs are written or named and none is finished. The rest of this
section is the ThreeCat record, kept because it is what the revert was decided on.


`CategoryIceScheme` = **3** in `param.py` and in all four tracked configs (was 2). The user had
asked for this some days earlier and it had not been carried out; `param.py` still had the
ThreeCat line commented out above a live TwoCat line.

**"ThreeCat is BROKEN (NaN)" IS STALE.** Run from the accepted configuration's own iteration-600
checkpoint, 600 -> 700 at 24 threads: exit 0, **zero NaN**, `max|w|` **17.97 m/s** against the
+-100 clamp, 10 min 27 s. `TwoCatIceScheme.h:189` still carries a comment citing "the ThreeCat
NaN blow-up" as the reason for a floor it added; whatever that was, it does not reproduce here.

**IT OVER-PRODUCES BY 3.8x AND THE EXCESS IS ALMOST ENTIRELY SNOW**, from the same checkpoint at
iteration 700:

| | TwoCat | ThreeCat | NASA |
|---|---|---|---|
| **Precipitation** | ~1200 | **3749 mm/a** | **978** |
| P_rain | 738 | 1056 | |
| **P_snow** | **0.29** | **2470** | |
| P_graupel | 0 | 464 | |
| P_conv | 0.23 | 0.049 | |
| max cell, all species | 1.8e+04 | **9.46e+04 mm/a** (259 mm/d) | |

**So the flip is a 3.8x regression on the model's headline output and it was made deliberately,
at the user's instruction, with this measurement in front of it.** The snow is the whole story:
2470 against 0.29 mm/a. `P_graupel` alone (464-920 mm/a depending on the print parity) is half
of NASA's total precipitation. Every species pegs the same 9.46e+04 mm/a per-cell ceiling, so a
cap is binding somewhere in all three.
**IDENTIFIED 2026-09-01**: it is `IceSchemeCommon::P_max_flux` = 3.0e-3 kg/(m2 s), and it is
not merely binding -- it is what sets the answer. See below.
**THE SNOW FIX IS NOW PORTED (2026-08-31), AND IT CUTS THE SNOW BY 62 %.** `c4d1bd1`'s two
changes — `c_c_au` 4.0e-4 -> 1.0e-3 and the SNOW-side riming `c_rim` -> `c_rim/5` — applied to
`ThreeCatIceScheme`. Warm-side shedding keeps the full `c_rim`, exactly as in TwoCat. Six
iterations from the same checkpoint:

| mm/a | before the port | ported | NASA |
|---|---|---|---|
| P_rain | 1190 | 1118 | |
| **P_snow** | **2751** | **1047** (-62 %) | |
| P_graupel | 921 | 919 (untouched) | |
| **total** | **4862** | **3084** (-37 %) | **978** |

**AND THE SAME TREATMENT APPLIED TO THE GRAUPEL RIMING** (`S_g_rim`, which TwoCat has no
equivalent of), six iterations from the same checkpoint:

| mm/a | before any port | + snow port | **+ graupel port** | NASA |
|---|---|---|---|---|
| P_rain | 1190 | 1118 | **1118** | |
| P_snow | 2751 | 1047 | **1047** | |
| P_graupel | 921 | 919 | **578** (-37 %) | |
| **total** | **4862** | **3084** | **2743** | **978** |

Rain and snow are unchanged to four figures, so the term is cleanly separated. Graupel falls
only 37 % rather than 80 % because riming is one of several graupel sources — `S_g_agg`,
`S_g_shed` and deposition are untouched.

**STILL 2.8x NASA, AND THE SNOW FRACTION IS THE NEXT THING.** Rain 1118, snow 1047, graupel 578:
snow is **38 % of the total** against Earth's 5-10 %, where the same fix took TwoCat to 16 %. So
the port helped and did not finish the job in ThreeCat.

**THE COLD-SIDE GRAUPEL RIMING WAS ALSO USING THE SNOW CONSTANT, AND THAT IS NOW FIXED — BUT
GRAUPEL IS NOT RIMING-LIMITED.** `c_g_rim` = 4.43 exists, is named for graupel riming, and was
used ONLY by the warm-side shedding `S_g_shed`; the cold-side `S_g_rim` reached for `c_rim` =
18.6, **4.2x larger**. The two corrections were measured SEPARATELY so neither is confounded:

| arm, 6 iterations from iteration 600 | P_rain | P_snow | P_graupel | total | x NASA | snow frac |
|---|---|---|---|---|---|---|
| before any port | 1190 | 2751 | 921 | 4862 | 4.97 | 56.6 % |
| + snow port | 1118 | 1047 | 919 | 3084 | 3.15 | 33.9 % |
| + graupel `c_rim/5` | 1118 | 1047 | 578 | 2743 | 2.80 | 38.2 % |
| **+ graupel `c_g_rim/5`** | **1118** | **1046** | **515** | **2679** | **2.74** | **39.0 %** |
| *Earth / NASA* | *~880* | *~70* | *~0* | *978* | *1.00* | *5-10 %* |

**A FURTHER 4.2x CUT IN THE RIMING COEFFICIENT BUYS 11 %** (578 -> 515). The constant is now the
right one and the change is free, but it settles the question: **the remaining graupel is not
riming, it is `S_g_agg`, `S_g_shed` and deposition**, none of which the port touches. That was
already visible in the first graupel arm falling 37 % where an 80 % fall was the naive
expectation.

**WHAT IS LEFT IS SNOW.** 1046 mm/a, **39 % of the total** against Earth's 5-10 %, and the
riming fix that took TwoCat to 16 % has already been applied. ThreeCat has snow sources TwoCat
lacks — `S_s_agg`, and the graupel/snow exchanges — and none of them has been looked at.
Precipitation is 2.74x NASA and the composition is wrong in the same direction: rain 42 %,
snow 39 %, graupel 19 %, against roughly 90 / 7 / 0.

**AND ONE MORE GAP, NOT CLOSED: `ThreeCatIceScheme`'s AUTOCONVERSION IS STILL GRID-MEAN.** It
reads `S_c_au = c_c_au*(q_c - 0.0002)` — a hardcoded 0.2 g/kg threshold on the GRID MEAN, where
TwoCat/OneCat/ZeroCat were all made fraction-aware in `3ea78e3` and now use `ATM_QC_CRIT`
(default 0.05 g/kg) against the IN-CLOUD value `q_c/f`. Under the now-default `ATM_CLOUD_FRAC`
the grid-mean `q_c` peaks near 0.06 g/kg, so `q_c - 0.0002` is negative almost everywhere and
ThreeCat's autoconversion is effectively OFF — its rain comes from accretion and melting. This
is the fifth occurrence of the grid-mean defect and the one module that never got the fix.
**CLOSED 2026-09-01** -- ported, and it is worth -598 mm/a; see the subsection below.

**`CategoryIceScheme` = 3 in the config selects ThreeCat**, and every measurement in this file
dated on or before 2026-08-31, or after 2026-09-01, was taken on TwoCat. The ThreeCat arms are
the ones dated 2026-08-31 evening and 2026-09-01, and they are labelled.

### The snow question was the wrong question: EVERY ThreeCat number is a clamp residual

**THE SNOW FRACTION WAS TO BE CHASED THROUGH `S_s_agg` AND THE GRAUPEL/SNOW EXCHANGES, ONE
COEFFICIENT PER RUN. THE INSTRUMENT ANSWERED IT IN ONE RUN AND THE ANSWER IS THAT NO COEFFICIENT
IN THIS SCHEME IS THE LEVER** (2026-09-01). `ATM_SS_DIAG=1`, new, print-only, default off: the
per-term budget of all three fluxes, walked exactly as the scheme integrates them, with the
`max(0, ...)` floor, the `P_max_flux` cap and the temperature window charged to their own bucket
so that `sources - sinks + clamp = P_x(ground)` is an IDENTITY. It closes to 1e-3 mm/a against
numbers of 1e+10, and to 1e-12 once the fluxes are physical.

Six iterations from the accepted configuration's iteration-600 checkpoint, 24 threads, cos-lat
global means in mm/a, on the SHIPPED scheme:

| snow | `S_i_au` | `S_s_agg` | `S_s_rim` | `S_s_dep` | `S_r_cri` | net demand | clamp | ground |
|---|---|---|---|---|---|---|---|---|
| mm/a | 538 | **8.1e+09** | **1.1e+10** | -7.5e+08 | **5.5e+10** | **7.35e+10** | **-7.35e+10** | **1166** |

**THE CLAMP REMOVES 99.999998 % OF THE DEMAND AND THE GROUND FLUX IS WHAT IS LEFT OVER.**
`P_snow` = 1046 mm/a is not the sum of any set of microphysical rates; it is `P_max_flux` and the
zero floor, applied level by level to a demand seven orders of magnitude larger. That is why
cutting the snow riming by 5 bought 62 %, the graupel riming by 5 bought 37 %, and a further 4.2
bought 11 %: **a saturated term does not care about its coefficient.** Every species pegging the
same 9.46e+04 mm/a per-cell ceiling — recorded above as "a cap binds somewhere in all three" — is
this, and the cap is `IceSchemeCommon::P_max_flux` = 3.0e-3 kg/(m2 s).

**THE CAUSE IS DIMENSIONAL: ThreeCat DIVIDES EVERY FLUX BY ITS OWN GROUND VALUE BEFORE USING IT.**

    Rain = P_rain[i] / max(P_rain[0], 1e-6)

and then hands that RATIO to relations that are dimensional in kg/(m2 s). The clearest case is
the mass content of falling rain, `r_q_r = A_r*B_rad^(-8/9)*Rain^(8/9)`: with the raw flux a
typical 1e-5 kg/(m2 s) gives **7.8e-5 kg/m3**, an ordinary 0.08 g/m3 of rain water; with the
ratio, which the 1e-6 floor lets reach `P_max_flux`/1e-6 = **3000**, the same expression returns
**~2.5e+3 kg/m3 — denser than liquid water.** Every collection term is a power of these
quantities, so all of them inflate together, and `S_r_cri ∝ ice/m_i * Rain^(13/9)` inflates most.

**TWOCAT USES THE RAW FLUX** (`TwoCatIceScheme.h:241`), and so does the COSMO documentation the
constants come from. The normalisation is ThreeCat's alone and has been there since the initial
commit. It is also the origin of the "ThreeCat NaN blow-up": `P_snow_0` in a denominator with
`S_s_rim ∝ Snow` is a geometric amplifier down the column, which is exactly what `P_norm_floor`
and `P_max_flux` were added to contain. **Both contain the symptom, and the containment is now
the model's precipitation.**

**AND THERE ARE NO AVAILABILITY LIMITERS AT ALL.** TwoCat carries five — a proportional
cloud-water limiter, a proportional ice limiter, and per-species clips on `S_ev`, `S_s_dep` and
`S_s_melt`. ThreeCat has none, and its own riming comments cite "the proportional cloud-water
limiter" as the mechanism they act through: **the comments were ported and the limiter they
describe was not.** Nothing stops a sink removing more water than the cell holds; the only bound
is the floor and the cap, applied one level later to the integrated flux. Measured on the
dimensionally-repaired branch, rain evaporation demands **5074 mm/a against 1664 mm/a of rain
sources** — three times the water present.

**THREE CHANGES, MEASURED SEPARATELY SO NONE IS CONFOUNDED** (same checkpoint, 6 iterations,
24 threads, mm/a):

| arm | P_rain | P_snow | P_graupel | total | vs NASA |
|---|---|---|---|---|---|
| shipped ThreeCat | 1118 | 1046 | 515 | **2679** | 2.74x |
| **+ in-cloud autoconversion (NOW THE DEFAULT)** | 661 | 1050 | 521 | **2081** | 2.13x |
| + `ATM_ICE_LIMITERS=1` | 52 | 22.6 | 1.5 | **76** | 0.08x |
| `ATM_ICE_RAW_FLUX=1` alone | 0.003 | 0.69 | 0.0 | **0.73** | 0.0007x |
| `ATM_ICE_RAW_FLUX` + in-cloud autoconversion | 93.0 | 0.69 | 0.0 | **93** | 0.10x |
| + `ATM_ICE_LIMITERS` (all three) | 8.7 | 0.69 | 0.0 | **9.4** | 0.010x |
| *TwoCat, same checkpoint, same 6 iterations* | *359* | *2.4* | — | *362* | *0.37x* |
| *NASA* | | | | *978* | |

**THE IN-CLOUD AUTOCONVERSION IS FLIPPED ON** — it is `3ea78e3`'s repair, which TwoCat, OneCat
and ZeroCat all received and ThreeCat did not (gap 2 above), and it is the same defect in the
same place: `c_c_au*(q_c - 0.0002)` tests a 0.2 g/kg threshold against the GRID MEAN, which under
the default `ATM_CLOUD_FRAC` peaks near 0.06, so ThreeCat's autoconversion was **off**. With the
fractional form `f*c_c_au*(q_c/f - q_c_crit)` and the matching accretion it takes total
precipitation 2679 -> 2081 and rain 1118 -> 661.

**THE OTHER TWO ARE DEFAULT OFF, AND THE REASON IS NOT DOUBT ABOUT THE PHYSICS.** A ratio fed to
a dimensional law is wrong and a sink that removes water that is not there is wrong. But each,
alone or together, takes precipitation to **10-90 mm/a** — the flip pattern this file has now
recorded six times, where removing one error of a cancelling pair makes the model worse. Read
them as measured, not as ready.

**WHAT THE REPAIRED BRANCH IS LIMITED BY, WHICH IS THE NEXT THING.** With the fluxes physical the
budget is legible for the first time: rain sources are `S_c_au` **1602** and `S_ac` 98, and the
sink is `S_ev` at **-5074** — evaporation removes essentially the whole flux at every level,
because a small flux evaporates faster than it falls (`S_ev ∝ Rain^(4/9)` against an availability
∝ `Rain`). TwoCat from the same state has the same shape and survives it: sources 2955, `S_ev`
demand 11562, **11.8 % surviving** against ThreeCat's 0.5 %.

**THE CLAMP IS NOW SPLIT INTO FLOOR / CAP / WINDOW, AND IT IS A DIFFERENT MECHANISM ON EACH
BRANCH AND FOR EACH SPECIES** (2026-09-01, same probe, mm/a):

| | net demand | floor (injects) | cap (truncates) | window (deletes) | ground |
|---|---|---|---|---|---|
| **shipped** snow | 2.174e+10 | +1.23e+07 | **-2.175e+10** | -1.26e+05 | 1166 |
| shipped graupel | 6.290e+09 | +0.0 | **-6.289e+09** | -7.51e+04 | 517 |
| shipped rain | -3.827e+09 | **+6.294e+09** | -2.466e+09 | **0.0** | 730 |
| **repaired** snow | 491.1 | +4.6 | **0.0** | **-499.0** | 0.7 |
| repaired rain | -5920.9 | **+5929.9** | **0.0** | **0.0** | 9.0 |

**ON THE SHIPPED BRANCH IT IS THE CAP, AND NOTHING ELSE.** 99.94 % of the snow removal and
essentially all of the graupel removal is `P_max_flux`; the window accounts for 0.0006 %. So
"`P_snow` = 1046 mm/a is `P_max_flux` applied level by level" is now measured rather than
inferred.

**AND THE SHIPPED RAIN IS NOT TRUNCATED, IT IS MANUFACTURED.** Its net demand is NEGATIVE —
-3.83e+09 mm/a, because `S_r_cri` removes rain at 6.15e+09 — and the floor **injects
+6.29e+09 mm/a of rain that no source produced**, six million times NASA's entire precipitation,
to keep the flux non-negative. The cap then removes 2.47e+09 of it. The rain reaching the ground
on the shipped branch is the residue of an injection, not of a generation.

**THE CAP IS INERT ONCE THE FLUXES ARE PHYSICAL** — 0.0 for every species on the repaired branch,
which is the independent confirmation that `ATM_ICE_RAW_FLUX` is the right diagnosis: no cell
reaches 3.0e-3 kg/(m2 s) any more.

**THE WINDOW IS THE WHOLE OF THE SNOW LOSS ON THE REPAIRED BRANCH, AND ZERO FOR RAIN — WHICH
HALF-REFUTES THE PARAGRAPH THIS ONE REPLACES.** Snow: the column generates 491 mm/a and the
window deletes **499**, leaving 0.7 at the ground. Snow crossing the melting level is discarded
rather than melted, in a scheme that HAS `S_s_melt`. That half stands and is now measured.
**The rain half was wrong**: the window removes **exactly 0.0**, because `S_c_au` and `S_ac` are
both gated on `t_u >= m.t_0`, so no rain is ever FORMED above the freezing level for the window
to delete. "Rain formed above the freezing level never reaches the ground" described a flux that
does not exist.

**WHAT LIMITED THE REPAIRED RAIN WAS THE FLOOR, BECAUSE THE LIMITER WAS CHARGING THE WRONG
QUANTITY.** The first version of the clip read `m.P_rain.x[i][j][k]`, which at that point in the
loop is the PREVIOUS pass's value at this level. The sink computed at level i is not charged
against that at all: it is charged one level lower, as
`P_x[i-1] = clamp(P_x[i] + rho[i]*S_x[i]*dz[i-1])`, so the flux it can take from is `P_x[i]` —
which the iteration is about to compute from `P_x[i+1]` and `S_x[i+1]`, both already known — over
a layer mass `rho[i]*dz[i-1]`, not `rho[i]*dz[i]`.

**AND THE FIRST REPAIR OF IT OVER-CLIPPED, BY A FACTOR OF TEN.** Charging a sink against the
ARRIVING flux alone forbids a level from evaporating the rain it makes in that same level, and
rain that condenses and evaporates inside one layer is a real process. The mass constraint is
only that the flux must not go NEGATIVE, and the level's own sources enter the same expression
the sinks are subtracted from, so the availability is **arriving + this level's sources**.
ThreeCat + `ATM_ICE_RAW_FLUX` + `ATM_ICE_LIMITERS`, same probe:

| clip charged against | `S_ev` | floor | cap | window | ground rain | total precip |
|---|---|---|---|---|---|---|
| stale same-level value (first try) | -7620 | **+5930** | 0.0 | 0.0 | 9.0 | 9.4 |
| arriving flux only (over-clips) | -1653 | +0.0 | 0.0 | 0.0 | 5.3 | 5.5 |
| **arriving + local sources** | **-1585** | **+0.0** | **0.0** | 0.0 | **72.0** | **72.9** |

**EVERY GRAM NOW LEAVES THROUGH A NAMED TERM.** Floor and cap are EXACTLY zero for all three
species; the only non-rate remover left in the scheme is the SNOW temperature window, -498.6 of
a generated 499.6.

### The accepted configuration's 992 mm/a stands on 8116 mm/a of manufactured water

**THE SAME DEFECT IS IN TWOCAT, THE DEFAULT SCHEME, AND IT IS MEASURED ON THE ACCEPTED
CONFIGURATION ITSELF** (`ATM_ICE_LIMIT_ARRIVING`, new, default 0 = shipped; `config_accept.xml`,
`nm` = 100 from scratch, moist gate 0, 24 threads — the run that produced the 992 mm/a every
cloud, humidity and radiation constant accepted on 2026-08-31 was fitted against):

| TwoCat, iteration 100 | sources | `S_ev` | `S_r_frz` | clamp | `P_rain(ground)` | **Precip mean** |
|---|---|---|---|---|---|---|
| **shipped** | 2846 | **7749 (272 %)** | 2231 | **+8116 INJECTED** | 366 | **992.2** |
| **arriving + local sources** | 3097 | **2347 (76 %)** | **388** | **-0.66 (0.0 %)** | 122 | **369.2** |
| *NASA* | | | | | | *978* |

**THE HEADLINE NUMBER DOES NOT SURVIVE MASS CONSERVATION, AND THE ARITHMETIC IS WORSE THAN A
PERCENTAGE.** `S_ev` demands **272 % of every rain source in the model**, so the shipped rain
budget is NEGATIVE — 2846 of sources against 9979 of sinks — and what reaches the ground is not a
reduced version of the sources, it is what `max(0, ...)` manufactured: **8116 mm/a, 8.2x the
reported total and eight times NASA's entire precipitation.** The identity closes on it:
2846 - 9979 + 8116 = **983**, against a reported `Precip mean` of 992.

*An earlier version of this paragraph called the total "63 % floor injection", which conflates
two numbers. 63 % is what is LOST when conservation is enforced (992 -> 369). The injection
itself is 8116 — larger than the reported total, not a fraction of it.*

With each sink able to take only water that is there, the same configuration rains **369 mm/a,
38 % of NASA**, and the clamp is **0.0 %**: the budget closes on rates alone for the first time
in this tree.

**THE OFF-BRANCH IS UNCHANGED, VERIFIED ON THE SAME RUN.** The control re-run with the new binary
reproduces the old one to every printed digit — sources 2846.40 against 2846.41, `Precip mean`
9.922e+02 against 9.922e+02, `P_rain mean` 9.704e+02 against 9.703e+02 — the documented
fixed-thread-count non-determinism and nothing else.

**SO THE PRECIPITATION AGREEMENT WAS A SIXTH CANCELLING PAIR, AND IT IS THE ONE THAT MATTERED
MOST.** An over-large evaporation sink and a floor that manufactured water to feed it. Both of
this tree's NASA matches — the shipped 1046 and the accepted 992 — are now explained, and neither
was a result. **Do not quote either as validation.** What can be said after today is narrower and
firmer: the microphysics can be made mass-conserving, and when it is, this model rains about a
third of what Earth does.

### The evaporation was un-weighted, and weighting it recovers the whole number

**`S_ev` IS THE SINK THAT FORCES THE FLOOR, AND IT WAS SPREAD OVER THE WHOLE GRID BOX**
(`ATM_RAIN_AREA=<fraction>`, new, default 0 = shipped, both schemes). Rain falls in shafts, not
evenly; evaporation is local, so the grid-mean tendency of a shaft covering a fraction `f` is
`f*E(R/f)`, and because `E ∝ R^(4/9)` is SUB-linear the transform reduces it by `f^(5/9)`.
**Fifth occurrence of the grid-mean defect** — the same shape as the autoconversion (`3ea78e3`),
the saturation adjustment (`6d163a0`), the convective trigger and the updraft condensate. The
`(q_sat - c)` driver is left grid-mean, because the in-shaft humidity is not a quantity this
model carries, so the correction is a LOWER bound.

`config_accept.xml`, `nm` = 100 from scratch, 24 threads, mm/a:

| arm | sources | `S_ev` | clamp | **floor injected** | **Precip mean** |
|---|---|---|---|---|---|
| **shipped** | 2846 | **7746 (272 %)** | -8114 | **8128 (819 % of the total)** | **992.8** |
| shipped + area 0.10 | 2825 | 2315 (82 %) | -2445 | 2458 (279 %) | 880.5 |
| mass-conserving, no area | 3097 | 2347 (76 %) | -0.66 | ~0 | **369.2** |
| + area 0.30 | 2770 | 1493 (54 %) | -0.03 | 0.44 | 892.9 |
| **+ area 0.10** | 2718 | **1362 (50 %)** | **-0.01** | **0.20** | **975.8** |
| + area 0.05 | 2749 | 1494 (54 %) | 0.00 | 0.10 | 877.6 |
| *NASA* | | | | | *978* |

**A MASS-CONSERVING CONFIGURATION LANDS ON NASA.** `ATM_ICE_LIMIT_ARRIVING=1 ATM_RAIN_AREA=0.10`
gives **975.8 mm/a against 978, with the floor injecting 0.20 mm/a instead of 8128** — the first
time this model's headline output has been a difference of rates rather than a residue of
manufactured water. The identity closes exactly: 2718 - 1749 + 0.01 = **968.46**, the printed
`P_rain(ground)` to the digit.

**THE TWO KNOBS ARE A PAIR AND EITHER ALONE IS WORSE.** Conservation alone gives 369; area
weighting alone leaves 2458 mm/a of injection standing and still moves the total to 880. Sixth
time in this file that fixing one of a cancelling pair makes the model worse.

**AND THE AGREEMENT SITS ON A PEAK, NOT A PLATEAU — READ IT AS A FITTED CONSTANT.** 877.6 at
0.05, 975.8 at 0.10, 892.9 at 0.30: the response is NON-MONOTONIC and one step either way costs
10 %. Two effects oppose each other — a smaller `f` cuts `S_ev` by `f^(5/9)` but raises the flux
density `R/f` that `S_ev` is computed FROM, and the larger surviving flux then feeds back through
accretion (55 -> 84 -> 125 as `f` falls) and snowmelt (89 -> 18 -> 7.5). **0.10 was chosen
because it lands on 978**, and a single constant cannot represent both stratiform rain, which
covers most of a 1-degree box, and convective rain, which covers a few per cent. This is a
scaffold in exactly the sense `ATM_RH_MIN` is one.

**FLIPPED ON BY DEFAULT 2026-09-01, AT THE USER'S INSTRUCTION, AS A PAIR.**
`ATM_ICE_LIMIT_ARRIVING` 0 -> 1 and `ATM_RAIN_AREA` 0 -> 0.10. Both directions verified on
`config_accept.xml`, 24 threads:

| | `S_ev` | clamp | floor injected | `Precip mean` |
|---|---|---|---|---|
| **new default**, clean environment | 1362 (50.1 %) | -0.01 | **0.199 (0.0 %)** | **975.8** |
| `ATM_ICE_LIMIT_ARRIVING=0 ATM_RAIN_AREA=0` | 7748 (272 %) | -8116 | 8129 (819.2 %) | **992.4** |

The new default reproduces the measured arm to every printed digit (975.8, `P_rain(ground)`
968.46, `S_ev` 1362.00) and the restore reproduces the shipped branch to 0.04 % — the documented
fixed-thread-count non-determinism. **Setting those two variables back restores the old branch**,
and the `[RUN CONFIG]` banner prints both with `*` when they are compiled-in.

### Scored against the NASA FIELD at last, and the mean was hiding a tropical spike

**THE MODEL HAS BEEN COMPARED WITH `precipitation_NASA` BY ITS GLOBAL MEAN ALONE SINCE THE
BEGINNING.** The field is read into memory, written to VTK and printed as one scalar beside the
model's; the two have never been differenced. `printDataAtm` now scores them — cos-lat weighted
on the same weights `GetMean_3D` uses, so the model mean it reports IS the `Precip mean` above
it. Unconditional, one 2-D pass, `nm` = 100:

| | model mean | bias | **pattern r** | centred RMS | sigma model/NASA |
|---|---|---|---|---|---|
| **new default** | 975.8 | **-0.3 %** | **+0.456** | **1432** | **2.33** |
| `LIMIT_ARRIVING=0 RAIN_AREA=0` | 993.6 | +1.6 % | **+0.214** | 2016 | 2.97 |
| *NASA* | *978.3* | | | | |

**THE FLIP IS VINDICATED BY SOMETHING IT WAS NOT TUNED AGAINST.** The pattern correlation more
than DOUBLES, 0.214 -> 0.456, the centred RMS falls 29 % and the variance ratio moves toward 1 —
and none of that was visible in a mean that was already "right" on both branches. The land/ocean
partition is the clearest single line:

| mm/a | model, new default | model, old branch | NASA |
|---|---|---|---|
| **land** | **766.3** | **2217.0** | **782.3** |
| **ocean** | **1058.7** | **509.4** | **1055.8** |

**The old branch was 2.8x too wet over land and 2x too dry over ocean, and its global mean was
right to 1.6 %.** The injection was concentrated where the sub-cloud air is driest — over land —
so removing it repaired the partition almost exactly. That is the strongest evidence the flip is
a physics repair and not a re-tune: nothing in it knew about the land mask.

**AND THE REMAINING ERROR IS ALL ONE SHAPE: A TROPICAL SPIKE WITH NOTHING POLEWARD OF IT.**

| mm/a by \|latitude\| | 0-15 | 15-35 | 35-65 | 65-90 |
|---|---|---|---|---|
| **model** (new default) | **3352.5** | **261.9** | **157.1** | **7.6** |
| model (old branch) | 2611.5 | 954.6 | 111.1 | 7.2 |
| *NASA* | *1487.0* | *761.4* | *981.1* | *364.2* |

2.3x too much rain in the deep tropics, 3x too little in the subtropics, **6x too little in the
storm-track band and 48x too little at the poles.** `sigma` = 2.33 is that spike measured a
second way. **This is a CIRCULATION result, not a microphysics one**: mid-latitude precipitation
is made by baroclinic eddies, and this tree's recorded jet spin-down, its `Psi(ground)`
non-closure at ~40 % of the Hadley cell, and its dead convective scheme are exactly the items
that would starve 35-65 degrees. The microphysics work of 2026-09-01 has taken the water budget
as far as it can go on its own.

**SO THE GLOBAL MEAN WAS NEVER THE PROBLEM AND IS NOT THE TARGET.** Two configurations match it
to 2 % with pattern correlations of 0.21 and 0.46 and land/ocean splits that differ by a factor
of three. Quote `r`, `sigma` and the four bands, or quote nothing.

**WHAT IT IS AND IS NOT.** It IS: the microphysics conserving mass, one cancelling pair removed,
and the number no longer standing on an injection. It is NOT a validation — `nm` = 100 is 20
seconds of physical time, the 1000-iteration run had precipitation still climbing, and the
PATTERN has never been compared with the NASA field at all, only its global mean.

**THE FLOOR INJECTION IS NOW PRINTED IN EVERY RUN**, unconditionally, directly under
`Precip mean`, as an absolute figure and as a percentage of the reported total. On the shipped
branch it reads 819 %. It is a function-local static in `IceSchemeCommon` rather than a model
member, deliberately: adding a member moves `sizeof(cAtmosphereModel)` and that is the
stack-canary hazard.

**AND `ATM_SR_DIAG`'s GROUND BUCKET WAS UNDER-COUNTING, WHICH IS HOW THE IDENTITY EXPOSED IT.**
The budget closed on 983 while the print's own `P_rain(ground)` read 366. The ground value was
assigned AFTER the convergence test, and that test `break`s — so every column that settled on
that pass skipped its own assignment and contributed zero. Fixed: it is written before the test.
**The sources, sinks and clamp were never affected**, so every number quoted from this instrument
stands; only its ground column was low. Fourth instrument-shaped defect found by making a budget
close.

**AND THE FIX DOES NOT CLOSE TWOCAT COMPLETELY WHERE IT CLOSES THREECAT.** `S_r_frz` falls
2231 -> 388 because it is now clipped with the rest, but TwoCat's shipped code has no clip on it
at all; the residual -0.66 is 0.02 % and the remaining gap to NASA is a physics gap, not a clamp.

**READ EVERY NUMBER IN THIS SUBSECTION AS A SIX-ITERATION RESPONSE TO A FIELD THAT WAS SPUN UP BY
THE UNREPAIRED SCHEME**, not as a climate. The checkpoint's cloud, ice and vapour were made by
1e+10 mm/a of demand being clamped; six iterations is ~1.2 seconds of physical time and cannot
re-equilibrate them. The arms are comparable to each other because they start from one state, and
none of them is a prediction.

**SO THE DEFAULT WENT BACK TO TWOCAT ON 2026-09-01**, at the user's instruction, on this
evidence: the calibration record through 2026-08-31 was all measured against TwoCat, and TwoCat
is the only scheme here whose precipitation is made of rates rather than of caps. `= 3` restores
ThreeCat.

**AND TWOCAT HAS THE SAME DISEASE, FAR MILDER, WHICH THE REVERT DOES NOT CURE.** From the same
checkpoint (`ATM_SR_DIAG`, 6 iterations): sources 2955, `S_ev` demand **11562 -- 391 % of the
sources** -- clamp -11816, ground 350, **11.8 % surviving** against ThreeCat's 0.5 %. So
TwoCat's answer is also partly set by the `max(0, ...)` floor, by a factor of ~4 rather than
~1e+7, and its `S_ev` carries no rain-area fraction either. Reverting buys a scheme whose numbers
are MOSTLY rates, not one that is clean.

### The moisture transport, measured: a real Hadley cell, NO eddy transport, and precipitation decoupled from both

**`ATM_MFC_DIAG=1`, new 2026-09-09, print-only, default off.** The question it answers was put by
the user from a plot: *the precipitation PATTERN looks nothing like NASA's while precipitable water
looks right.* Those are consistent, and the reason is that they are different kinds of quantity.
**PW is a STATE** — temperature through Clausius-Clapeyron times a largely PRESCRIBED relative
humidity (`ATM_RH_PROFILE` plus the `ATM_RH_MIN` floor, both scaffolds chosen to land in the
observed band) — **while P is a FLUX**, and in equilibrium `P - E = -div(INT rho_v V dz)`, so the
GEOGRAPHY of precipitation is set by moisture CONVERGENCE. A model can hold exactly the right
amount of water and put the rain in the wrong places, and this tree does.

The probe integrates `PrecipitableWater`'s own integrand — vapour density `e/(R_v T)` with
`e = q p/ep` — times the horizontal velocity, from `i_topography` up, and takes the spherical
divergence. Run from `output_sp600ctl/atm_restart_0Ma_600.bin` on that arm's own branch
(`ATM_SATADJ_PHASE=0 ATM_BUOY_CONSISTENT=0`), 24 threads, mm/a:

| | MFC | P - E |
|---|---|---|
| global cos-lat mean | **-0.74** | +509.29 |
| rms magnitude | **1363.19** | 559.85 |
| **0-15 deg** | **+1455.31** | +1789.71 |
| **15-35 deg** | **-1224.19** | **+152.84** |
| **35-65 deg** | **+68.65** | +40.48 |
| 65-90 deg | -13.54 | -7.64 |
| **r(MFC, P-E)** | **+0.302** | *balance needs +1* |
| **regression slope** | **+0.150** | *balance needs +1* |

**THE GLOBAL MEAN IS -0.74 mm/a ON TERMS OF ±1400, WHICH IS THE OPERATOR'S OWN CONTROL** — a
divergence integrates to zero over a sphere, and it does.

**FINDING 1: THE CELLS ARE TRANSPORTING MOISTURE, AND THE TROPICAL BRANCH IS ABOUT THE RIGHT
SIZE.** 0-15 deg converges **+1455 mm/a** against the +1790 that `P - E` asks for, and 15-35 deg
diverges **-1224**. Convergence at the ITCZ, divergence in the subtropical descent: that is a
working Hadley overturning. **So "the precipitation pattern is wrong because the initial cell
structure is wrong" is REFUTED as stated** — the prescribed cell is moving water, at the right
sign and the right order, in the half of the globe where it exists. (What IS wrong with the
initial profile is separate and already recorded: it does not conserve column mass, leaving
`Psi(ground)` = 1.55e+11 where it must be zero, of which `ATM_V_MASSBAL` removes 94.8 %.)

**FINDING 2: THE PRECIPITATION DOES NOT FOLLOW THE TRANSPORT, AND THE SUBTROPICS PROVE IT.**
`r` = **+0.302** and the slope is **+0.150**, where moisture balance requires both to be 1. The
clearest single cell of evidence is 15-35 deg: **the model's own circulation exports 1224 mm/a of
moisture from a band that rains 153 mm/a MORE than it evaporates.** No column can do that. It is
possible here only because the water budget does not close — `P/E` = 1.78, and the surface source
is a re-pin rather than a flux (`waterVapourEvaporation` ASSIGNS `c[0]`, and the `E` in the budget
line is a Dalton diagnostic that drives nothing). **The rain is not being fed by the transport.**

**FINDING 3: IN MID-LATITUDES THE TRANSPORT IS SIMPLY ABSENT.** 35-65 deg convergence is
**+68.65 mm/a** against NASA's **981.1** of precipitation in that band — about **7 %** of what it
needs. That is the missing baroclinic eddy transport, measured as a MOISTURE SUPPLY rather than as
a rainfall shortfall, and it is the same defect the momentum budget reports as `wbud_advh`
**80x below** Coriolis. **The storm track is starved of water as well as of momentum.**

**AND THE SAME CONCLUSION FROM THE OTHER SIDE, IN ONE CORRELATION.** On the `nm` = 100 field,
cos-lat weighted over the globe: **r(model P, model PW) = +0.619 against r(NASA P, model PW) =
+0.344.** *(That PW was the frozen initial field; on the live field it is +0.608 / +0.623 / +0.667
at iterations 100 / 600 / 1200 against +0.344-0.348 — re-checked 2026-09-22, holds.)* The model's rain tracks its own column water about **twice as tightly** as real rain
tracks that same field — and better than it tracks the observed rainfall (r = +0.456). That is the
signature of precipitation being DIAGNOSED locally from what is in the column instead of being
DELIVERED where the water was carried. It is why the field comes out as a broad tropical maximum
where `q_sat` and the RH floor are both largest, with little poleward of it, and why
`sigma` = 2.33.

**SO "THIS IS A CIRCULATION RESULT, NOT A MICROPHYSICS ONE" NOW HAS A MECHANISM AND A NUMBER.**
The band table below says the model is 6x too dry at 35-65 deg; this says its moisture supply
there is 7 % of requirement. **And it is not reachable by a microphysics constant** — that work is
done, and it is what made the land/ocean partition right (766/1059 against 782/1056). It needs the
structural items: a pressure that answers the flow, thermal wind so eddies can grow, and
integration lengths this tree cannot presently afford.

**CAVEATS.** The MFC is an INSTANTANEOUS snapshot ten iterations past the checkpoint, not a time
mean, while `P` carries the 2dt sawtooth — the two printed parities agree to 0.03 % on MFC, so the
sawtooth is not in this term. The Earth radius is a literal in the probe (6.371e6 m) because this
tree has no named constant for it; the metric carries `r0` in units of `L_atm`. And the probe is
read-only: it allocates two 2-D scratch fields and writes no model array.


### The precipitation is NOT stable past iteration 600 — it resumes climbing, and the drift is entirely tropics and subtropics

**THE "STABLE BETWEEN 100 AND 600" BY-PRODUCT RECORDED BELOW DOES NOT EXTEND TO 1200**
(2026-09-09). Measured off `output_bctlL`, a 600 -> 1200 restart from
`output_twctl/atm_restart_0Ma_600.bin` at 24 threads that has been on disk since the
`ATM_BUOY_CONSISTENT` A/B: it was run as that arm's CONTROL, and the control's own trajectory was
never read. *Tenth occurrence of "the answer was in output nobody opened", and the second where
the output was a control rather than a probe.*

| iteration | 600 | 700 | 800 | 900 | 1000 | 1100 | 1200 |
|---|---|---|---|---|---|---|---|
| **Precip, high parity** | **998.4** | 1014.9 | 1032.1 | 1056.1 | 1084.4 | 1125.2 | **1181.5** |
| Precip, low parity | — | 921.2 | 933.8 | 953.7 | 977.7 | 1014 | **1062** |
| **pattern r** | +0.457 | +0.458 | +0.458 | +0.457 | +0.456 | +0.455 | **+0.453** |
| centred RMS | — | 1477.9 | 1495.9 | 1520.0 | 1547.1 | 1589.5 | **1652.2** |
| **sigma model/NASA** | — | 2.41 | 2.44 | 2.47 | 2.51 | 2.57 | **2.66** |
| *NASA* | *978.3* | | | | | | *978.3* |

*⚠ 2026-09-22: THIS DRIFT IS REMOVED BY `ATM_MC_EVAP_LIMIT=1` — it is the unbacked sub-cloud
evaporation's moistening accumulating through `MC_q`. See ★ B.10 ATTRIBUTED.*

**+18.4 % ON THE HIGH PARITY AND +15.3 % ON THE LOW ONE, MONOTONE, STILL CLIMBING AT 1200 — AND
EVERY SHAPE METRIC DEGRADES WITH IT.** The sawtooth amplitude is roughly constant (94 -> 120), so
this is not the 2dt alternation collapsing the way the pre-flip run's did; both parities rise
together.

**AND THE DRIFT IS ONE SHAPE: THE TROPICAL SPIKE GROWING, WITH THE STARVED BANDS FROZEN.**

| mm/a by \|latitude\| | 700 | 900 | 1100 | 1200 | change | NASA |
|---|---|---|---|---|---|---|
| **0-15** | 3479.5 | 3589.3 | 3758.9 | **3896.2** | **+12.0 %** | 1487.0 |
| **15-35** | 285.7 | 329.1 | 413.6 | **483.3** | **+69.2 %** | 761.4 |
| **35-65** | **156.5** | **156.5** | **156.4** | **156.3** | **-0.1 %** | 981.1 |
| 65-90 | 7.5 | 7.4 | 7.4 | 7.3 | -2.7 % | 364.2 |
| land / ocean | 815.0 / 1094.0 | 847.9 / 1138.5 | 903.7 / 1212.9 | 955.4 / 1271.1 | +17.2 / +16.2 % | 782.3 / 1055.8 |

**156.5 -> 156.3 IS THE FIFTH OCCURRENCE OF THAT NUMBER**, and it is now measured over 600
iterations of free drift rather than across a knob: the storm-track band does not move whatever
happens, which is *no dynamical change can move a precipitation band in this tree* arriving from
the other direction. The 15-35 deg band gaining 69 % while 35-65 gains nothing is the model
walking AWAY from the observed distribution, not toward it — the subtropics are already 3x too
dry, but they are gaining rain that belongs 20 degrees poleward.

**AND IT IS A CONVERSION-EFFICIENCY DRIFT, NOT A MOISTENING — precipitable water is 30.27 mm at
EVERY checkpoint**, unchanged to four figures while precipitation rises 18 %. *⚠ Re-checked
2026-09-22: that 30.27 was the frozen initial value. Live, PW rises 30.84 -> 31.63 (+2.6 %) over
this window; the conclusion survives — see the re-check table under* ⚠⚠ PRECIPITABLE WATER WAS
COMPUTED ONCE. Same signature as
the pre-flip 1000-iteration run recorded under `ATM_CLOUD_FRAC` below ("the precipitation is
growing four times faster than the condensate that feeds it"), so the 2026-09-01 mass-conservation
flip did not cure it — it deferred it past iteration 600.

**CONSEQUENCE FOR EVERY NUMBER IN THIS FILE, AND IT IS NARROW BUT REAL.** Nothing is retracted:
the arms are comparisons at a fixed iteration count against a control at the same count, which is
what makes them valid, and the knob measured against this control moved precipitation **-0.3 %**
where the control drifted **+18 %**. What changes is that **an absolute precipitation figure from
this tree is only meaningful with its iteration count attached**, and 600 is not a converged
state — it is a point on a curve that is still rising. The same warning already stands on the
accepted configuration's 992 mm/a; it now applies to the 998.4 that replaced it.


## The jet spin-down is the radial Shapiro filter, measured two ways and 100 % attributed

**THE JET IS NOT SPINNING DOWN. IT IS BEING FILTERED AWAY** (2026-09-01). Over the 1000-iteration
run the zonal-wind maximum falls **27.58 -> 18.55 m/s** and its core **sinks 9007 -> 5512 m**, in
a quasi-linear decay that shows no sign of equilibrating.

**THE ATTRIBUTION WAS ALREADY WRITTEN AND NOBODY HAD OPENED IT.** That run left 45
`w_momentum_budget_*.csv` files in `output_spin1000/`. At the jet core (31S, 4988 m,
`wbar` = 16.48 m/s), per iteration:

| stage | dw, m/s |
|---|---|
| **`dw_radial`** — the radial (vertical) Shapiro filter | **-3.707e-03** |
| `dw_dyn` — ALL the physics: PGF + Coriolis + advection + diffusion + drag | **-8.47e-06** |
| `dw_polar`, `dw_orog` | 0.000 — the jet sits at 31 deg, outside both |
| sum of the four captured stages | -3.715e-03 |
| **actual `wbar` change, 980 -> 1000** | **-3.750e-03** |

The budget closes to 99.1 %, and a NUMERICAL SMOOTHER is **99.8 % of what it captures, 437x the
entire resolved dynamics.** *Seventh occurrence of "the answer was in output nobody opened".*

**AND THE A/B CONFIRMS IT EXACTLY, ON A KNOB THAT WAS ADDED FOR THIS ON 2026-07-21 AND NEVER
SWEPT.** `ATM_RADIAL_SHAPIRO_STRENGTH` (default 1.0) appears in no results table in this file.
Four arms, 600 -> 700 from the same checkpoint, 24 threads:

| strength | jet at 620 | jet at 700 | decay over 80 iters | per 20 iters |
|---|---|---|---|---|
| **1.0 (shipped)** | 18.4293 | 17.9733 | **0.4560** | 0.1140 |
| 0.5 | 18.4842 | 18.2586 | 0.2256 | 0.0564 |
| 0.25 | 18.5120 | 18.3941 | 0.1179 | 0.0295 |
| **0.0 (off)** | 18.5396 | **18.5388** | **0.0008** | 0.0002 |

**EXACTLY LINEAR IN THE STRENGTH** — 0.456 x 0.5 = 0.228, x 0.25 = 0.114, x 0 = 0 — and with the
filter off the jet is FROZEN to four decimal places, 570x less decay. **The spin-down is the
filter and nothing else.**

**THE MECHANISM IS THE STRETCHED GRID, AND IT EXPLAINS THE SINKING CORE.** `dw_radial` down the
31S column: **+9.1e-04 at 1211 m, +2.0e-03 at 2163 m** — the filter ADDS momentum on the lower
flank — then **-3.7e-03 at the 4988 m core and -5.6e-03 at 6719 m**, removing most ABOVE the
maximum. A smoother eating a vertical maximum takes from the peak and gives to the flanks; the
removal is top-heavy because the filter is uniform in INDEX space while the layer spacing runs
from 38.9 m at the bottom to over a kilometre aloft. **This tree's stretch spread is 23.21x, the
worst in the family**, so the same filter is far harsher in physical terms at the top of the jet
than at its base — and the maximum migrates downward, 9007 -> 5512 m.

**AND THERE IS NO GENERATION TERM, WHICH THE FILTER HAS BEEN HIDING.** At strength 0 the jet does
not recover, it FREEZES: nothing damps it and nothing drives it. **Removing the filter stops the
decay; it does not give the model a jet that is maintained by a temperature gradient**, and the
thermal-wind balance that maintains a real jet is not acting here.
**THE `pgf` = 1.5e-11 THAT WAS QUOTED HERE AS THE EVIDENCE IS AN IDENTITY, NOT A MEASUREMENT**
(2026-09-02) — it is the ZONAL pressure gradient in a ZONAL MEAN, which is zero over a periodic
domain by construction. The CONCLUSION survives and is now measured in the right equation: see
*There is no thermal wind* below, where the MERIDIONAL `pgf`/`coriolis` is 2.5e-05 and the cause
is that no term in the horizontal momentum equations carries the temperature at all.

**THE FROM-SCRATCH TEST HAS NOW BEEN RUN, THE GUARD HOLDS AT QUARTER STRENGTH, AND THE JET IS
23 % STRONGER — AND IT BUYS NOTHING IN MID-LATITUDE RAIN** (2026-09-01, default TwoCat
configuration, `config_accept.xml` at `nm` = 600, moist physics from iteration 0, 24 threads,
62 min per arm). Zonal-mean jet above 3 km, from the run's own budget files:

| iteration | 20 | 160 | 320 | **600** | core height at 600 |
|---|---|---|---|---|---|
| **strength 1.0** | 26.488 | 22.573 | 20.422 | **18.303** | **5513 m** |
| **strength 0.25** | 27.190 | 25.590 | 24.277 | **22.599** | **6719 m** |

**BOTH ARMS RAN 600 ITERATIONS FROM SCRATCH, EXIT 0, ZERO NaN** — past 155, 357 AND 483, the
three documented failure points. `max|u|` ends at 0.0412 against the control's 0.0237: larger, as
expected from a weaker filter, and three orders below anything resembling the +-100 m/s coastal
blow-ups the guard exists for. **At quarter strength the guard still holds.**

**BUT THE ATTRIBUTION IS WEAKER HERE THAN THE RESTART TEST SAID, AND THE TWO DISAGREE.** Over the
settled late stretch (iterations 400 -> 600) the decay is **0.674 per 100 iterations at strength
1.0 and 0.517 at 0.25**. Fitting `decay = A*s + B`, the filter-proportional part is A = 0.210 and
the residual **B = 0.464 — so the filter is only 31 % of the late decay here**, against ~100 % in
the 600 -> 700 restart test where strength 0 froze the jet outright. The two measurements are on
different configurations (ThreeCat restart vs TwoCat from scratch) and different fields, and the
from-scratch core is still migrating downward in BOTH arms at iteration 600, so part of `B` is
plausibly the analytic initial condition still adjusting rather than a steady drain. **The
discrepancy is real and unexplained; the clean resolution is a strength-0 arm on THIS
configuration, and it has not been run.**

**AND THE STORM TRACK DOES NOT COME BACK. AT ALL.**

| iteration 600 | Precip | pattern r | 0-15 | 15-35 | **35-65** | 65-90 |
|---|---|---|---|---|---|---|
| strength 1.0 | 998.4 | +0.457 | 3432.2 | 271.0 | **156.6** | 7.5 |
| strength 0.25 | 1001.4 | +0.461 | 3443.0 | 272.0 | **156.6** | 7.5 |
| *NASA* | *978.3* | | *1487.0* | *761.4* | ***981.1*** | *364.2* |

**156.6 in both arms, identical to four figures**, with `r` moving 0.457 -> 0.461 and the
land/ocean split unchanged. **A 23 % stronger, 1.2 km higher jet buys nothing.** That is the
prediction made before the run and it is confirmed: the jet is unmaintained whether or not it is
being eroded, and **the eddies are STARVED, not damped.** (The `pgf` = 1.5e-11 first cited here is
the wrong instrument — see below — but the eddy statement stands on `wbud_advh` = +4.0e-08 against
`wbud_cor` = -3.2e-06, 80x smaller.)
Easing the filter preserves the shear; it does not create the baroclinic growth that turns shear
into rain. **Do not expect a filter setting to fix the 35-65 degree band.**
**AND THE 156.6 IN BOTH COLUMNS IS NOT EVIDENCE ABOUT THE EDDIES AT ALL — corrected 2026-09-03.**
`ATM_TW_BALANCE` has since produced a jet **71 % stronger and relocated INTO this band**, and the
35-65 deg precipitation moved **0.013 %**. 600 iterations is 120 s, over which a 0.33 m/s meridional
flow carries a parcel **36 metres**, so no dynamical arm of this length can move a precipitation
band whatever it does to the circulation. The eddy statement stands where it was measured, in the
momentum budget; the precipitation columns of this table measure the advective displacement. See
*The balanced initial state DOES give this model a mid-latitude jet* below.

*Useful by-product*: the control is `Precip` 998.4 at `r` = 0.457 after 600 iterations against
975.8 at `r` = 0.456 at `nm` = 100 — so under the 2026-09-01 defaults the precipitation field is
STABLE between iterations 100 and 600, where the pre-flip 1000-iteration run climbed 992 -> 1215.
**AND IT IS NOT STABLE PAST 600**: over 600 -> 1200 the same configuration climbs **998.4 -> 1181.5
(+18.4 %)**, monotone and still rising, with `r` 0.457 -> 0.453 and sigma 2.41 -> 2.66. See *The
precipitation is NOT stable past iteration 600* above.
And both arms wrote `atm_restart_0Ma_600.bin`, the first spun-up checkpoints on the CURRENT
default configuration; every probe before this restarted from a ThreeCat-conditioned state.

**AND THE PRECIPITATION NUMBERS IN THOSE FOUR ARMS ARE WORTHLESS — WRONG CONFIG, MY ERROR.** They
were run from `config_ggrim.xml`, which is a ThreeCat probe with the raw-flux and limiter knobs
OFF, so all four report ~13300 mm/a at `r` = -0.02: ThreeCat's clamp residual, identical across
arms because the clamp does not care about the jet. **The storm-track question — does easing the
filter recover the 35-65 deg band, 157 against NASA's 981 — is UNANSWERED**, needs the default
TwoCat configuration, and needs far longer than 100 iterations because baroclinic eddies have to
grow before they rain.

## The six-cell structure: the model never had one, and now it does at initialisation

**THE USER FOUND THIS BY LOOKING AT `output_sp600on`** (2026-09-09): the Hadley/Ferrel cells are
squeezed and the polar cells absent. Measured, `Psi` at ~5 km, 1e9 kg/s, over that run:

| iteration | 75N | 45N | 15N | 15S | 45S | 75S |
|---|---|---|---|---|---|---|
| 20 | -2.6 | **+98.9** | **-142.0** | +123.4 | **-109.6** | +1.9 |
| 600 | **+1.5** | +68.7 | **-44.8** | +39.8 | -78.4 | **-1.5** |

**Hadley falls to 31 %, Ferrel to 69 %, and the polar cells SIGN-FLIP into noise.** Three separate
defects, and they needed separating before any of them could be fixed.

### 1. The radial Shapiro filter erases the cells, exactly as it erases the jet

`v_momentum_budget_600.csv` was already on disk and had never been read for this. At 15N:

| z | `vbar` | `dv_radial` | `dv_dyn` (ALL physics) | ratio |
|---|---|---|---|---|
| 3316 m | +0.90 | -3.55e-04 | -2.59e-05 | 13.7 |
| **6719 m** | **-0.60** | **+7.74e-04** | **+9.71e-07** | **796** |
| 9007 m | -0.51 | +7.33e-04 | +4.77e-06 | 154 |

The filter pushes BOTH branches toward zero, and at the Ferrel core it is 1.4x the dynamics AND
OPPOSITE IN SIGN — the physics is trying to maintain that cell and the filter is beating it.
**`ATM_RADIAL_SHAPIRO_STRENGTH_VW`** (default = the global knob, bit-identical) applies the filter
to `v`/`w` only, leaving `u`'s CFL guard at full strength — the hazard and the damage are in
different components. Measured 20 -> 200: Hadley -40.3 % -> **-25.0 %**, Ferrel 45S -15.2 % ->
**-3.5 %**. Fitting `decay = A*s + B` gives A = 20.4, B = 19.9, so **about half the Hadley decay is
the filter**.

### The filter changes the cell's SHAPE, not just its size, and it eats the UPPER branch

**ASKED 2026-09-12** — *"what drives the cell shape to change from iter=0 to iter=400 that much,
the initial velocity profile is completely gone and I thought it only would change the size but
not the form"*. **The expectation is right about the PHYSICS and the acting term is not physics.**
Measured on `output_pdc600` (600 from scratch, `_VW=0.25`), normalised by the cell amplitude so
size is divided out, at 15N:

| normalised `Psi`-`Psi`(gnd) | 0.13 km | 0.82 | 2.41 | 3.32 | **4.51** | 6.09 | 8.17 | **10.93 km** |
|---|---|---|---|---|---|---|---|---|
| iter 20 | -0.046 | -0.309 | -0.777 | -0.922 | **-1.000** | -0.942 | -0.674 | **-0.188** |
| iter 400 | -0.049 | -0.330 | -0.813 | -0.951 | **-1.000** | -0.842 | -0.436 | **-0.068** |
| change | 6 % | 7 % | 5 % | 3 % | — | **-11 %** | **-35 %** | **-64 %** |

**BELOW THE MAXIMUM THE SHAPE IS INVARIANT TO A FEW PER CENT AND ABOVE IT THE RETURN BRANCH IS
ERASED.** In `vbar` itself the asymmetry is starker: at 10.93 km it goes **-1.110 -> -0.379,
-66 %**, against the 938 m branch's **+0.972 -> +0.846, -13 %.** The amplitude falls 16 %. So the
cell is not decaying, it is becoming BOTTOM-HEAVY, and the `Psi` maximum duly migrates downward —
4988 -> 4510 -> 4075 m over 500 iterations, the same thing the jet does over 1000 (9007 -> 5512 m).

**ONE VARIABLE SAYS IT IS THE FILTER AND NOTHING ELSE** (`output_bcs0` `_VW=0.25` against
`output_vw0` `_VW=0`, both `BUOY_CONSISTENT=0`, 600 from scratch, one binary), normalised `Psi` at
15N, iteration 20 -> 400:

| | 4.51 km | 4.99 | 5.51 | 6.09 | 6.72 | **7.41 km** | amplitude |
|---|---|---|---|---|---|---|---|
| `_VW=0.25`, iter 20 | -1.000 | -1.000 | -0.982 | -0.942 | -0.879 | **-0.791** | 109.32 |
| `_VW=0.25`, iter 400 | -1.000 | -0.976 | -0.925 | -0.841 | -0.727 | **-0.588** | 91.28 (**-16.5 %**) |
| `_VW=0`, iter 20 | -0.998 | -1.000 | -0.985 | -0.949 | -0.891 | -0.807 | 112.55 |
| **`_VW=0`, iter 400** | **-0.998** | **-1.000** | **-0.985** | **-0.949** | **-0.890** | **-0.806** | 111.31 (**-1.1 %**) |

**With the filter off the profile is IDENTICAL TO THREE DECIMALS AT EVERY LEVEL after 380
iterations.** So the filter is the whole of the shape change as well as ~90 % of the amplitude
decay — *the earlier result that `_VW=0` "freezes the Hadley cells" is stronger than recorded: it
freezes their FORM too.*

**AND THE REASON IT IS TOP-HEAVY IS THE STRETCHED GRID, MEASURED RATHER THAN ARGUED.** A 1-2-1
filter removes the INDEX-space second difference, and that is the quantity the 23.21x stretch
inflates aloft. Down the 15N column at iteration 400:

| z | 938 m | 2163 | 3316 | 4988 | 6719 | 8173 | **9007** | 9923 |
|---|---|---|---|---|---|---|---|---|
| layer `dz` | 124 m | 238 | 346 | 501 | 662 | 797 | 875 | 960 m |
| `(dz/dz_0)^2` | 10 | 38 | 79 | 166 | 289 | 420 | **505** | 608 |
| **1-2-1 `d2(vbar)`** | -0.0041 | -0.0049 | -0.0152 | -0.0159 | +0.0550 | +0.0956 | **+0.0905** | +0.0611 |
| `dv_radial` /iter | -4.7e-05 | +1.5e-05 | +1.8e-05 | -2.8e-04 | +9.2e-05 | +6.1e-04 | **+7.6e-04** | +7.9e-04 |
| \|`dv_radial`/`dv_dyn`\| | 1.1 | 0.4 | 0.7 | 30 | 145 | 290 | **17 679** | 382 |

**The profile is SMOOTH IN METRES and sharply curved PER INDEX aloft** — `|d2(vbar)|` is 0.004 to
0.005 below 2 km and **0.09 to 0.10 at 8-9 km, a factor of 20** — because the levels there are
eight times further apart. `dv_radial` carries the SAME SIGN as `d2(vbar)` at every level, which is
the mechanism identified rather than inferred: on the upper branch `vbar` is negative and
`dv_radial` is POSITIVE, i.e. pushed toward zero, at **145 to 17 700x the entire resolved
dynamics**, where below 3.3 km it is comparable to them (0.4-1.1x).

Integrating the tendencies over iterations 20-480 at 15N (budget written every 20 iterations, so
this is a RANKING and not a closed budget — a rectangle rule on a decaying rate closes to 134 % on
the upper branch and 38 % on the lower):

| 15N | actual `vbar` change | `dv_radial` | `dv_dyn` (ALL physics) | `dv_orog` |
|---|---|---|---|---|
| **10.93 km, upper branch** | **+0.731 m/s** | **+0.980** | **+0.0007** | 0.000 |
| 0.94 km, lower branch | -0.127 m/s | -0.025 | -0.021 | -0.002 |

**On the upper branch a numerical smoother is 1400x the whole of the resolved dynamics; on the
lower branch the two are comparable and both are small.** That 66 %-against-13 % asymmetry IS the
change of form. **A smoother does not scale a profile, it reshapes it** — and one that is uniform
in index space on this tree's grid reshapes it from the top down.

### `ATM_RADIAL_SHAPIRO_STRENGTH_VW=0` freezes the Hadley cells, and the poles resist

**THE FILTER IS ~90 % OF THE TROPICAL CELL DECAY AND ~10 % OF THE NORTHERN POLAR ONE**
(2026-09-11, `output_vw0` against `output_bcs0`, ONE VARIABLE — `_VW` 0.25 -> 0 — same binary
`cli/atm_rot600`, both `nm` = 600 from scratch with `BUOY_CONSISTENT=0`, `CELLS_FROM_PSI=1`,
`V_MASSBAL_STRIDE=1`, `TROPO_INDEX_FIX=1`). Detrended cell decay, iteration 20 -> 600:

| | 75N | 45N | 15N | 15S | 45S | **75S** |
|---|---|---|---|---|---|---|
| `_VW=0.25` | -22.0 % | -20.4 % | **-20.3 %** | -20.8 % | -9.3 % | **-61.2 %** |
| **`_VW=0`** | **-20.5 %** | **-6.9 %** | **-1.7 %** | **-1.7 %** | **-2.7 %** | **-33.6 %** |

**THE HADLEY CELLS ESSENTIALLY FREEZE — 20.3 % -> 1.7 %, A 12x REDUCTION** — and the Ferrel cells
go 20.4 % -> 6.9 %. That is the jet result reproduced in the meridional circulation: easing the
radial Shapiro filter does not slow the decay, it removes it.

**AND IT COSTS NOTHING IN STABILITY.** 600 iterations from scratch, exit 0, **zero NaN**, straight
through iterations **155, 357 and 483** — this tree's three documented failure points — and
`max|u|` is **identical to `bcs0` to five figures** (0.025303 against 0.025298). The CFL guard the
filter exists for lives on `u`, which `_VW` does not touch: *the hazard and the damage really are
in different components*, and this is that claim measured at zero rather than at quarter strength.

**THE TWO POLAR BANDS RESIST, AND THAT IS THE RESIDUAL `B` TERM MADE CONCRETE.** 75N moves only
-22.0 -> -20.5 % and 75S still loses **33.6 %**. So yesterday's fit `decay = A*s + B` was right
that a substantial `B` exists, and it is now located: **`B` is concentrated at the poles**, where
`dv_orog` — the OROGRAPHIC Shapiro filter — is **16x the dynamics at 75S** on `bcs0`'s own budget.
The filter accounts for the tropics and the mid-latitudes; something else, most likely orographic,
accounts for the poles. Not chased.

**WHAT THIS IS NOT.** It stops the cells WEAKENING; it does not give the model a circulation that
anything MAINTAINS. The meridional `pgf` is **-2.4e-09 against Coriolis -4.2e-05**, four orders,
so with the filter off the cells FREEZE at their initial value rather than being sustained — the
same ceiling the jet hit at strength 0. **Default stays at the global knob** (bit-identical): what
is measured is 600 iterations on a non-default configuration (`CELLS_FROM_PSI=1`), and nothing has
been run at `_VW=0` on the shipped default.

### ★ THE ATMOSPHERE CONVERGES WITH `_VW=0`, AND IT HAS NEVER CONVERGED WITH THE FILTER ON

**`converged` = 1 IN EXACTLY THE TWO `_VW=0` ARMS AND IN NONE OF THE SIX `_VW=0.25` ONES**
(2026-09-12). This tree's convergence monitor has read `converged` = 0 in every atmosphere run
ever recorded, and the standing note says *"circulation never fully converges"*. It converges when
the radial Shapiro filter is off on `v`/`w`, at iteration ~225, and then holds for 375 more:

| 600 from scratch | `_VW` | `BUOY_CONSISTENT` | ceiling | **mean KE m2/s2** | **drift KE %** | **conv** |
|---|---|---|---|---|---|---|
| **`output_vw0`** | **0** | 0 | 3.0 | **36.369** | **0.052** | **1** |
| **`output_vw0pdc`** | **0** | **1** | **50** | **36.434** | **0.016** | **1** |
| `output_bcs0` | 0.25 | 0 | 3.0 | 19.329 | 4.145 | 0 |
| `output_tr600d` | 0.25 | 1 | 3.0 | 19.401 | 4.052 | 0 |
| `output_pdc600` | 0.25 | 1 | 50 | 19.399 | 4.057 | 0 |
| `output_ms600on` / `ms600ctl` / `cellpsi` | 0.25 | 1 | 3.0 | 27.58 | 3.51 | 0 |
| `output_sp600ctl` / `twctl` | 0.25 | 0 | 3.0 | 20.499 | 5.591 | 0 |

**NEITHER THE BUOYANCY BRANCH NOR THE CEILING MATTERS — 36.37 against 36.43 across `BUOY` 0/1 AND
ceiling 3/50, both converged; 19.33 / 19.40 / 19.40 across the same, none converged.** The one
variable that separates the table is `_VW`.

**THE MECHANISM IS THAT THE FILTER IS A CONTINUOUS KE SINK, AND IT IS REMOVING HALF THE MODEL'S
KINETIC ENERGY.** The filtered arms hold **53 %** of the unfiltered KE and are still draining at
**~4 % per 100 iterations at iteration 600**: `pdc600` runs 30.87 -> 25.55 -> 23.32 -> 21.87 ->
20.80 -> 19.95 -> 19.40, monotone, **-37 % over the run**. `vw0pdc` runs 36.482 -> 36.462 ->
36.448 -> 36.4448 -> 36.4444 -> 36.4402 -> 36.434, i.e. **flat to 0.13 % over 575 iterations**.
*A model losing 4 % of its kinetic energy every hundred iterations cannot converge, and that is
the whole of why this one never did.*

**⚠ AND `output_vw0` HAS BEEN ON DISK SINCE 2026-09-11 CARRYING THIS RESULT.** It was run to answer
the CELL-decay question, its `convergence.csv` was never opened, and the cell answer was written up
without it. **Fourteenth occurrence of "the answer was in output nobody opened", and the largest:
the first converged atmosphere in this tree sat unread in a run made for something else.**

**WHAT IT COSTS, AND IT IS ONE NUMBER.** `max|w_u|` goes **19.77 -> 40.60 m/s**, 2.05x — the zonal
wind is no longer being filtered away — and it EQUILIBRATES rather than running away: -29.8, -36.2,
-35.4, -41.1, -40.8, **-40.6** over the run, flat-to-falling from iteration ~400, at **41 % of the
+-100 clamp**. `max|u|` is **1.296528 against 1.296571**, identical to five figures, so **`_VW` has
nothing to do with the radial runaway** — that is `ATM_BUOY_CONSISTENT` and nothing else, confirmed
on a third pair. Exit 0, zero NaN, through 155, 357 and 483.

**AND THE CELLS REPRODUCE THE RECORDED `_VW=0` FIGURES ON A DIFFERENT BRANCH**, which is the
cross-validation: iteration 20 -> 600 decay **-20.4 / -7.3 / -1.7 / -1.7 / +2.3 / -33.7 %** at
75N/45N/15N/15S/45S/75S against the recorded -20.5 / -6.9 / -1.7 / -1.7 / -2.7 / -33.6 % measured
at `BUOY_CONSISTENT=0` with the shipped ceiling. **The Hadley figure is -1.7 % against `pdc600`'s
-20.3 %, the same 12x**, and the `Psi` PEAK HEIGHT is unchanged at every latitude (3316 / 4510 /
4988 / 4988 / 4075 / 4988 m at both 20 and 600) where `pdc600`'s migrates down to
3316 / 4075 / 4075 / 4075 / 3678 / 4510.

**⚠ WHAT "CONVERGED" DOES AND DOES NOT MEAN HERE, AND THIS IS THE QUALIFICATION THAT MATTERS.**
It means the volume-mean KE and temperature stopped changing. It does NOT mean the circulation
reached a dynamical balance: with the filter off the cells FREEZE rather than being maintained —
the meridional `pgf` is **-2.4e-09 against `coriolis` -4.2e-05**, four orders — so the steady state
is the initial condition sitting still, not a balance. **Convergence was bought by removing a sink,
not by supplying a force.** And it buys no climate: Precip **947.2 against 953.3 (-0.6 %)**,
`r` +0.458 against +0.460, sigma 2.29 against 2.30 — null, like every dynamical arm in this tree.

**DEFAULT UNCHANGED** (`_VW` follows the global knob). What is settled is that the filter, not the
physics, is what has kept this model from converging, and that a converged atmosphere is reachable
in 62 minutes. What is not settled is whether a frozen circulation is worth having, and whether
`max|w_u|` = 40.6 stays put past 600.

### ⚠ `max|w_u|` DOES NOT STAY PUT: it is a LID-TRAPPED mode, and `converged` = 1 is blind to it

**FOUR DEFAULTS FLIPPED 2026-09-12 AT THE USER'S INSTRUCTION**, on the convergence result above:
`ATM_CELLS_FROM_PSI` 0 -> 1, `ATM_TROPO_INDEX_FIX` 0 -> 1, `ATM_RADIAL_SHAPIRO_STRENGTH_VW`
(inherit) -> **0.0**, `ATM_V_MASSBAL_STRIDE` 0 -> 1, plus `ATM_VTK_STRIDE` 1 -> **5** (a slice set
every 100 ITERATIONS at the shipped `checkpoint` = 20; every CSV stays on `checkpoint`).
**BOTH DIRECTIONS VERIFIED, 13 OF 14 WRITTEN FILES BYTE-IDENTICAL EACH WAY**, 1 thread, `nm` = 20
**from scratch** (mandatory: `load_state()` overwrites everything `CELLS_FROM_PSI` and
`TROPO_INDEX_FIX` produce, so a restart cannot exercise either): new binary CLEAN against
`cli/atm_preflip` with the four SET, and new binary with the four SET BACK against `atm_preflip`
clean. The comparison includes both momentum budgets, the streamfunction CSV, all six VTK slices
and both transfer files; **the only difference is `RUN_CONFIG.txt`, and only in the `*` markers.**
*The VTK stride itself is NOT exercised by that check — at `nm` = 20 only one checkpoint occurs and
stride 1 and stride 5 both write it.*

**⚠ AND `ATM_RADIAL_SHAPIRO_STRENGTH` NO LONGER REACHES `v`/`w`.** `_VW` used to INHERIT it, so the
global knob moved all three components; it now governs `u` alone — the component the CFL guard is
actually for. **Every `ATM_RADIAL_SHAPIRO_STRENGTH` sweep recorded in this file was taken under the
inheriting behaviour, so the `v`/`w` half of those sweeps is not reproducible without `_VW` set.**

**THE 1200-ITERATION CONTINUATION SAYS THE 40.6 WAS A PLATEAU BETWEEN STEPS, NOT AN EQUILIBRIUM**
(`output_vw1200`, restart from `vw0pdc`'s own iteration-600 checkpoint md5 `3d875ea1`, `nm` = 1200
so iterations 601-1200, 24 threads, 71 min, exit 0, **zero NaN**):

| iteration | 600 | 700 | 800 | 900 | 1000 | 1100 | **1200** |
|---|---|---|---|---|---|---|---|
| **`max\|w_u\|`** | **40.60** | 46.73 | 46.59 | 52.85 | 52.73 | 52.63 | **58.60** |
| mean KE m2/s2 | 36.434 | 36.42 | 36.41 | 36.39 | 36.370 | 36.345 | **36.329** |
| `converged` | 1 | 0 | 0 | **1** | **1** | **1** | **1** |

**A STAIRCASE: it jumps ~+6 m/s, plateaus or decays slightly, then jumps again** — steps near 700,
900 and 1200 — with a roughly LINEAR envelope of **+3 m/s per 100 iterations**, +44 % over the
window. At 58.60 it is **59 % of the +-100 clamp**, and on that envelope it reaches the clamp near
**iteration 2580**. The plateau at 600 that looked like equilibration (41.1 -> 40.8 -> 40.6) was
one tread of the staircase.

**⚠ `w_u` IS NOT THE ZONAL WIND — IT IS THE UPDRAFT'S ZONAL VELOCITY, AND THE FIRST WRITE-UP OF
THIS ARM GOT THAT WRONG.** `MoistConvection.h:534` sets `m.w_u = vel * m.w` and `:1086-1099` builds
it from a mass-flux-weighted recurrence up the column, so **`max w_u` is a CONVECTION-SCHEME
quantity**, not a resolved wind. (`cAtmosphereModel.h:1020` calls it *"u-velocity component in the
updraft"*, which is wrong too: it is the `w` component; `u_u` and `v_u` are the other two.) The
extremum does sit at **16 023 m, the model lid, at 24-25N 43-46E** — but that is the top of the
updraft recurrence, not an unconstrained boundary wind. **The zonal-mean `w` momentum budget is
EXACTLY 0.000e+00 at the lid and in every tendency there**, which is what exposed the error: a
resolved lid jet cannot be invisible to its own budget.
*The retracted claims are "it is a lid-trapped ZONAL mode", "the zonal component at the lid is not
pinned", "the filter was doing a real job at the top boundary" and the recommendation that followed
them — a lid sponge on the zonal wind. None of that is supported.*

**AND THE RESOLVED WINDS ARE THE OPPOSITE STORY — THE ZONAL WIND IS FROZEN, WHICH IS `_VW=0`
WORKING.** `max|w|`, the actual zonal wind, runs **26.601 (init) -> 26.484 (600) -> 26.374
(1200)**: **-0.85 % over 1200 iterations**, monotone and flat. That is the jet result reproduced on
the zonal wind over twice the length — at filter strength 0 the jet does not decay, it freezes —
and it is the strongest form of that claim recorded. `max|v|` is 2.52 -> 2.84, also stable.

| `max\|...\|` m/s | init | 600 | 1200 | change |
|---|---|---|---|---|
| **`w` (ZONAL WIND)** | 26.601 | 26.484 | **26.374** | **-0.85 %** |
| `v` (meridional) | 3.021 | 2.523 | 2.841 | — |
| `u` (radial) | 1.752 | 2.397 | **2.939** | +23 %, **flattening** |
| **`w_u` (updraft zonal)** | 29.808 | 40.600 | **58.599** | **+44 %** |

**AND THE RADIAL RUNAWAY SATURATES, WHICH IS NEW.** `max|u|` goes 2.633 / 2.787 / 2.880 / 2.929 /
2.945 / **2.939** over iterations 700-1200 — decelerating and slightly FALLING at the end, settling
near **2.94 m/s**. The 51x growth recorded at iteration 620 is a transient of the first few hundred
iterations, not an unbounded runaway. *An earlier version of this section said "+80 %", which
compared the positive `max` at 600 with the positive `max` at 1200 and is not the magnitude; by
`max|u|` it is +23 %.*

**AND THE CONVERGENCE MONITOR CANNOT SEE IT, WHICH RETIRES `converged` = 1 AS EVIDENCE OF A STEADY
STATE.** Mean KE is **36.434 -> 36.329, FALLING 0.29 %**, `drift_KE` 0.044-0.058 %, and the flag
reads 1 at 875, 1000, 1125 and 1200 — while `max|w_u|` climbs 44 %. **The growth is a
REDISTRIBUTION into a lid-trapped mode, not an energy gain**, and a cos-lat volume mean is blind to
a mode confined to one boundary layer of cells. *That was the branch pre-registered in
`run_vw1200.sh` as the outcome that would matter, and it is the one that happened.*

**AND `_VW=0` DOES NOT CURE THE POST-600 PRECIPITATION DRIFT.** Precip **947.2 -> 1090.7,
+15.2 %**, `r` +0.458 -> +0.452, centred RMS 1406 -> 1547, sigma **2.29 -> 2.51** — against the
filtered control's +18.4 % over the same 600 -> 1200 window (*The precipitation is NOT stable past
iteration 600*). So that drift is **not** the radial filter; removing the filter leaves it almost
untouched. `max|u|` goes **1.2965 -> 2.3378, +80 %**, the radial runaway continuing exactly as
`ATM_BUOY_CONSISTENT` predicts and `_VW` does not touch.

**WHAT THIS MEANS FOR THE FLIP.** `_VW=0` does what it was flipped for and more than was claimed:
the cells keep their amplitude and their form, the KE stops draining, AND the resolved zonal wind
is frozen to -0.85 % over 1200 iterations. But **"the atmosphere converges" must be read as "the
volume-mean KE and T converge", not as a steady state** — a convection-scheme variable grows 44 %
underneath a flag reading 1. Defaults are NOT reverted. **The open item is `w_u` in
`MoistConvection`, not a boundary condition**: what governs it is the updraft mass-flux recurrence
at the top of the column, and whether 58.6 m/s there is a hazard or a harmless diagnostic has not
been established — `MCv_max` = 0.01 clamps the convective momentum TENDENCY, not `w_u` itself.

**And one print was lying.** `Results_Atm.cpp:276` read
`searchMinMax_3D(" max w_d ", " min w_u ", ...)` — the min label was a copy-paste from the `w_u`
line above it, so **`min w_d` has been printing as `min w_u` in every run this tree has ever
made**, and a grep for `min w_u` returns two different quantities (-58.60 at the lid and -0.855 at
38 m). Fixed to `" min w_d "`; print-only, and it postdates the byte verification above.

### `w_u` HAS NO LIVE CONSUMER ITS GROWTH CAN REACH — and the trace found two larger things

**TRACED 2026-09-12, READ-ONLY, NO CODE WRITTEN.** Five readers of `w_u`; the growth to 58.6 m/s
reaches none of them in a way that acts:

| site | what it does | does the lid value reach it? |
|---|---|---|
| `MoistConvection.h:973` | `sigma_p = min(1, \|M_u\|/(rho*\|w_u\|*u_0))`, Nordeng's convective area fraction | **NO** — read at CLOUD BASE (`i_base`) only |
| `:1627` | the same formula inside `ATM_MC_DIAG` | print-only |
| `:1415-1421` -> `RHS_Atm_Turb.cpp:1363` | `MC_w` = `safe_cap(-d[M_u*(w_u-w) + M_d*(w_d-w)]/dz * u_0, MCv_max)` | the ONLY momentum route, and see below |
| `:1086-1099` | its own recurrence | self-feeding — the amplifier |
| `UtilsAtm.h:433`, `Paraview_Atm.cpp` | restart binary, VTK/panorama | persists across restarts; plotted |

**THE AMPLIFIER IS EXPLICIT AND STRUCTURAL.**
`w_u[i] = (M_u[i-1]*w_u[i-1] + dz*E_u[i-1]*w[i-1]) / M_u[i]`, so wherever `M_u` DECREASES with
height the value is multiplied by `M_u[i-1]/M_u[i]` per level — a geometric amplifier UP the
column, the same shape as ThreeCat's `P_snow_0` in a denominator. Guarded only BELOW
`coeff_recurr` = 0.1, where `w_u` is replaced by the environment `w`. **That is why the extremum
sits at the top of the column, at the lid.**

**AND THE MOMENTUM ROUTE IS DEAD TO IT: `max\|MC_w\|` IS EXACTLY 1.0000e-02 = `MCv_max` AT EVERY
CHECKPOINT OF BOTH RUNS, FROM ITERATION 0 THROUGH 1200.** Saturated the whole time. Whatever `w_u`
does, `MC_w` reads the cap. **So there is nothing to write for `w_u`** — and that conclusion cost
one trace and no runs.

**★ A. `max w_u` IS THIS TREE'S MOST-CITED STABILITY WITNESS AND IT IS AN UNCONSUMED DIAGNOSTIC.**
This file leans on *"max w_u against the +-100 clamp"* in the `ATM_BUOY_CONSISTENT` acceptance
(*"the same value to six decimals, so the CFL guard is nowhere near touched at full physical
strength"*), the `ATM_METRIC_SIN_FLOOR` sweep, the ThreeCat arms and the `ATM_HYDRO_PGF` arms. It
measures the updraft recurrence's `1/M_u` amplification near the column top, **not a wind**, and it
reaches momentum only through a term that is pegged. *Eighth instrument-shaped defect in this tree,
after `Psi`'s constant density, `Q_Sensible`, `brunt_N2`'s terrain extrema, the "OLR" that was the
lid temperature, `ATM_SR_DIAG`'s ground bucket, the two pressure clamps, and `min w_d` printing as
`min w_u`.* **Every acceptance that rested on it needs a different stability witness** — `max|w|`,
`max|u|` and mean KE are the resolved ones and all three are available in every log.

**★ B. THE CONVECTIVE MOMENTUM TRANSPORT IS A CLAMP RESIDUAL, AND IT IS CORIOLIS-SIZED.** Median
\|term\| in the w-equation, 20-70 deg, above 3 km, `output_vw1200` at iteration 1200:

| term | median | vs `coriolis` |
|---|---|---|
| `adv_vert` | 1.72e-05 | 8.4x |
| `coriolis` | 2.05e-06 | 1.00 |
| **`drag_mc`** | **1.51e-06** | **0.74**, non-zero in 32 % of cells |
| `diffusion` | 4.31e-07 | 0.21 |
| `adv_horiz` | 4.99e-08 | 0.024 |
| `pgf` | 2.97e-09 | 0.0015 |
| `dw_radial` | **exactly 0** | `_VW=0` confirmed in the budget |

**A term pegged at its cap is ~74 % of Coriolis where it acts.** ⚠ **THAT SENTENCE IS TWO CLAIMS
AND BOTH ARE CORRECTED BELOW** (2026-09-13): the bundle is entirely convective, and `MC_w` is
truncated in **0.93 %** of cells, so it is pegged at its MAXIMUM and is not a clamp residual at its
median. The magnitudes in the table stand.

### The split, measured: `drag_mc` is 100 % convective, and the surface drag is a millionth of Coriolis IN ITS OWN LAYER

**`vbud_other`/`wbud_other` NOW CARRY `coeff_MC_vel*MC_{v,w}` ALONE AND TWO NEW ARRAYS CARRY THE
SURFACE RAYLEIGH DRAG** (2026-09-13). The momentum-budget CSVs gain a `drag_sfc` column and the
bundled `drag_mc` column is **RENAMED `drag_conv`** — renamed rather than reused, so a stale reader
fails instead of silently getting the convective half under the bundled name. Nothing the model
integrates reads either array; `dyn_sum` sums both and stays an identity.

`output_dm1260`, a 1200 -> 1260 continuation of `output_vw1200` on that arm's own branch
(`ATM_PDYN_CEILING=50`, everything else now a default), 24 threads, exit 0, zero NaN. Same window
as the table above — 20-70 deg, above 3 km, n = 1734 — with the median taken over NON-ZERO cells,
which is what the earlier row reported:

| term | median (non-zero) | vs `coriolis` | non-zero % |
|---|---|---|---|
| `adv_vert` | 1.709e-05 | 9.61 | 88.6 |
| **`drag_conv`** | **2.258e-06** | **1.27** | **25.7** |
| `coriolis` | 2.050e-06 | 1.00 | 94.1 |
| `diffusion` | 4.333e-07 | 0.24 | 94.1 |
| `adv_horiz` | 4.979e-08 | 0.028 | 94.1 |
| `pgf` | 3.080e-09 | 0.002 | 94.1 |
| **`drag_sfc`** | **2.528e-13** | **1.2e-07** | 14.8 |

**THE CONVECTIVE HALF IS THE WHOLE OF IT**, as predicted before the run: the drag ramps to zero
over `drag_n_layers` = 5 cells above the LOCAL ground and over ocean level 5 is 236 m, so aloft it
survives only over the Andes, Tibet and the Antarctic rim. Its largest zonal-mean value anywhere
above 3 km is **7.6e-12 against `drag_conv`'s 1.5e-05** — seven orders.

**AND THE OTHER HALF OF THE SPLIT IS THE FINDING. INSIDE THE DRAG LAYER THE DRAG IS STILL A
MILLIONTH OF CORIOLIS**, same run, 20-70 deg, BELOW 300 m (n = 714):

| term | median (non-zero) | vs `coriolis` |
|---|---|---|
| `coriolis` | 6.972e-06 | 1.00 |
| `diffusion` | 2.863e-06 | 0.41 |
| `adv_vert` | 1.634e-06 | 0.23 |
| `pgf` | 3.494e-08 | 0.005 |
| **`drag_sfc`** | **8.530e-12** | **1.2e-06** |
| `drag_conv` | **exactly 0** | convection does not reach the surface layer |

### `surf_drag` IS THE LAST EXTRA-`dt` TERM, IT IS 4.0e5 TOO WEAK, AND A COMMENT SAYS IT WAS REPAIRED

Arithmetic, no run required. `RHS_Atm_Turb.cpp:1337` is

    surf_drag = (rayleigh_kf * ndimLength() / u_0 * dt) * drag_profile;

and `RungeKutta_Atm_Turb.cpp` integrates `v += (k1+2k2+2k3+k4)*dt/6`, so `rhs_v` is a TENDENCY and
**the `* dt` inside the coefficient is a second, spurious one**. `ndimLength()` returns `L_atm` =
400 m unless `ATM_LENGTH_NDIM` is set, where the Coriolis coefficient beside it uses
`metricShellLength()` = 16 024 m. Two factors, one term:

| | value |
|---|---|
| shipped `kf*L_atm/u_0*dt` | 5.787e-08 |
| consistent `kf*metricShellLength()/u_0` | **2.318e-02** |
| **ratio** | **4.006e+05** = `dt` x 1e4 times the metric's 40 |
| `force_nd` = `omega*metricShellLength()/u_0` | 1.461e-01 |
| intended `drag/force_nd` = `kf/omega` | **0.159** |
| shipped `drag/force_nd` | **3.96e-07** |

**The field confirms the arithmetic**: the measured `drag_sfc`/`coriolis` of 1.2e-06 sits within a
factor of 3 of the coefficient ratio 4.0e-07, the difference being that the drag goes as `w` and
`coriolis_phi` as `v`, and `max|w|` is 26 m/s against `max|v|` 2.8.

**SO THIS MODEL'S ONLY MOMENTUM SINK IS EFFECTIVELY ABSENT**, which is the same shape as
`ATM_BUOY_CONSISTENT` (5.0e5 on a body force), the ocean's `buoy_nd` (~1e-7) and ATHAD's items
34/42 — and it is the term that section names: `RHS_Atm_Turb.cpp:1259` calls the buoyancy *"item
34's second extra-`*dt` term, **the half the surf_drag repair did not touch**"*, i.e. it asserts
the surf_drag half WAS repaired. The `* dt` is still on the line. **Sixth instance in this tree of
a comment describing code that does not run**, and the standing note 900 lines above it
(*"STILL ON L_atm, and therefore still 40x too weak: ... the Rayleigh surface drag
(rayleigh_kf*L_atm/u_0)"*) states the coefficient WITHOUT the `dt`, so the recorded error is 40x
where the real one is 400 000x.

**AND THE CALIBRATION STORY REFERS TO A DELETED FILE.** `rayleigh_kf` carries a tuning record —
1/8640 -> 1/86400 because *"baseline 1/day gave ~34 m/s eastward `w` off W-coast S-America; 10x cut
the surface to ~28 m/s"* — and the scaling comment says it is *"scaled in advective time ... to
match the laminar `RHS_Atm.cpp`"*. **`atmosphere/RHS_Atm.cpp` does not exist**, and `rayleigh_kf`
appears in exactly one file. A 10x change to a coefficient that is 4.0e5 too small cannot have
moved a surface wind by 6 m/s; whatever did, it was not this term on this branch.

**WHAT A REPAIR WOULD AND WOULD NOT BUY, BEFORE ANYONE WRITES IT.** At the consistent coefficient
the drag's e-folding is `1/kf` = one day = **4.31e+05 iterations**, against 1.73e+11 shipped. So
the repair is correct and **cannot change a run this tree can afford** — the same wall as
`ATM_HYDRO_PGF`'s `1/f`, `HYD_BAROCLINIC_PGF` and `HYD_SFC_FLUX`. What changes is a statement
about the model: *the only velocity-proportional momentum sink in the atmosphere is absent by a
factor of 400 000*, which is worth having beside *the jet freezes at `_VW=0`* and *there is no
thermal wind*. **Nothing is written and nothing is flipped.**
**THE KNOB IS NOW WRITTEN (2026-09-24): `ATM_SURF_DRAG_CONSISTENT=<s>`, default 0.0 = shipped, a
strength blending `kf*L_atm/u_0*dt` -> `kf*metricShellLength()/u_0`; `[TIMESCALES]` prints both and
the e-folding (4.31e+05 iterations at s = 1). Off branch byte-identical, 13 of 14 at 1 thread
(`RUN_CONFIG.txt` by the banner token). NO SCIENCE ARM, deliberately, at the user's instruction.**
**⭐ DEFAULT 1.0 SINCE 2026-09-29 (`55489e9`, user).** Fresh -O2 pair, 600 from scratch (`run_sdr.sh`): median
`drag_sfc`/`coriolis` below 300 m, 20-70 deg, **1.4e-6 -> 0.561**; climate null (precip +0.2 %, r, sigma, bands, KE
unchanged). -O0 byte check both directions 13/14 (banner token), control 9/14. `ATM_SURF_DRAG_CONSISTENT=0` restores.
*The 09-28 pair (`run_sd0928.sh`) is void: `cp -n` onto an existing `cli/atm_sd` left a 09-24 binary in place.*

### `ATM_MC_T_NDIM`: the latent half of `MC_t` carries a spare `t_0`, and removing it is a null

**THE DEFECT IS ARITHMETIC BEFORE IT IS A MEASUREMENT** (2026-09-13). `MC_t` is assembled as

    raw_t = -(d flux_s) * inv_step_rh * t_0  +  (L/cp_l) * conv_src * t_0

and `coeff_MC_t = ndimLength()/(u_0*t_0)` (`RHS_Atm_Turb.cpp:375`) says `MC_t` must be in K/s.
**`s` IS NON-DIMENSIONAL** — `MoistConvection.h:321` sets `s = cp_l*T/s_0` and
`cAtmosphereDefaults.cpp.inc:101` gives `s_0 = 274515.75`, which is `cp_l*t_0 = 1005 x 273.15`
**exactly** — so `s = T/t_0`, the flux divergence comes out in nondim-`s` per second and `* t_0`
is its CORRECT conversion. The latent term is `(L/cp_l)*conv_src` with `conv_src` in (kg/kg)/s
and `L/cp_l` in K per (kg/kg): **it is already K/s.** The nondim-consistent form is
`(L/s_0)*conv_src`, and `(L/s_0)*t_0 == L/cp_l`. **So the `* t_0` applied to the SUM inflates the
latent half by `t_0` = 273.15** — a half-applied non-dimensionalisation, applied to a sum where
only one addend needed it. Fourth of that shape found in this tree in one day, after
`ATM_BUOY_CONSISTENT` (5.0e5), `ATM_MICRO_NDIM` (2783x) and `surf_drag` (4.0e5).

**THE HALF-SPLIT CENSUS ISOLATES IT, AND THE LAST ROW IS THE TEST** — the same field with only
the disputed factor removed. Fractions of all 2 354 864 fluid cells, iteration 1260:

| of `raw_t` | over `MCt_max` | >10x | **>100x** |
|---|---|---|---|
| flux half alone | 2.64 % | 1.32 % | **0.0000 %** |
| **latent half alone** | 14.67 % | 14.09 % | **10.19 %** |
| **latent half / `t_0`** | 8.54 % | 4.29 % | **0.024 %** |
| *(whole `MC_t`)* | *15.71 %* | *14.77 %* | *10.17 %* |

The latent half carries the ENTIRE >100x band and dividing it by `t_0` removes it; the flux half
never reaches 100x at all.

**`ATM_MC_T_NDIM=<strength>`, DEFAULT 0.0 = SHIPPED and BYTE-IDENTICAL.** A strength rather than a
flag, like `ATM_MICRO_NDIM`, because the endpoint is a factor of 273 on a term feeding `rhs_t`;
the off branch is the original expression VERBATIM rather than a hoisted coefficient, for the
reason `ATM_BUOY_CONSISTENT`'s off branch records (`*` is left-associative and floating-point
multiplication is not). Verified 1 thread, `nm` = 20 from scratch against the pre-knob binary:
**13 of 14 written files byte-identical**, `RUN_CONFIG.txt` differing only by the output path and
the two new banner entries. *(`ATM_MICRO_NDIM` had been a live knob since 2026-09-07 and had never
appeared in the banner; it does now.)*

**AND IT DOES WHAT THE DIAGNOSTIC PREDICTED, TO THE DIGIT.** 1200 -> 1260 from
`output_vw1200`'s checkpoint, **both arms 22 threads, one binary** (`output_mt0` / `output_mt1`),
exit 0, zero NaN:

| | `=0` (shipped) | **`=1.0`** | |
|---|---|---|---|
| `MC_t` truncated | 15.71 % | **10.21 %** | -35 % |
| **`MC_t` >100x the cap** | **10.17 %** | **0.020 %** | **-99.8 %** |
| Precip mm/a | 1132.2 | 1130.5 | **-0.15 %** |
| pattern `r` | +0.450 | +0.449 | |
| centred RMS | 1592.6 | 1590.4 | -0.14 % |
| sigma | 2.57 | 2.57 | |
| 0-15 / 15-35 / 35-65 / 65-90 | 3681.0 / 498.3 / 155.2 / 8.5 | 3675.5 / 497.2 / **155.2** / **8.5** | |
| land / ocean | 914.6 / 1218.3 | 911.9 / 1217.0 | |
| **`max\|u\|`** | **2.404855** | **2.404855** | **identical to 7 figures** |
| `max w_u` | 28.848426 | 28.848422 | |
| precipitable water | 30.2 | 30.2 mm | |

The knob's >100x figure lands on the control's own `latent / t_0` row — **0.0204 % against
0.0236 %** — which is the cross-check: the census predicted the number before the knob existed.

**THE CLIMATE IS A NULL AND THE DIRECTION IS THE RIGHT WAY ROUND.** Correcting the term makes the
convective heating SMALLER, so the cells that stop being capped heat less and the model rains
**0.15 % less**; the two starved bands do not move at all and the velocities are identical to
seven figures. Same shape as `ATM_MICRO_NDIM`, where a 2783x coefficient correction moved
precipitation 0.5 %. **60 iterations is 12 s of physical time**, so this is a local thermodynamic
response and not a climate one.

**DEFAULT STAYS 0.0**, for the reason this tree always gives: what has been measured is 12 seconds.
What IS settled is that the convective heating in a tenth of the grid was set by `MCt_max` and a
unit error rather than by the scheme.

**AND THE CAP STILL BINDS WHEN CORRECTED, WHICH IS THE NEXT QUESTION AND A DIFFERENT ONE.** At
`=1.0` the truncation is still **10.21 %**, of which the flux half accounts for 2.64 % and the
corrected latent half for 8.53 %. `MCt_max` = 0.01 K/s is **864 K/day**, so 8.5 % of the
atmosphere still demands more latent heating than that. **That is a question about `conv_src`'s own
magnitude — `c_u - e_d - e_l - e_p` — and this knob does not touch it.** Note also that
`coeff_MC_t = ndimLength()/(u_0*t_0)` carries the same `ATM_LENGTH_NDIM` 40x defect as
`coeff_MC_vel`, so the whole convective heating term is 40x weaker than its own convention
intends, independently of this.

### ★ B.10 ATTRIBUTED: the capped "convective heating" is COOLING, from 460 000 mm/a of evaporation of rain that does not exist

**THE PREDICTION WAS CONDENSATION AND IT WAS WRONG** (2026-09-22). `ATM_MC_CAP_DIAG` now splits
`conv_src = c_u - e_d - e_l - e_p` in the cells where the UNIT-CORRECTED latent half,
`(L/cp_l)*conv_src` in K/s (what `ATM_MC_T_NDIM=1` applies), exceeds `MCt_max`. 20 iterations from
`output_rks0/atm_restart_0Ma_600.bin` (today's defaults), 24 threads:

| of the 8.69 % of fluid cells over the cap | |
|---|---|
| **sign** | **100 % COOLING**, 0 % heating |
| largest term | **`e_p` 99.998 %** (sub-cloud rain evaporation), `e_d` 0.002 %, `c_u` 0, `e_l` 0 |
| `e_p` alone over the cap / >10x | 99.7 % / 14.0 % |
| `c_u` alone over the cap | **0** |
| height | **99.96 % below 2 km** |
| `\|M_u\|` | < 0.1 in 94 %, never near the 3.0 clamp |
| **evaporation demand > rain arriving + made there** | **100 %** |

**AND THE WATER BEHIND IT**, cos-lat column integrals, mm/a: convective rain generated `g_p`
**733**; evaporation DEMAND `e_d` 19 755 + `e_p` 441 134 = **460 889**; of which backed by rain
present **733**; **UNBACKED 460 156** — 630x the rain that exists; `P_conv` at the ground 0.056.

**THE MECHANISM IS THE MANUFACTURED-WATER PATTERN, IN THE CONVECTION SCHEME.** `downdraftRecurrence`
floors the rain flux, `P_conv[i] = max(0, P_conv[i+1] + rho*dz*(g_p - e_d - e_p))`, so a demand
larger than the rain is silently truncated IN THE FLUX — while `rhsForcing` applies the FULL
`e_d + e_p` to `MC_t` (cooling) and `MC_q` (moistening). The cooling of evaporating rain that was
never there is what pegs `MCt_max` in a tenth of the atmosphere. Same shape as the 8129 mm/a
microphysics floor before `ATM_ICE_LIMIT_ARRIVING`.
*Not the lever on its own*: `alf_1` = 0.05 s^-1 against Tiedtke's 5.44e-4 (92x; the `1e1/alf_2` =
200 matches his `1/alpha_2` = 196.5) — but even 92x smaller the demand would be ~6x the rain.

**`ATM_MC_EVAP_LIMIT=<0|1>`, DEFAULT 0 = SHIPPED**: charge each level's `e_d + e_p` against the
rain arriving plus the rain generated there, scaling both together; zero at `i = 0`, where the
recurrence passes the flux through unchanged. Off-branch byte-identical, 1 thread, `nm` = 20 from
scratch: 13 of 14 files, `RUN_CONFIG.txt` by the path and the `MC_EVAP_LIMIT=0*` token. Same
20-iteration restart:

| | shipped | `=1` |
|---|---|---|
| unbacked evaporation | 460 156 mm/a | **0** — the self-check |
| corrected latent over `MCt_max` | 8.69 % | **0.00 %** |
| `MC_q` truncated | 3.98 % | **0 %** |
| `MC_t` truncated (shipped units) | 13.9 % | 3.0 % = flux half 1.2 % + the spare `t_0` |
| `e_p` demand | 441 134 | **0** — `e_d` evaporates 99.99 % of the rain inside the cloud |

**★ THE 600-ITERATION TRIO IS RUN, AND IT REMOVES THE PRECIPITATION DRIFT** (`python/run_el600.sh`,
`output_el0/1/2`: control / `=1` / `=1` + `ATM_MC_T_NDIM=1`; 600 from scratch, one binary
`cli/atm_el`, 3 x 7 threads concurrent, 15 s/iter). **All exit 0, zero NaN** through 155/357/483;
`max v` **2.279457 at 18S 68W, 12 029 m in all three** — the seam mode that killed
`ATM_BC_SECOND_ORDER` is not there; `max u`/`max w` identical to 5 figures; mean KE 36.369 / 36.370 /
36.370, `converged` = 1 in all three.

| iteration 600 | el0 control | **el1 `=1`** | el2 `=1` + `MC_T_NDIM` | NASA |
|---|---|---|---|---|
| Precip, low / high parity | 939.0 / 988.8 | **886.4 / 934.4** | 886.4 / 927.8 | 978.3 |
| r / sigma | +0.474, +0.456 / 2.29 | +0.476, +0.457 / **2.23** | +0.476, +0.456 / 2.23 | |
| centred RMS (high) | 1407.2 | **1370.7** | 1367.6 | |
| 0-15 / 15-35 | 3270.6 / 335.2 | **3163.6 / 248.0** | 3140.0 / 245.8 | 1487.0 / 761.4 |
| 35-65 / 65-90 | 184.2 / 20.5 | 184.1 / 20.5 | 184.1 / 20.5 | 981.1 / 364.2 |
| land / ocean | 758.6 / 1079.9 | 708.0 / 1024.0 | 706.5 / 1015.4 | 782.3 / 1055.8 |
| unbacked evaporation, mm/a | **400 869** | **0** | 0 | |
| `MC_t` truncated | 11.1 % | 2.46 % | **1.15 %** (flux half only) | |
| corrected latent over cap | 6.39 % | **0** | 0 | |

**THE DRIFT, BY ITERATION — one parity, mm/a:**

| | 100 | 200 | 300 | 400 | 500 | 600 |
|---|---|---|---|---|---|---|
| el0 global | 883.0 | 884.7 | 891.7 | 896.3 | 917.2 | **939.0** |
| **el1 global** | 880.8 | 881.4 | 884.7 | 883.5 | 881.2 | **886.4** |
| el0 15-35 | 169.2 | 175.4 | 175.0 | 179.4 | 209.5 | **258.0** |
| **el1 15-35** | 172.3 | 171.6 | 169.9 | 172.1 | 169.5 | **170.6** |

**AND THE WATER SAYS WHY** (`[PW RESTART]`, zero-iteration restarts of both runs' checkpoints):

| precipitable water, mm | 100 | 200 | 300 | 400 | 500 | 600 | change |
|---|---|---|---|---|---|---|---|
| el0 | 30.363 | 30.433 | 30.514 | 30.605 | 30.701 | 30.802 | **+1.45 %**, steady from the start |
| **el1** | 30.257 | 30.262 | 30.265 | 30.269 | 30.272 | 30.275 | **+0.06 %** |

The control moistens steadily from the first checkpoint, all of it in 0-35 deg; 35-65 and 65-90
are identical in both runs to four figures, because convection does not reach them. **So the
monotone moistening this file recorded as +2.6 % over 600 -> 1200, and the precipitation drift that
follows it, are the unbacked `e_p` moistening accumulating through `MC_q`.** With the limiter the
column water and every band are flat to ~1 % over 600 iterations: the first run in this tree whose
precipitation does not drift. *(That is the 600 -> 1200 section's drift explained; it was measured
there on an older default branch, so the attribution to that exact run is by shape, not re-run.)*

**WHAT IT COSTS.** The global mean at 600 is **-4.5 % of NASA** (high parity) where the drifting
control reads +1.1 % — but at iterations 100-400 the two agree, so the control's agreement at 600 is
the drift reaching the number. By this file's rule (`r`, sigma, bands): `r` unchanged, sigma and
centred RMS better, 0-15 better (toward 1487), 15-35 lower than the drifting control's 335 and equal
to its pre-drift ~175, both starved bands unchanged; land/ocean move away from NASA (708/1024 against
782/1056). **The mean now sits below NASA on a branch that no longer drifts, which puts
`ATM_RH_MIN_PTOP` = 475 back in question** — it was fitted on a branch carrying this manufactured
moisture, the `ATM_SATADJ_PHASE` situation exactly. `ATM_MC_T_NDIM` on top is a climate null
(886.4 both) that halves the remaining `MC_t` truncation to the flux half alone.

**⭐ FLIPPED ON BY DEFAULT 2026-09-22, AT THE USER'S INSTRUCTION, AS A PAIR** —
`ATM_MC_EVAP_LIMIT` 0 -> **1** and `ATM_MC_T_NDIM` 0.0 -> **1.0**. Setting either variable back
restores the old branch, and the `[RUN CONFIG]` banner prints `MC_EVAP_LIMIT=1*  MC_T_NDIM=1.0*`.
**BOTH DIRECTIONS VERIFIED TWICE, 1 thread, `nm` = 20 from scratch**, against `cli/atm_el` (the
binary with both still default off): `ATM_MC_EVAP_LIMIT` alone, then the pair — **13 of 14 files
byte-identical each way**, the 14th `RUN_CONFIG.txt` differing only in the banner tokens, and the
`want_differ` control firing both times (**12 of 14 differ**), so neither pass is vacuous.
*`ATM_MC_T_NDIM` is measured twice as a climate null that removes a unit error — precip -0.15 % on
the 1200 -> 1260 restart pair and 886.4 in BOTH trio arms — and it halves what is left of the
`MC_t` truncation, 2.46 % -> 1.15 %, leaving the flux half alone. It is read in ONE physics site;
the census's split deliberately uses the corrected value on both branches, so it does not move
with the default.*
**⚠ THE STANDING ITEM THIS FLIP CREATES: `ATM_RH_MIN_PTOP` = 475 was fitted against NASA on the
drifting branch**, and the mean is now 4.5 % below NASA on a branch that does not drift. Re-sweeping
it is the `ATM_SATADJ_PHASE` precedent, and it has NOT been done.

### The cap census: `MCv_max` truncates 0.9 % of cells and `MCt_max` exceeds its cap 100-FOLD in a tenth of the atmosphere

**`ATM_MC_CAP_DIAG=1`, new, print-only, default off.** Counts only — no sums of doubles — so it is
deterministic under OpenMP. Same run, per call, 2 354 859 fluid cells, steady from iteration 1202
to 1260 (`output_dm2`, 23 threads; `output_dm1260` at 24 threads agrees to 4 significant figures
on every row):

| | cap | truncated | >2x | >10x | **>100x** |
|---|---|---|---|---|---|
| **`MC_t`** | 0.01 K/s | **15.71 %** | **15.59 %** | **14.76 %** | **10.17 %** |
| `MC_q` | 2.0e-5 (kg/kg)/s | 6.51 % | 4.28 % | 0.196 % | **0** |
| `MC_w` | 0.01 m/s2 | 0.93 % | 0.63 % | 0.039 % | **0** |
| `MC_v` | 0.01 m/s2 | 0.010 % | 0 | 0 | 0 |

**THE MOMENTUM CAPS ARE STABILISERS AND THE HEATING CAP IS NOT.** `max|MC_w|` = `MCv_max` exactly
is **one cell in a hundred**, nothing exceeds it by 10x in more than 0.04 % of cells and nothing
by 100x at all — a guard catching outliers. **The seventh clamp-residual claim is therefore
WITHDRAWN FOR `MC_w`**, and what the `drag_conv` row above says instead is that the convective
momentum transport is **Coriolis-sized where it acts (1.27x) and acts in a quarter of the cells**,
which is a statement about the convection rather than about the cap.

**IT IS TRUE OF `MC_t` INSTEAD, AND FAR MORE STRONGLY THAN IT WAS EVER CLAIMED OF `MC_w`.**
`MCt_max` = 0.01 K/s is **864 K/day**, already an enormous heating rate, and **10.17 % of every
fluid cell in the model demands more than 100 TIMES it** — over 1 K/s, 86 400 K/day. 94 % of the
truncated cells are over the cap by more than 10x. So in a tenth of the atmosphere the convective
temperature tendency is not being trimmed, it is being REPLACED: what `rhs_t` receives there is
`MCt_max` and the sign of the raw value, and nothing else. **Seventh occurrence of the
clamp-residual pattern, and the same shape as ThreeCat's `P_max_flux`** — a cap containing a term
that is unphysical by orders of magnitude rather than one that is merely large.

**`MC_q` IS THE MIDDLE CASE AND THAT IS THE USEFUL CONTROL.** Same construction, same
`inv_step_rh`, same mass-flux divergence — truncated in 6.5 % of cells, over 10x in 0.20 %, over
100x in **none**. So the 100x band is not a property of the flux-divergence form itself; it is
specific to what `MC_t` adds on top of it, which is the LATENT term
`(L/cp)*(c_u - e_d - e_l - e_p)*t_0`. That is where to look, and it has NOT been looked at.

**WHAT THIS DOES AND DOES NOT SAY.** It does NOT say the model's temperature is wrong by that
factor — the cap is applied before `rhs_t` ever sees the value, so the field is the CAPPED one and
has been all along. It says the convective heating in a tenth of the grid is set by a constant
rather than by the scheme, exactly as ThreeCat's precipitation was, so **no `MCt_max` value is a
lever and tuning it would move the answer without meaning anything.** `MCt_max` was cut for the
2026-06 SaturationAdjustment limit cycle, `MCq_max` 2.0e-4 -> 2.0e-5 with it; that history reads
differently now — it was containing a defect, not choosing a strength.

**AND THE CENSUS FOUND A DATA RACE IN THE LAND MASK, BY BEING AN INTEGER THAT SHOULD NOT HAVE
MOVED.** The fluid-cell count is `SUM(j,k) max(0, im-1-i_topography[j][k])` — a pure function of
the mask, no state and no floating point in it — and it read 2 354 866 at 24 threads against
2 354 859 at 23. Probed across six thread counts on the shipped binary it takes **four different
values**:

| threads | 1 | 3 | 7 | 16 | 23 | 24 |
|---|---|---|---|---|---|---|
| **before** | 2 354 864 | 2 354 864 | 2 354 864 | **2 354 865** | **2 354 859** | **2 354 866** |
| **after** | 2 354 864 | 2 354 864 | 2 354 864 | 2 354 864 | 2 354 864 | 2 354 864 |

See *The land mask depended on the thread count* below.


### 2. The polar cells were never cells, in any commit this repository has ever had

`init_v_or_w(v, j, coeff_trop, coeff_sl)` ramps surface -> tropopause, so a CELL is the difference:
Hadley `(-3.0, +4.0)` shear 7.0, Ferrel `(+4.0, -1.5)` shear 5.5, **polar `(+0.5, +0.6)` shear 0.1
and no sign reversal**. What appeared as a polar cell in `Psi` is `ATM_V_MASSBAL` removing the
column mean afterwards. `git log --follow`: **(0.5, 0.6) is byte-identical in every commit since
`f03ff0b`**, and `24ff23a` is titled *"revive Hadley/Ferrel cells"* — not polar. `ATM_POLAR_CELL_SHEAR`.

**AND THE HADLEY PAIR IS ASYMMETRIC BY A HALF-APPLIED EDIT.** Symmetric at 3.0/3.0 in `f03ff0b` and
`ee821ab`; `24ff23a` raised the NORTH to 4.0 and left the south at 3.0, **with the intended southern
replacement written and commented out directly above the live line**. Fifth instance of "a comment
describing code that does not run". Consequence: `Psi` 1.15x asymmetric, and precipitation NH/SH
**1.42 at iteration 20** against NASA's 1.04 — but 1.07 by iteration 600, so it is a spin-up
transient. `ATM_HADLEY_SL`.

### 3. `Psi`'s zonal mean divided by a level-varying count

`write_meridional_streamfunction` divided each level by `n`, the FLUID-cell count at that level,
which varies with height wherever terrain varies with longitude. `balance_column_mass_flux` makes
every COLUMN's integral vanish and `Psi(ground)` still did not. **The natural experiment that proves
it**: with the repaired initial condition five of six bands closed and only the SOUTHERN polar one
did not — 1.750 against 0.137 for its northern twin. That band is Antarctica; the Arctic at the same
latitude is ocean and closed. Fixing the divisor: 1.750 -> 0.496. Integrating **each column then
averaging** — the definition, since each column's integral carries a bottom half-weight at its OWN
ground: **every band to 0.0000**. Written as an ADDITIONAL column `psi_fixdiv_kg_per_s`, so no
recorded `Psi` number changes meaning.

**⚠ AND `plot_streamfn.py` WENT ON PLOTTING THE BROKEN COLUMN FOR AS LONG AS THE FIXED ONE HAS
EXISTED — FIXED 2026-09-12.** Adding the repair as an ADDITIONAL column is what kept every
recorded number meaningful, and it is also what left `plot_streamfn.py:18` reading
`values="psi_kg_per_s"`. **So the cells look OPEN in every plot of a run whose cells are closed**,
and the two columns disagree by a factor of **50 to 500** on closure. `output_pdc600`, the same
file, the same iteration:

| \|`Psi`(gnd)\|/cell | 75N | 45N | 15N | 15S | 45S | **75S** |
|---|---|---|---|---|---|---|
| **plotted** (`psi_kg_per_s`), iter 20 | 0.0992 | 0.1375 | 0.0507 | 0.0754 | 0.0075 | **0.4729** |
| **plotted**, iter 200 | 0.0954 | 0.1348 | 0.0486 | 0.0739 | 0.0075 | **0.4621** |
| **real** (`psi_fixdiv`), iter 20 | 0.0007 | 0.0004 | 0.0041 | 0.0051 | 0.0004 | 0.0052 |
| **real**, iter 200 | **0.0004** | **0.0008** | **0.0001** | **0.0009** | **0.0004** | **0.0048** |

**THE TELL IS THAT THE PLOTTED NON-CLOSURE IS ALREADY AT FULL STRENGTH AT ITERATION 20 AND DOES
NOT GROW** — it slightly IMPROVES to 200, while `max|p_dyn|` grows three orders over the same
window (7.9e-04 -> ~1.3). **So a plot showing stretched, unclosed cells at iteration 200 is not
showing a pressure effect**, and on the correct column the cells close BETTER at 200 than at 20 in
four of six bands. The two columns give the same `peak|Psi|` and the same overturning depth to the
digit; they differ only in the ground offset, which is what a per-level divisor error does.
The script now defaults to `psi_fixdiv_kg_per_s`, takes `<outdir> <it1> <it2> [--col=fixed|old|both]`
instead of needing to be edited, and prints the closure of BOTH columns on every run so this
cannot recur silently. *Same shape as `u-v-Cell` versus `uv_plot`: the repaired quantity sat beside
the broken one and the tool kept reading the broken one. Thirteenth "the answer was in output
nobody opened", and the second instrument left half-switched by a deliberately additive repair.*

**AND THE VERTICAL STRETCH IS `ATM_TROPO_INDEX_FIX`, IN THE INITIAL CONDITION, NOT THE PRESSURE.**
The knob's recorded cost — *"the deeper span spreading the same prescribed `Psi` over nearly the
whole shell"* — is this, measured per band at iteration 20 as the `Psi` peak height and the highest
level carrying 10 % of the cell amplitude (`output_ms600on` `=0` against `output_tr600d` `=1`, one
variable, both 600 from scratch):

| iter 20, peak z / cell top, m | 75N | 45N | 15N | 15S | 45S | 75S |
|---|---|---|---|---|---|---|
| `TROPO_INDEX_FIX=0` | 1068 / 2413 | 2686 / 5513 | 4075 / 9923 | 4075 / 9923 | 2163 / 5513 | 1211 / 7412 |
| **`=1`** | **3316 / 7412** | **4510 / 9923** | 4510 / 10927 | 4988 / 10927 | **4075 / 9923** | **4988 / 8173** |
| deepening | **3.1x** | **1.8x** | 1.1x | 1.1x | **1.8x** | 1.1x |

**The extratropical cells are 1.8-3.1x deeper before a single time step**, and with the fix on the
mid-latitude bands no longer reverse sign above the peak inside the shell where at `=0` they
reversed at 6719-7412 m. A vertically stretched cell with no visible return branch is exactly what
the knob buys, and it is the initial condition. **`ATM_TROPO_INDEX_FIX` is default 0** and is set
explicitly in `tr600d`, `pdc600`, `bcs0` and `vw0`.

**THE PRESSURE IS EXONERATED AT ITERATION 200 TWO INDEPENDENT WAYS.** `output_pdc600`
(`ATM_PDYN_CEILING=50`) against `output_tr600d` (shipped): `Psi_max` **95.75 at 4510 m** and
`Psi_min` **-97.36** in BOTH, to every printed digit. And `output_bcs0` (`BUOY_CONSISTENT=0`)
against `tr600d` (`=1`): closure 0.0004 / 0.0008 / 0.0001 / 0.0009 / 0.0004 / 0.0047 against
0.0004 / 0.0008 / 0.0001 / 0.0009 / 0.0004 / 0.0048, and cell amplitudes agreeing to four figures
in all six bands — **while `max|u|` differs 12x, 0.505 against 0.041.** `Psi` is built from the
zonal-mean `v` ALONE and is blind to `u` by construction, so the radial runaway does not enter this
diagnostic at all: read it on `ATM_CELL_ROT_DIAG`, never on `Psi`.

**AND A SHARED LINEAR COLOUR SCALE CANNOT RENDER THIS MODEL'S POLAR CELLS AT ALL** (2026-09-12,
asked as *"is it correct that I can't see closed equatorial and polar Hadley cells anymore"* —
the answer is yes for the polar pair, no for the tropical one, and neither is physics). The
six-cell structure spans a factor of **13 in amplitude**, and with 21 levels over +-108.9 the
contour interval is **10.89e9 kg/s**:

| \|latitude\| | 85 | **75** | 65 | 55 | 45 | 35 | 25 | **15** |
|---|---|---|---|---|---|---|---|---|
| cell amplitude, 1e9 kg/s | 2.3 | **11.5** | 8.6 | 18.3 | 35.6 | 17.6 | 46.9 | **97.4** |
| **contour intervals spanned** | 0.21 | **1.06** | 0.79 | 1.68 | 3.27 | 4.30 | 4.30 | **8.94** |

**The 75S cell spans 0.69 of one interval, so not a single contour line is drawn for it**; 75N gets
one and 85 deg gets a fifth of one. **The cells are there and they are closed** — signed `Psi` at
z ~ 4510 m reverses at **-61/-60, -30/-29, 0/1, 29/30, 60/61**, and at 2163 m and 9007 m at the
same latitudes, i.e. six cells with boundaries at 0, +-30, +-60, closed laterally, closed at the
lid by construction and closed at the ground to 0.0001-0.005. Only the plot could not resolve
them. The script now defaults to SYMMETRIC-LOG levels, which render all six in one panel, and
draws the `Psi` = 0 contour heavier — that contour IS the cell boundary, which is what "closed"
refers to visually. `--levels=lin` restores the old spacing. *On the OLD divisor column the two
effects compound at the poles: `Psi`(ground) is 46 % of the cell amplitude at 75S, so those
contours run into the ground as well as being sub-resolution.*

### `ATM_CELLS_FROM_PSI`: build `v` from `Psi` instead of `Psi` from `v`

`Psi(phi,z) = A(phi)*S(zeta)` per column, `zeta` measured from that column's own ground to the
tropopause, `v = -(1/(2*pi*a*cos(phi)*rho)) dPsi/dz`. Closure is then structural. Amplitudes are
knobs; `ATM_PSI_SHAPE=1` (default) uses `S ~ zeta*(1-zeta)^2` so `v` is maximal at the surface,
reverses at `zeta` = 1/3 and goes to zero SMOOTHLY at the tropopause.

| lat | Psi(ground) | cell | ratio |
|---|---|---|---|
| 75N | -0.000000 | 6.15 | **0.0000** |
| 45N | 0.000000 | 42.80 | **0.0000** |
| 15N | -0.000000 | 129.16 | **0.0000** |
| 75S | 0.000000 | 3.35 | **0.0000** |

**`balance_column_mass_flux` finds 3.461e-17 to remove against 2.6e-01 on the shipped ramp** — the
built-in check, because if the cells close there is nothing left for it to do.

**FOUR WRONG VERSIONS GOT HERE AND TWO OF THEM WERE CAUGHT BY THE USER IN THE PLOT, NOT BY ANY
CHECK.** (1) the analytic derivative integrates to zero in the CONTINUUM, not on a 23x-stretched
41-level grid; (2) the top half-interval at the tropopause was omitted; (3) columns whose ground
reaches the tropopause fell back to the LID, which over the Antarctic plateau put a second
circulation ABOVE the tropopause — **every mass check passed**; (4) `Psi ~ sin(pi*zeta)` puts `v` at
its maximum AT the tropopause and `1/rho` amplifies it there too, giving a thin fast sheet pinned to
the lid that dropped discontinuously to zero — **also invisible to every check**. *Numerical checks
verified the integral and said nothing about the shape.*

### What 600 iterations say, and it retracts a claim made the same day

`output_cellpsi`, closed-cell IC + `_VW=0.25`, 600 from scratch, exit 0, zero NaN:

| iteration | 75N | 45N | 15N | 15S | 45S | 75S |
|---|---|---|---|---|---|---|
| **cell, 20** | 11.7 | 39.1 | 120.2 | 119.0 | 40.6 | 5.0 |
| **cell, 600** | 6.5 | **58.3** | 95.6 | 94.0 | **63.9** | 1.8 |
| change | -44 % | **+49 %** | -20 % | -21 % | **+57 %** | -64 % |
| **closure, 20** | 0.024 | 0.056 | 0.019 | 0.022 | 0.033 | 0.094 |
| **closure, 600** | 0.760 | 0.554 | **0.193** | **0.196** | 0.523 | **1.952** |

**THE HADLEY CELLS ARE STILL CLOSED AT 600. The Ferrel cells are marginal and GROW by ~50 %. The
polar cells are gone.** And `Psi(ground)` grows at a similar ABSOLUTE rate at every latitude —
~5 / 32 / 18 e9 by iteration 600 — so it is an accumulating offset that does not scale with the
cell: **the polar cells fail because they are small, not because they are polar.**

**⚠⚠ EVERY NUMBER IN THE `change` ROW ABOVE IS THE OFFSET, NOT THE CELL — CORRECTED 2026-09-10,
FROM THAT RUN'S OWN FILES AND WITHOUT RE-RUNNING ANYTHING.** `cell` was read as `max|Psi|` down the
column, and `Psi(ground)` is an additive contaminant sitting on top of it. Score it instead as
`max|Psi - Psi(ground)|`, over the same `output_cellpsi` files, iteration 20 -> 600:

| | 75N | 45N | 15N | 15S | 45S | 75S |
|---|---|---|---|---|---|---|
| **raw**, as quoted above | -44 % | **+49 %** | -20 % | -21 % | **+57 %** | -32 % |
| **detrended** | **-3.5 %** | **-12 %** | **-3.4 %** | **-3.4 %** | **-15 %** | **-10 %** |

**THE CELLS BARELY DECAY AT ALL.** The offset has the SAME sign as the Ferrel cell, inflating it,
and the OPPOSITE sign to the Hadley and polar cells, eating them — so it faked a growth and a
collapse in the same table. **"The Ferrel cells GROW by ~50 %" is an ARTEFACT: detrended they
WEAKEN by 12-15 %. "The polar cells are gone" is mostly one too: 75N loses 3.5 % over 600
iterations and 75S 10 %.**

**AND THE DETRENDING IS CROSS-VALIDATED BY AN ARM THAT REMOVES THE OFFSET FROM THE PHYSICS.** At
iteration 200 the detrended control gives 45N = 32.80e9 and `ATM_V_MASSBAL_STRIDE=1` — which
actually deletes the drift every step — gives **33.79e9, 3 % apart.** Two independent routes to the
same number, so the offset really is additive and largely decoupled from the dynamics.

**CONSEQUENCE: THE POLAR CELLS WERE BEING MEASURED AWAY MORE THAN THEY WERE DECAYING**, and the
real target is 3.5-15 % over 600 iterations rather than 44-64 %. *Eleventh occurrence of "the
answer was in output nobody opened", and the third where the output was a control rather than a
probe.*

**⚠ RETRACTED: "the dynamics reopen the cells within twenty iterations, `Psi(ground)` 0 -> 89e9".**
That was measured with the DISCONTINUOUS sine profile, and a jump in `v` is a divergence source — so
the initial condition under test was injecting the divergence then attributed to the time loop, and
it was read through the old divisor as well. Corrected: at iteration 100 every band is closed
(0.11 at 15N), and at 600 the tropics still are. **D.1 is real and roughly an order of magnitude
slower than that claim**, and the structural verdict drawn from it — that only a solver rewrite
could keep cells closed — is UNPROVEN, not established.

**AND THE PRECIPITATION DOES NOT NOTICE ANY OF IT.** 949.9 mm/a at `r` = +0.459, RMS 1405.8, sigma
2.29, against the control's 947.3 / +0.459 / 1405.5 / 2.29. **Six closed cells, a 50 % stronger
Ferrel circulation and a quarter-strength filter move the headline field by 0.3 %** — *no dynamical
change can move a precipitation band in this tree*, confirmed on the largest circulation change yet
made. **Everything in this section is DEFAULT OFF.**


### The offset is a standing leak, and `ATM_V_MASSBAL_STRIDE` removes it — 15x on closure, free

**`balance_column_mass_flux()` IS CALLED ONCE, AT `cAtmosphereModel.cpp:584`, AND THE TIME LOOP
STARTS 758 LINES LATER** (2026-09-10). It removes 94.8 % of `Psi(ground)` at initialisation and it
does not stay removed. **`ATM_V_MASSBAL_STRIDE=<N>` re-applies it every N iterations; default
0 = off and byte-identical** (6 of 7 written files at 1 thread against a pre-change binary).

**WHY THIS MODE.** On `output_cellpsi`'s own v-momentum budget the eroding tendency `dv_dyn` is
dominated by its COLUMN MEAN at every latitude carrying a cell — mean/rms **2.57 / 3.70 / 1.30 /
1.36 / 8.23 / 3.18** at 75N/45N/15N/15S/45S/75S. A column-mean tendency is not a cell, it is an
OFFSET. The accounting closes: `<dv_dyn>` x 600 iterations is 0.055 m/s at 75N and 0.126 at 45N,
which through `Psi = 2*pi*a*cos(phi)*INT(rho dz)*dv` predicts 5.9e9 and 3.7e10 against a MEASURED
`Psi(ground)` of **4.97e9 and 3.23e10 — both within ~20 %**.

**WHY IT IS LEGITIMATE EVERY ITERATION.** In a real atmosphere `INT(rho*v*dz)` per column need not
vanish instantaneously — its divergence is `d(p_s)/dt`. **This model has no prognostic surface
pressure**: `p_stat` is diagnosed barometrically from the temperature and does not respond to mass
convergence at all. A column-integrated mass flux here has nothing to raise and nowhere to go.

Four arms, closed-cell IC + `_VW=0.25`, `nm` = 200 from scratch, 24 threads, one pinned binary:

| closure at 200 | 75N | 45N | 15N | 15S | 45S | 75S | **mean** |
|---|---|---|---|---|---|---|---|
| stride 0 | 0.1736 | 0.2721 | 0.0608 | 0.0588 | 0.2397 | 0.2208 | **0.1710** |
| **stride 1** | **0.0014** | **0.0016** | **0.0011** | **0.0000** | **0.0013** | 0.0612 | **0.0111** |
| stride 10 | 0.0049 | 0.0250 | 0.0024 | 0.0015 | 0.0175 | 0.1370 | 0.0314 |
| stride 100 | 0.0843 | 0.1659 | 0.0377 | 0.0395 | 0.1456 | 0.0656 | 0.0898 |

**15x ON THE MEAN, 100-180x ON FIVE OF SIX BANDS, AND IT COSTS NOTHING**: `max w_u` 34.194269 /
34.193712 / 34.193737 / 34.194015, `Precip` 927.1-927.2, `r` +0.456 in all four, zero NaN, +1 % of
wall clock. **The leak is continuous rather than a startup transient** — the knob's own correction
is 4.27e-02 non-dim `v` at iteration 1 and still 1.02e-02 at iteration 200, i.e. fully regenerated
every step, which is also why stride 100 is nearly useless.

**TWO POLAR CANDIDATES WERE CHECKED AND REFUTED, both from output nobody had opened.** `dv_polar`,
the polar zonal filter, is **1e-16 in the zonal mean at every latitude including 75N/75S** — it
conserves the zonal mean even through its solid-neighbour substitution, at 12 capped passes per
iteration. And the radial filter is not preferentially eating the polar cell, whose profile is
SMOOTHER in index space than the Hadley one (rms 1-2-1 second difference 0.044 against 0.110).
**Nothing polar is doing this.**

**CONFIRMED AT 600 ITERATIONS FROM SCRATCH** (2026-09-10, `output_ms600ctl` / `output_ms600on`, a
PAIR with one pinned binary under the current defaults, 24 threads, both exit 0 with zero NaN):

| mean closure | iter 20 | iter 200 | **iter 600** |
|---|---|---|---|
| stride 0 | 0.0411 | 0.1711 | **0.5380** |
| **stride 1** | 0.0091 | 0.0111 | **0.0144** |

**The control degrades 13x over the run and stride 1 is FLAT.** Per band at 600: 75N
**0.7632 -> 0.0010** (763x), 45N 0.5538 -> 0.0012, 15N 0.1926 -> 0.0016, 45S 0.5228 -> 0.0013, and
the southern polar cell **1.0000 -> 0.0810** — in the control `Psi`'s maximum has migrated onto the
ground entirely, which is the same failure mode `Psi_max` shows in the shipped configuration.
Still free: `Precip` 949.9 against 949.6, `r` +0.459 both, centred RMS 1406.0 / 1405.5, `max w_u`
31.791495 / 31.791041.

**AND THE DETRENDING SHORTCUT HAS A LIMIT, WHICH THIS PAIR MEASURES.** The cross-check above holds
at iteration 200 (32.80e9 detrended against 33.79e9 with the knob, 3 % apart); by 600 the two
diverge, because an offset that has grown to closure ~1 is no longer a small additive perturbation:

| detrended cell at 600, 1e9 kg/s | 75N | 45N | 15N | 15S | 45S | 75S |
|---|---|---|---|---|---|---|
| stride 0, detrended | 11.52 | 32.29 | 113.98 | 112.38 | 33.43 | 4.11 |
| stride 1, no offset by construction | 8.87 | 29.90 | 105.22 | 103.16 | 39.26 | **1.55** |

**So `max|Psi - Psi(ground)|` is a good estimate of the cell while the leak is small and only
approximate once it is not** — use it to re-read old runs, not as a substitute for removing the
leak. The 75S column is the sharpest case: 4.11 detrended against 1.55 actual, i.e. most of what
the control still showed as a southern polar cell at 600 was the offset.

**Default stays 0.**

### `ATM_TROPO_INDEX_FIX`: the tropopause height is turned into an index by dividing by the stretch amplitude

`init_tropopause_layers()` sets `tropopause_layers[j] = round(h / L_atm)` — the conversion for a
UNIFORM 400 m grid, where `cAtmosphereModel.h:695` states that **L_atm is the AMPLITUDE OF THE
EXPONENTIAL STRETCH, not a grid step**. Default 0 = shipped, byte-identical (6 of 7 at 1 thread).

| lat | intended | shipped index -> height | fixed |
|---|---|---|---|
| 0 | 15000 m | 38 -> 13239 m (88 %) | 39 -> 14567 m (97 %) |
| 45 | 12308 m | 31 -> 6719 m (55 %) | 37 -> 12030 m (98 %) |
| **75** | **9330 m** | **23 -> 2987 m (32 %)** | **34 -> 9007 m (97 %)** |
| 90 | 8000 m | 20 -> 2163 m (27 %) | 33 -> 8173 m (102 %) |

**AND IT IS WHY 75S IS THE WORST BAND EVERYWHERE IN THIS FILE.**
`install_cells_from_streamfunction` zeroes any column with no room between ground and tropopause.
At 75 deg the false tropopause is **2987 m** and the Antarctic plateau stands at **2500-4000 m**,
i.e. at or above it — the run log reads *"installed over 61 451 columns"* of 65 341. So the
southern polar cell is built from only the low-lying part of its latitude circle: **2.90e9 against
75N's 10.58e9, a factor of 3.6**, and with a comparable absolute offset it closes worst at every
mass-balance stride. **The streamfunction's own two divisor columns confirm the terrain
independently**: `max|psi_old|/max|psi_fixdiv|` is 1.000 at 45N/15N/15S/45S/85N and **1.975 at 75S,
2.005 at 85S** — about half those latitude circles is land.

**MEASURED AT 600 FROM SCRATCH (2026-09-11), AND IT HOLDS.** `output_tr600d` against
`output_ms600on` (stride 1, both 600 from scratch, one binary, 62 min, exit 0, zero NaN):

| cell change vs control | 75N | 45N | 15N | 15S | 45S | **75S** |
|---|---|---|---|---|---|---|
| iteration 20 | +6.8 % | +5.6 % | -8.0 % | -7.7 % | +0.9 % | **+159.8 %** |
| **iteration 600** | +10.5 % | +3.4 % | **-17.2 %** | **-17.0 %** | -8.0 % | **+174.4 %** |

**The southern polar cell is 2.7x stronger and STAYS so, and its closure improves 25x at 600**
(0.0810 -> 0.0033) — it stops being the outlier at every checkpoint, not just at initialisation.
Closure improves in all six bands. **The cost GROWS**: the Hadley cells lose 8 % at iteration 20
and **17 % at 600**, which is the deeper span spreading the same prescribed `Psi` over nearly the
whole shell, and is not a transient. Precipitation 949.6 -> 953.0 mm/a, `r` +0.459 both — null, as
every dynamical arm in this tree is.
**The polar ascent/descent boundary, both hemispheres read at 5512 m: N 71.5 -> 71.7 deg,
S 87.1 -> 72.7 deg.** Shipped, the southern polar descent is confined to the last THREE degrees of
latitude against 18.5 in the north; the fix makes the hemispheres symmetric.
⚠ Read the ROTATION half of that arm with the runaway caveat above: past iteration ~60 the radial
runaway has destroyed the cells' vertical structure in BOTH arms.

**⚠ WHAT THE FIX COSTS.** In the tropics the corrected index is **39 of 40, one level below the
lid** — the shell is 16 023 m against an intended 15 000 m tropopause, and the top layer is 1456 m
thick, so 0 and 15 deg both land on 39 and the tropopause goes FLAT across the tropics in index
space. Clamped to `im-2`. **It moves three consumers at once** — `ThermoAtm.h:440`,
`balance_thermal_wind` (three sites) and the cell construction. **UNMEASURED: nothing has been run
with it on.**
*It also fixed a latent race it would otherwise have introduced*: `init_tropopause_layers()` ran in
an `omp parallel sections` block alongside `init_layer_heights()`, whose output the fix reads. Both
are now sequential.

### `ATM_METRIC_SIN_FLOOR`: the polar metric floor, swept at last — and flipped to 0.26

`sin(theta)` is `cos(latitude)` here and divides every zonal derivative and every `cot(theta)`
curvature term. The guard is a hard FLOOR, a different device from the polar zonal filter beside
it: the filter removes short zonal wavelengths, **the floor lies about the geometry**. It was a
hard-coded literal at three sites — RHS geometry, Poisson operator, residuum diagnostic — was
raised 0.4 -> 0.55 for a coastal blow-up at i=1, and **had never been swept**.

**FLIPPED 0.55 -> 0.26 ON 2026-09-10, AT THE USER'S INSTRUCTION.** 0.26 is cos(75 deg) to 0.5 %, so
the metric is exact where the polar cells are scored — at 0.55, `1/sin` there is **2.13x too
small** and the zonal diffusion, carrying `1/sin^2`, **4.5x too weak**. `=0.55` restores the shipped
branch. **BOTH DIRECTIONS VERIFIED AT ONE THREAD**, 6 of 7 files byte-identical each way; a
24-thread pair differed 0.05 % on `Precip` and **could not tell the flip from the threads**.

**⚠ IT IS A NULL ON WHAT IT WAS FLIPPED FOR, AND THAT IS THE HEADLINE.** At `nm` = 60 the cell
closure and amplitude are identical to four figures at 0.55, 0.26 AND 0.02 — closure 75N
0.0532/0.0533/0.0533, cells 11.85/35.79/117.66/115.97/38.58/4.36 in all three; the only movement
anywhere is 75S closure by **0.4 %**. The whole sweep left `Precip` 7.977e+02, `max w_u` 36.943735,
`max u` 0.067101 and `r` +0.441 IDENTICAL at every floor. **This is a CORRECTNESS change, not a
measured improvement**, and it goes against this tree's rule of flipping on measurements.

Seven arms, `nm` = 60, 24 threads, **all exit 0 with zero NaN down to a floor of 0.02**:

| floor | 0.55 | 0.40 | 0.30 | 0.20 | 0.10 | 0.05 | 0.02 |
|---|---|---|---|---|---|---|---|
| binds poleward of | 56.6 | 66.4 | 72.5 | 78.5 | 84.3 | 87.1 | 88.9 deg |
| `1/s` vs 0.55 | 1.0 | 1.4 | 1.8 | 2.8 | 5.5 | 11.0 | **27.5** |
| max\|u\| >60 deg, iter 60 | 0.05148 | 0.05151 | 0.05155 | 0.05161 | 0.05180 | 0.05209 | **0.05259** |

**A 27.5x AMPLIFICATION OF THE FORCE BUYS +2.2 % OF VELOCITY**, and `max|v|`/`max|w|` are identical
to six figures throughout. The reason is that below ~0.19 the floor only reaches rows where
`v -> 0` by construction **and the polar zonal filter is already pinned at its 12-pass cap: the
filter, not the floor, is doing the work.** That is also why raising 0.4 -> 0.55 bought nothing —
the 0.55/0.40 pair is an exact null on every diagnostic. The effect is strictly confined to the
rows where the floor binds: 0.05 against 0.10 differs by <= 3e-4 poleward of 80 deg and by
**exactly zero** equatorward of 75 deg.

**THE EVIDENCE WAS 12 SECONDS; IT IS NOW 120, AND IT PASSES ALL THREE DOCUMENTED FAILURE POINTS**
(2026-09-10, later the same day). `output_ms600ctl` is this configuration at 0.26 for **600
iterations from scratch** and yesterday's `output_cellpsi` is the SAME configuration at 0.55, so the
pair is a direct 600-iteration A/B: detrended cells **identical to four significant figures at all
six latitudes** (11.52 / 32.29 / 113.98 / 112.38 / 33.43 / 4.11), `Precip mean` **9.499e+02 in
both**, and the only movement anywhere is 75N closure 0.760 -> 0.763, the same 0.4 % seen at 60
iterations. Exit 0, zero NaN, straight through iterations **155, 357 and 483** — all three of this
tree's documented failure points.
**So "a screen, not a clearance" is now too pessimistic FOR THIS CONFIGURATION**, and two limits
remain: the arm carries `ATM_CELLS_FROM_PSI=1` and `_VW=0.25`, which are NOT defaults, so the
default configuration has not been run at 0.26 for 600; and what is cleared is that the flip is
HARMLESS, not that it is useful — the null on the cells is unchanged at 600.
**IF A HIGH-LATITUDE INSTABILITY APPEARS IN A LONG RUN, THIS IS STILL THE FIRST THING TO PUT
BACK.**

**NOT TOUCHED, TWO WAYS**: `TurbulenceAtm.h`'s three sites use `if (sinthe == 0.0) sinthe = 1.0e-5`,
no floor at all, so the closure and the RHS now disagree about the metric poleward of **75 deg
instead of 57**. Narrower than before, still there, and it needs its own knob and arm. **And the
OCEAN still floors at 0.4** — `RungeKutta_Hyd_Turb.cpp:55` and three sites in `PressureSolverHyd.h`
— unswept, with no knob; the 0.4 this file used to quote for the atmosphere is still live one model
over.

*A caution the sweep produced by accident*: the seven arms all printed `Precip` 7.977e+02 and
`max w_u` 36.943735 EXACTLY, while two later 24-thread arms at the same settings printed 7.981 and
7.977. **Agreement inside one sweep script is not evidence that a re-run reproduces it** — this
tree's thread non-determinism is intermittent, not steady.

## There is no thermal wind, because nothing in the horizontal momentum equations carries the temperature

**THE QUESTION THIS FILE ASKED — "why is `pgf` = 1.5e-11 at the jet core?" — HAS AN ARITHMETIC
ANSWER, AND THE PHYSICS QUESTION IS NEXT DOOR** (2026-09-02).

`wbud_pgf` is `-dpdphi_invrs`, the ZONAL pressure gradient, and `write_w_momentum_budget` reports
it as a ZONAL MEAN. The zonal mean of a zonal derivative over a periodic domain is zero to
round-off, so 1.5e-11 is an identity, not a measurement: median `|wbud_pgf|/|wbud_cor|` over
20-70 deg above 3 km is **4.2e-06**. **The zonal-mean zonal momentum equation has no
pressure-gradient term by construction, and nothing about the jet's forcing can be read off that
print.** What CAN be read off it is that the jet's two real sources are Coriolis on the mean
meridional flow (-3.16e-06) and eddy momentum flux convergence (`adv_horiz`, **+3.98e-08, 80x
smaller**) — which is the "eddies are starved" statement, measured.

**THE BALANCE THAT MAINTAINS A JET IS THERMAL WIND, AND IT LIVES IN THE MERIDIONAL EQUATION.
THERE IS NONE.** From the same run's `v_momentum_budget_600.csv` (`output_rsfull100`, the
from-scratch default-configuration checkpoint), 20-70 deg, above 3 km, n = 1632:

| v-equation term | median \|term\| | at the jet core (31S, 5513 m) |
|---|---|---|
| `coriolis` | 1.390e-04 | -2.7392e-04 |
| `diffusion` | 6.500e-08 | +4.78e-08 |
| `adv_vert` + `adv_horiz` | ~8e-09 | -2.6e-08 |
| **`pgf`** | **2.769e-09** | **+2.7413e-08** |
| **\|pgf\|/\|coriolis\|** | **2.49e-05** (p95 3.2e-03) | **1.00e-04** |

**The meridional momentum equation is `dv/dt = -f w` and nothing else.** Coriolis is 50 000x the
pressure gradient. The model is not geostrophic anywhere, at any latitude, at any height.

**AND THE MODEL'S OWN TEMPERATURE FIELD ASKS FOR SIX TIMES THE JET IT HAS.** At 31S on the 87E
section, `dT/dy` = **0.683 K per degree** over 1-10 km, which by thermal wind
(`du/dz = -(g/fT) dT/dy`) calls for **+28.1 m/s** of westerly shear over that depth. The model's
own shear there is **+4.56 m/s — 16 %**. The shear is present in the temperature and absent from
the wind.

### The cause is one sentence, and it is structural rather than a mis-scaling

**NOTHING IN `rhs_u`/`rhs_v`/`rhs_w` CARRIES THE TEMPERATURE FIELD.**

1. **The only pressure in the momentum equations is `p_dyn`** (`RHS_Atm_Turb.cpp:95-340` — every
   one of the twelve `dpdr`/`dpdthe`/`dpdphi` branches reads `p_dyn` and nothing else).
   **`p_stat` — which `ThermoAtm` builds barometrically and which holds the entire hydrostatic,
   thermal structure — appears in no momentum equation.**
2. **`p_dyn` is a divergence-removal pressure, not a mass-field pressure.** Its Poisson source is
   `div(aux)`, the divergence of the momentum TENDENCY (`PressureSolverAtm.h:427`). A projection
   pressure removes the divergent part of the forces already present; it cannot manufacture the
   geostrophic pressure a mass field implies, because no mass field is given to it.
3. **The Boussinesq buoyancy is the one surrogate route from `t` into momentum, it is RADIAL
   only, and it is inert.** Measured in this very run (`output_pmf_ctl`, iteration 700):
   `ubud_buoy` = **2.46e-05** against `ubud_pgf` = **8.23e-02** — **0.03 %, a factor of 3346.**
   `ATM_BUOY_CONSISTENT` puts the correctly non-dimensionalised value 5e5 higher (the 400 000x
   recorded in the knob section above).

So thermal-wind balance is impossible here **by construction**, and the jet is what
`VelocityInitializer`'s analytic profile left behind, being eroded by the radial Shapiro filter.
**That closes yesterday's result from the other side**: easing the filter bought a 23 % stronger,
1.2 km higher jet and moved the 35-65 deg band by 0.0 mm/a, because a jet with no thermal-wind
generation is a decaying initial condition whichever rate it decays at.

### The obvious suspect was swept, and it is a null — `ATM_POISSON_METRIC_FIX`

**THE POISSON OPERATOR'S HORIZONTAL METRIC REALLY IS INCONSISTENT WITH ITS OWN div AND grad.**
The source (`:427`) and the gradient correction (`:1019` in the time loop, `:1092` in
`project_initial_velocity`) each carry ONE power of `inv_rm`, so the composition `div.grad`
carries two; the Laplacian (`:240-241`) carries one. The RADIAL term already does it right —
`exp_2_rm` in the Laplacian against `exp_rm` once each in div and grad. **So the horizontal
pressure response is under-resolved by `rmet` = 397.5 by construction**, and the knob has existed
since 2026-07-21 and appeared in no results table. Swept at last, 600 -> 700 from
`output_rsfull100/atm_restart_0Ma_600.bin`, `config_accept.xml` defaults, 24 threads, exit 0:

| iteration 700 | control | `ATM_POISSON_METRIC_FIX=1` |
|---|---|---|
| v-eq `pgf` at the jet core | +2.850e-08 | **+3.339e-08 (+17 %)** |
| `pgf`/`coriolis` | 1.075e-04 | 1.259e-04 |
| **jet, m/s** | **17.720** | **17.720** |
| `div(u)` rms | 1.888e-03 | 1.888e-03 |
| `Psi(ground)` | — | identical to six figures |
| **Precip / r / all four bands / land / ocean** | 1014.9 / +0.458 | **identical to every printed digit** |
| rms `p_dyn` | 6.412e-04 | 6.560e-04 |
| `p_dyn` checkerboard index | 0.0164 | **0.0429 (2.6x)** |

**IT BUYS 17 % WHERE THE OPERATOR ALGEBRA PREDICTS 398x, AND THE REASON RETIRES THE KNOB.** The
Poisson operator is RADIALLY DOMINATED. At the jet level `c_r = 2*exp_2_rm/dr^2` = **431** against
`c_the = 2*inv_rm/dthe^2` = **16.5** — a ratio of 26 shipped, and **10 400 with the fix**. The
pressure amplitude is set by `c_r*k_r^2`, so the horizontal Laplacian coefficient is not the lever
on the horizontal pressure gradient at all; making it consistent moves the pressure by 2 % and the
velocity by nothing, while multiplying the checkerboard by 2.6. **Default stays 0.** (This is also
the resolution of `c_phi/c_r` = 0.0322 recorded above: the horizontal directions are weakly
constrained, and making them *more* weakly constrained is the consistent choice and changes
nothing.)

### And `p_dyn` is not in the units this tree has always said it is

**THERE IS NO EULER NUMBER IN THE PRESSURE-GRADIENT TERM.** `rhs_v` gets `-inv_rm * dp/dthe` with
no `p_0/(rho u_0^2)` coefficient, so for the momentum equation to be dimensionally consistent
`p_dyn` must be non-dimensionalised by **`rho*u_0^2`**, not by `p_0` = 1013.25 hPa.
`PressureSolverAtm.h:98` states the wrong one. Verified three independent ways:

| check | predicted | measured |
|---|---|---|
| the code's `pgf` rebuilt from the written `p_dyn` | 3.558e-05 | 3.427e-05 (zonal mean vs 87E) |
| the code's Coriolis rebuilt from `force_nd` | -0.3446 | -0.3424 |
| **`pgf`/`cor` from the field under `rho u_0^2`** | **1.03e-04** | **1.00e-04 (the budget's own)** |

Under the `p_0` normalisation the third line would read **0.240**, and the budget would have to be
wrong. It is not; the label is.

**AND WHICH `rho` IS THE REFERENCE ONE — 77.06 Pa, NOT THE 43.7 THIS SECTION USED TO SAY**
(corrected 2026-09-06). All three checks above are RATIOS of non-dimensional quantities, so they
pin the FORM `rho*u_0^2` and say nothing about the density; the 43.7 was a mid-tropospheric value
(rho ~ 0.68 at the ~5.5 km jet core where it was measured). **The momentum equation settles it.**
`RHS_Atm_Turb.cpp:933-935` assembles `dpdr*exp_rm`, `dpdthe*inv_rm` and `dpdphi*inv_rmsinthe`
BARE — no `1/rho` — and the shipped Poisson source is `div(aux)` with no density in it either
(`ATM_ANELASTIC` adds the `dln(rho)/dr` terms and is default off). So the system is Boussinesq and
the density absorbed into `p_dyn` is a single REFERENCE constant, `r_air` = 1.2041, which is also
the fallback `rho_c` uses at `RHS_Atm_Turb.cpp:1044`. **One non-dim unit is
`r_air*u_0^2` = 1.2041 * 64 = 77.06 Pa.**

**THE VTK FACTOR IS NOW FIXED** (2026-09-06). All four `PressureDynamic` writers
(`Paraview_Atm.cpp`, panorama / radial / zonal / longal) used `p_0` and now use
`r_air*u_0^2/100`, i.e. **hPa, the same unit `PressureStatic` is dumped in**. The written field
was `p_0/(r_air*u_0^2)` = **1315x too large** — the previously recorded 2320x was that ratio taken
against the 43.7. A/B at ONE thread, `nm` = 4, pre-fix against post-fix binary: of the 74 arrays
in the zonal slice **73 are byte-identical and only `PressureDynamic` moves**, by a median
7.605355e-04 against a predicted 7.605468e-04 (the scatter is the ASCII output's 3 significant
digits); every budget CSV, both transfer files, `PlotData_Atm.xyz`, `convergence.csv` and the
streamfunction are byte-identical, and the iteration-0 slices are too because `p_dyn` is zero
there. The plotted values are now genuinely small — max \|`p_dyn`\| ~ 0.017 nd is **0.013 hPa =
1.3 Pa** — and that smallness IS the finding of this section, so hPa was kept rather than
switching to Pa to make the numbers look larger.

**AND IT LEAVES ONE INCONSISTENCY IN THE CODE, UNFIXED AND RECORDED.** `ATM_HYDRO_PGF`'s Euler
number uses the LOCAL density — `rho_c = r_humid.x[i][j][k]` at `RHS_Atm_Turb.cpp:1043` — where
the bare projection term beside it in the same `rhs_v` implies the constant `r_air`. The two
differ by `rho_local/r_air`: 1 at the surface, ~1.8 at 5 km, ~4 at 10 km. So on its own branch
the hydrostatic term is up to 4x too WEAK aloft relative to the convention the rest of the
equation uses. **Not touched here** — the knob is default 0 and every measurement recorded for it
was taken with the local density, so changing it would silently invalidate those arms. It needs
its own arm.

**CONSEQUENCE: THE TWO PRESSURE CLAMPS ARE THREE ORDERS SMALLER THAN THEIR COMMENTS SAY.**
`p_dyn_cap` = 2.0 is **154 Pa**, not 2000 hPa; `p_dyn_ceiling` = 3.0 is **231 Pa** (both
re-derived 2026-09-06 under the reference density; they read 87 and 131 while this file used
43.7). A geostrophically balanced mid-latitude pressure field in these units is `p_dyn` ~ **40** —
**13x above the ceiling**, so the conclusion is unchanged and its margin is smaller.
**⚠ "NEITHER BINDS TODAY" WAS FALSE FROM 2026-09-09 TO 2026-09-13 AND IS TRUE AGAIN —
CORRECTED 2026-09-12, RE-CORRECTED 2026-09-14.** The 0.017 quoted here, 176x below the ceiling, is
an `ATM_BUOY_CONSISTENT=0` number, which is the default once more. Under the 2026-09-09 flip
`max|p_dyn|` grew monotonically to the ceiling, first clipped at iteration **~400** of a
600-iteration from-scratch run, and truncated **4.8-7.6 %** of all cells thereafter, so every
pressure-amplitude measurement dated in that window was taken through it — see *And the 24 % was
measured through a CLAMP* below. On the reverted default it is a latent barrier again. But any repair that
gives this model a real thermal pressure field will hit them before it works, and re-sizing them
is part of that repair rather than a follow-up. *Sixth instrument-shaped defect in this tree,
after `Psi`'s constant density, `Q_Sensible`, `brunt_N2`'s terrain extrema, the "OLR" that was the
lid temperature, and `ATM_SR_DIAG`'s ground bucket.*

### The hydrostatic term is now written: `ATM_HYDRO_PGF`, default 0.0 and byte-identical off

**THE REPAIR NAMED ABOVE IS IN** (2026-09-02, `RHS_Atm_Turb.cpp`). A strength, not a flag:
`ATM_HYDRO_PGF=<s>` adds `-s*(100/(rho*u_0^2))*inv_rm*d(p_hyd)/dthe` to `rhs_v` and the matching
`inv_rmsinthe` term to `rhs_w`. **Off-branch verified BYTE-IDENTICAL over all 6 physics files at
1 thread**; the only file that differs is `RUN_CONFIG.txt`, by the new `[RUN CONFIG] dynamics
knobs` line (which also prints `POISSON_METRIC_FIX`, `RADIAL_SHAPIRO_STRENGTH`, `V_MASSBAL` and
`BUOY_CONSISTENT`, none of which any run was recording).

**IT CARRIES AN EULER NUMBER AND `p_dyn` DOES NOT, AND THAT IS THE WHOLE POINT OF THE SUBSECTION
ABOVE.** `p_dyn` is normalised by `rho*u_0^2` so its three `dpd*` lines need no coefficient;
`p_stat` is a real pressure in hPa, so this term needs `100/(rho u_0^2)` and gets it.

**HORIZONTAL ONLY, AND THE RADIAL OMISSION IS THE MEASURED PART, NOT AN OVERSIGHT.** In the
radial direction the hydrostatic gradient is gravity to within a per cent, and `rhs_u` does not
contain `-g` — the model is Boussinesq, so `rhs_u` carries only the RESIDUAL, as
`buoyancy*g*dt/u_0*(t - t_ref)`. Measured at 31S on the 87E section:

| z | `-(1/rho)dp/dz` | g | residual |
|---|---|---|---|
| 938 m | +9.7920 | 9.81 | **-0.018** |
| 5513 m | +9.7230 | 9.81 | **-0.087** |
| 9923 m | +9.6377 | 9.81 | **-0.172** |

In the model's own non-dimensional radial tendency (x `L/u_0^2` = 250.4) the full gradient is
**+2434.3** against `ubud_pgf` = 0.0823, `ubud_diff` = 0.00235 and `ubud_buoy` = 0.0000246 —
**29 586x the largest term in `rhs_u`**, which unbalanced would accelerate every cell upward by
**1.95 m/s per iteration** and peg the +-100 m/s clamp globally in ~50 iterations. The
normalisation does not save it either: dividing by `p_stat(1)` removes the horizontal offset, not
the vertical structure. **Adding it radially means adding `-g` with it, and their difference IS
the buoyancy term already there.** So the radial direction was the one place this model was
already doing the right thing. Do not "complete" the port with a third line.

**TWO FORMS, AND THE BAROCLINIC ONE IS THE DEFAULT WHEN THE KNOB IS ON.** `ATM_HYDRO_PGF_RAW=1`
differences `p_stat` as `ThermoAtm` builds it. That is the literal reading, and it is wrong at the
surface for a reason worth recording on its own: **`densities()` sets the sea-level pressure to
`p_sl = 1e-2*r_air*R_Air*T_surface`** — a CONSTANT-DENSITY sea-level pressure, correlating
**+1.0000** with surface temperature by construction and spanning **749..1046 hPa** against
Earth's ~980..1040. The default instead normalises every column at a common HEIGHT,
`p_hyd = p_0*p_stat(i)/p_stat(1)`, which leaves the BAROCLINIC part — the thermal wind. Level 1
rather than level 0 because `densities()` overwrites `p_stat.x[0]` with the value at
`i_topography`, and normalising a column at its own ground is the sigma-coordinate error (Tibet's
ground is at ~4 km: `p_hyd` at 5 km would be 0.88`p_0` against 0.51`p_0` over the neighbouring
ocean). Level 1 is never overwritten and holds the true barometric value in rock as in air.
**`p_hyd` is then an analytic function of (height, surface temperature) alone, so it is
horizontally smooth across every coastline and plateau edge and cannot produce the
sigma-coordinate pressure-gradient error at all.** The price is that it knows nothing about
topography: there is no mountain in this pressure field, only a temperature pattern.

**WHAT IT GIVES, READ OFF THE MODEL'S OWN FIELD BEFORE IT WAS RUN** (87E, 31S, dp/dy northward in
hPa/deg, and the zonal wind that gradient is in geostrophic balance with):

| z | 39 m | 938 | 2163 | 5513 | 9923 |
|---|---|---|---|---|---|
| raw `dp/dy` | 2.143 | 2.134 | 2.100 | 1.906 | 1.533 |
| **baroclinic** | **-0.000** | **0.208** | **0.438** | **0.816** | **0.937** |
| -> `u_g` | -0.00 | +2.27 | +5.41 | **+14.32** | **+26.88** |
| the model's own `w` | +0.62 | +2.51 | +7.29 | **+17.75** | **+6.60** |

**THE FLOW IS ALREADY CLOSE TO THERMAL-WIND BALANCE THROUGH THE LOWER AND MIDDLE TROPOSPHERE —
to ~20 % — AND NOTHING WAS HOLDING IT THERE.** That is the finding restated from the other side.
The exception is the top row: at 9.9 km the temperature calls for **26.9 m/s** and the model has
**6.6**, so this term builds the upper-tropospheric jet the 35-65 deg storm track needs.

**THREE ARMS, 600 -> 700 from `output_rsfull100/atm_restart_0Ma_600.bin`, `config_accept.xml`
defaults, 24 threads, all exit 0 with ZERO NaN** (`max|w|` 18.0-18.1, `max|u|` 0.022, i.e. the
CFL guard is nowhere near touched at FULL physical strength):

| iteration 700 | control | **`ATM_HYDRO_PGF=1.0`** | `+ _RAW=1` |
|---|---|---|---|
| v-eq `pgf` at the jet core | +2.85e-08 | **+1.989e-04** | +4.55e-04 |
| `pgf`/\|`coriolis`\| there | 0.0001 | **0.7502** | 1.7144 |
| **ageostrophic residual there** | **0.9999** | **0.2498** | 0.7144 |
| band median `pgf`/\|`cor`\| | 0.0000 | 2.209 | 4.378 |
| band median residual | 1.000 | 1.209 | 3.378 |
| **band p05 residual** | **0.997** | **0.079** | 0.615 |
| median \|`pgf`\| below 1 km | 3.04e-09 | **1.48e-05** | **3.43e-04** |
| jet, m/s | 17.7201 | **17.7201** | 17.7222 |
| Precip / r | 1014.9 / +0.458 | 1014.8 / +0.458 | 1014.9 / +0.458 |

**THE MODEL HAS GEOSTROPHICALLY BALANCED CELLS FOR THE FIRST TIME.** The p05 of the ageostrophic
residual goes **0.997 -> 0.079**: before, the MOST balanced cell in the extratropical free
troposphere was 99.7 % out of balance; now the balance closes to 8 %. At the jet core Coriolis is
75 % opposed where it was 0.01 % opposed.

**AND THE RAW BRANCH IS WORSE ON EVERY MEASURE, WHICH IS THE PREDICTION CONFIRMED.** Residual at
the core 0.714 against 0.250, band p05 0.615 against 0.079, and **23x the baroclinic term's
near-surface pressure gradient** — that last row is `p_sl ∝ T_surface` measured directly, a
barotropic surface gradient that should not exist. Use the default.

**WHAT IT DOES NOT DO, AND THIS IS THE LIMIT THAT MATTERS: THE VELOCITY DOES NOT MOVE.** The jet
is 17.7201 in both the control and the full-strength arm — identical to six figures — and every
precipitation number is identical to the printed digit. That is not a failure of the term, it is
the timescale recorded above: geostrophic adjustment takes `1/f`, which at 31 deg is **13 315 s =
66 500 iterations** at `dt` = 0.2 s. This ran 100, i.e. **0.15 % of one inertial time unit**, and
showing a circulation response would take ~155 hours of wall clock at the current step.
**So the term is verified CONNECTED, CORRECTLY SIZED and STABLE, and it is NOT yet verified to do
anything to the climate.** The obvious lever is `dt`, exactly as this file concluded for
`ATM_SFC_FLUX` — one hour of physical time is 17 973 iterations. **THAT LEVER HAS NOW BEEN TRIED
AND IT DOES NOT REACH: the next subsection measures the `dt` ceiling at ~4x on the model's own
precipitation, where `1/f` needs 16x and 16 600 iterations.**

**DEFAULT STAYS 0.0** for that reason and no other: nothing about it has been shown on a spun-up
field, and this tree flips defaults on measurements, not on arguments. **The attempt to reach the
spun-up measurement by raising `dt` failed, and failed in an instructive way — see the next
subsection before repeating it.**
### `dt` CANNOT BE RAISED FAR ENOUGH TO REACH THE ADJUSTMENT, AND THE LADDER THAT SAID IT COULD WAS JUDGED ON THE WRONG CRITERION

**THE ATTEMPT.** Geostrophic adjustment takes `1/f` = 13 315 s at 31 deg = **66 500 iterations** at
`dt_visc` = 1e-4, so `ATM_HYDRO_PGF`'s effect on the CIRCULATION is unreachable at the shipped
step. `dt_visc` was swept 2x, 4x, 8x, 16x, 60 iterations each from the iteration-600 checkpoint,
and **all four passed exit 0, zero NaN, and `max|u|` within 5 % of the control.** On that basis a
paired 1000-iteration run (`ATM_HYDRO_PGF` on / off, `dt_visc` = 16e-4 = 3.20 s/iter) was launched
and reached iteration 1600 clean.

**THE LADDER WAS WRONG, AND THE MODEL'S OWN PRIMARY DIAGNOSTIC SAYS SO.** Precipitation at
iteration 660, which nobody looked at until the long run had finished:

| `dt_visc` | s/iter | Precip mm/a | vs 1e-4 | pattern r | `max|w|` |
|---|---|---|---|---|---|
| **1e-4 (shipped)** | 0.20 | **1014.9** | — | +0.458 | 17.97 |
| 2e-4 | 0.40 | 1019.4 | +0.4 % | +0.454 | 18.27 |
| 4e-4 | 0.80 | 1048.4 | +3.3 % | +0.456 | 18.57 |
| 8e-4 | 1.60 | 1127.3 | **+11 %** | +0.454 | 19.17 |
| **16e-4** | 3.20 | **1598.1** | **+57 %** | +0.422 | 20.35 |

And at iteration 1600 the 16e-4 pair reports **8733 mm/a — 793 % of NASA** — with `r` degraded
0.458 -> 0.263 and `max|w|` **90.2 m/s** in the hydrostatic arm against a +-100 clamp. **The runs
never NaN'd and were never valid.**

**SO THE USABLE CEILING IS ~4x, NOT 16x**, and that does not help: `1/f` is 16 600 iterations at
`dt` = 4e-4, ~46 hours of wall clock, and at 4x the per-iteration filters are already 4x weaker per
unit physical time. **"Raise `dt` and run to adjustment" is not reachable in this model.**

*This is the tree's own recorded trap, and it was walked into with the warning in the file.*
CLAUDE.md already says **"Check `Precip mean` against the NASA line before calling any moisture
change an improvement"**, recorded as the sixth occurrence of "the answer was in output nobody
opened". A `dt` change is not a moisture change, which is exactly why the rule was not applied —
and `dt` multiplies every rate in the microphysics. **Exit 0 and no NaN is not a stability
criterion in this tree.** Seventh occurrence.

**TWO CLAIMS MADE FROM THAT RUN ARE RETRACTED.** An interim reading at iteration 660 reported
`Psi(ground)` **-14.9 %** with its growth arrested. Neither survives: by iteration 1200 the sign
reverses and at 1600 the hydrostatic arm is **+22.6 %** ABOVE the control (4.734e+11 against
3.863e+11), and the run it came from is invalid anyway. **`ATM_HYDRO_PGF`'s effect on
`Psi(ground)` is UNMEASURED.**

**AND THE ONE THING THE INVALID RUN SUGGESTED IS TRUE FOR A REASON THAT NEEDS NO RUN AT ALL.**
In the hydrostatic arm `vbar` at the jet core did not settle toward balance — it crossed zero near
iteration 1100 and ran away the other way, -0.21 -> -0.20 -> **+3.40**, while the control ran away
negatively, -0.21 -> **-3.46**. That is what the structure requires: **`p_stat` is DIAGNOSED from
the temperature** — `densities()` builds it as an analytic barometric function of layer height and
`t.x[0]` — **and it does not respond to the flow's mass convergence at all.** So a prescribed
hydrostatic pressure gradient is a FORCING, not an adjustment mechanism: there is no restoring
feedback, and `v` integrates whatever residual imbalance is left rather than settling into
geostrophy. Real adjustment needs the pressure to answer the flow, i.e. a prognostic surface
pressure or a mass-continuity equation, and this model's only flow-responsive pressure is `p_dyn`
— which the section above measures at four to five orders too weak.

**WHAT THAT MEANS FOR THE KNOB.** `ATM_HYDRO_PGF` can hold the model NEAR thermal-wind balance
where the temperature field is right; it cannot drive the model TOWARD it. The measurements that
stand are the ones taken at the shipped `dt` in the subsection above — connected, correctly sized,
stable, byte-identical off, and the first geostrophically balanced cells this model has had. The
circulation response remains unmeasured, and the obstacle is no longer "run it longer": it is that
this model has no pressure that answers to the flow.
### The balanced initial state DOES give this model a mid-latitude jet — and the precipitation cannot feel it, for a reason that retires the whole class of experiment

**`ATM_TW_BALANCE=1.0` AGAINST A CLEAN CONTROL, 600 ITERATIONS FROM SCRATCH EACH, `config_accept.xml`
DEFAULTS, MOIST PHYSICS FROM ITERATION 0, 24 THREADS, ONE BINARY, ~61 MIN PER ARM** (2026-09-03,
`output_twctl` / `output_tw10`; both exit 0 with **zero NaN**; the two `[RUN CONFIG]` banners differ
in `TW_BALANCE` and nothing else — `HYDRO_PGF=0` in BOTH, so this is the initial state alone).

From scratch is mandatory rather than preferred: `load_state()` overwrites everything the init path
produces, so a restart arm cannot exercise this knob at all — and the byte-identical check that
cleared it was a restart, i.e. it could only ever have verified the OFF branch.

**THE CONTROL IS ALSO THE FROM-SCRATCH OFF-BRANCH CHECK, AND IT REPRODUCES `output_rsfull100` TO
EVERY RECORDED DIGIT** — zonal-mean jet above 3 km **26.4877 / 22.5733 / 20.4221 / 18.3027** at
iterations 20 / 160 / 320 / 600 against the recorded 26.488 / 22.573 / 20.422 / 18.303, core at
5513 m. That binary has since gained `ATM_TW_BALANCE`, `ATM_EVAP_SPREAD`, the pressure-clamp
instrument and the re-sized clamps; none of them touches the default branch.

**THE KNOB DOES EXACTLY WHAT IT WAS WRITTEN TO DO.** At initialisation: 64 619 columns, **largest
shear added 242.45 m/s**, capped at the 80 m/s ceiling in 6798 cells. Zonal-mean jet above 3 km:

| iteration | 20 | 200 | 400 | **600** | core at 600 | latitude |
|---|---|---|---|---|---|---|
| **control** | 26.488 | 21.919 | 19.651 | **18.303** | 5513 m | **31S** |
| **`TW_BALANCE=1.0`** | 45.261 | 37.130 | 33.428 | **31.232** | 5513 m | **65S** |

**A 71 % STRONGER JET, AND IT IS IN THE MID-LATITUDES WHERE THE CONTROL HAS NOTHING.** The control's
zonal-mean maximum sits at 30-31S for the whole run; this one sits at 64-65S from iteration 20
onward. That is a storm-track jet, in the band the model is 6x too dry in.

**AND THE DECAY IS THE SAME FRACTION, WHICH IS THE THIRD CONFIRMATION THAT THE FILTER IS LINEAR.**
-30.9 % for the control against **-31.0 %** for the balanced arm over the same 600 iterations, and
`dw_radial` in the 20-70 deg band above 3 km is 2.09e-03 against **4.38e-03**, 2.1x — tracking the
amplitude, as a linear damping must. The balanced state is not held by anything: with `HYDRO_PGF=0`
there is no pressure gradient to balance it, so it is a larger initial condition being eroded at the
same rate, exactly as the strength sweep predicted.

**THE EDDIES DO RESPOND. THE PRECIPITATION DOES NOT.** Band-median eddy momentum flux convergence
`wbud_advh` goes 6.5e-08 -> **2.15e-07, 3.3x** — still 20x below Coriolis, but plainly alive. Then,
from the two runs' own written fields at full precision (not the 1-decimal print):

| cos-lat mean, mm/a | control | `TW_BALANCE=1.0` | change | NASA |
|---|---|---|---|---|
| 0-15 | 3436.381 | 3440.865 | +0.131 % | 1487.0 |
| 15-35 | 273.961 | 273.142 | -0.299 % | 761.4 |
| **35-65** | **156.628** | **156.649** | **+0.013 %** | **981.1** |
| 65-90 | 7.481 | 7.474 | -0.088 % | 364.2 |
| precipitable water | — | — | **+0.000 % in every band** *(frozen value; live: within 0.1 % in every band, re-checked 2026-09-22)* | |
| surface temperature | — | — | **within 0.015 %** | |

**156.6 FOR THE FOURTH TIME, AND IT IS NOT A PRINT-PRECISION ARTEFACT** — 0.013 % is measured off the
fields. The Shapiro sweep got 156.6 at two filter strengths; this gets 156.6 with the jet 71 %
stronger AND relocated 34 degrees poleward into the band itself.

**THE REASON IS ARITHMETIC, IT WAS AVAILABLE WITHOUT RUNNING ANYTHING, AND IT APPLIES TO EVERY
DYNAMICAL ARM IN THIS FILE.** 600 iterations is **120.2 s** of physical time. The 35-65 deg band's
median \|`vbar`\| above 500 m is **0.33 m/s**, so a parcel moves **36 metres — 0.03 % of a 1-degree
cell.** One cell meridionally is **1.85 MILLION iterations**; even the 31 m/s jet needs **18 500**
to move air one cell zonally. **Precipitation here is a local column response to a thermodynamic
state that transport cannot have touched** — which the table above measures directly: precipitable
water identical to six figures in every band, temperature to 0.015 %, and the precipitation moving
by about as much as the local moisture did and no more.

**SO THE FOUR "THE JET BUYS NOTHING" ARMS ARE ONE MEASUREMENT, AND IT IS OF THE ADVECTIVE
DISPLACEMENT, NOT OF THE EDDIES.** *"The eddies are STARVED, not damped"* stands where it was
measured — on `wbud_advh` against `wbud_cor` in the momentum budget — and **must not be read off the
precipitation bands, which cannot respond to either.** Likewise *"do not expect a filter setting to
fix the 35-65 degree band"* generalises: **do not expect ANY dynamical change to move ANY
precipitation band in a run this tree can afford.** A circulation experiment scored on precipitation
is scoring nothing, whatever the size of the circulation change.

**WHAT IS AND IS NOT SETTLED.** Settled: the balanced initial state is written, stable at full
strength, byte-identical off, from-scratch verified, and it is the only thing in this tree that has
ever put a jet in the mid-latitudes. Not settled: whether that jet does anything to the climate,
because no run of this length can show it. The lever is the same one the `dt` subsection above
failed to reach — physical integration length — and the honest next instrument is a
circulation-side score (eddy heat/momentum flux, `Psi`, the jet itself) rather than another
precipitation table. `Psi(ground)` is -0.4 % between the arms, as it must be: `ATM_TW_BALANCE_V` is
off, so only the ZONAL wind was touched and `Psi` is meridional.

### What this does and does not say

It IS: the meridional pressure gradient measured against Coriolis on a spun-up default-
configuration field; the mechanism read off the source; the leading candidate repair swept and
retired; the pressure's normalisation corrected; and the first of the three repairs written and
measured (the subsection above). **It is NOT yet a repair of the CLIMATE**: `ATM_HYDRO_PGF` is
verified connected, correctly sized, stable at full strength and byte-identical off, and it moves
no velocity on any run this tree can afford. **ALL THREE ROUTES HAVE NOW BEEN WRITTEN AND
MEASURED, AND NOT ONE MOVES A PRECIPITATION BAND.** `ATM_HYDRO_PGF` (force side, jet-core
ageostrophic residual 0.9999 -> 0.2498); `ATM_BUOY_CONSISTENT` (the buoyancy's missing factor of
5.0e5, reaching momentum through the model's own elliptic pressure, band p05 residual 0.996 ->
0.437 at 100 iterations and 0.336 at 600 — and it did NOT turn out to be unstable, as this file
expected, *though it did turn out to accelerate the radial velocity 390x past what continuity
allows, which is why it was default ON for five days and is off again*); and `ATM_TW_BALANCE`,
the balanced initial state in the manner of ATHAD's `initBalancedState`, which is the only one that moves a VELOCITY — a 71 % stronger jet, relocated
into the storm-track band — and moves the 35-65 deg precipitation by **0.013 %**. The subsection
above says why, and the reason is not a property of any of the three.
And one more caveat with teeth: **one iteration is 0.2 s, so 1/f at 31 deg is 13 315 s = 66 500
iterations.** The longest run in this tree is 1000. Nothing here has been integrated for 2 % of an
inertial time unit — which does NOT excuse the missing balance (a projection pressure is
diagnostic and re-solved every step, so it does not need an inertial period to appear), but does
mean no arm in this file can be read as an adjusted state.

## The ocean has the atmosphere's defect one model over, and `HYD_PHYDRO_SALT` repairs the field the missing force would need

**`RHS_Hyd_Turb.cpp:722` HAS BEEN SAYING THIS IN A COMMENT ALL ALONG**: *"a real baroclinic ocean
needs the horizontal grad(p_hydro) in rhs_v/rhs_w, not just this term."* The ocean's only route
from temperature or salinity into momentum is `buoy_nd` in `rhs_u` — RADIAL only, and the same
comment records it as carrying "the spurious dt of the pre-`5f71571` convention (~1e-7 too small),
so buoyancy is effectively OFF and the ocean is dynamically barotropic (wind + Coriolis only)".
**That is `ATM_HYDRO_PGF`'s finding in the other model**: no horizontal pressure gradient in the
horizontal momentum equations, and the one vertical surrogate inert.

**AND THE FIELD THAT FORCE WOULD BE BUILT FROM DOES NOT KNOW ABOUT SALT.** `p_hydro` integrates
`r_water` — thermal expansion and compressibility — while `r_salt_water`, computed three lines
below in the same loop, is the full Gill approximation in temperature, SALINITY and depth.
`HYD_PHYDRO_SALT=<0|1>` (**default 0 = shipped**, first environment knob in the hydrosphere)
integrates the latter instead, with a plausibility floor and an unconditional one-line print.

**FOUR ARMS. THE TWO THAT MATTER ARE AT ONE THREAD, BECAUSE THIS MODEL IS NOT BIT-REPRODUCIBLE
UNDER OpenMP** (`project_hydro_nondeterminism`: a race survives in the momentum path). A
multi-threaded pair cannot tell "the knob changed nothing" from "the threads did".

| arm | binary | threads | nm |
|---|---|---|---|
| `qb0` | `hyd_base`, HEAD, knob absent | 1 | 20 |
| `qn0` | new binary, knob unset | 1 | 20 |
| `qn1` | new binary, `HYD_PHYDRO_SALT=1` | 1 | 20 |
| `ps0` / `ps1` | new binary, off / on | 24 | 300 |

All four exit 0 with **zero NaN**, on the current default atmosphere's own surface forcing
(`output_twctl/0Ma_smooth_Transfer_Atm_600.vwtp`, yesterday's from-scratch control).

**OFF-BRANCH: BYTE-IDENTICAL OVER ALL 19 WRITTEN FILES**, `qb0` against `qn0` — every VTK slice,
the panorama `.vts`, both SST transfer files, `PlotData_Hyd.xyz`, all four budget CSVs, and the
**364 MB restart binary** (`md5 f8de6005...` both). Not one byte.

**AND THE KNOB IS DYNAMICALLY INERT, MEASURED RATHER THAN READ OFF THE SOURCE.** `qn1` against
`qn0` at one thread: **16 of the 17 restart arrays are BIT-IDENTICAL — `t`, `u`, `v`, `w`, `c`,
their `n` copies, `p_dyn`, `tke`, `dis`, `nue` all differ by exactly 0.0** — and only `p_hydro`
moves, by 2.30 % rms. That is the dependency graph confirmed: `p_hydro` and `r_water` reach only
`PresGradForce` and `CentrifugalForce`, which are diagnostics **nothing in `rhs_u`/`rhs_v`/`rhs_w`
reads**, plus the restart and the VTK writers. `r_salt_water` is not touched at all — its depth
term is `p_km = d_i*step_km`, GEOMETRIC depth, not `p_hydro`.

**So this knob cannot change the ocean today, and that is the point of it rather than a
disappointment**: it repairs the field, and the force that would consume it does not exist yet.

**THE MAGNITUDE, ON THE 300-ITERATION 24-THREAD PAIR** (grid 41x181x361, and note the ocean is in
SHALLOW mode: `p_hydro` maxes at 20.6 bar, a ~200 m column). Cos-lat mean `p_hydro`
**10.9125 -> 11.1651 bar**; over fluid cells the rms difference is **2.29 %**, max 0.60 bar. Every
other field in the restart moves 1e-4 to 1e-9 relative — the documented non-determinism, worst in
the velocity path exactly where that memory says the surviving race is.

**BUT THE MEAN IS NOT THE QUANTITY. A CONSTANT OFFSET IS INVISIBLE TO A GRADIENT, AND THE GRADIENT
IS THE FORCE.** Median \|(1/rho) dp/dy\| over the extratropical fluid interior:

| | median \|(1/rho)dp/dy\| | \|pgf\|/\|f w\| median | rms change |
|---|---|---|---|
| **all fluid cells** shipped | 5.33e-08 | 0.126 | — |
| all fluid cells, salt-aware | **8.42e-07** | **2.105** | 2.0 % of the shipped rms |
| **salty columns only** shipped | 5.71e-08 | 0.157 | — |
| salty columns, salt-aware | **6.27e-07** | **1.619** | 3.3 % of the shipped rms |

**AN ORDER OF MAGNITUDE, NOT A CORRECTION — AND IT IS NOT THE SALINITY BUG.** Restricting to
columns carrying no fresh cell at any level above (63.8 % of the scored ocean) it is still
**11.0x**. The rms change is only 2-3 % because the rms is set by a few coastal cells where both
branches are large; the TYPICAL cell is where the shipped field has essentially no horizontal
structure at all.

**AND THE CHANGE'S OWN RATIONALE IS HALF WRONG: IT IS NOT MAINLY THE SALT.** The knob's comment
argues from `beta_p` ~ 0.8 kg/m3 per psu against `alfa_t_p` ~ 0.2 per degC. Rebuilding the column
integral from the Gill equation with one variable frozen at its global fluid mean at a time
(post-processing of `ps0`'s own restart, no re-run), median \|dp/dy\| in salty columns:

| | thermal only (S = S_bar) | haline only (T = T_bar) | both | neither |
|---|---|---|---|---|
| median \|dp/dy\| | **6.83e-07** | 3.71e-07 | 6.20e-07 | **0.0** |
| lateral sigma(rho) | 2.22 | 9.92 | 8.68 kg/m3 | 0.00 |

**The THERMAL half is the larger one**, the two partly oppose (both < thermal alone), and the
`neither` row returning exactly 0.0 is the pipeline's own control. **The reason is that shipped
`r_water` has no absolute temperature in it either**: it is anchored at
`r_water[im-1] = r_0_water`, a GLOBAL CONSTANT, and propagated downward by *increments* —
`beta_water*(T_i - T_{i+1})` between adjacent LEVELS, plus compressibility. A density built from
vertical differences of a constant carries no lateral structure whatever the temperature does. So
the shipped `p_hydro` is **barotropic by construction**, and what the knob restores is the whole
equation of state, of which salinity is the smaller half.

**AND THE PLAUSIBILITY FLOOR IS CATCHING 12.35 % OF THE OCEAN, NOT THE ~3 % ITS COMMENT CLAIMS.**
Measured on `ps0`'s own field: **11.62 % of fluid cells are below 5 psu and 28.75 % below 30 psu**,
the floor rejects **12.35 %** (the model's own print says 214 661 per call, against 222 850
reconstructed — 3.7 % apart, which is the reconstruction's flat-depth approximation), and the
rejected cells have median salinity **0.028 psu** and span **every level, i = 0 to 40** — not the
coast-surface artefact the recorded bug describes. `project_hydro_salinity_ic`'s "coast-adjacent
water cells still 0" is a much larger defect than that phrase suggests, and it is now the largest
single obstacle to using this field.
**⚠ FOUND AND FIXED 2026-09-08, AND THE ATTRIBUTION IN THE SENTENCE ABOVE WAS WRONG.** It is not
the coast-adjacent artefact: it is the SSS file's -32767 missing-data sentinel, which the `Ma` = 0
branch of `initSalinity` copied straight in. `HYD_SSS_FILL` (default on) takes this floor from
**269 637 to 19 607 rejected cells per call, -93 %**, and the ocean's mean salinity from 28.6 to
34.5 psu. See *The ~12 % of spuriously fresh ocean was the SSS file's missing-data sentinel* below.
The coast-adjacent artefact is real and is what remains — 0.44 % of fluid cells, two orders
smaller than the defect it was credited with.

**TWO LIMITS OF THE FLOOR, BOTH MEASURED RATHER THAN ARGUED.** It is a fixed 1005 kg/m3 threshold,
and `C_p` alone reaches 1019 at 4 km, so on a deep grid it would stop catching fresh cells
entirely; it works here only because the column is 200 m. And falling back to `r_water` at a
rejected cell puts a density DISCONTINUITY next to its salty neighbour, which manufactures exactly
the horizontal gradient this field is being repaired to provide — which is why the all-cells 15.8x
must be read as the salty-column **11.0x** plus contamination, and why the salinity IC is a
prerequisite rather than a follow-up.

**WHAT THIS IS AND IS NOT.** It IS: the field a horizontal baroclinic PGF would be built from,
repaired, verified inert, and measured at an order of magnitude on the quantity that force would
use. It is **NOT a change to the ocean's circulation and cannot be one** — `p_hydro` and `r_water`
reach only `PresGradForce` and `CentrifugalForce`, which are diagnostics nothing reads, plus the
restart and the VTK. **The force itself is still unwritten.** Default stays 0 for the same reason
`ATM_HYDRO_PGF`'s does: nothing about it has been shown on a circulation, and this tree flips
defaults on measurements.

### The strength sweep says run it at 1.0, and the reason is that the model is exactly linear in it

**SWEPT AT THE USER'S INSTRUCTION BECAUSE THE TERM RUNS ~5x CORIOLIS AT STRENGTH 1.0**
(2026-09-04). Five arms, `HYD_PHYDRO_SALT=1` throughout, **1 thread** so the off-branch noise is
exactly zero and a strength of 0.1 is still measurable, `nm` = 20 = **1.67 s** of physical time.
All five exit 0 with **zero NaN**. 932 602 clean cells (salty, coast-free, 15-70 deg).

| strength | surviving (median) | rms dv / rms v | max\|u\| nd | max\|w\| nd |
|---|---|---|---|---|
| 0.0 | — | 0 | 6.7679e-02 | 6.7929e-01 |
| 0.1 | **64.8 %** | 6.408e-05 | 6.7678e-02 | 6.7929e-01 |
| 0.2 | **64.8 %** | 1.282e-04 | 6.7678e-02 | 6.7929e-01 |
| 0.5 | **64.8 %** | 3.204e-04 | 6.7677e-02 | 6.7929e-01 |
| 1.0 | **64.8 %** | 6.408e-04 | 6.7676e-02 | 6.7929e-01 |

**THE RESPONSE IS EXACTLY LINEAR AND THE STABILITY IS IDENTICAL AT EVERY STRENGTH.** `rms dv` goes
1x, 2x, 5x, 10x with the strength to four figures; the surviving fraction is the same 64.8 % at all
four; the Pearson, Spearman and least-squares slope against the applied force are **identical** at
0.1 and at 1.0; and `max|u|` and `max|w|` agree with the strength-0 control to four and five
figures. **There is no threshold, no nonlinearity and no instability anywhere below 1.0, so
reducing the strength buys nothing except a proportionally smaller effect.** Run it at 1.0.

**AND THE "5x CORIOLIS" IS NOT A NUMERICAL HAZARD, IT IS A STATEMENT ABOUT THE CURRENTS.** The
geostrophic zonal current implied by the model's OWN `p_hydro` is **0.0069 m/s** against an actual
**0.0041 m/s** (medians, same cells) -- the density field asks for currents **2.4x** stronger than
the model has. That is the atmosphere's "+28 m/s implied against +4.6 m/s actual" in the ocean, and
scaling a DERIVED force down to make `|pgf|/|cor|` = 1 would be fitting the force to a flow that is
wrong. The excess is the flow's, not the term's.

**THE BALANCE ITSELF IS NOT REACHABLE, AND THE ARITHMETIC IS THE SAME WALL AS EVERYWHERE ELSE IN
THIS FILE.** At strength 1.0 the zonal current closes **0.00175 %** of its 1.25e-02 m/s geostrophic
gap in 1.67 s; extrapolated linearly that is **26.5 hours = 1.14e+06 iterations**, against `1/f` at
30 deg of 1.37e+04 s = **1.65e+05 iterations** -- the same order, within a factor of 7, which is
what says the term is adjusting at the rate a geostrophic adjustment should. **A "does the current
move toward `w_g`" test returns -0.025 at every strength, and that is the WRONG TEST at
t << 1/f**: the immediate response to a suddenly-applied MERIDIONAL force is meridional, and the
zonal response only appears after Coriolis has turned it, i.e. after `1/f`. Do not read that -0.025
as the term failing.

### The force is now written: `HYD_BAROCLINIC_PGF`, default 0.0, and unlike the atmosphere's it MOVES THE VELOCITY

**`HYD_BAROCLINIC_PGF=<strength>`** adds `-(1e5*L_hyd/(rho_0_water*u_0^2*R_Earth)) * d(p_hydro)/dthe`
to `rhs_v` and the matching `1/sin(theta)` term to `rhs_w` (`RHS_Hyd_Turb.cpp`). Horizontal only,
for the reason `ATM_HYDRO_PGF` is: radially the hydrostatic gradient IS gravity, and `rhs_u` carries
no `-g`. **Off-branch verified BYTE-IDENTICAL through two binary generations** — `output_r0`'s
restart has the same md5 as `output_qn0`'s, which has the same md5 as `hyd_base`'s.

**AND THE OCEAN IS MISSING THE HORIZONTAL METRIC NORMALISATION THE ATMOSPHERE HAS.** This was found
while sizing the term and it is larger than the term. The horizontal derivatives are scaled by
`inv_rm` with `rm = rad.z[i]`, and the ocean's `rad.z` runs **1.000 to 2.000** (`StretchedCoordinates`
from `r0` = 1.0 over a length `(im-1)*dr` = 1.0), so the implied metric radius is
`rm*L_hyd` = **200 to 400 m**. In the atmosphere the same expression carries `rmet` ~ 397.5, and
397.5 * `L_atm` = 397.5 * 16 024 m = **6.370e6 m — the Earth's radius, exactly.**

Measured rather than argued, from `output_ps0`'s iteration-300 field: the code's median
\|horizontal advection\|/\|Coriolis\| is **18 972x** the same ratio formed physically, against a
predicted `R_Earth/(rm*L_hyd)` of 31 850..15 925 over `rm` in [1,2] — the measurement sits inside
the band. **So the ocean's horizontal advection, diffusion and `p_dyn` gradient are all ~2e4 too
large relative to Coriolis**, which is the one horizontal term that needs no metric (it is
`2*omega*L_hyd/u_0*cos(theta)*w`, a proper inverse Rossby number) and is therefore the one that is
right.

**THIS TERM THEREFORE USES `R_Earth`, NOT `inv_rm`, AND DELIBERATELY DOES NOT MATCH ITS NEIGHBOURS.**
The rule in this tree is to match the existing term's structure and supply only the Euler number,
and it is set aside here for a specific reason: the entire purpose of this force is to balance
CORIOLIS — that balance is what geostrophy and thermal wind ARE — and written with `inv_rm` it
would be ~2e4 times the force it exists to oppose, so the balance could never form. Correctly
sized against Coriolis and wrongly sized against terms that are themselves wrong is the better of
two bad options. **`rad.z` was NOT touched**: fixing it moves advection, diffusion, the Poisson
operator and the projection together, and is a far larger change than this one.

**NO NORMALISATION VARIANT IS NEEDED, WHICH THE ATMOSPHERE COULD NOT SAY.** `ATM_HYDRO_PGF` needed
`_RAW` versus a common-height renormalisation because `densities()` makes `p_sl` proportional to
surface temperature. Here `p_hydro[im-1] = p_0/1000`, the SAME CONSTANT in every column, so the raw
field has zero horizontal gradient at the surface and carries only the baroclinic part beneath it.
And the ocean grid is a z-coordinate — level `i` is the same depth in every column — so differencing
at constant `i` is differencing at constant depth and the sigma-coordinate error cannot arise. The
one hazard is LAND, where `ThermoHyd` sets `p_hydro` = 0; one-sided differences at a land face,
exactly as `Forces()` already does for `PresGradForce`.

**THE TERM IS CORRECTLY SIZED AGAINST CORIOLIS ON THE SHIPPED FIELD AND FIVE TIMES TOO LARGE ON THE
SALT-AWARE ONE**, median over the fluid interior at iteration 300:

| meridional term, nondim `dv*/dt*` | median | p90 | vs Coriolis |
|---|---|---|---|
| `Coriolis_the` | 3.63e-04 | 5.03e-03 | 1.00 |
| **`centrifugal_the`** | **2.19e-09** | 2.91e-09 | **6.0e-06** |
| `bcl_the`, shipped `p_hydro` | 1.91e-04 | 1.58e-03 | **0.53** |
| `bcl_the`, salt-aware `p_hydro` | 2.89e-03 | 9.61e-02 | **7.96** (5.13 on salty columns) |

**`centrifugal_the` CANNOT COLLIDE WITH ANYTHING**: it is six orders below Coriolis, because it
carries `(dt/u_0)^2` = 1.7e-07 — a THIRD non-dimensionalisation, neither `L_hyd/u_0^2` nor anything
else, which its own comment flags as the open model-wide body-force unit question. And the
temptation to think the new PGF now absorbs it — its comment says the centrifugal force is
"absorbed into the geopotential" on the real planet, i.e. balanced by a meridional pressure
gradient — is wrong: `p_hydro` is a hydrostatic integral under a UNIFORM surface pressure and
carries no oblateness or sea-surface tilt, so the artefact stays exactly as unopposed as before.

**AND IT SURVIVES THE PROJECTION, WHICH IS THE RESULT THAT SEPARATES THIS FROM THE ATMOSPHERE.**
The term is left inside `aux_v`/`aux_w` so the pressure solve removes only its DIVERGENT part. The
note further down records that `f x u_bt` was not injected as a force because it is curl-free and
the projection deletes it; a baroclinic gradient's curl is the thermal wind, so its solenoidal part
should survive. Measured, three arms at 1 thread, `nm` = 20, all exit 0 with **zero NaN**, over
1 029 132 clean cells (both meridional neighbours fluid, no fresh cell anywhere in the column,
10-70 deg):

| arm | median \|dv\| predicted unopposed | median \|dv\| measured | **surviving** | Spearman |
|---|---|---|---|---|
| **`r1` shipped `p_hydro`** | 1.87e-07 | 7.74e-09 | **4.2 %** | 0.18 |
| **`r2` salt-aware `p_hydro`** | 4.43e-06 | 2.69e-06 | **60.7 %** | 0.35 |

**THE SURVIVAL FIGURE DEPENDS ON THE STATISTIC AND THE MEDIAN ONE OVERSTATES IT** (corrected
2026-09-04, same arms). By medians the salt-aware field keeps **60.7 %** of the unopposed velocity
change; by least squares over the same cells the slope is **0.043**, and the rank correlation
between the applied force and the velocity response is **+0.33**. Both are right and they say
different things: the TYPICAL cell keeps most of the force, while the cells carrying the LARGEST
gradients keep almost none — which is what a projection does, since the strongest gradients are the
most divergent. **Quote the pair, not the 61 %.** `f293f4d`'s message says 60.7 % without the
least-squares number beside it.

**THE SALT-AWARE FIELD IS STILL WHAT MAKES IT SURVIVE — 61 % against 4 % by the same median measure** — which is the code comment's
own prediction with a number on it: the salt-blind `p_hydro` is nearly curl-free and the projection
eats it, the baroclinic one is not and it does not. **`HYD_PHYDRO_SALT` and `HYD_BAROCLINIC_PGF` are
a PAIR**, and the first is close to useless without the second and measurably weaker alone.

**THE VELOCITY MOVES IN TWENTY ITERATIONS**, which `ATM_HYDRO_PGF` never managed on any run: rms
relative change against the off arm, `u` **4.3e-03**, `v` 8.6e-04, `w` 1.3e-04 for `r2`, and
1.6e-05 / 1.7e-06 / 6.5e-07 for `r1`. The radial component moves most, as a horizontal force
driving convergence through continuity should. **The reason the ocean can show this and the
atmosphere cannot is structural**: the atmosphere's time loop never applies `v <- v - grad(p)` at
all, while `PressureSolverHyd::project_velocity` does, so the ocean actually has a working
velocity-pressure coupling to deliver the force through.

**WHAT IS NOT SHOWN, AND THE TIMESCALE IS NOW PRINTED BY EVERY RUN.** The new `[SCALES]` banner
reports `L_hyd/u_0` = 833.3 s and **one iteration = 0.0833 s**, so `nm` = 20 is **1.67 seconds** and
the 300-iteration pair is 25 seconds. Geostrophic adjustment takes `1/f` ~ 2.7e4 s at 30 deg =
**324 000 iterations**. So this is first light — connected, correctly sized against Coriolis,
stable, byte-identical off, and surviving the projection — and it is **not** a circulation result.
**Default stays 0.0**, and the strength should be swept below 1.0 before it is run at full: at 1.0
on the salt-aware field it is ~5x the Coriolis force it is meant to balance.

### The ocean's horizontal metric is a 2e4 error, the fix is written, AND THE MODEL CANNOT TAKE IT — the obstacle is the pressure solver, not the metric

**`HYD_METRIC_RADIUS=<km>`, default 0 = OFF**, ported from the atmosphere's `ATM_METRIC_RADIUS`
(2026-07-28), which fixed the identical defect there. **Off-branch verified BYTE-IDENTICAL across
ten call sites** — `output_m0`'s restart has the same md5 as `output_r0`, `output_qn0` and
`hyd_base`'s, i.e. through three binary generations.

**THE DEFECT.** `RungeKutta_Hyd_Turb` sets `geo.rm = rad.z[i]` and `inv_rm = 1/rm`, and the RHS uses
that as the PLANETARY radius in `v/r d/dthe`, `1/(r sinthe) d/dphi` and every Laplacian. `rad.z`
runs **1.000 to 2.000** and one `rad.z` unit is `L_hyd` = 200 m, so the implied metric radius is
**200 to 400 m**. Measured from `output_ps0`'s iteration-300 field: the code's median
\|horizontal advection\|/\|Coriolis\| is **18 972x** the same ratio formed physically, against a
predicted `R_Earth/(rm*L_hyd)` of 31 850..15 925 -- inside the band. **So the ocean's horizontal
advection, diffusion and `p_dyn` gradient are all ~2e4 too large relative to Coriolis**, the one
horizontal term that needs no metric and is therefore right.

**THE ATMOSPHERE'S `rad.z` RUNS 1.0 TO 2.0 TOO — an earlier version of this file said it "carries
`rmet` ~ 397.5" and that was wrong about the MECHANISM.** What the atmosphere has is a SEPARATE
`m_metric_r0` that gives only the 1/r factors the planetary radius while leaving `rad.z` alone. The
substance held (its horizontal metric radius IS the Earth's); the ocean was missing a mechanism,
not a coordinate value. **The restraint is the whole design and it is not optional**: `rad.z` is
also the stretched RADIAL coordinate `exp_rm = 1/(rm+1)` is built on, the thing
`(rad.z[i+1]-rad.z[i])*L_hyd` turns into a layer thickness, and the thing `TurbulenceHyd` turns
into a WALL DISTANCE. Moving `rad.z` to 31 850 would divide every radial derivative by 2e4 and put
the wall 6370 km from the seafloor.

**TEN SITES, AND FINDING THEM ALL MATTERED MORE THAN ANY ONE EDIT**: the RHS `geo`, **four** in
`PressureSolverHyd` (the `geo` build, the operator sweep, the source, the gradient correction — the
first attempt patched one of the four), three in `TurbulenceHyd`, and the residuum monitor. A
partial fix is worse than none: **the Poisson operator and the RHS must see the same metric, or the
projection stops being the adjoint of the divergence it solves for.** Left alone deliberately:
`ThermoHyd`'s `Forces()` and `EkmanPumping`, output-only diagnostics already on a different
metres-based convention.

**AND SWITCHING IT ON KILLS THE MODEL IN ONE ITERATION.** `HYD_METRIC_RADIUS=6370`, 1 thread:
`*** NaN/Inf DETECTED *** stage=post-RK4 iter=1 field=u`. `project_barotropic` is bit-identical
between the arms (`max|Psi|=44948654.487430`), so the divergence starts after it.

**IT IS NOT A CFL FAILURE AND IT IS NOT A BUG, AND THE SWEEP IS WHAT SAYS SO.** Both horizontal CFL
numbers IMPROVE as the radius grows — advection and diffusion each fall like 1/r — and a bug would
fail identically at every radius. Instead the failure is GRADED, `nm` = 5, 1 thread:

| radius km | metric r0 | `c_the/c_r` | reached |
|---|---|---|---|
| shipped (~0.3) | 1.5 | **8.55** | 20/20 |
| 1 | 5 | 2.56 | 5/5 |
| 10 | 50 | 0.256 | 5/5 |
| **100** | 500 | **0.0257** | **5/5** |
| **200** | 1 000 | **0.0128** | **NaN at 3** |
| 300 | 1 500 | 0.00855 | NaN at 2 |
| 500 | 2 500 | 0.00513 | NaN at 2 |
| 700 | 3 500 | 0.00366 | NaN at 1 |
| 1 000 | 5 000 | 0.00256 | NaN at 1 |
| **6 370 (Earth)** | 31 850 | **0.00040** | **NaN at 1** |

**THE ONSET IS AT `c_the/c_r` ~ 0.02 AND THE TIME TO FAILURE SHORTENS MONOTONICALLY WITH THE
ANISOTROPY.** That is a conditioning failure, in one specific place: as the horizontal coupling
collapses the Poisson problem tends toward a set of DECOUPLED 1-D RADIAL COLUMNS WITH NEUMANN ENDS,
which is singular, and a fixed 60-sweep Jacobi cannot solve it. The pressure comes out wrong and
the correction `u -= dpdr*exp_rm` — **the one term the metric does not shrink** — injects a
spurious radial velocity. Which is exactly the field the detector names.

**AND THE ATMOSPHERE SITS JUST ABOVE THE OCEAN'S THRESHOLD, WHICH IS THE STRONGEST EVIDENCE FOR THE
DIAGNOSIS.** CLAUDE.md records `c_phi/c_r` = **0.0322** for this tree's atmosphere with its metric
fix ON, against an ocean onset near 0.02. The reason is geometry, not tuning: the ocean's shell is
**200 m over a 6370 km radius (aspect 3e-5)** against the atmosphere's 16 km (2.5e-3), so at the
CORRECT metric the ocean's Poisson operator is **~80x more radially dominated**. The atmosphere
could carry this repair; the ocean, with this solver, cannot.

**SO THE REPAIR THE METRIC IMPLIES IS A PRESSURE SOLVER, NOT A METRIC.** A direct tridiagonal solve
in the radial direction, or a preconditioner that handles the anisotropy, in place of the fixed
Jacobi sweep count. **Until that exists `HYD_METRIC_RADIUS` must stay 0** — and that is not a
judgement about the metric, which is wrong by 2e4 and known to be wrong. It is a statement that the
ocean's horizontal dynamics are currently held up by the error.

*Two mistakes made getting here, both recorded because this file's rule is to record them.* The
`rmet` mechanism error above. And an "the damage is present at initialisation" claim, quoting a
20 K temperature difference at iteration 0, that was **comparing iteration 20 against iteration 0**
— the control's in-loop `writeFile` had overwritten `PlotData_Hyd.xyz` while the failed arm's copy
was still the setup state. Nothing about the initialisation is implicated by anything measured.

### The metric fix was blocked by ONE BOUNDARY CONDITION, and with both in the radial velocity falls 180x

**`HYD_RUN_NEUMANN=1`, default 0 = shipped.** `PressureSolverHyd::run()`'s radial pressure BC is a
CUBIC EXTRAPOLATION:

    p_dyn[0] = p_dyn[3] - 3*p_dyn[2] + 3*p_dyn[1]

That is a zero-third-derivative SMOOTHNESS condition, not a boundary condition. **A projection
pressure requires `dp/dn` = 0 at a rigid boundary** — that is precisely what makes the corrected
normal velocity vanish there. Cubic extrapolation permits a non-zero normal gradient at the
seafloor and the lid, i.e. it permits flow THROUGH them, and the gradient correction then drives a
radial velocity into the wall. **`project_velocity` uses zero-gradient, so the two solvers have
disagreed about the radial pressure BC all along** — and the extrapolating one is the one whose own
header records that it "left `div(u)~2`, radial `u~0.5`".

**AND IT IS WHAT BLOCKED `HYD_METRIC_RADIUS`.** Every metric arm before this NaN'd at iteration 1.
With the BC corrected, `nm` = 20 at 1 thread, all exit 0 with **zero NaN**:

| arm | metric | run() BC | line solve | result |
|---|---|---|---|---|
| control | off | cubic | — | 20/20 |
| **`w0`** | off | **Neumann** | — | **20/20, and a NULL** |
| **`w1`** | **6370 km** | **Neumann** | — | **20/20** |
| `w2` | 6370 km | Neumann | lagged | 20/20 |

**`w0` IS A NULL AND THAT IS THE ATTRIBUTION.** Corrected BC at the SHIPPED metric gives
`max|u|` 0.016243 against the control's 0.016243 and `max|w|` 0.163028 against 0.163030. The BC only
matters once the metric is right — which is exactly why it was never found: at a 200 m metric radius
the horizontal terms swamp the radial BC error by 2e4.

**THE REPAIRED OCEAN, `w1` AGAINST THE SHIPPED CONTROL** (iteration 20, 1 thread, from the restart
binaries):

| | shipped | repaired | ratio |
|---|---|---|---|
| rms `u` (RADIAL) | 1.052e-03 | **5.856e-06** | **0.0056** |
| rms `p_dyn` | 2.304e-04 | **3.008e-06** | **0.013** |
| rms `w` (zonal) | 5.257e-02 | 5.990e-02 | 1.14 |
| rms `v` | 1.341e-02 | 1.048e-02 | 0.78 |
| **max\|u\|** | **0.016243 m/s** | **0.000101 m/s** | **1/161** |
| **\|u\|/\|w\| rms** | **0.0200** | **0.00010** | |

**THE SPURIOUS RADIAL VELOCITY COLLAPSES BY ~180x AND THE HORIZONTAL CURRENT STRENGTHENS.** That is
the defect `project_hydro_radial_velocity_runaway` is about — the one previously treated by pinning
`u` = 0 at both radial walls. A 200 m deep, 111 km wide cell has an aspect ratio of 1.8e-3, so
continuity puts `|u|/|w|` at that order: the shipped 0.0200 is an order of magnitude ABOVE it and
the repaired 0.00010 is at or below it.

### AND THE VELOCITY DISTRIBUTION SAYS THE CONTROL IS THE BETTER FIELD — the metric fix buys noise

**CORRECTED 2026-09-04, at the user's observation, and it retracts a claim two paragraphs down.**
`max` is one cell. The DISTRIBUTION over ocean surface cells at iteration 1000, speed in cm/s:

| | p50 | p90 | p99 | max | grid-scale noise |
|---|---|---|---|---|---|
| control | 0.94 | 4.35 | 14.20 | **49.6** | **0.72** |
| metric+Neumann | 0.92 | 4.12 | 14.67 | **112.3** | **1.69** |

**THE BULK OF THE DISTRIBUTION IS IDENTICAL** — p50, p90 and p99 agree to a few per cent — and what
the repair adds is a 112 cm/s OUTLIER and **2.3x the grid-scale noise** (rms of the 5-point
Laplacian of surface `w`, normalised by rms `w`). **"The ACC jet appears, 1.12 m/s at 40S 175E" was
a single noisy cell read as a physical feature and is RETRACTED**: in the ZONAL MEAN the 45-60S band
is WEAKER in the repaired arm, 3.43 against 3.93 cm/s.

**THE MECHANISM WAS FLAGGED BEFORE THE FIRST RUN AND THEN DROPPED WHEN IT DID NOT NaN.** Correcting
the metric cuts horizontal diffusion by `inv_rm^2` ~ **4e8**, so nothing is left to damp grid-scale
structure. **This ocean has no horizontal eddy viscosity of its own — it was getting one by accident
from the metric error**, and that is also why the repaired arm's KE drift is worse (2.08 % against
1.29 % — **but see the restart-ramp contamination flagged two subsections down; both figures need
re-measuring**).

**⚠ SUPERSEDED 2026-09-21: THE NOISE AND THE OUTLIER ARE BOTH CURED by a DERIVED biharmonic
strength (B = 3.0e18, chosen to reach 4dx rather than 2dx), and what remains is the PROFILE
alone. See the ladder subsection below.** The paragraph as written stands as the state of the
evidence on 2026-09-04.
**SO `HYD_METRIC_RADIUS` TRADES A SPURIOUS VERTICAL MODE FOR HORIZONTAL NOISE, AND IS NOT USABLE
UNTIL A REAL HORIZONTAL VISCOSITY EXISTS.** The radial-velocity collapse (2065x) is real and so is
the noise; both are consequences of removing a 2e4 error that two different defects were leaning on.
Default stays 0. **Read the 1000-iteration section below with this in front of it.**

### The viscosity arms: both knobs work, the Laplacian is 3.2x the biharmonic at equal nominal strength — and the VELOCITY PROFILE is wrong in every metric-fixed arm

**THREE ARMS, 1000 -> 1200 FROM `output_kr1`'s OWN CHECKPOINT** (2026-09-05, 24 threads, one pinned
binary, all exit 0 with **zero NaN**). All three carry `HYD_METRIC_RADIUS=6370 HYD_RUN_NEUMANN=1`,
because that is the configuration that HAS the noise — testing a viscosity on the shipped branch
would be testing it against the 1e6 m^2/s the metric error already supplies. Both strengths set for
the SAME 2*dx e-folding of 100 iterations, so the arms differ only in selectivity; the model prints
both, and the domain-scale figures are the argument for the biharmonic:

    A_H       = 1.503e+08 m^2/s -> 2dx 99.99 iterations, domain scale    0.78 d
    A_H_BIHARM= 1.882e+17 m^4/s -> 2dx 100.01 iterations, domain scale 6313.46 d

| arm | noise i=39 | noise i=40 | p50 | p90 | p99 | **max** | 45-60N | 45-60S | mean T |
|---|---|---|---|---|---|---|---|---|---|
| *kr0 shipped metric* | *0.642* | *0.576* | *0.64* | *3.42* | *12.80* | *45.61* | *1.80* | *3.36* | *14.46* |
| start (kr1 @1000) | 1.179 | 1.605 | 0.58 | 3.19 | 13.22 | 46.15 | 2.12 | 2.86 | 15.15 |
| **va0 control** | **1.397** | **1.864** | 0.69 | 3.56 | 13.51 | **57.57** | 2.18 | 3.23 | 15.163 |
| **va1 `A_H`** | **0.996** | **1.339** | 0.69 | 3.52 | 13.10 | **42.75** | 2.15 | 3.23 | 15.163 |
| **va2 `BIHARM`** | **1.272** | **1.703** | 0.69 | 3.54 | 13.32 | **54.07** | 2.17 | 3.23 | 15.163 |

**THE NOISE IS STILL GROWING IN THE CONTROL** — 1.179 -> 1.397 over 200 more iterations — so
yesterday's 2.3x was not a settled state. The Laplacian cuts it **-28.7 % against the control** and
takes `max` from 57.57 to **42.75 cm/s, below even the shipped arm's 45.61**. The biharmonic cuts it
**-9.0 %**.

**THE LAPLACIAN IS 3.2x MORE EFFECTIVE AT EQUAL NOMINAL STRENGTH, WHICH IS NOT A CONTRADICTION OF
THE SELECTIVITY ARGUMENT BUT ITS OTHER HALF.** The two were matched at 2*dx, and the noise this
index measures is NOT a pure 2*dx mode: a Laplacian at this strength also e-folds 3*dx and 4*dx
within the run, where `k^4` has already fallen off by 5x and 16x. **Selectivity cuts both ways —
the biharmonic leaves the circulation alone because it leaves everything but the very shortest
scales alone.** To match the noise removal it needs a stronger coefficient, and it can afford one:
its domain-scale e-folding is 6313 days against the Laplacian's 0.78.

**AND NEITHER COSTS ANYTHING MEASURABLE.** `p50` is 0.69 in all three, `p90` within 1 %, the
zonal-mean bands within 1.4 %, mean T identical to five decimals. That was the prediction made
before the runs and it holds — but it is a WEAK result, because at 200 iterations the Laplacian has
used 0.02 % of one domain-scale e-folding. **This arm shows the knobs are connected, stable and
effective on the noise. It does NOT yet price the Laplacian's collateral damage**, which needs a
run this tree cannot afford.

**AND THE ARM FOUND SOMETHING LARGER THAN IT WAS ASKED: THE VELOCITY PROFILE IS WRONG IN EVERY
METRIC-FIXED ARM, AND THE VISCOSITY IS NOT THE CAUSE** (found by the user, looking at the field).
Scored on a FIXED population of **33 111 full-depth columns**, so every level scores the same cells
and this is not the land mask:

| depth | kr0 median | va0 median | kr0 rms | **va0 rms** |
|---|---|---|---|---|
| 0 m | 1.090 | 1.249 | 3.066 | 4.256 |
| 11 m | 0.454 | 0.308 | 2.156 | 2.130 |
| 105 m | 0.289 | 0.242 | 0.995 | 1.177 |
| **200 m** | 0.283 | 0.253 | **0.962** | **2.155** |

Below 11 m the repaired profile is FLATTER than the shipped one (0.31 -> 0.25 against 0.45 -> 0.28)
and its rms **RISES toward the seafloor**, 1.18 at 105 m to **2.16** at the bottom, where kr0 falls
1.00 -> 0.96. **A bottom-intensified horizontal current in a wind-driven ocean is backwards.**
`va0` carries no viscosity and has it, and so does `kr1` at iteration 1000, so it predates these
arms entirely — it arrived with the metric fix and yesterday's write-up recorded only that the
horizontal flow was "not merely preserved, it is STRONGER" without looking at WHERE.

**THE LIKELY MECHANISM, NOT YET MEASURED**: the shipped ocean's vertical structure was partly
manufactured by the spurious radial velocity the metric fix removes (rms `u` **2.4e-02 -> 1.0e-05**,
a factor of 2400), which was advecting momentum down the column. Take that away and nothing is left
to shear the column: the buoyancy carries the ~1e-7 spurious `dt`, `HYD_BAROCLINIC_PGF` is default
0, and `project_barotropic` pins a depth-mean mode every iteration (`max|u_bt|` = 38 cm/s). **So the
repaired ocean has no mechanism to build vertical shear at all.** That is a THIRD count against
`HYD_METRIC_RADIUS` alongside the grid-scale noise, and it points at the same missing physics
`HYD_PHYDRO_SALT` + `HYD_BAROCLINIC_PGF` were written for. Default stays 0.

### ★ THE FOUR-STEP LADDER, FROM SCRATCH: two of the three counts are CURED, the profile is not

**EVERY PREVIOUS METRIC ARM WAS A RESTART FROM `hyd_restart_0Ma_300.bin`, AND THAT CHECKPOINT
PREDATES `HYD_SSS_FILL`** (default ON since 2026-09-08). `load_state` overwrites `c`, so all of
them — `r0`/`r1`/`r2`, `m0`, `w0`/`w1`/`w2`, `kr0`/`kr1`, `va0`/`va1`/`va2`, `f0`/`f1`/`s1`/`s2`,
`von`/`voff` — ran on the SSS-sentinel ocean: 13.73 % of fluid cells below 5 psu, mean salinity
28.6 psu against Earth's 34.7. And `HYD_PHYDRO_SALT` could not have worked there anyway, because
its plausibility floor was rejecting 12.35 % of cells and falling back to `r_water`, which
MANUFACTURES the very horizontal density gradient the field is being repaired to provide.
**So the metric fix had never been run on a correct ocean.** Run 2026-09-21 as a ladder, one
change per rung, `nm` = 1000 **from scratch**, 4 x 6 threads concurrent, one pinned binary
`cli/hyd_oc`, forcing `output_twctl/..._Transfer_Atm_600.vwtp` in every arm; all four exit 0 with
**ZERO NaN**, past the documented from-scratch barotropic CFL hazard at iterations 65-69:

| arm | adds |
|---|---|
| `oc_ctl` | shipped |
| `oc_met` | `HYD_METRIC_RADIUS=6370 HYD_RUN_NEUMANN=1` |
| `oc_vis` | `+ HYD_A_H_BIHARM=3.0e18` |
| `oc_full` | `+ HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0` |

**THE BIHARMONIC STRENGTH WAS DERIVED, NOT REUSED, AND IT IS WHY TWO COUNTS FELL.** The measured
2026-09-05 arm used B = 1.882e+17 (2dx e-folding 100 iterations) and cut the noise **9.0 %**,
because that index is not a pure 2dx mode — which is exactly why the Laplacian got 28.7 % at equal
nominal strength, by also damping 3dx and 4dx where `k^4` has fallen off 5x and 16x. Reaching 4dx
needs ~16x, and the biharmonic can afford it: 6313 days of domain-scale e-folding becomes ~396.
The model's own `[SCALES]` print confirms the arithmetic — **2dx e-folding 6.27 iterations,
domain-scale 396.06 d** against a pre-registered 6.3 and 396.

**★ COUNT 1, THE GRID-SCALE NOISE: CURED.**

| noise index | iter 100 | iter 300 | **iter 1000** |
|---|---|---|---|
| `oc_ctl` | 0.6975 | 0.7225 | **0.5495** |
| `oc_met` | 0.6736 | 0.8794 | **1.6863 (3.07x)** |
| **`oc_vis` / `oc_full`** | — | 0.6258 | **0.5120 — BELOW the control** |

**★ COUNT 2, THE OUTLIER: CURED AND ATTRIBUTED.** Surface speed over the fixed column set, cm/s:

| arm | p50 | p90 | p99 | **max** |
|---|---|---|---|---|
| `oc_ctl` | 0.982 | 4.277 | 11.679 | **37.27** |
| **`oc_met`** | 0.946 | 4.034 | 11.833 | **99.60** |
| **`oc_vis`** | 0.951 | 3.967 | **10.465** | **38.65** |

The recorded 112 cm/s reproduces at **99.60** — *and only in the arm with no viscosity.* This was
PRE-REGISTERED as the discriminator ("it appears in `met` and not in `vis`") and it fired. **The
outlier is a missing-viscosity defect, not a metric defect**, and the biharmonic also gives the
lowest p99 of the four.

**⚠ COUNT 3, THE VELOCITY PROFILE: STANDS, AND IS WORSE AT 1000.** Horizontal speed rms, cm/s,
over 39 689 FIXED full-depth columns so every level scores the same cells:

| depth | `oc_ctl` | `oc_met` | `oc_vis` | `oc_full` |
|---|---|---|---|---|
| 0 m | 2.956 | 3.340 | 2.732 | 2.733 |
| -64.8 m | 1.334 | 1.466 | 1.434 | 1.434 |
| -117.4 m | 1.134 | **1.386** | **1.345** | 1.345 |
| **-200 m** | **1.040** | **2.152** | **2.047** | 2.047 |
| | **2.84x DECAY** | **+55 % RISE** | **+52 % RISE** | +52 % |

It grew from +22-28 % at iteration 300, and **`oc_met`'s 2.152 reproduces the recorded 2.155 to
three digits** — from scratch, on a corrected salinity field, with a working viscosity. **So the
bottom intensification is neither the SSS sentinel nor the missing viscosity.** Neither
prerequisite touches it.

**AND THE ONE WRITTEN REPAIR FOR IT IS INERT, FOR A REASON THAT IS ARITHMETIC RATHER THAN A
FAILURE.** `oc_full` equals `oc_vis` to four digits at every level and to SIX on `rms|u|`
(9.788611e-06 against 9.788713e-06). The pair IS engaged — per-array rms relative difference
`p_hydro` **2.64 %** (record: 2.29-2.30 %), `v` **8.4e-04**, `w` **1.35e-04**, which reproduce the
recorded 20-iteration figures 8.6e-04 and 1.3e-04 almost exactly. So `HYD_BAROCLINIC_PGF` is
connected and correctly sized and moves the velocity **0.08 %**, because geostrophic adjustment is
`1/f` = 2.7e4 s = **324 000 iterations** and 1000 is **0.31 % of one**. **The shear mechanism is
therefore UNTESTED, NOT REFUTED** — the pre-registered inference "if the profile is still inverted
with a working baroclinic PGF, that mechanism is wrong" does NOT hold, and the per-array
diagnostic is what separates "too weak" from "wrong". *Recorded because the profile table alone
would have produced the wrong conclusion.*

**★ AND THE CONTAMINATED KE-DRIFT FIGURES ARE RE-MEASURED AT LAST — THE CONCLUSION SURVIVES.**

| arm | mean KE | vs ctl | **drift_KE %** | `converged` |
|---|---|---|---|---|
| `oc_ctl` | 1.2326e-04 | — | **1.101** | 0 |
| `oc_met` | 1.4949e-04 | **+21.3 %** | **1.996** | 0 |
| `oc_vis` | 1.4186e-04 | +15.1 % | 1.630 | 0 |

The recorded **1.29 % / 2.08 %** carried the warning *"contaminated by the barotropic ramp
re-firing on every restart, re-measure before quoting"*. From scratch it is **1.10 % / 2.00 %** —
the artefact inflated both and **the ordering and the verdict survive**; the recorded **+21 %** KE
gain is reproduced exactly. The biharmonic cuts the repaired drift 2.00 -> 1.63 and does NOT bring
it below the control. **Nothing converged, and the CONTROL has the lowest drift** — so this is not
the ocean's `_VW=0` moment, and that hope is refuted rather than deferred.

**THE VERDICT, AND IT IS A NARROWING RATHER THAN A FLIP.** `HYD_METRIC_RADIUS` **stays 0**. But
the case against it has collapsed from three counts to one, and that one is now sharply isolated:
**not salinity, not viscosity, and not reachable by `HYD_BAROCLINIC_PGF` at any length this tree
can afford.** Meanwhile its benefit is unchanged and the control's defect is still GROWING —
`rms|u|` 6.4e-03 -> 1.6e-02 -> **2.4e-02** over iterations 100/300/1000, with `|u|/|horiz|` at
**0.365, i.e. 200x the 1.8e-3 a 200 m deep 111 km wide cell can support**, while the repaired arms
sit flat at 1.4e-04. **The open question is what builds vertical shear in this ocean**, and it is
now the only thing between the correct metric and a usable one.

**AND THE VERTICAL VELOCITY IS PHYSICAL ON THE REPAIRED BRANCH AND WAS NOT ON THE SHIPPED ONE**,
which needed dimensions rather than a ratio to see: rms `|u_radial|` is **1.548e-03 m/s =
48 758 m/yr** in the control against **2.152e-06 m/s = 68 m/yr** repaired — a 200 m column
overturning in **1.5 days** against 1076. Earth's Ekman pumping is ~30-50 m/yr. *The shipped
ocean's radial velocity is not a vertical velocity, it is a continuity violation*, and that is the
same thing the bottom-intensified profile reports from the other side: it was the spurious `u`
doing the column's vertical momentum transport. **⚠ The PATTERN is not established on either
branch** — the repaired field's `u` noise index is 2.57 at its peak level, two zonal bands have
the wrong Ekman sign, and a four-of-four eastern-boundary upwelling result collapses once it is
noticed that **68 % of the ocean is upwelling at that level anyway**. Ekman pumping needs ~1/f to
establish, so no run of this length can settle it.

**FOUR BY-PRODUCTS**: `output_oc_{ctl,met,vis,full}/hyd_restart_0Ma_1000.bin` are this tree's
**first ocean checkpoints from scratch on a correct salinity field**, and supersede
`hyd_restart_0Ma_300.bin`, which every ocean arm since 2026-09-04 has restarted from and which
carries the sentinel. The instrument is `python/ocprofile.py`, kept because the profile is the
score that matters here and `max` is the one that misleads.

### The 1000-iteration pair: the repair holds, and the control is still spreading

**1000 ITERATIONS = 83 s OF PHYSICAL TIME, 24 THREADS, BOTH EXIT 0 WITH ZERO NaN.** Run as a
RESTART from each arm's own iteration-300 checkpoint, which is the exact continuation and saves
re-running the first 300 iterations of both (`nm` counts NEW iterations; `total_iter_count`
accumulates). Binary pinned to `cli/hyd_kr` so a rebuild could not swap it between the two
sequential arms.

| iter | control max\|u\| | control rms `u` | repaired max\|u\| | repaired rms `u` | ratio |
|---|---|---|---|---|---|
| 300 | 0.125180 | 1.343e-02 | 0.000162 | 8.995e-06 | 1492x |
| 500 | 0.126306 | 1.516e-02 | 0.000160 | 9.029e-06 | 1679x |
| 700 | 0.127016 | 1.747e-02 | 0.000159 | 9.095e-06 | 1921x |
| **1000** | **0.127636** | **1.887e-02** | **0.000158** | **9.135e-06** | **2065x** |

**THE REPAIRED OCEAN IS FLAT AND SLIGHTLY DECAYING** — `max|u|` 1.62e-4 -> 1.58e-4, rms drifting
+1.5 % over 700 iterations and levelling. **THE CONTROL IS NOT, AND THE TRAJECTORY SHOWS SOMETHING
THE ENDPOINT WOULD HAVE HIDDEN**: its `max|u|` SATURATES near 0.128 m/s while its **rms `u` keeps
climbing, 1.34e-02 -> 1.89e-02, +41 %**. The runaway did not stop after iteration 300; it stopped
growing at the PEAK and went on spreading through the volume. Hence the widening ratio.

At iteration 1000, `|u|/|w|` is **0.389 control against 0.00016 repaired**, on a geometric bound of
1.8e-3 — the control is **216x above what a 200 m deep, 111 km wide cell can support**, the repaired
an order below.

| rms at iteration 1000 | control | repaired | ratio |
|---|---|---|---|
| `u` | 1.887e-02 | **9.135e-06** | **0.0005** |
| `p_dyn` | 1.003e-03 | **5.476e-06** | **0.0055** |
| `w` (zonal) | 4.855e-02 | 5.632e-02 | **1.16** |
| `v` | 3.307e-02 | 3.480e-02 | **1.05** |
| `t` | 1.03263 | 1.03261 | 1.0000 |
| `c` | 0.71367 | 0.72477 | 1.016 |

**The horizontal circulation is not merely preserved, it is STRONGER** — `w` +16 %, `v` +5 %, with
temperature identical to five figures. That is the signature of energy that was going into a
spurious vertical mode staying in the horizontal flow instead.

**AND THE CAVEAT, FROM THE MODEL'S OWN CONVERGENCE MONITOR, WHICH CUTS THE OTHER WAY.**
`convergence_hyd.csv` at iteration 1000: mean KE **1.225e-04 control against 1.487e-04 repaired**
(+21 %, consistent with the stronger horizontal flow) — but the KE DRIFT is **1.29 % control
against 2.08 % repaired**, and `converged` is **0 for both**. So the repaired ocean carries more
energy and is drifting FASTER in it, not settling sooner. Temperature drift is marginally better
(0.0090 % against 0.0103 %). **Neither arm is converged and the repair does not make the ocean
converge**; it removes a spurious vertical mode, which is a different claim.
**⚠ BOTH DRIFT FIGURES WERE CONTAMINATED — RE-MEASURED FROM SCRATCH 2026-09-21 AND THE VERDICT
SURVIVES: 1.10 % control against 2.00 % repaired (1.63 % with the biharmonic), none converged,
and the +21 % KE gain reproduces exactly. See the ladder subsection above.**
(2026-09-07). These arms were RESTARTS, and the barotropic cold-start ramp re-fired on every
restart — on a 300 -> 500 restart it accounts for **nine tenths** of the apparent KE growth. See
*The ocean's KE ramp was ~90 % a cold-start ramp re-firing on every restart* below. The
radial-velocity collapse and the rms table above are unaffected; only the KE-drift column and the
`converged = 0` reading rest on it.

**READ THIS AS A NUMERICAL RESULT, NOT A CLIMATE ONE.** 1000 iterations is 83 seconds. The KE-drift
work in this tree's own record runs to 1600+ iterations and judges on exactly the column that says
`converged = 0` here.

### The radial tridiagonal solve: written, works, and was NOT the cure

**`HYD_LINE_SOLVE=1`** replaces the pointwise sweep in `project_velocity` with a direct Thomas solve
down each radial column, in maximal contiguous runs of water cells. **`HYD_LINE_FOLD` (default 1)
must be set to 0.** The series, `nm` = 20, 1 thread:

| arm | ends | gauge | metric | result |
|---|---|---|---|---|
| `t1` | fold | — | shipped | **NaN @5** |
| `u1` | fold | + compat/gauge | shipped | **NaN @3** |
| **`v0`** | **lag** | — | shipped | **20/20 clean** |
| `v1` | lag | — | 6370 km | NaN @1 |
| `w2` | lag | — | 6370 km + Neumann BC | 20/20 |

**THE FOLD IS ALGEBRAICALLY EXACT AND DESTABILISES ANYWAY.** Substituting `p[0]=p[1]` into the
`i=1` row reduces it to `aRp*(p[2]-p[1]) + aT*(..) + aP*(..) = src`, which is what the folded
tridiagonal assembles — checked, not assumed. But at a CORNER, where the radial Neumann meets the
theta one, the row loses `aRm` AND `aTm` from its diagonal while its off-diagonals are unchanged, so
that mode's iteration matrix has spectral radius exactly 1. The pointwise scheme leaves it marginal
and slow; an exact radial solve removes the damping that was hiding it. Measured: `p_dyn` runs to
its clamp, **+-10132.5 hPa = 10*p_0, at 90N/90S and -200 m** — the pole-bottom corner — and those
cells are never written by the line solve, they are BC copies of `j=1` and `i=1`. Lagging the ends
keeps the damping at the cost of an inexact boundary row, and runs clean.

**AND IT IS NOT NEEDED.** `w2` (with it) gives `max|u|` 0.000276 against `w1`'s 0.000101 — slightly
WORSE. The line solve is a convergence-quality option, not a stability requirement, and should be
judged on `div(u)` and `Psi(ground)` rather than on survival. Default stays 0.

### Three of this session's own claims, retracted

1. **"The metric failure is solver conditioning"** — that the Poisson problem tends toward singular
   decoupled radial columns a 60-sweep Jacobi cannot solve. **Wrong.** The graded `c_the/c_r`
   threshold (0.0257 runs, 0.0128 NaNs at 3, 0.00040 at 1) is real data and is now explained by the
   BC: as the metric radius grows the RADIAL term dominates more, so a wrong RADIAL BC becomes
   progressively more damaging. Same ordering variable, wrong mechanism. `5100766`'s commit message
   carries the wrong version.
2. **"The line solve exposes a pure-Neumann singularity"** — tested by removing the source's
   water-cell mean and pinning the gauge. **Refuted**: `u1` died at iteration 3 where `t1` died at
   5, i.e. slightly worse. The growth is a localised CORNER mode, not a global constant, which is
   why a global mean could not touch it.
3. **"The damage is present at initialisation"**, from a 20 K temperature difference at iteration 0
   — that compared iteration 20 against iteration 0, because the control's in-loop `writeFile` had
   overwritten `PlotData_Hyd.xyz` while the failed arm's copy was still the setup state.

### The theta and phi BCs are not extrapolations — `c43` and `c13` are declared `int`

**THE PARAGRAPH THIS REPLACES WAS WRONG TWICE OVER.** It said `run()`'s theta and phi boundary
conditions "are also extrapolations (`c43*p[1] - c13*p[2]`), not zero-gradient". They are not
extrapolations, they ARE zero-gradient — and only by accident:

    cHydrosphereModel.h:74   const int c43 = 4.0/3.0, c13 = 1.0/3.0;

**Declared `int`.** `c43` truncates to **1** and `c13` to **0**, so every `c43*A[1] - c13*A[2]` in
this model executes as plain `A[1]`. The intent, and the comment at every call site, is the
SECOND-ORDER one-sided Neumann condition — `dA/dn = 0` discretised as
`(-3A[0] + 4A[1] - A[2])/(2h) = 0`, i.e. `A[0] = (4A[1] - A[2])/3`. What runs is the FIRST-ORDER
form `A[0] = A[1]`.

**Not wrong in KIND — both are valid Neumann — but one order less accurate than the code says,
everywhere, by accident rather than by choice.** ~60 call sites in the hydrosphere: `BC_Hyd`,
`InitValues_Hyd`'s v and w boundary values, `PressureSolverHyd`'s `p_dyn` and `aux_*` boundaries,
and `ThermoHyd`'s force and Ekman diagnostics. `ThermoHyd.h:401` declares its own LOCAL
`const double c43 = 4.0/3.0`, so the tree contains both the correct value and the truncated one.

**`HYD_BC_SECOND_ORDER=1` restores the intended form at all ~60 sites together**, which is the
honest granularity: a model with second-order Neumann on some boundaries and first-order on others
is a third thing nobody has tested. **Default 0 is byte-identical BY ARITHMETIC, not by a guard** —
it sets `c43 = 1.0` and `c13 = 0.0`, the exact values the truncated `int`s already had, and every
call site is `c43*A - c13*B` evaluated in double, where `int` 1 and 0 promote to the same 1.0 and
0.0. Verified that no call site uses either constant in an integer context.

**THE SAME DECLARATION IS AT `atmosphere/cAtmosphereModel.h:91`, AND `ATM_BC_SECOND_ORDER` WAS
FLIPPED ON AND REVERTED ON 2026-09-21** — the 600-iteration arm it owed showed it reactivates the
**k=1 coast-seam jet blow-up** (`max |v|` 2.28 -> 26.02 m/s, growing, at the phi seam) while every
climate score and the convergence monitor read null. **The `int` truncation is accidentally
damping a known seam instability**, so the accuracy repair needs the seam fixed first. Both
models are first-order again. See the subsection in the `grad(nu)` section above.

**AND THE RADIAL BC IS NOW FIRST-ORDER ON PURPOSE.** `HYD_RUN_NEUMANN` uses `p[0] = p[1]`, matching
`project_velocity`, rather than the `(4p[1] - p[2])/3` form — because the radial grid is STRETCHED
and the uniform-spacing coefficients 4/3 and -1/3 are not the second-order one-sided formula there.
A stretched-grid second-order radial Neumann is a further refinement and is not written.

### The horizontal eddy viscosity the metric error was supplying is 1e6 m^2/s, a PHYSICAL one cannot act here, and both `HYD_A_H` and `HYD_A_H_BIHARM` are now written

**`HYD_A_H=<m^2/s>`, an explicit horizontal eddy viscosity on `rhs_v`/`rhs_w`, default 0 = OFF.**
Written 2026-09-05 as the named prerequisite for `HYD_METRIC_RADIUS`: correcting the metric cuts
horizontal diffusion by ~4e8 and leaves nothing to damp grid-scale structure, which is why the
repaired arm carries 2.3x the control's grid-scale noise. The operator is the HORIZONTAL part of
the existing `diffusion_v`/`diffusion_w`, term for term including the curvature and the cross
couplings, so it is the same vector Laplacian with a different coefficient; the metric in it is
the EARTH'S, deliberately not `inv_rm`, so that `A_h` means m^2/s whether or not
`HYD_METRIC_RADIUS` is set — the same exception, for the same reason, as `HYD_BAROCLINIC_PGF`.

**WHAT THE MODEL HAS BEEN GETTING BY ACCIDENT, MEASURED FROM ITS OWN FIELD** (`output_za`,
iteration 300, no re-run). The k-epsilon `nue` has median **9.54e-05 nd = 0.0046 m^2/s** — a
molecular-scale number, which is what a closure tuned on the VERTICAL should give. Put through
the broken horizontal metric it becomes an implied horizontal viscosity of:

| | implied `A_h` |
|---|---|
| at the surface (`rm` = 2) | **1.16e+06 m^2/s** |
| at the seafloor (`rm` = 1) | **4.64e+06 m^2/s** |
| *what a 1-degree ocean model uses* | *1e2 .. 1e4* |

**So the metric error is not a correction to the horizontal mixing, it IS the horizontal mixing,
at ~100x the largest defensible value.**

**AND THE PHYSICAL VALUE CANNOT ACT ON ANY RUN THIS TREE CAN AFFORD — WHICH NEEDED NO RUN TO
ESTABLISH.** A Laplacian damps a 2*dx mode with e-folding `1/(A_h k^2)`, `k = pi/dx`,
`dx` = 111.2 km at the equator so `k^2` = 7.99e-10. One iteration is **0.0833 s** and the longest
run in this tree is 1000:

| `A_h` m^2/s | 2*dx e-folding | iterations |
|---|---|---|
| 1e2 | 145 days | 1.5e8 |
| **1e4** (the large end of physical) | **1.45 days** | **1.5e6** |
| 1e6 (what the metric error supplies) | 21 min | 1.5e4 |
| **1.5e7** | **83 s** | **1.0e3 — one run** |

**A physically-sized horizontal eddy viscosity is three orders of magnitude too slow to damp
anything here.** So *"a real horizontal eddy viscosity is the prerequisite for the metric fix"* —
this file's own next step, written 2026-09-04 — **is not achievable as stated.** What is
achievable is an EXPLICIT viscosity at a value you choose, in place of one the geometry hands
you: same wall as `ATM_HYDRO_PGF`'s `1/f` and `HYD_BAROCLINIC_PGF`'s, and the same resolution the
atmosphere's `omega_teq` and this model's `sst_relax_alpha` already carry — **read `A_h` at the
values that ACT as a NUMERICAL knob, and do not call a value chosen to control noise an eddy
viscosity.**

**STABILITY IS NEVER THE BINDING CONSTRAINT**, which is worth recording because it is the usual
reason such a term is kept small: explicit stability wants `A_h` <= **7e10 m^2/s** at `dt` = 1e-4,
and every value in the table is 3 to 9 orders under it.

**AND THE BIHARMONIC IS NOW WRITTEN TOO — `HYD_A_H_BIHARM=<B in m^4/s>`, default 0.0 = OFF.**
The argument for it is one ratio. At the strength that gives a 2*dx e-folding of 83 s — one
1000-iteration run — the two operators cost the CIRCULATION completely different amounts:

| at equal grid-scale control (2*dx e-folding 83 s) | strength | domain-scale e-folding |
|---|---|---|
| Laplacian `HYD_A_H` | 1.51e+07 m^2/s | **7.8 days** |
| **biharmonic `HYD_A_H_BIHARM`** | **1.89e+16 m^4/s** | **62 878 days** |

**8 090x less damping of the large scale for the same control of the small one**, because
selectivity goes as `(k_2dx/k_L)^4` = 6.5e7 against `(k_2dx/k_L)^2` = 8.1e3. The physical value is
as unreachable as the Laplacian's — B = 1e11 m^4/s, a 1-degree value, gives a 2*dx e-folding of
**181 days** and 1e12 gives 18.2 — so B is a numerical knob at the strengths that act. **What the
biharmonic changes is not the reachability, it is the COST of using a numerical value.** Explicit
stability again does not bind: `B` <= **2.3e20 m^4/s**.

**THREE IMPLEMENTATION FACTS THAT ARE NOT DETAILS.**
1. **`nabla^4` is not computable from one cell**, so the inner Laplacian is a separate pass over
   the grid and its result lives in `HydHorizViscosity.h` as inline variables — NOT as `Array`
   members, because adding members moves `sizeof(cHydrosphereModel)` and that is this tree's
   stack-canary hazard. ~43 MB, allocated only when the knob is on.
2. **The inner pass runs on `vn`/`wn`, not on the running `v`/`w`.** This RK4 is POINTWISE — all
   four stages are taken at one cell before the sweep moves on — so a neighbour's `v` is at a
   stage that depends on the sweep order, and an operator built from it would be thread-order
   dependent in a model already documented as not bit-reproducible. `vn`/`wn` are constant through
   the sweep, so the operator is deterministic; the price is a one-iteration lag.
3. **The two knobs differ in operator SHAPE, deliberately.** `HYD_A_H` is the horizontal part of
   the shipped `diffusion_v`/`diffusion_w` term for term, including the `u`-coupling
   (`2*dudthe`, `2*dudphi/sin`), because the rule here is to match the existing term and supply
   only the coefficient. The biharmonic has to be the SAME operator twice and the outer
   application has no `lap_u` to couple to, so it is the 2-D horizontal vector Laplacian with the
   `u`-coupling dropped — which is what an ocean model's biharmonic is. It also switches itself
   off within two cells of any coast (the inner pass marks where it ran and the outer pass
   requires all five of its stencil points marked), rather than differencing against a zero that
   means "not evaluated".

### ⭐ `ATM_NUE_GRAD` FLIPPED ON 2026-09-21 — AND `ATM_BC_SECOND_ORDER` FLIPPED AND REVERTED THE SAME DAY

**⚠⚠ THE HEADLINE IS THE REVERT, AND IT IS THE STRONGEST ARGUMENT IN THIS FILE FOR RUNNING THE
ARM A CORRECTNESS FLIP OWES.** `ATM_BC_SECOND_ORDER` passed its both-directions byte check, and
at 600 iterations from scratch it passed every climate score too — precipitation **+0.58 %**,
land +0.83 %, cloud LW forcing **-1.4 %** (toward Earth's ~25), both starved bands +0.3/+0.5 %,
**mean KE 36.3694 -> 36.3709 and `converged` = 1 in BOTH arms**, exit 0 with zero NaN through
155, 357 and 483. On those numbers it is a null and it would have stayed default ON.

**AND IT REACTIVATES THE k=1 COAST-SEAM JET BLOW-UP, WHICH NOT ONE OF THOSE NUMBERS CAN SEE.**
`max |v|` goes **2.279456 -> 26.016917 m/s**, and not as a spike — the extremum LEAVES its
physical home (18S 68W at 12 029 m, the upper troposphere) for **11N 1E at 236 m** and grows
monotonically: 3.40, 4.86, 6.61, 8.71, 11.23, 14.26, 17.91, 22.30, 25.99, 26.02 — **~1.28x per
checkpoint** — ending as a VERTICAL GRID-SCALE DIPOLE with `min v` at exactly **-24.000000** in
the adjacent level of the same column. **It saturates near 26 because the COASTAL SPONGE catches
it** (`max_pre` = 3.29 nondim = 26.3 m/s, `clamped` = 6), which is containment and not stability
— *exit 0 and zero NaN is not a stability criterion in this tree*, recorded after the `dt` ladder
reached 8733 mm/a without ever NaN-ing.

**THE MECHANISM, AND IT IS WHY THE DEFECT WAS LOAD-BEARING.** `c43`/`c13` are used in `bcPhi`,
and **the phi boundary IS the seam**. The truncated-`int` first-order form `A[0] = A[1]` is a
plain COPY, strongly damping there; the intended second-order `A[0] = (4A[1] - A[2])/3` is an
EXTRAPOLATION, and is not. The coastal sponge's own locator settles it:

| arm | `i5_max` | at |
|---|---|---|
| `bc_ctl` | 1.23 | (j=135, k=63, topo=0) — benign interior |
| **`bc_bc` / `bc_new`** | **3.02** | **(j=80, k=0, topo=5) — the PHI SEAM, over land** |

`j` = 80 is 10N, **`k` = 0 IS the seam**, and the runaway cell at 1E is `k` = 1, its neighbour.
That is the **k=1 coast-seam jet blow-up fixed in `4273578`** (`project_seam_velocity_minmod`,
`project_seam_damping`) coming back. **So the `int` truncation was ACCIDENTALLY HOLDING A KNOWN
SEAM INSTABILITY TOGETHER — a LESS accurate scheme doing load-bearing work**, which is this
tree's cancelling-pair pattern in a new place. The accuracy defect is real and remains real;
repairing it needs the seam damped on its own terms FIRST — the minmod and the `bcPhi` Shapiro
pass are the precedent — not a knob flip. **`ATM_BC_SECOND_ORDER` is default 0 again and the
source carries a do-not-re-flip note.**

**⚠ AND THE BYTE CHECK WAS NOT AT FAULT. IT PASSED CORRECTLY AND PROVED EXACTLY WHAT IT CAN
PROVE.** 20 iterations is 4 s of physical time and this mode needs ~300 to leave the noise. **A
both-directions byte check clears REVERSIBILITY; it never clears STABILITY.** That distinction is
the lesson, and it is why the 600-iteration arm was recorded as OWED rather than waived.

**`ATM_NUE_GRAD` IS KEPT AT 1.0**, and the trio separates the two cleanly: on the BC branch it
moves `max v` by **6e-06**, precipitation **-0.08 %**, and is a null everywhere except the two
starved bands, which it nudges **+0.5 % and +1.0 %** in the right direction.
*⚠ The surviving default pair (`ATM_NUE_GRAD` = 1.0 with `ATM_BC_SECOND_ORDER` = 0) is a
combination the trio did not run — `bc_ctl` was 0/0 and `bc_new` 1/1 — so it carries its own
confirmation arm.*

**AND THE TRIO'S CONTROL IS ALSO A CHAIN CHECK THAT PASSED**: `bc_ctl` reproduces `output_mn_on`
across FOUR binary generations — 986.4 against 986.9 mm/a, `r` +0.456 against +0.455, bands
3264/334.0/183.1/20.3 against 3268/333.0/183.2/20.3 — so nothing in `SATADJ_FADE`,
`FREEZE_LATENT`, `EVAP_FLUX` or either flip touched the default branch unintentionally.

### ⭐ THE ORIGINAL FLIP RECORD, KEPT BECAUSE IT IS WHAT THE REVERT WAS JUDGED AGAINST

**AT THE USER'S INSTRUCTION, AND AS A CORRECTNESS CHANGE WITH NO CLIMATE MEASUREMENT BEHIND IT** —
the `ATM_METRIC_SIN_FLOOR` precedent, invoked deliberately. `ATM_NUE_GRAD` 0.0 -> **1.0** supplies
the `grad(nu).grad(phi)` half of `div(nu grad phi)` this model was dropping while maintaining the
gradients it needs; `ATM_BC_SECOND_ORDER` 0 -> **1** makes the 29 atmosphere call sites run the
second-order one-sided Neumann their own comments describe. **Setting either variable back to 0
restores the shipped branch**, and the banner now prints `NUE_GRAD=1.0*  BC_SECOND_ORDER=1*` —
neither was in it before, and a compiled-in default that no run records is the defect this tree
keeps rediscovering.

**BOTH DIRECTIONS VERIFIED, 1 thread, `nm` = 20 from scratch, four arms** (`cli/atm_preng`, md5
`1b775b8e`, as the pre-flip binary): new binary with both SET BACK against pre-flip clean, and
pre-flip with both SET against new binary clean — **13 of 14 written files byte-identical each
way**, the 14th being `RUN_CONFIG.txt` differing only by the output path and the two new banner
tokens. The `want_differ` control **passes with 13 of 14 differing**, so the flip fires at 20
iterations and the two passes are not vacuous.

**⚠ THE TWO ARE NOT IN THE SAME EVIDENTIAL STATE, AND THE FILE SHOULD NOT PRETEND THEY ARE.**
`ATM_NUE_GRAD` was measured connected and stable at full strength on 2026-09-07. **`ATM_BC_SECOND_ORDER`
HAS NEVER BEEN RUN PAST 20 ITERATIONS IN THIS MODEL** — its own header says so and warns that the
ocean's 300-iteration null must not be assumed to carry over, because this model has a moist
boundary layer and `IceSchemeCommon` uses `c43`/`c13` on the PRECIPITATION-FLUX edges, a field
with sharp gradients. 29 sites move at once. **The 600-iteration from-scratch arm through
155/357/483 is owed and is not yet run.**
*One detail worth keeping from the check: the ONE file identical in the `want_differ` control is
`convergence.csv` — the volume-mean KE and T do not move at 20 iterations while every field does.
Same blindness as `max|w_u|` growing 44 % under `converged` = 1: passing a cos-lat volume mean is
not evidence of a null.*
**THE OCEAN TWINS STAY 0.** `HYD_NUE_GRAD` would inherit the broken 200-400 m horizontal metric,
which is a different question; `HYD_BC_SECOND_ORDER` stays first-order, so **the two models now
differ in boundary order** — deliberate, and it needs its own arm.

**BOTH KNOBS ARE NOW MEASURED, AND THE OFF-BRANCH BYTE CHECK PASSED ACROSS BINARY
GENERATIONS**: `cli/hyd_tf`, built before `HYD_A_H`, `HYD_A_H_BIHARM` and `HYD_SFC_FLUX`
existed, against `cli/hyd` carrying all three at their default off — **19 of 19 written files
byte-identical**, the VTK slices, the panorama `.vts`, both SST transfer files,
`PlotData_Hyd.xyz`, the budget CSVs and the 364 MB restart binary. 1 THREAD, `nm` = 20 from
the iteration-300 checkpoint, atm transfer present (`output_byte_b1` / `output_byte_b2`);
one thread because the momentum-path race means a 24-thread pair could not tell a null knob
from the threads. The arms themselves are in *The viscosity arms* above: the Laplacian cuts
the grid-scale noise 28.7 % and the biharmonic 9.0 % at equal nominal 2*dx strength.

*The `[RUN CONFIG]` banner was printing two of the eight hydrosphere knobs. It now prints all
eight, and `[SCALES]` prints `dx`, the horizontal metric radius actually in force, and `A_h`'s
2*dx e-folding in iterations — because every argument about the metric has had to re-derive
these.*

### The ocean has no air-sea heat flux at all, and `HYD_SFC_FLUX` writes one — into `im-2`, not the skin

**`rhs_t` CARRIES NO SURFACE HEAT SOURCE OF ANY KIND.** The ocean's entire surface thermal
boundary condition is `t.x[im-1] = t_surf_fix`, a hard Dirichlet re-pin at `sst_relax_alpha` =
1.0, and `t_surf_fix` is a SNAPSHOT taken once at initialisation from the atmosphere transfer
file. So the surface temperature is a static prescribed field wearing a coupling's name: the ocean
cannot warm or cool through its surface, and any SST anomaly its own circulation builds is erased
in the iteration it is built. The re-pin's own comment says as much — it exists to stop a cold
collapse, not to represent a flux — and records that a physically calibrated Haney restoring maps
to `alpha` ~1.6e-8 here, indistinguishable from unforced. **The two available settings are
"erase the ocean's own SST" and "no forcing at all".**

**`HYD_SFC_FLUX=<c_H in W/(m^2 K)>`, default 0 = OFF**, adds `c_H*(T_skin - T)` as a temperature
tendency — and it goes into **`im-2`, the top PROGNOSTIC level, not into the skin.** `im-1` is not
integrated (`RungeKutta_Hyd_Turb` runs `i` from 1 to `im-2`), so a flux applied there would be
overwritten by the pin before anything read it. **This is the atmosphere's own conclusion
transplanted**: this file records that if level 0 there is a prescribed SST skin then the repair
is to apply the bulk flux to level 1, not to the skin. Same structure, same repair, other model.

**AND IT AVOIDS `ATM_SFC_FLUX`'s FAILURE MODE RATHER THAN REPEATING IT.** That knob measured a
null because `apply_teq_relaxation` absorbed **93 %** of everything it added, in the same
iteration, at the same level. Here nothing competes: the pin is one level above `im-2`. This term
is SLOW, not ABSORBED, and those are different defects.

**THE TIMESCALE, WHICH SAYS WHAT TO EXPECT BEFORE ANYONE RUNS IT.** `tau = rho*cp*dz/c_H`, and the
top layer is **2.758 m** (sinh stretch, `beta` = 2, over a 200 m column):

| `c_H` W/(m^2 K) | `tau` | iterations |
|---|---|---|
| 10 | 13.3 days | 1.38e+07 |
| **40** (the standard Haney value) | **3.33 days** | **3.45e+06** |
| 100 | 1.33 days | 1.38e+06 |

One iteration is **0.0833 s** and the longest run in this tree is 1000. **So it is connected,
correctly sized, and cannot move an ocean on any run this tree can afford** — the same wall as
`HYD_BAROCLINIC_PGF` and `ATM_HYDRO_PGF`. It is written because the surface exchange being ABSENT
and the surface exchange being SLOW are different states of the model, and only the second can be
quoted. The 2.758 m layer is also why the number looks as good as it does: the same `c_H` over a
realistic 50 m mixed layer is **60 days**. A real implementation would distribute the flux over a
mixed-layer depth rather than dumping it in the top cell; this does the simple thing and says so.

It does NOT replace the resolved exchange — `diffusion_t` still moves whatever the closure's `nue`
moves across that interface, which is additive and small (`nue` median **0.0046 m^2/s**,
molecular-scale). `[SCALES]` prints the top prognostic layer thickness unconditionally and the
flux timescale in ITERATIONS when the knob is set. **UNMEASURED.**

### The polar cold bias is a missing phase boundary, and `HYD_T_FREEZE` is SUBSURFACE-ONLY because the surface already has one

**`HYD_T_FREEZE=1`, default 0 = shipped and bit-identical off.** The temperature floor in
`ValueLimitationHyd` was a flat **-4 C**, about 2 C below where seawater freezes, so the model
permits supercooled ocean and stops it at an arbitrary constant. The knob replaces it with
`max(T_f(S), -4 C)`, `T_f` the UNESCO/Millero freezing point (0.000 C at 0 psu, -1.638 at 30,
-1.922 at 35). Cells below 5 psu fall back to -4 C, because ~12 % of this ocean is spuriously
fresh and a naive `T_f` would floor those at 0 C and warm the Arctic by four degrees.

**THE PREMISE THE KNOB WAS WRITTEN ON WAS WRONG, AND THE DEFECT IS BIGGER THAN THE PREMISE**
(2026-09-05). `28857b2` argued that both 1000-iteration arms sit in the 2 C window between `T_f`
and the clamp, "and the clamp is what is holding them". Measured on those two restarts: **EXACTLY
ZERO cells sit at -4 C in either arm.** The clamp was never binding. What is real is the
supercooling itself — of the cells the knob acts on (S >= 5 psu):

| | iter 300 (shared start) | kr0 control @1000 | kr1 metric+Neumann @1000 |
|---|---|---|---|
| min T | -3.387 C | -2.899 C | -3.655 C |
| **cells at the -4 C floor** | **0** | **0** | **0** |
| **supercooled, T < T_f(S)** | **101 136 = 6.34 %** | **79 474 = 4.88 %** | **50 929 = 3.36 %** |
| worst T - T_f | -3.10 C | -2.62 C | -2.96 C |

**THE PAIRED ARMS, 300 -> 500 FROM THE CONTROL'S OWN CHECKPOINT** (`output_f0` / `output_f1`,
24 threads, one pinned binary, both exit 0 with **zero NaN**):

| iteration 500, S >= 5 psu | `HYD_T_FREEZE=0` | `HYD_T_FREEZE=1` |
|---|---|---|
| min T | **-3.224 C** | **-1.912 C** |
| supercooled cells | 85 634 (5.32 %) | **15 282 (0.95 %)** |
| worst T - T_f | -2.944 C | -1.195 C |
| min T 76-90N / mean | -3.224 / -1.767 C | **-1.912 / -0.309 C** |
| mean T | 14.542 C | 14.647 C |
| rms `u` / `v` / `w` | — | **1.3e-05 / 1.6e-05 / 9.4e-06 relative** |
| mean KE | 1.10587e-04 | 1.10586e-04 |

**IT REMOVES 82 % OF THE SUPERCOOLING AND DOES NOT TOUCH THE CIRCULATION.** The velocity components
agree to five figures and the mean KE to six, at 200 iterations — this is a thermodynamic local
repair, not a dynamical change. Max warming in any cell is **+2.93 C**; the largest cooling anywhere
is -0.0002 C, i.e. advective response and nothing else.

**AND THE HEAT IT INJECTS IS FRONT-LOADED, NOT A RUNAWAY.** Flooring is a heat source with no
reservoir — nothing tracks the ice that would have formed — so the obvious worry is unbounded
warming. Measured, arm minus control, mean ocean T: **+0.032 K at iteration 325, then +0.037,
+0.038, +0.041, +0.042, +0.044, +0.044, +0.045 at 500.** Most of it lands in the first 25
iterations (removing the standing supercooled reservoir) and the maintenance flux after that is
~0.5 mK per 25 iterations and shrinking. Both arms still cool overall on the recorded deep-
ventilation trend, the treated one marginally less (-0.083 K against -0.096 K over the 200).

**THE SURFACE IS UNTOUCHED, AND THE REASON RETIRES HALF THE KNOB'S PURPOSE: `t_pole_salt` IS
ALREADY A FREEZING FLOOR, AND IT WINS.** Per level, mean dT over salty cells (i = 40 is the
SURFACE, i = 0 the seafloor):

| level | 40 | 39 | 35 | 30 | 20 | 10 | 0 |
|---|---|---|---|---|---|---|---|
| mean dT | **+0.00000** | +0.058 | +0.093 | +0.097 | +0.096 | +0.103 | **+0.274** |
| cells changed | **101** | 40 380 | 43 019 | 43 413 | 42 241 | 41 537 | 38 521 |

`InitValues_Hyd.cpp:851` clamps the prescribed SST at `t_pole_salt` = **0.993 nd = -1.912 C**, and
`cHydrosphereModel.cpp:219` snapshots that field into `t_surf_fix` and **re-pins `t.x[im-1]` to it
every iteration**. So the ocean surface has carried a freezing floor all along — a CONSTANT one, at
`T_f` for ~34.8 psu — and it overrides the limiter. 2 859 of the 2 961 cells sitting at -1.912 C in
the control are at i = 40; they are that pin, not a coincidence.

**WHICH IS WHERE THE RESIDUAL 0.95 % LIVES.** 2 731 of the 15 282 still-supercooled cells are AT
the surface, and they are supercooled for exactly the reason the knob exists: a cell at 31.6 psu
freezes at **-1.731 C** and the constant pin holds it at **-1.912 C**. **The salinity-dependent
floor cannot reach the one place sea ice actually forms.** Making `t_surf_fix` carry `T_f(S)`
instead of `t_pole_salt` is the follow-up, and it is a change to the surface FORCING rather than to
the limiter.

**FLIPPED ON BY DEFAULT 2026-09-05, AT THE USER'S INSTRUCTION, AS A PAIR** — `HYD_T_FREEZE` and
`HYD_T_FREEZE_SFC` both 0 -> 1, on the four-arm measurement below: together they take supercooling
from **5.32 % to 0.78 %** of the salty ocean with the circulation untouched (rms `u`/`v`/`w` to five
figures, mean KE to six). They are a pair because each alone leaves the other's level set exactly
unchanged. **Setting either variable back to 0 restores the old branch.**
**THE BOTH-DIRECTIONS VERIFICATION IS NOW DONE, AND BOTH DIRECTIONS REPRODUCE THEIR ARM
EXACTLY** (2026-09-06, `output_von` / `output_voff`, same iteration-300 seed as every arm above —
`hyd_restart_0Ma_300.bin` md5 `3736f3f8` plus the atm transfer file — 300 -> 500, 24 threads, one
pinned binary `cli/hyd_ver`; both exit 0 with **zero NaN**):

| | supercooled (sfc / interior / total) | min T | mean T | mean KE |
|---|---|---|---|---|
| `s2`, the measured arm | 50 / 12 539 / **12 589** | -1.9121 | 14.64706 | 1.10586e-04 |
| **`von`, CLEAN ENVIRONMENT** | **50 / 12 539 / 12 589** | **-1.9121** | **14.64706** | **1.10586e-04** |
| `f0`, the shipped branch | 2 731 / 82 903 / **85 634** | -3.2243 | 14.54199 | 1.10587e-04 |
| **`voff`, explicit `=0` on both** | **2 731 / 82 903 / 85 634** | **-3.2243** | **14.54199** | **1.10586e-04** |

**EVERY CELL COUNT IS IDENTITY, NOT AGREEMENT** — to the cell, in both directions — and `min T`,
`mean T` and the convergence monitor's whole row match to every printed digit. `von`'s banner reads
`T_FREEZE=1* T_FREEZE_SFC=1*`, starred as compiled-in and not set in the environment, and its
surface census raises the same 2 742 of 34 641 cells by the same 0.624 C; `voff`'s reads
`T_FREEZE=0 T_FREEZE_SFC=0` unstarred and prints no census line at all.

**AND THE RESIDUAL IS PLACED AGAINST THE SIGNAL RATHER THAN CALLED SMALL**, rms relative difference
over the restart arrays:

| | `t` | `p_dyn` | `u` |
|---|---|---|---|
| reproduction, `von` vs `s2` | **3.1e-09** | 9.0e-04 | 7.3e-04 |
| reproduction, `voff` vs `f0` | **7.3e-10** | 1.5e-04 | 7.6e-05 |
| **knob effect**, `s2` vs `f0` | **1.547e-03** | 8.1e-04 | 6.3e-04 |
| **knob effect**, `von` vs `voff` | **1.547e-03** | 5.6e-04 | 5.5e-04 |

In the TEMPERATURE the reproduction residual is **six orders below the knob effect**, and that knob
effect is `1.547e-03` on the old pair and `1.547e-03` on the new one, to four figures. In `p_dyn`
and `u` the reproduction residual is the SAME SIZE as the "knob effect" — which is the dynamical
inertness measured a second way: neither number is a signal, both are the documented
fixed-thread-count non-determinism, worst in the velocity path exactly where the surviving race is.

*The census used here is validated against the recorded four-arm table before being pointed at the
new arms, and reproduces all four exactly. One correction it needed is worth keeping: a strict
`T < T_f` OVER-counts by 700 cells in `f1` and 683 in `s2`, because a cell the interior floor WROTE
sits at a deficit of ~1e-12 C — round-off through the non-dimensionalisation. A cell held AT the
floor is not supercooled; the tolerance is 1e-9 C.*
**What is settled is the physics**: 200 iterations is 16.7 s from a ThreeCat-era checkpoint, so this
is not a spun-up result, but the knobs are connected, stable, dynamically inert, and remove a defect
that is real and was mis-attributed to a clamp that never fired.
**AND THE VELOCITY PROFILE IS THE OTHER HALF OF THAT INSTRUCTION**: `HYD_METRIC_RADIUS` STAYS 0.
The shipped metric is the only branch whose horizontal velocity decays with depth; every
metric-fixed arm is flat below 11 m and bottom-intensified in rms. See the viscosity-arm subsection
above.

### And the surface half is now measured too: `HYD_T_FREEZE_SFC` removes 98 % of what the interior floor cannot touch

**FOUR ARMS FROM ONE CHECKPOINT, 300 -> 500, 24 threads, all exit 0 with zero NaN.** `f0` neither,
`f1` interior only, `s1` surface only, `s2` both. Supercooled cells are those with `T < T_f(S)` at
`S >= 5 psu`; the SURFACE row is level `im-1`, the prescribed skin:

| arm | **surface** | interior | total | mean T | rms `u`/`v`/`w` |
|---|---|---|---|---|---|
| `f0` neither | 2731 | 82 903 | 85 634 (5.32 %) | 14.54199 | — |
| `f1` interior | **2731** | 12 551 | 15 282 (0.95 %) | 14.64680 | identical to 5 figures |
| `s1` surface | **50** | 82 545 | 82 595 (5.13 %) | 14.54368 | identical |
| **`s2` both** | **50** | 12 539 | **12 589 (0.78 %)** | 14.64706 | identical |

**EACH KNOB ACTS ON EXACTLY ITS OWN LEVEL SET AND NEITHER TOUCHES THE OTHER'S.** The interior floor
leaves the surface count at 2731 — unchanged to the CELL — which turns this morning's structural
argument into a measurement. The surface floor takes it **2731 -> 50, 98.2 %**, and moves the
interior by 0.4 %, which is advection. No arm moves the circulation.

**AT INITIALISATION THE FLOOR RAISES 2742 OF 34 641 SALTY OCEAN SURFACE CELLS (7.9 %), BY UP TO
0.624 C**, and the coldest prescribed SST is exactly `t_pole_salt` = -1.912 C.

**THE 50 SURVIVORS ARE THE LIMIT OF A ONE-TIME FLOOR, AND THEY NAME THE NEXT STEP.** Their median
deficit is **0.0017 C** — the freezing point to rounding — because the floor is built on `c_fix`,
the PRESCRIBED salinity, while the running salinity has drifted. Exactly ONE cell carries a real
deficit: it began at `>= 34.8 psu`, so `T_f(S_fix) <= -1.912` and the floor declined to raise it,
and it has since freshened to **17.17 psu** where the freezing point is **-0.93 C**. Flooring at
the re-pin with the RUNNING salinity would close it. One cell is an argument, not an urgency.

**AND THE FIRST ARM OF THIS KNOB WAS A NULL FOR A REASON THAT WAS NOT THE KNOB** (2026-09-05). It
reported "0 cells raised" because its output directory had been seeded with the restart `.bin`
alone: the atmosphere transfer file was absent, the run fell back to the NASA surface temperature
whose minimum is **-0.01 C**, and nothing was within 1.9 C of a freezing point. The log said
`WARNING: transfer file not found` forty lines above the census line that was being read.
**EIGHTH occurrence of "the answer was in output nobody opened", and the first where the missing
output was a WARNING in the same log.** The census print now reports cells scored, cells skipped as
fresh, the coldest prescribed SST and `max(T_f - SST)` even when negative — so "the floor found
nothing to do" and "the floor had nothing to read" no longer print the same line.

### The ~12 % of spuriously fresh ocean was the SSS file's missing-data sentinel, copied straight in

**`HYD_SSS_FILL=1`, NEW AND DEFAULT ON 2026-09-08; `=0` restores the shipped branch and is
BYTE-IDENTICAL.** `initSalinity`'s NASA branch has two halves. The `Ma>0` half was given a
missing-data guard on 2026-07-18 (`1cba198`) after the polar surface salinity was found sitting at
exactly 0; that write-up recorded *"the Ma=0 2-D branch has the SAME latent sentinel bug"* as its
follow-up (1), and it was never done. **`Ma` = 0 is the slice every ocean run in this tree uses.**

    c.x[i_max][j][k] = sss.y[j][k] / c_35 + c_paleo_nd;      // sss = -32767 where masked

**MEASURED RATHER THAN READ OFF THE SOURCE: 20.5 % OF OCEAN SURFACE CELLS CARRY THE SENTINEL** —
70 % of the ocean north of 60N, 41 % south of 60S, 5-15 % elsewhere in marginal seas; the model's
own new census prints 8816 of 43457 (20.29 %). **And salinity is the ONLY input field affected**:
of the five NASA/reconstruction files, `SurfaceTemperature`, `SurfacePrecipitation`, `v_surface`
and `w_surface` contain no value below -1000 at all, and `SurfaceSalinity` contains 30 234.

**WHY IT REACHES EVERY LEVEL, WHICH IS THE PART THE "SURFACE SALINITY" FRAMING HIDES.** The
sentinel enters as `c_surf` = -32767/`c_35` = **-947** non-dim, and Step 4's linear profile
`c(i) = c_floor*(1-s) + c_surf*s` crosses zero at **s = 0.0011** — between `i` = 0 and `i` = 1. So
every level above the seafloor cell hits the `if (c < 0) c = 0` clamp, and **a sentinel column is
0 psu from `i` = 1 to the surface.** That is exactly the defect the bug register carried as B.8:
*"~12 % of fluid cells below 5 psu, median 0.028 psu, spanning every level i = 0..40 — NOT the
coast-surface artefact the recorded bug describes"*. It is not a coastal artefact and it is not a
surface artefact; it is an ice mask in a data file.

**THE FIX IS THE ONE THE OTHER HALF ALREADY USES**, so the two branches stop disagreeing: the
zonal mean over ocean cells with VALID data, with the nearest-valid-row fill for fully masked
rows, computed once and used by both — as the `Ma>0` profile, and as the per-cell fill value at
`Ma` = 0. No new constant.

**FROM SCRATCH, `nm` = 2, 1 thread, both arms exit 0. 3-D census over 1 642 794 fluid cells:**

| | < 5 psu | < 30 psu | median | **mean** |
|---|---|---|---|---|
| **shipped** (`HYD_SSS_FILL=0`) | **13.73 %** | 21.86 % | 34.564 | **28.601 psu** |
| **repaired** (default) | **0.02 %** | 0.44 % | 34.625 | **34.499 psu** |

**The shipped ocean was 6 psu fresh in the MEAN.** The repaired mean is 34.50 against Earth's
34.7.

**AND IT UNBLOCKS TWO KNOBS, ONE OF THEM UNPREDICTED.**

| | shipped | repaired |
|---|---|---|
| `HYD_PHYDRO_SALT` plausibility floor, cells rejected per call | 269 637 | **19 607 (-93 %)** |
| `HYD_T_FREEZE_SFC` census: surface cells raised | 2742 of 34641 | **9627 of 43457** |
| ... of which skipped as < 5 psu | **8816** | **0** |

The floor's fallback to `r_water` at a rejected cell puts a density DISCONTINUITY next to its
salty neighbour, **manufacturing the very horizontal gradient the salt-aware `p_hydro` is built to
provide** — which is why this was the prerequisite for `HYD_BAROCLINIC_PGF` rather than a
follow-up. And the surface freezing floor was blind to a fifth of the ocean surface: **the 8816
cells its own census reported as "skipped as < 5 psu" ARE the sentinel cells**, and that line has
been printing in every log since 2026-09-05.

**WHAT IS LEFT IS NOW SMALL, AND IT IS THE OTHER RECORDED FOLLOW-UP.** 0.44 % of fluid cells below
30 psu, median 28.3 psu, **62 % of them adjacent to land or seafloor** — the coast-adjacent
artefact of the same 2026-07-18 note, a real defect two orders of magnitude smaller than the one
it had been conflated with.

**⚠ ONLY FROM-SCRATCH RUNS SEE THIS.** `load_state` overwrites `c`, so **every existing checkpoint
in this tree — including `hyd_restart_0Ma_300.bin`, the seed of every ocean arm since
2026-09-04 — carries the fresh field.** Any measurement of what the repair does to a CIRCULATION
has to start from scratch, and none has been made: what is measured here is the initial state.
Off-branch verified at 1 thread from scratch, 18 of 18 written files byte-identical including the
364 MB restart.

### The ocean's KE ramp was ~90 % a cold-start ramp re-firing on every restart

**`apply_barotropic_mode_split` MEASURED ITS RAMP WITH `iter_n`, AND THE HYDROSPHERE LOOPS
`for(iter_n = 1; iter_n <= nm; ...)`, SO ITER_N RESTARTS AT 1 ON EVERY RESUME** (2026-09-07,
`19d1187`). The ramp exists to bring the imposed depth-mean in over `N_ramp` = 120 iterations so
that the full `u_bt` does not shock a near-zero from-scratch field (the CFL runaway at iteration
65-69). **A restart is not a cold start**: its field already carries the barotropic mode at full
strength, and the ramp tore it back down to `iter_n`/120 and spent 120 iterations putting it back.

Same `iter_n` / `total_iter_count` asymmetry as the VTK-stamping bug recorded in `UtilsHyd.h`,
which is why that file stamps with `total_iter_count`. Fixed the same way. The seed call before
the loop stays on `iter_n`, which is what distinguishes it from the in-loop call.

**FOUND WITH `HYD_KE_SPLIT=1`** (new, print-only, default off), which splits the same
cos-lat/dz-weighted mean KE the convergence monitor reports into the PINNED depth-mean part and
the FREE deviation part, and cross-checks against that monitor exactly (1.105863e-04 against
`convergence_hyd.csv`'s 0.000110586). 300 -> 500 restart, 24 threads, mean KE [m2/s2]:

| | | iter 325 | iter 500 | change |
|---|---|---|---|---|
| **BEFORE** | barotropic | 3.751e-05 | 8.142e-05 | **+117 %** |
| | baroclinic | 1.856e-05 | 2.916e-05 | +57 % |
| | **TOTAL** | 5.607e-05 | 1.106e-04 | **+97 %** |
| **AFTER** | barotropic | 7.694e-05 | 8.288e-05 | **+8 %** |
| | baroclinic | 2.679e-05 | 3.119e-05 | +16 % |
| | **TOTAL** | 1.037e-04 | 1.141e-04 | **+10 %** |

The pinned mode now starts AT the level the buggy run took 120 iterations to climb back to, and
the buggy climb stopped dead at total iteration ~445 — exactly where `iter_n` reached 120.

**CONSEQUENCE FOR EVERY OCEAN NUMBER IN THIS FILE: THE APPARENT KE RAMP OVER THIS WINDOW FALLS
FROM +97 % TO +10 %, SO ROUGHLY NINE TENTHS OF IT WAS THIS ARTEFACT.** Every ocean KE-drift figure
in this tree that was measured FROM A RESTART is affected, **including the 1000-iteration pair
above whose drift (1.29 % control against 2.08 % repaired) and whose `converged = 0` conclusion
this file quotes.** Those need re-measuring before they are quoted again.

**WHAT SURVIVES.** The BAROCLINIC deviation still climbs **+16 % over 175 iterations**,
monotonically and without the 2dt parity alternation the pinned mode shows. The ocean's missing
velocity-proportional momentum sink is real; it was just far smaller than the instrument said.
Fresh-run branch byte-identical, 16 of 16 written files, 1 thread, `restart_from_iter` = -1 —
where `total_iter_count == iter_n` the fix is a no-op by construction and measures so.

### The momentum sink is now written — `HYD_BC_DRAG`, on the component the barotropic split leaves alone

**`HYD_BC_DRAG=<r in 1/s>`, default 0.0 = off and byte-identical** (2026-09-07, `94b4b66`). The
ocean's horizontal momentum equation is `rhs_{v,w}` = -PGF - advection + diffusion (+ wind stress,
+ Coriolis), so its only sink is viscous diffusion, which damps GRADIENTS and not the large-scale
wind-driven flow. The atmosphere converges partly because it HAS a Rayleigh drag
(`rayleigh_kf` = 1/86400); the ocean had no equivalent.

**WHY THE DEVIATION AND NOT THE FULL VELOCITY.** `apply_barotropic_mode_split` re-pins each
column's depth-MEAN to the prescribed `v_bt` every iteration and leaves the deviation alone, so a
drag on the full velocity has its barotropic part erased by the next re-pin.
**THAT RETIRES A RECORDED CONCLUSION**: the 2026-07-18 A/B saw `-r*(v,w)` bite 28 % and then
"recover", and recorded the drag as FAILING with the follow-up that friction must go INSIDE the
Stommel solve instead. Measured with `HYD_KE_SPLIT` that reading does not hold — the drag was
working on the only component it can reach and KE returned to the floor set by the pinned mode.
And `project_barotropic` runs ONCE before the loop and its solve already HAS a friction parameter
(`eps` = 3.0e-6 in `cTp`/`cTm`/`cP`), which sets the pinned CONSTANT and so cannot address a
growth that lives in the deviation. `damp_baroclinic_deviation()` damps `v` and `w` toward the
column mean rather than toward zero; order relative to the split is immaterial, they act on
orthogonal parts.

**SWEEP, 300 -> 500 from the same checkpoint, 24 threads, one pinned binary, KE split on in every
arm, all exit 0:**

| `r` [1/s] | baroclinic @325 | @500 | change | barotropic @325 | @500 |
|---|---|---|---|---|---|
| off | 2.679e-05 | 3.119e-05 | **+16.4 %** | 7.694e-05 | 8.288e-05 |
| 0.01 | 2.648e-05 | 2.977e-05 | +12.4 % | 7.701e-05 | 8.318e-05 |
| 0.03 | 2.588e-05 | 2.733e-05 | +5.6 % | 7.715e-05 | 8.377e-05 |
| **0.10** | 2.390e-05 | 2.164e-05 | **-9.5 %** | 7.764e-05 | 8.555e-05 |

**Monotone in `r`, and at 0.10 the baroclinic KE DECLINES — the growth is arrested and reversed,
the first time anything in this tree has stopped the ocean's KE climbing.** The arrest threshold
is between 0.03 and 0.10, about `r` = 0.05. The pinned mode moves +0.9 % across the whole sweep,
which is the orthogonality claim measured rather than argued.

**READ THE STRENGTH AS A NUMERICAL KNOB, NOT AS BOTTOM FRICTION.** One ocean iteration is
0.0833 s, so an e-folding of `tau` seconds is `tau`/0.0833 iterations: 30 days is 3.1e+07, one day
1.0e+06, one hour 4.3e+04. **The arrest value `r` = 0.05 is `tau` = 20 s = 240 iterations — five
orders of magnitude stronger than a defensible interior or bottom drag.** The longest ocean run in
this tree is ~1000 iterations, so anything that visibly acts here is far outside the physical
range. Same wall, and the same honesty, as `HYD_A_H`. Horizontal only — the radial component has
its own history and is pinned to zero at both radial walls. Off-branch verified at 1 thread,
300 -> 320, 15 of 15 written files byte-identical. **Default stays 0.0**: what is measured is 200
iterations, and the value that acts is not a physical one.

## The radial velocity runs away, and it is `ATM_BUOY_CONSISTENT=1` — REVERTED 2026-09-14

**`max u-component` GROWS NEAR-LINEARLY IN EVERY LONG RUN IN THIS TREE** — 0.088 m/s at iteration
120 to **1.296 at 620** — and it is identical in `output_ms600on`, `output_ms600ctl` and
`output_tr600d`, i.e. independent of the tropopause fix, of `ATM_V_MASSBAL_STRIDE` and of
`ATM_CELLS_U_FROM_PSI`. For a large-scale vertical velocity that is three orders too big:
continuity against the cells wants ~1e-3 m/s.

**FROM-SCRATCH PAIR, ONE VARIABLE, ONE BINARY** (2026-09-11; `output_tr600d` IS the `=1` arm, so
only the `=0` arm had to be run — 62 min, not two hours; both exit 0, zero NaN):

| iter | 60 | 140 | 260 | 380 | 500 | **620** |
|---|---|---|---|---|---|---|
| `ATM_BUOY_CONSISTENT=1` (default then; NOT now) | 0.0648 | 0.1044 | 0.3017 | 0.6367 | 0.9842 | **1.2966** |
| **`=0`** | 0.0595 | 0.0439 | 0.0340 | 0.0312 | 0.0282 | **0.0253** |

Growth over iterations 320->620: **`=1` gives +2.79e-03 m/s per iteration, `=0` gives -2.47e-05.**
The shipped branch does not merely grow more slowly — it **DECAYS**, monotonically from iteration
60, settling near 0.025 m/s. **51x at iteration 620.**

**AND REMOVING IT COSTS THE CIRCULATION NOTHING MEASURABLE.** At iteration 600 the two arms'
detrended cells agree within **0.4 %** at all six latitudes, **peak heights are IDENTICAL at every
latitude**, and closure matches to four decimals; at iteration 200 they agree to every printed
digit.

**WHY THE 2026-09-09 ACCEPTANCE DID NOT SEE IT.** That flip was judged on `max w_u` (30.804076,
"the same value to six decimals, so the CFL guard is nowhere near touched"), precipitation,
pattern `r` and the band p05 ageostrophic residual. **`max u-component` — the radial velocity, the
component that runs away — was not among them**, and `max w_u` is a different component which
genuinely did not move. The flip's benefit (residual 0.996 -> 0.336, the force reaching momentum
through the model's own elliptic pressure) is real and is not in question. Its cost was never
measured. **THE DEFAULT WAS NOT CHANGED HERE, AND IT WAS CHANGED THREE DAYS LATER** — on
2026-09-14, at the user's instruction, after the same field was scored against what the model's own
`Psi` requires: 1.19 mm/s rms against the `u` array's 0.58-0.84, a factor of ~500, with the `=0`
branch landing on the requirement to 20 %. See the yardstick table under
*The ported A/B knobs* above. **`ATM_BUOY_CONSISTENT=1` restores the flipped branch.** This tree
flips on measurements, in both directions, and this is the first default it has flipped back.

**CONSEQUENCE FOR EVERY LONG RUN: the runaway destroys the cells' VERTICAL structure by iteration
~60.** `ATM_CELL_ROT_DIAG`'s polar ascent/descent boundary prints four times in a 600-iteration run
and then 56 times as *"zonal-mean u does not change sign between 60 and 90 deg"*. So a glyph plot
or a rotation reading past iteration ~60 is measuring the runaway, not the circulation.

### The mechanism: the pressure opposes only 24 % of the buoyancy

**`ATM_UBUD_BALANCE=1`, new 2026-09-11, print-only, default off.** The `max|term|` table beside it
CANNOT answer this question — those six maxima sit in six different cells. This reports, over
fluid cells, the rms of each `rhs_u` term, their correlation, the regression slope, the
cancellation achieved and the rms NET. `output_ubal2`, iterations 640/660/680, and `output_bc0`:

| | `CONSISTENT=1` | `=0` |
|---|---|---|
| rms `ubud_buoy` | **3.894** | 7.7e-06 |
| rms `ubud_pgf` | 1.169 | 0.901 |
| **corr(pgf, buoy)** | **-0.751** | *degenerate* |
| **slope(pgf on buoy)** | **-0.238** | *degenerate* |
| **cancellation** | **0.204** | *degenerate* |
| **rms NET `rhs_u`** | **3.099 = 0.796 of the larger** | 0.903 |

**THEY DO ANTI-CORRELATE — THE ELLIPTIC ROUTE WORKS — AND THE PRESSURE RESPONDS WITH LESS THAN A
QUARTER OF THE REQUIRED AMPLITUDE.** Only 20 % of the buoyancy is cancelled locally; **80 %
survives as net radial force**, and that net is CONSTANT (3.106 / 3.103 / 3.099), which is exactly
why `u` grows LINEARLY rather than exponentially or saturating.
⚠ **The slope and cancellation columns on the `=0` branch divide by the variance of a 7.7e-06
field and are meaningless** — quote only the two rms columns and the net there.
⚠ **The maxima give the OPPOSITE answer and are wrong**: `ubud_pgf` max 29.6 against `ubud_buoy`
max 12.4 suggests the pressure dominates 2.4x, where by rms the buoyancy is **3.3x larger**.

**`ATM_PROJECT_IN_LOOP` DOES NOT ARREST IT.** `output_pl0`/`pl1`, 600->700, 10 sweeps: `max|u|`
1.527 against 1.525, **0.16 %**. The in-loop velocity projection removes **5.5 %** of the
divergence per call (9.563e-02 -> 9.032e-02). And the divergence is **100 % RADIAL** — the
`ratio rms/radial` drifts 0.845 at iteration 20 to **1.00 by 200** and stays there while the rms
grows 1.77e-03 -> 9.31e-03.

**THIS IS THE FOURTH INDEPENDENT MEASUREMENT POINTING AT THE SAME PLACE.** The meridional
`pgf`/`coriolis` = 2.5e-05 (*There is no thermal wind*); the projection removing 45-53 % of what it
should and getting WORSE as the solver converges (*The projection's shortfall is ADJOINTNESS*);
the cell budget's `pgf` = -2.4e-09 against `coriolis` = -4.2e-05; and now 24 % opposition of a body
force. **This model's pressure cannot answer a body force.** That these are ONE defect is NOT
proven — it has not been tested — but four measurements now converge on it.

### And the 24 % was measured through a CLAMP: `p_dyn_ceiling` has been binding since iteration ~400

**THE PRESSURE'S AMPLITUDE WAS NOT SOLVER-LIMITED, IT WAS CLAMP-LIMITED, AND EVERY RUN HAS BEEN
PRINTING IT** (2026-09-12, from `output_lsbal` / `output_ubal2` — both already on disk — plus two
new arms). `PressureSolverAtm.h`'s ceiling carries a counter and a `*** CEILING BINDING ***`
marker, added on 2026-09-06 precisely because *"the first repair that works will hit the clamp
before it shows a circulation, and would otherwise look like a null."* **That is what happened,
and the marker was in the log.** *Twelfth occurrence of "the answer was in output nobody opened",
and the first where the output was a warning the previous session had asked for.*

| 600 from scratch, current defaults (`output_tr600d`) | iter 20 | 120 | 320 | 420 | **~400 on** | 600 |
|---|---|---|---|---|---|---|
| `max\|p_dyn\|` pre-clip | 7.9e-04 | 1.8e-02 | 1.1e-01 | 1.8e-01 | **pegs at 3.0** | **3.076** |
| cells clipped | 0 | 0 | 0 | 0 | 132 -> | **128 644 = 4.80 %** |

**IT BINDS IF AND ONLY IF `ATM_BUOY_CONSISTENT=1` — SO SINCE THE 2026-09-14 REVERT IT DOES NOT
BIND AGAIN, AND "neither clamp binds today" IS TRUE ONCE MORE.** Read every pressure-amplitude
measurement dated 2026-09-09 to 2026-09-13 as taken through a clamp; on the current default they
are not. At 600 from scratch, `max|p_dyn|` is
**4.3e-03** (`output_vw0`), **4.2e-02** (`output_bcs0`) and **1.7e-02** (`output_sp600ctl`) — all
three `=0` arms, never one clipped cell, and the 1.7e-02 is exactly the 0.017 this file quotes as
"176x below the ceiling". With `=1` it is **3.076, pegged**, and `output_bc0` (a `=0` restart FROM
the clipped state) shows the field decaying back through the ceiling, 7254 clipped cells -> 0 in
~120 iterations. **So "neither clamp binds today" was a statement about the PRE-FLIP branch and
stopped being true on 2026-09-09**; the paragraph in *`p_dyn` is not in the units this tree has
always said it is* is corrected accordingly. The clipping is localised: the `ubud_pgf` extremum is
pinned at **exactly -29.629630** in both arms at every checkpoint, at DIFFERENT cells each time,
always the Antarctic coastal ground layer at 38 m (74-80S, 92-131E) — a saturated plateau whose
value is set by the clamp and not by the field.

**FOUR ARMS, 600 -> 680 from `output_tr600d`'s checkpoint (md5 `ad8d87f6`), 24 threads, ONE
VARIABLE PER EDGE, all exit 0 with ZERO NaN** and `max w_u` 22.95 against the +-100 clamp in all
four. `ATM_PDYN_CEILING=50` is above the ~40 non-dim a geostrophically balanced mid-latitude field
needs; `cli/atm` with `ATM_PRESS_LINE_SOLVE` unset is byte-identical to `atm_rot600`, which is what
makes `pdc_pw` a legitimate partner for `ubal2`:

| iteration 680 | solver | ceiling | `max\|p_dyn\|` | clipped | **rms `pgf`** | corr | **cancellation** | **NET / larger** | `max\|u\|` |
|---|---|---|---|---|---|---|---|---|---|
| `ubal2` | pointwise | 3.0 | 3.076 | **5.35 %** | 1.169 | -0.751 | 0.2038 | 0.7959 | 2.5981 |
| `lsbal` | line | 3.0 | 3.415 | **7.60 %** | **1.116** | -0.820 | 0.2159 | 0.7837 | 2.5854 |
| `pdc_pw` | pointwise | **50** | 4.120 | **0** | 1.263 | -0.773 | 0.2285 | 0.7712 | 2.5981 |
| **`pdc_ls`** | **line** | **50** | **6.853** | **0** | **1.418** | **-0.857** | **0.2908** | **0.7089** | 2.5840 |

**THE CLAMPED ARMS ARE PINNED AND THE RELEASED ONE IS STILL CLIMBING.** Over 640/660/680 the
pointwise-clamped `rms pgf` reads 1.168 / 1.169 / 1.169 — FLAT — the line-solve-clamped one
**FALLS** 1.148 / 1.129 / 1.116, and the released line solve **RISES** 1.255 / 1.339 / 1.418 with
cancellation 0.2381 / 0.2670 / 0.2908, monotone and not converged at the end of the arm.

**AND THEY ARE SUPER-ADDITIVE, WHICH IS THE ATTRIBUTION.** On `rms pgf`: the ceiling alone
**+8 %**, the line solve alone **-5 %**, together **+21 %**. On cancellation: +12 %, +6 %, together
**+43 %** where additive would be +18 %. The released line solve reaches `max|p_dyn|` **6.853
against the pointwise 4.120, 1.66x** — so the converged column mode is exactly the thing that
wants the amplitude, and the clamp was exactly what stopped it. **NINTH CANCELLING PAIR IN THIS
TREE, and the commit that introduced the line solve named the wrong partner**: it wrote that the
solver fix and the ADJOINTNESS fix are a pair. The partner is the CLAMP.

**SO YESTERDAY'S CONCLUSION IS CORRECTED.** *"The pressure tracks the buoyancy's SHAPE much better
and its AMPLITUDE barely moves, so the binding constraint is the amplitude and the amplitude is set
by the wide-gradient correction, so the face-consistent correction is the other half"* — the shape
half stands (corr -0.751 -> -0.820 -> -0.857), the amplitude half was measured through a clamp and
is **NOT established**. A face-consistent correction is no longer the evidenced next step.

**WHAT IT DOES NOT DO, AND THIS IS THE LIMIT THAT MATTERS: THE RUNAWAY IS NOT ARRESTED.**
`max|u|` is **2.598102 against 2.598105** between `pdc_pw` and `ubal2` — identical to six figures,
so the ceiling ALONE moves the radial velocity by nothing — and `pdc_ls` gives 2.5840 against
`lsbal`'s 2.5854, **-0.06 %**. Growth per iteration over 600-680 is 2.42e-03 pointwise against
2.22e-03 with the line solve, an 8 % reduction where 100 % is needed. **71 % of the buoyancy still
survives as net radial force even in the best arm**, and 80 iterations is 16 s of physical time —
far too short for a 0.796 -> 0.709 change in the net to show in an integrated velocity.
Precipitation is 953.1-953.4 mm/a in all four and `Psi` is identical to four figures at every
checkpoint: null, as every dynamical arm in this tree is.

**THE 600-ITERATION FROM-SCRATCH ARM IS RUN, THE RELEASED CEILING IS STABLE, AND IT BUYS NO
CIRCULATION** (2026-09-12, `output_pdc600` against `output_tr600d`, `ATM_PDYN_CEILING=50` the ONE
variable, both `nm` = 600 from scratch, 24 threads, 63 min). Exit 0, **zero NaN, ZERO ceiling-
binding events in all 600 iterations**, straight through **155, 357 and 483** — the three
documented failure points, and 483 is the runaway the ceiling was lowered 10.0 -> 3.0 for:

| iteration 600 | `tr600d` ceiling 3.0 | **`pdc600` ceiling 50** |
|---|---|---|
| `max\|p_dyn\|` | **3.076, pegged** | **5.413** (+76 %) |
| cells clipped | **128 644 = 4.80 %** | **0 = 0.0000 %** |
| **rms `p_dyn`** | **1.045** | **1.248 (+19 %)** |
| cancellation(pgf, buoy) | ~0.204 | **0.2348**, still climbing |
| rms NET `rhs_u` / larger | ~0.796 | **0.7650** |
| **`div(u)` rms** | 9.014e-02 | **8.921e-02 (-1.0 %)** |
| **`max\|u\|`** | **1.296572** | **1.296571** |
| `max w_u` | 23.294676 | 23.294667 |
| **mean KE m2/s2** | **19.4008** | **19.3992** |
| mean T | 249.115 | 249.115 |
| Precip / `r` | 953.0 / +0.459 | 953.3 / +0.460 |

**SO THE CLAMP TRUNCATES 4.8 % OF THE GRID AND THE MODEL IS INDIFFERENT TO IT.** The pressure field
plainly changes — +76 % on the maximum, **+19 % on the global rms**, 128 644 cells no longer
truncated — the buoyancy balance improves, `div(u)` falls 1 %, and **the global kinetic energy is
identical to 0.008 % and every printed prognostic to five or six figures.** `max|u|` agreeing to
seven digits is not a coincidence of a single cell either: mean KE is a cos-lat volume mean and it
does not move.

**AND THE CANCELLATION QUESTION IS ANSWERED: IT KEEPS CLIMBING AND HAS NOT CONVERGED AT 600.**
From scratch, monotone: **0.0234 / 0.0497 / 0.0716 / 0.0906 / 0.1077 / 0.1353 / 0.1645 / 0.1903 /
0.2136 / 0.2348**, with `corr(pgf, buoy)` -0.41 -> **-0.76** over the same window. The reason is
visible in the two rms columns: **`rms buoy` SATURATES at 3.89 by iteration ~360 and `rms pgf` is
still rising at 1.32** — the cancellation improves because the pressure is still catching up, not
because the buoyancy is shrinking. The 80-iteration restart arm cross-checks it: `pdc_pw` read
0.2285 at iteration 680 against this run's 0.2348 at ~560.

**WHAT THE CLAMP WAS AND WAS NOT.** It was BINDING, contrary to what this file said; releasing it
is SAFE over a full run at 17x the shipped value; it was contaminating the amplitude measurement,
which is why yesterday's "the amplitude barely moves" conclusion had to be withdrawn. It was
**not load-bearing in either direction** — neither holding the model together nor holding the
circulation back. *Which is this tree's dominant pattern arriving at the pressure clamp: the model
does not respond to a better pressure, for the same reason the meridional `pgf` is 2.5e-05 of
Coriolis and four other measurements say the pressure cannot answer a body force.*

**NOTHING IS FLIPPED.** `ATM_PDYN_CEILING` stays at its shipped phase-dependent value: 600
iterations is 120 s of physical time, the arm carries `ATM_CELLS_FROM_PSI=1`, `_VW=0.25` and
`ATM_TROPO_INDEX_FIX=1` — none of them defaults — and a knob that changes no prognostic is not a
reason to move a stabiliser that was installed against a NaN. What it IS is a clearance: the
release can be used as an instrument without fear, and any future repair that needs a real pressure
field will not be silently truncated by it.

### And the glyphs: plot `uv_plot`, never `u-v-Cell`

**THE POLAR CELLS TURN THE RIGHT WAY AND THE GLYPH FIELD WAS THE PROBLEM** (2026-09-11, found by
the user looking at the plot). The zonal slice writes TWO vector fields, and its geometry is
**X = height, Y = latitude**, with one plot unit worth **555x** more metres along Y than along X.

`u-v-Cell` writes raw m/s into that geometry — it matches the written scalars exactly, checked at
four points, so nothing is mis-written — but its arrows therefore do not point along the DRAWN
flow. Measured from `output_rotf`'s own POINTS block: it draws the northern Ferrel cell rotating
**WITH** Hadley instead of against it, and the southern polar cell at 2.87e-02, an order of
magnitude weaker than any other band. `uv_plot`, which is scaled into plot coordinates, gives
**all six senses correct**. `u-v-Cell`'s own comment already says it is "close to useless as a
glyph here"; the trap is that it has the obvious-looking name.

## The projection's shortfall is ADJOINTNESS, and converging the solver makes it WORSE

**`ATM_PROJ_CONSISTENCY=1`, new 2026-09-06, print-only, default off.** This tree concluded, BY
ELIMINATION, that "the solver converges to a fixed point that is not divergence-free, and more
relaxation converges to it harder". The elimination was sound and the conclusion is now measured
directly — and its second clause is exactly backwards.

**THE SUSPECT, READ OFF THE SOURCE.** At convergence the Jacobi update (`PressureSolverAtm.h:492`)
satisfies `Lc(p) = div_src`, with `Lc` the **COMPACT** 7-point Laplacian
`(p[i+1] - 2p[i] + p[i-1])/dr^2`, because `denom = 2*(num1+num2+num3)`. But the velocity correction
(`:1063` in the loop, `:1132` in `project_initial_velocity`) applies the **WIDE** gradient
`(p[i+1] - p[i-1])/(2dr)`, so what the divergence operator sees subtracted is
`Lw(p) = div(grad_wide p)` — on the same stencil `(p[i+2] - 2p[i] + p[i-2])/(4dr^2)`, **a different
operator**, which decouples even from odd points and annihilates the Nyquist mode exactly. The
probe rebuilds both from the model's own `p_dyn` and `aux`, with the solver's own metric
coefficients, over cells whose entire 13-point stencil is fluid.

**THREE ARMS, 200 OUTER SWEEPS x `ATM_PROJ_SWEEPS` RELAXATIONS, 8 threads, `rms div_src` =
5.370e-03 in ALL THREE** (same initial field; the arms differ only in relaxation):

| relaxations | solver residual \|Lc-div\| | **removed by the SOLVER** | correction leaves \|div-Lw\| | **removed by the CORRECTION** | `div(u)` after |
|---|---|---|---|---|---|
| **200 (shipped)** | 1.610e-03 | **70.01 %** | 2.505e-03 | **53.36 %** | 3.014e-03 |
| 2 000 | 4.917e-04 | 90.84 % | 2.785e-03 | 48.14 % | 3.376e-03 |
| **10 000** | **9.848e-05** | **98.17 %** | 2.940e-03 | **45.26 %** | **3.586e-03** |

**THE SOLVER CONVERGES PERFECTLY WELL — 98.2 % — AND THE APPLIED CORRECTION GETS MONOTONICALLY
WORSE AS IT DOES**: 53.4 -> 48.1 -> 45.3 %, with `div(u)` after the projection RISING
3.014e-03 -> 3.586e-03. That is the adjointness defect isolated, and it is sharper than "the gap
stays put". The mechanism follows: as the solver converges, `p_dyn` satisfies the COMPACT operator
ever more exactly, including at the grid scale where compact and wide differ most, so the WIDE
gradient applied to it removes less and less. **Relaxing harder does not converge toward a
divergence-free velocity; it converges toward a pressure that is right for an operator the
correction does not use.**

**SO THE STANDING CONCLUSION IS CORRECTED.** The fixed point is not "not divergence-free" — it is
the exact solution of the solver's OWN operator, and the velocity correction uses a DIFFERENT one.
This also explains the sign of `ATM_PROJ_SWEEPS` being measured **negative** (-0.04 % at 10x,
-0.07 % at 100x on `Psi(ground)`), which was read as inertness with a rounding-level sign: it is
this effect, and it is real.

**AND THE NAMED REPAIR IS NOW MEASURED, AND IT IS NOT THE CURE** (2026-09-08). The probe also
forms `u_new = aux - grad_wide(p)` at centres, interpolates it to FACES with the Rhie-Chow term at
unit coefficient, and takes the face divergence — the quantity a staggered projection would make
zero. On a uniform grid the algebra closes: the bracket's face difference is exactly `Lc - Lw`, so
the face divergence of the corrected field should be `div_wide(u*) - Lc(p)`, i.e. the SOLVER's
residual, and a face projection would inherit 98 % instead of 45 %. **It does not hold here.**

| relaxations | solver | correction CENTRE | **correction FACE** |
|---|---|---|---|
| 200 | 70.01 % | 53.36 % | **50.24 %** |
| 2 000 | 90.84 % | 48.14 % | **48.96 %** |
| 10 000 | 98.17 % | 45.26 % | **46.52 %** |

**THE FACE FIGURE TRACKS THE CENTRE ONE, NOT THE SOLVER, AND DEGRADES WITH CONVERGENCE THE SAME
WAY.** The identity assumes a UNIFORM metric; here the metric factors sit INSIDE the gradient
(`exp_rm` at the cell, not at the face) and the operator carries the extra first-derivative `num_a`
from the stretch curvature. **So the shortfall is not the centre-vs-face choice, and a staggered
rewrite bought on that argument would have delivered ~46 % where 45 % stands today.** Tested at
unit Rhie-Chow coefficient, which is the natural choice for a pure projection because the
correction IS `-grad p`; a different `d_f` was not swept, so what is refuted is the repair AS
NAMED, not every possible face scheme.

**AND THE OBVIOUS REPAIR IS RULED OUT BY THE SOLVER'S OWN COLOURING, WHICH IS WHY THIS SECTION
STOPS HERE.** The natural fix — build the Poisson operator as the exact composition of the
discrete divergence and gradient actually used, i.e. make it WIDE — cannot be solved by this
solver: a `+-2` stencil leaves `(i+j+k)` parity UNCHANGED, so every stencil neighbour shares the
cell's own colour and red-black Jacobi decouples into eight independent sub-grids that never
communicate. **The wide operator and red-black relaxation are incompatible by construction.** The
repair proposed here was the other direction — make the CORRECTION consistent with the compact
operator by applying it at FACES (a staggered / Rhie-Chow momentum-interpolation projection) —
**and that has now been measured and is NOT the cure; see the table above.** It is not written,
and on this evidence it should not be.

*`ATM_RHIE_CHOW` is not that repair and does not become it.* It adds a `D4` term to the divergence
which damps the checkerboard; it does not make `div.grad` equal the operator being inverted, which
is why it measured null on `Psi(ground)` and why that null is structural.

**ONE CONFOUND WAS CHECKED AND ELIMINATED BY MEASUREMENT RATHER THAN ARGUMENT.** The solver CLAMPS
`div_src` at `denom*p_dyn_cap` (`:456`) before it ever sees it, so `Lc(p)` converges onto the
CLAMPED value and differencing against the raw divergence would charge the clamp to the solver. The
probe applies the same clamp and counts it: **0 cells clamped, 0.00 %**, so the clamp is not
involved at all here and the numbers above are unaffected. *(The first version of the probe did
difference against the raw value; it read the same 70.01 % / 53.36 %, because nothing clamps.)*

**WHAT THIS IS AND IS NOT.** It IS: the projection's shortfall attributed, on the model's own
field, to a named operator inconsistency, with a monotone three-point response and a mechanism that
predicts its direction; and one standing conclusion in this file corrected. It is **NOT** a repair,
and it is measured only at the INITIAL projection, where `aux` holds a velocity. In the time loop
`aux` holds a TENDENCY, so the same probe there would be measuring a different thing and has not
been run.

## The surface turbulent flux is 10-56 W/m2, it COLLAPSES, and the model rains four times what it evaporates

**THE SURFACE ENERGY LEAK IS NOW A NUMBER** (2026-09-06, unconditional print at the end of
`waterVapourEvaporation`). This file recorded both halves of the surface exchange as open and
neither as sized: the balance in `MultiLayerRadiation` DEBITS the surface `c_H*(T_s - T_air1)` and
nothing credits it to the air, and `waterVapourEvaporation` moistens levels 0..3 and **never writes
`t`**, so the phase change removes no enthalpy either. The surface balance is closed BY
CONSTRUCTION — it is solved for `T_s` — so the non-conservation is invisible there and shows up
only as energy the atmosphere never receives.

| | model | Earth |
|---|---|---|
| sensible `c_H*(T_s - T_air1)` | **3.2 - 4.0 W/m2** | ~20 |
| latent `lv*E` | **6.4 - 51.9 W/m2** | ~80 |
| **total leaked** | **10 - 56 W/m2** | ~100 |
| mean `T_s - T_air1` | **0.21 - 0.26 K** | ~1.3 K at this `c_H` |

**THE LEAK IS SMALL, AND NOT BECAUSE THE COUPLING IS NEARLY CLOSED — BECAUSE BOTH FLUXES ARE FAR
TOO SMALL.** Crediting them to the air is a ~15 W/m2 repair, not a ~100 W/m2 one, and the larger
defect is upstream of the coupling. `c_H` = 15 W/(m2 K) is a defensible bulk coefficient; what is
wrong is that the model's surface-to-air temperature difference is **0.21 K where Earth's needs
~1.3**. *That is D.3's defect measured from the other side*: level 0 is relaxed onto `t_eq` at
`omega_teq` = 0.20/iteration and level 1 is dragged with it, so the surface layer is nearly
isothermal and a bulk flux proportional to `T_s - T_air1` has almost nothing to act on.

**AND THE LATENT HALF DOES NOT SETTLE, IT COLLAPSES — 8x IN FOUR ITERATIONS.** Per call, the
implied evaporation: **649.7 -> 184.6 -> 79.8 mm/a**, against Earth's ~1000.

**THE CAUSE IS THE MOISTENING, AND ITS OWN COMMENT PREDICTED THIS BEFORE THE PROBE EXISTED.**
`ATM_EVAP_SPREAD`'s note records that the shipped update is not the one its comment describes:
level 0 RELAXES toward equilibrium while levels 1..`n_spread` take an **absolute addition** of
`c_eq*weight` every iteration, ungated and independent of how moist they already are, so "levels
1..3 over ocean ratchet to saturation within a few iterations and stay pinned there". A Dalton
evaporation is driven by the vapour-pressure DEFICIT, so saturating the air it moistens switches it
off. Three arms, `nm` = 10, 8 threads, implied evaporation in mm/a per call:

| `ATM_EVAP_SPREAD` | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| **0 (shipped)** | 649.7 | 184.6 | **79.8** | **62.1** | 71.5 | 93.8 |
| 1 (deficit form) | 649.7 | 309.3 | **235.6** | **225.8** | 236.4 | 257.9 |
| 2 (per-level relaxation) | 649.7 | 308.2 | **234.2** | **224.3** | 234.9 | 256.4 |

**⚠ THAT 2.7x IS RETRACTED — IT IS A SPIN-UP ARTEFACT, AND THE SAME THREE ARMS ARE A NULL ON A
SPUN-UP FIELD** (2026-09-06, re-run from `output_twctl/atm_restart_0Ma_600.bin`, 600 -> 700,
24 threads, one pinned binary, all three exit 0):

| `ATM_EVAP_SPREAD` | P mm/a (hi / lo) | **E mm/a (hi / lo)** | P/E |
|---|---|---|---|
| **0 (shipped)** | 1014.6 / 921.4 | **512.5 / 526.6** | 1.98 / 1.75 |
| 1 (deficit form) | 1014.6 / 918.4 | **510.9 / 526.5** | 1.99 / 1.74 |
| 2 (per-level relaxation) | 1014.9 / 918.8 | **511.3 / 526.7** | 1.99 / 1.74 |

**Evaporation differs by 0.2 % across the three**, against the 2.7x measured in the transient. The
ratcheting is real there and does not survive it: on a settled field the near-surface humidity
reaches the same equilibrium whichever way the increment is applied, so the same Dalton deficit and
the same E come out. **The absolute-addition form remains a genuine code defect read off the
source — a moisture source no flux produced, bounded only by `c_sat_i` — but it does NOT control
the settled evaporation.**

*What these arms do NOT test: all three still ADD the moisture, differing only in how it is spread
over levels 1..`n_spread`. A null between them says the FORM does not matter; it does not exonerate
the addition itself. That needs an arm with the addition removed, which no mode provides.*

**AND THE WATER BUDGET DOES NOT CLOSE, BY A FACTOR OF FOUR TO TWELVE.** In any closed atmospheric
water budget the long-run global means of P and E are equal. This tree's accepted configuration
rains **975.8 mm/a at `nm` = 100 and ~1000 at `nm` = 600**, and evaporates **510-527 on a spun-up
field** (the 80-260 first written here was the spin-up transient). So about HALF the water this
model precipitates is not coming from its surface. *Same shape as the microphysics floor that
manufactured 8129 mm/a.* **The candidate source first named here — `ATM_EVAP_SPREAD`'s absolute
moisture addition — is REFUTED as the lever**: changing its form moves the settled evaporation by
0.2 %. **Where the ~500 mm/a comes from is OPEN.**

**READ THE ABSOLUTE NUMBERS AS SPIN-UP, THE RATIOS AS REAL.** `nm` = 10 is **2 seconds** of
physical time, so no arm here is a climate. The three evaporation trajectories start from an
identical 649.7 and are run from one binary and one initial state, so the 2.7x between them is a
comparison; the 80-260 against 1000 is a diagnostic of the surface state at those iterations, not
a converged flux. **NOTHING IS FLIPPED** — `ATM_EVAP_SPREAD` stays 0 — because two seconds is not
evidence for a default, and because the repaired branch changes the humidity field that every
cloud and radiation constant was calibrated against.

### Level 0 is a PRESCRIBED SKIN, at the user's decision — and that settles what is missing

**THE DECISION, 2026-09-06.** This file recorded that "the model has not decided whether ocean
level 0 is the ocean or the air", and that the repair depends on which. **It is the prescribed SST
skin**, and the turbulent flux belongs at the first AIR level. That matches the ocean's own choice
one model over — `HYD_SFC_FLUX` puts its flux into `im-2`, the top PROGNOSTIC level, not the pinned
skin — so both models now treat their interface the same way.

**AND UNDER THAT READING THE SENSIBLE TERM IS ALREADY WRITTEN.** `ATM_SFC_FLUX` (default 0.0)
applies `c_H*(T_s - T_1)` at `i_topography+1`, treats the surface as a fixed reservoir, and is
correctly non-dimensionalised by `metricShellLength()` rather than `L_atm`. Its own comment says
"crediting the surface back requires level 0 to be prognostic, which is the larger question this
defect raises" — that is the question just answered, and the answer means it does not need to be.

**THE LATENT TERM IS NOT MISSING, AND ADDING ONE WOULD DOUBLE-COUNT.** This file has said "both
halves of the surface energy exchange are open" and that is half wrong. Evaporation puts energy
into the air as VAPOUR, not as heat; the heat appears when that vapour condenses, and
`SaturationAdjustment` already releases `lv/cp` per unit condensate. So there is no missing
air-HEATING term, and crediting `lv*E` to `rhs_t` would count the same energy twice. What
evaporation genuinely does not do is COOL THE SURFACE — and under the prescribed-skin convention
the surface is a fixed reservoir by construction, so that is a stated consequence of the choice
rather than a defect to repair. **Only the sensible half was ever missing.**

**THE RELAXATION PRESCRIBES PART OF THE GRADIENT THE FLUX ACTS ON — MEASURED, AND IT IS NOT THE
WHOLE STORY.** `apply_teq_relaxation` runs over EVERY level `0..im-1`, and `t_eq`'s own
level0-to-level1 difference is **0.24 K** against a model `T_s - T_air1` of 0.21-0.26 K early on:
the same number. `ATM_TEQ_SKIN_ONLY=1` (new, default 0, **byte-identical off over 13 files at 1
thread**) restricts it to `i <= i_topography`, which under this convention is exactly the
prescription, leaving the air free. Four arms, `nm` = 20, 8 threads:

| arm | `T_s - T_air1` | sensible W/m2 | latent W/m2 |
|---|---|---|---|
| control | 0.31 K | 4.71 | 16.71 |
| **`ATM_TEQ_SKIN_ONLY=1`** | **0.38 K** | **5.64** | 17.57 |
| `+ ATM_SFC_FLUX=15` | 0.38 K | 5.63 | 17.57 |
| `ATM_SFC_FLUX=15` alone | 0.31 K | 4.71 | 16.72 |

**FREEING THE AIR RECOVERS 23 % OF THE SURFACE-AIR DIFFERENCE** (0.31 -> 0.38 K) and 20 % of the
sensible flux. The control settles at 0.31 K against `t_eq`'s 0.24, so the model does generate
0.07 K of its own; freed, it generates 0.14 K — **the relaxation was suppressing about half of the
model's self-generated gradient.** That is real and it is the first time this layer has been moved
by anything other than a convective adjustment.

**AND MY OWN CLAIM THAT THIS WOULD MAKE `ATM_SFC_FLUX` ACT IS REFUTED BY THE SAME TABLE.** The flux
is a null on BOTH branches — `fluxonly` reproduces the control to every digit and `skinflux`
reproduces `skin` to 5.63 against 5.64. I had written that the relaxation "prescribes both
endpoints of the difference the flux is proportional to, so even an infinite `c_H` would act on a
gradient the model did not compute". Half right: it prescribes about half of it, and removing it
does NOT make the flux reachable. **The timescale wall stands unchanged** — `nm` = 20 is 4 seconds
against a 3293 s flux timescale, i.e. 0.12 % of the way — and it, not the relaxation, is why
`ATM_SFC_FLUX` measures null. Two explanations that had been conflated are now separated, and both
are true of different things.

**WHAT IS LEFT ON THIS ITEM.** Even with the air freed, `T_s - T_air1` = 0.38 K against the ~1.3 K
Earth needs at this `c_H`, so **3.4x of the gap is neither the relaxation nor the missing credit**.
And `ATM_TEQ_SKIN_ONLY` MUST NOT BE FLIPPED on the strength of the table above: the levels it stops
relaxing are the scaffold that makes the CO2 signal persist — the physical Held-Suarez term enters
at ~1e-8/iteration — so every CO2-sensitivity result in this tree is on the other branch. It exists
to make the surface layer measurable.

**WHAT IS AND IS NOT SETTLED.** Settled: both halves of the surface exchange are sized for the
first time; the sensible half is starved by a 0.21 K surface-air difference; the latent half is
suppressed 2.7x by the moistening's absolute-addition form, measured on two independent
replacements. Not settled: whether crediting the fluxes to the air changes anything (~15 W/m2
against the timescale wall that made `ATM_SFC_FLUX` a null — `omega_teq` is 3290x faster than a
surface flux BY CONSTRUCTION), and where the precipitated water actually comes from.

## The planetary albedo is RIGHT and the SHORTWAVE PARTITION is wrong: the surface takes 69 % where Earth's takes 47

**HALF OF THIS TREE'S SHORTWAVE OPEN RISK IS STALE, AND THE OTHER HALF IS NOW SIZED**
(2026-09-06, `[SW BUDGET]`, unconditional print at the end of `MultiLayerRadiation::run()` once
the albedo is final; physics-neutral, 13 of 13 written files byte-identical at 1 thread).

The recorded risk reads: *"no atmospheric SW absorption and no Rayleigh scattering, so
`albedo_equator` = 0.1 is a SURFACE albedo doing a PLANETARY albedo's job (absorbs 387.7 W/m2 at
the equator against Earth's ~316)"*. **The albedo half no longer holds.** The fixed pole-to-equator
albedo parabola was replaced by a surface-type value with a live ice/snow feedback — 0.08 ocean /
0.20 land / 0.60 ice over a ramp about freezing — and then composited with a cloud reflectivity
bump toward 0.50 on the column condensate path. Measured:

| | shipped | `ATM_SW_INSOL=1361` | Earth |
|---|---|---|---|
| TOA incoming | 151.3 W/m2 | **340.3 W/m2** | 340.3 |
| reflected | 46.5 | 105.6 | ~99 |
| **planetary albedo** | **0.307** | **0.310** | **~0.29** |
| absorbed by the ATMOSPHERE | **0.0 W/m2 = 0.0 %** | **0.0 W/m2 = 0.0 %** | ~23 % |
| absorbed by the SURFACE | 104.8 = **69.3 %** | 234.7 = **69.0 %** | ~47 % |

**THE PLANETARY ALBEDO IS 0.31 AGAINST EARTH'S 0.29 — within 7 %, and on BOTH branches.** That is
the ice feedback and the cloud bump doing exactly the job the open risk says is not being done, and
the 0.1 in that sentence is a constant that no longer sets the answer. *(`ATM_SW_INSOL` moves the
albedo by 0.003, which is the check that it is a genuine field property and not a coincidence of
the insolation profile — and with it on, TOA incoming is 340.3 W/m2 against Earth's 340.3, because
the corrected form has no free constants.)*

**WHAT IS REAL, AND IT IS THE TRANSMISSION, NOT THE REFLECTION.** Nothing attenuates the beam on
its way down: every watt not reflected arrives at the GROUND. So the surface absorbs **69 %** of
the incoming where Earth's absorbs ~47 %, and the atmosphere absorbs **0.0 %** where Earth's
absorbs ~23 % in water vapour, ozone and cloud. At the corrected insolation that is **~78 W/m2
delivered to the surface that should have been deposited in the air** — comparable to the entire
latent heat flux, and in the wrong place.

**AND IT COMPOUNDS TWO DEFECTS THIS FILE ALREADY HAS.** The troposphere is heated only from below
and by longwave, which is exactly the direction that makes a radiative equilibrium too STABLE — the
`ATM_RAD_EQUIL` chain's finding — and the surface is over-heated in a model whose surface already
cannot pass energy up (the sensible flux is debited and credited to nothing, and is 3.2-4.7 W/m2
against ~20). **The missing shortwave absorption is a third term pushing the same way.**

**THE REPAIR IS BOUNDED BUT IT IS NOT A COEFFICIENT.** Attenuating the beam requires depositing the
absorbed part as a layer heating, and the two radiation branches would take it differently: the
`ATM_RAD_EQUIL` sweep uses a single column flux `F` as its constant, which an absorbing atmosphere
no longer is, and the shipped tridiagonal branch admits shortwave only through the surface balance.
**Not written.** What must not be done is to attenuate the surface term alone — that removes energy
from the model instead of moving it, and would cool the whole column. *Same shape as the
`ATM_RAD_EQUIL` / `ATM_SW_INSOL` pair, where fixing either alone is worse than fixing neither.*

## The water budget does not close, and now every run says so

**`water budget closure` IS PRINTED BESIDE THE PRECIPITATION COMPONENTS** (2026-09-06,
unconditional). P and E must have equal long-run global means: the atmosphere holds ~25 mm of
precipitable water against ~1000 mm/a of rainfall, so it turns its entire reservoir over in ~9 days
and cannot run a persistent imbalance. The two have never been printed together, in one unit, in
this tree. First readings, `nm` = 20 (4 seconds of physical time), 8 threads:

    water budget closure:  P = 467.7 mm/a   E = 189.7 mm/a   P - E = 277.9 mm/a   P/E = 2.46
    water budget closure:  P = 567.3 mm/a   E = 209.2 mm/a   P - E = 358.1 mm/a   P/E = 2.71

**READ ON A SPUN-UP FIELD IT IS 1.75-1.98, NOT THE 4-5 THIS PARAGRAPH FIRST PREDICTED.** Restarted
from `output_twctl/atm_restart_0Ma_600.bin` — the from-scratch default-configuration control, every
knob compiled-in — run 600 -> 700 at 24 threads, exit 0 with zero NaN. The ratio SETTLES by
iteration ~609 and then holds for ninety iterations, on both parities of the 2dt sawtooth:

| parity | P mm/a | E mm/a | **P - E** | **P/E** |
|---|---|---|---|---|
| **high** | 1010 - 1024 | 510 - 514 | **494 - 510** | **1.98** |
| **low** | 913 - 921 | 521 - 527 | **388 - 395** | **1.75** |

**TWO PREDICTIONS MADE FROM THE SHORT RUNS ARE REFUTED, AND BOTH IN THE MODEL'S FAVOUR.** (1) P/E
is **~1.9**, not 4-5. (2) Evaporation on a spun-up field is **510-527 mm/a**, about HALF Earth's
~1000 — not the 80-260 the `nm` = 20 arms showed, and not "5-12x too low". **The evaporation
collapse measured at `nm` = 10-20 is a SPIN-UP ARTEFACT of the analytic initial condition, not the
model's settled state**, and the `ATM_EVAP_SPREAD` comparison (2.7x between the shipped and
repaired forms) was measured entirely inside that transient. **Re-run from this checkpoint it is a
NULL — 0.2 % on E across all three modes — so the 2.7x is RETRACTED; the table is in the
surface-flux section above.**

**WHAT SURVIVES, AND IT IS STILL LARGE.** `P - E` = **390-500 mm/a** on a settled field: about
**40-50 % of everything this model precipitates has no surface source.** P = 1014.6 at iteration
700 also reproduces the recorded ~1000 for this configuration, so the P side is the model's own
headline number and it is the E side that is short. The gap is real, it is measured on a spun-up
field for the first time. **And the candidate source is now REFUTED**: re-running the three
`ATM_EVAP_SPREAD` modes from this same checkpoint moves the settled evaporation by 0.2 %, so the
form of the moistening is not what supplies the missing ~500 mm/a. **The source is unidentified**,
and the instrument that would narrow it is a COLUMN WATER BUDGET — the vapour tendency against
evaporation, condensation and transport, summed to close — not another knob.
**THAT INSTRUMENT IS NOW WRITTEN, AND THE QUESTION WAS MIS-POSED: SEE THE SECTION BELOW.** There
is no 500 mm/a source. `P - E` is the residue of two terms of **5e+06 mm/a**, and the `E` in it is
a diagnostic that reaches the water field nowhere.

**⚠ AND THE FIRST CHECKPOINT AFTER A RESTART CAPTURES NO RADIAL MOMENTUM BUDGET** (2026-09-11).
`ubud_*` are filled only when `do_vbudget = (iter_n % checkpoint == 0)` fires, and on a restart the
first such checkpoint yields ZERO: `output_pl0`'s first two budget prints read 0.000e+00 and its
later four read 2.963e+01. **A 20-iteration restart therefore measures NOTHING** — it prints a
full, plausible-looking table of zeros. Any restart shorter than ~40 iterations cannot read
`ubud_*`, which is plausibly why `rhs_u`'s balance had never been looked at. Cost one wasted arm.

**⚠ `nm` MEANS DIFFERENT THINGS IN THE TWO MODELS, AND THE FIRST ATTEMPT AT THIS RUN WAS A
SILENT NO-OP.** `cAtmosphereModel.cpp:1319` is `for(iter_n = iter_start; iter_n <= nm; iter_n++)`,
so in the ATMOSPHERE `nm` is the TOTAL iteration count; restarting at 600 with `nm` = 100 runs
**zero** iterations. The hydrosphere is the other way round — its `nm` counts NEW iterations and
`total_iter_count` accumulates, which is how every ocean restart in this file was set up. The
no-op exits 0, writes its files, prints a full set of diagnostics from the SETUP state, and says
nothing about having skipped the loop. *Ninth occurrence of "the answer was in output nobody
opened": the tell was `total_iter_count 600` in a run that was supposed to end at 700.*

**The candidate source is named in `ATM_EVAP_SPREAD`'s own comment**: an absolute moisture addition
to levels 1..`n_spread` every iteration that no flux produced, bounded only by the `c_sat_i` clamp.
That is the same shape as the microphysics floor which manufactured 8129 mm/a before 2026-09-01,
and it is now measurable in one line of every run log rather than by instrumenting a scheme.

## ⚠⚠ PRECIPITABLE WATER WAS COMPUTED ONCE, AT SETUP — every PW figure before 2026-09-22 is the initial column

**`ThermoAtm::precipitableWater()` WAS CALLED ONLY AT `cAtmosphereModel.cpp:497`, BEFORE THE TIME
LOOP.** Every "precipitable water average" printed by every run, the VTK `PrecipitableWater`, the
`PlotData_Atm.xyz` column and the restart copy were the INITIAL field. Found by the
`ATM_RK_SCALAR_SYNC` trio below: all three arms printed **30.24 mm, max 77.508369, to every digit**,
while `ATM_CWB_DIAG`'s own column water path read **30.66 against 38.91**. Now recomputed per
checkpoint, before `print_min_max_atm`. Diagnostic only — nothing integrated reads it. Verified
1 thread, `nm` = 20 from scratch, old binary against new: 11 of 14 files byte-identical; the three
that differ are the iteration-20 radial VTK (**only** the `PrecipitableWater` array of 66),
`PlotData_Atm.xyz` (**only** column 9, precipitable water) and `RUN_CONFIG.txt` (output path). At
iteration 20 it reads **31.1 mm** where the frozen value printed 30.2.

**CONSEQUENCE: EVERY ARGUMENT IN THIS FILE THAT RESTS ON "PW DID NOT MOVE" IS UNSUPPORTED** — not
refuted, unmeasured. Among them: `ATM_TW_BALANCE`'s *"precipitable water identical to six figures in
every band"*; the post-600 drift's *"a conversion-efficiency drift, not a moistening — PW 30.27 mm at
EVERY checkpoint"*; `ATM_RH_MIN_PTOP`'s *"a pure CONVERSION-EFFICIENCY lever"*; and every PW row in
the B+1/B+2/B+3 and SATADJ tables. **RE-CHECKED 2026-09-22 — EVERY CONCLUSION SURVIVES, AND EVERY ABSOLUTE PW NUMBER WAS WRONG.**
Instrument: `[PW RESTART]`, printed after `load_state()` (restart files do not carry
`precipitable_water`), and one ZERO-iteration restart (`nm` = `restart_from_iter`) per saved
checkpoint — **122 checkpoints across 23 runs**, each in a new `output_pwchk/<run>_<iter>/` with the
original `.bin` symlinked, 12 s each (`python/run_pwchk.sh`, results `pwchk_results.txt`). Values use
the corrected sum from `i_topography`, ~2 % below the old `i = 0` sum globally, so compare them with
each other, not with the old prints. Cos-lat means, mm:

| claim (old evidence) | live precipitable water | verdict |
|---|---|---|
| post-600 drift, "30.27 mm at EVERY checkpoint" (`bctlL`) | **30.84 -> 31.63 (+2.6 %)**, monotone; 0-15 +3.9 %, 15-35 +2.1 %, 35-65 and 65-90 flat to 4 figures | "unchanged" FALSE; the conclusion holds — precip +18.4 % against PW +2.6 %, and the 15-35 band gains 69 % of rain on 2.1 % of water |
| `ATM_TW_BALANCE`, "+0.000 % in every band" (`twctl`/`tw10` @600) | 30.8366 / 30.8344; bands within **0.1 %** (35-65 -0.002 %) | holds |
| `ATM_SATADJ_PHASE` (`sp600ctl`/`on` @600) | 30.837 / 30.803 (**-0.11 %**) | holds; precip -5 % on -0.1 % water |
| `ATM_SATADJ_FADE`, three arms (`sf_*` @600) | 30.7862 / 30.7859 / 30.7861 | holds |
| B+3 `ATM_EVAP_FLUX`, "does not move at all" (`ef_*` @600) | 30.787 / 30.577 (**-0.68 %**), **ocean only** — land identical to 4 figures | "at all" FALSE; small and consistent with precip -0.8 % |
| `ATM_MICRO_NDIM`, "vapour field standing still" (`mn_*` @600) | 30.787 / 30.804 (+0.05 %); 35-65 +0.03 %, 65-90 -0.04 % | holds — the +14.6 %/+101 % band gain moved no water |
| `ATM_RH_MIN_PTOP`, "30.1/30.2/30.2/30.3 over a 35 % precip range" (`pt*`, `mn_on` @600) | 30.687 / 30.744 / 30.804 / 30.864 (**0.6 % span**) | holds — a conversion-efficiency lever |
| `ATM_MC_T_NDIM` (`mt0`/`mt1` @1260) | 31.6840 / 31.6839 | holds |
| pre-flip 1000-iteration run, "30.27 unchanged" (`spin1000` @1000 only) | 31.59 against ~30.4 at iteration 100 on the successor config (**~+4 %**) | "unchanged" FALSE; precip +22 % still dwarfs it |
| `ATM_CLOUD_FRAC` flip, "29.6 mm on a SPUN-UP field at iteration 400" | 29.6 was the INITIAL value; today's default (which contains that flip) holds **30.6 at 400** | the "caveat discharged" sentence is FALSE; the comparison with 49.6 is initial-vs-initial |
| MFC, **r(model P, PW) = +0.619 vs r(NASA P, PW) = +0.344** (initial PW field) | live field: **+0.608 / +0.623 / +0.667** at 100 / 600 / 1200 vs +0.344-0.348; the validation `r(model P, NASA P)` = +0.461 against the printed +0.457 | holds, and TIGHTENS with time |

**THE PATTERN THE CORRECTION FOUND IS THE SAME ONE EVERY PRECIPITATION SCORE FOUND: WATER MOVES
ONLY IN THE TROPICS.** From scratch to 1200 the 35-65 band reads **13.2089 -> 13.2096 mm** and 65-90
**1.8901 -> 1.8906** — frozen to four figures for 1200 iterations in every run — while 0-15 climbs
52.1 -> 55.1. The extratropical column is the initial condition, which is the moisture-transport
result (*35-65 deg convergence is 7 % of requirement*) measured on the state instead of on the flux.
And the live bands are 53 / 40 / 13 / 1.9 mm against Earth's roughly 45 / 30 / 18 / 6: too wet in
the tropics and subtropics, too dry poleward of 35 deg.
**AND THE COLUMN STARTED IN THE ROCK — FIXED THE SAME DAY.** A column is fixed `(j,k)` along `i`,
and the sum ran from `i = 0` rather than `i_topography`. It now starts at the local ground; rock
levels get `PrecipitableWaterLocal` = 0. **It was 8.1 % of land PW, not the ~1-3 % first estimated
from level 0 alone**, because `bcSolidGround` zeroes the moisture only in FULLY BURIED rock cells
(`BC_Atm.h:125-148`) — cliff-face rock cells, adjacent to air in `j` or `k`, keep their vapour, and
the old sum collected all of them. Verified 1 thread, `nm` = 20 from scratch against the previous
binary: **0 of 43 602 ocean rows changed, 21 680 of 21 739 land rows**, land mean -1.32 mm
(-8.07 %), global 31.1 -> 30.5 mm; every non-PW file byte-identical.

**AND `S_g` WAS MISSING FROM FOUR BC SITES AND TWO VTK SLICES.** Both solid-ground zeroing branches
(`BC_Atm.h:197`, `:346`) and both level-0 copies (`:455` Pass 3, `:1089` `bcScalarSurfSur`) handled
`S_c_c/S_v/S_c/S_i/S_r/S_s` and not `S_g`, while the generic BC lists and the restart included it —
so under ThreeCat a stale graupel rate could sit inside rock and feed `rhs_g` and the `ls` latent
term (`RHS_Atm_Turb.cpp:1151`). Added at all four, and `S_g` is now written to the radial, longal
and panorama VTKs (zonal already had it). Verified 1 thread against the previous binary: on TwoCat
(`nm` = 20) every physics file is byte-identical and the radial/longal VTKs differ ONLY by the new,
all-zero `S_g` array; on ThreeCat (`nm` = 4) the same, with `S_g` non-zero. **A null on the physics,
as it must be**: a fully buried cell has no air neighbour by definition and RK4 never integrates
level 0, so neither edit can reach the air — it is consistency, not a repair. **AND THREECAT NOW HAS THE SUB-TERRAIN GUARD** TwoCat (`:273`)
and OneCat (`bc7048b`) carry: it computed every rate, `S_g` included, inside the rock and
integrated the flux through it down to sea level. Cells below `i_topography` now get zero fluxes
and rates. **Its flux normalisation moved to the local ground with it** — `Rain = P_rain[i] /
P_rain[0]` read `x[0]`, which over land was the rock-integrated flux and which the guard makes
zero; it now reads `x[i_topography]`, the surface the comment always meant. `ATM_SS_DIAG`'s
`i_gnd` is left as it was. Verified 1 thread, `nm` = 20 from scratch: **TwoCat byte-identical**
(13 of 13 physics/VTK files; `RUN_CONFIG.txt` by the output path); **ThreeCat moves on land
only** — ocean 13 497 -> 13 499 mm/a, land **39 062 -> 37 436 (-4.2 %)**, exit 0, zero NaN. Read
the ThreeCat absolutes as the clamp residual they are; the land/ocean split is the result. The panorama now also writes `S_i`/`S_s` (it had only `S_c_c/S_v/S_c/S_r`), and
`bcScalarSurfSur`'s level-0 copy now includes `P_graupel` beside `P_rain`/`P_snow` — consistency
only, since every scheme's `applyTopography()` already projects its ground fluxes down through the
rock (`IceSchemeCommon::fillTopography`) before `precipitationSum()` rebuilds `Precipitation`.

## `ATM_RK_SCALAR_SYNC`: RK4 discards the pre-RK4 physics, and the discard is LOAD-BEARING

**THE `RungeKutta` WATER BUCKET IS 103 % `leapfrog_reset`** (`ATM_CWB_DIAG`'s split, 2026-09-22).
RK4 integrates `c/cloud/ice/gr` from `cn/...`, which `storeIntermediateData3D` last wrote at the END
of the previous iteration — after RK4 — so every direct write `SaturationAdjustment`, the moisture
filters and `waterVapourEvaporation` make before RK4 is overwritten, surviving only through the
tendencies. The pre-RK4 buckets sum to **+7.6452e+06 mm/a** against `leapfrog_reset`
**-7.6451e+06**, an identity to five figures. **The RK4 positivity floor — my proposed defect — is
3.60 mm/a, 2e6 times smaller**, though it clips ~18 % of cells per call (ice and cloud; vapour never).

`ATM_RK_SCALAR_SYNC=<0|1|2>` (default 0, byte-identical off) copies the moisture scalars (1) or
those and `t` (2) into the time-level-n arrays before RK4. **600 from scratch, 3 x 8 threads, one
binary** (`output_rks0/1/2`), all exit 0, zero NaN through 155/357/483:

| iteration 600 | control | `=1` | `=2` | NASA |
|---|---|---|---|---|
| Precip mm/a | 989.1 | **7688** | **6615** | 978.3 |
| r / sigma | +0.457 / 2.29 | +0.003 / 8.73 | +0.010 / 7.69 | |
| 35-65 / 65-90 | 184.1 / 20.5 | 10433 / 7246 | 8983 / 5880 | 981.1 / 364.2 |
| CWB column water path | 30.66 mm | **38.91, still rising** | 39.54 | |
| CWB evaporation bucket | 5.40e+06 | 7.7e+05 | 9.8e+05 | |
| `leapfrog_reset` | -7.85e+06 | **0.0000** | **0.0000** | |
| `max v` | 2.2795 | 2.2792 | 2.2774 | |
| `converged` | 1 | 1 | 0 (mean T +0.8 K) | |

Self-check passes (`leapfrog_reset` exactly 0 with the sync on), the control reproduces
`output_ng600` (KE 36.3694 exact), and the velocities are identical — the seam mode is not back.
**And the model rains seven times NASA with the pattern gone**: let the pre-RK4 moisture writes
persist and the column gains ~8 mm in 120 s with no plateau, the per-cell cap pins from iteration
~200. **Tenth cancelling pair**: a ~5e+06 mm/a evaporation re-pin that RK4 undoes every step. The
repair is the re-pin (B+3), not the integrator. **Default stays 0.**

## The column water budget: `P - E` is the residue of a cycle 5000x its size, and the microphysics pays 0.69 mm/a for 984 mm/a of rain

**`ATM_CWB_DIAG=1`, new 2026-09-07, print-only, default off, and the off-branch is verified
BYTE-IDENTICAL over all 20 written files at 1 thread** (the 21st, `RUN_CONFIG.txt`, differs only
in the output path). It is the instrument the section above named as the next step: the column's
TOTAL water — vapour + cloud + ice + graupel, from `i_topography` up — differenced after every
stage of the time loop that can write it, charged to that stage, and reported as a rate in mm/a
beside the model's own `P` and `E`. Same design as `ATM_T0_ATTRIB`, and for the same reason: this
file has repeatedly recorded a mechanism read off the control flow that a measurement then
contradicted.

**THE LAYER MASS IS FROZEN FOR THE WINDOW, AND WITHOUT THAT THE INSTRUMENT IS NOISE.** The obvious
formulation — difference `SUM(rho*q*dz)` between marks — fails, because `densities()` rewrites
`r_humid` inside every moist iteration and W then moves when no water did. A window is ~2 s of
physical time and the answer is quoted in mm/a, a factor of 1.6e+06, so a **1e-6** relative
density drift on a 30 mm reservoir prints as **~470 mm/a** — the size of the thing being chased.
Freezing `rho*dz` makes every bucket `SUM(M*dq)`, the sums telescope, and the identity closes on
arithmetic. The true water path is printed beside it and the difference between the two IS the
density drift, named and charged to no stage.

Iterations 611-620 from `output_twctl/atm_restart_0Ma_600.bin`, `config_accept.xml` defaults,
24 threads, exit 0 with zero NaN. Cos-lat means on the same weights `Precip mean` uses:

| stage | total mm/a | surface band i0..i0+3 | aloft |
|---|---|---|---|
| **evaporation** | **+5.0008e+06** | **+5.0008e+06** | 0.0 |
| **RungeKutta** | **-7.8455e+06** | -4.0167e+06 | -3.8288e+06 |
| **damp_wiggles(q)** | **+2.5153e+06** | -9.5893e+05 | +3.4742e+06 |
| **SaturationAdjust** | **+5.5107e+05** | +7.7e+02 | +5.5029e+05 |
| BC_Atm | -5.8180e+04 | -4.0027e+04 | -1.8153e+04 |
| orographic_shapiro | -7.6894e+03 | -5.6199e+03 | -2.0695e+03 |
| IceScheme, MoistConvection, cap_S+clamp, ConvectiveAdjust, ThermoAtm, radiation/teq, pressure+project | **0.0000e+00** | | |
| **`unattributed`** | **0.0000e+00** | | |
| **NET** | **+1.5578e+05** | -1.9681e+04 | +1.7546e+05 |
| *reference: P* | *983.6* | | |
| *reference: E* | *522.3* | | |

`unattributed` is **exactly zero**, so the fourteen hooks account for the whole field and the
table is closed rather than sampled. The reservoir moves 30.7156 -> 30.7252 mm, the budget says
9.894e-03 mm of that is water and **-3.143e-04 mm is the density** — 3 % of the change, which is
what freezing the mass was for.

**FINDING 1: `P - E` COMPARES A FLUX WITH A DIAGNOSTIC, AND THE TWO ARE THREE ORDERS APART.** The
line printed unconditionally since 2026-09-06 reads `E = 522.3 mm/a`. That is
`Evaporation_Dalton`, and **the water `waterVapourEvaporation` actually puts into the air is
5.0e+06 mm/a — 5100x larger.** The routine does not apply a flux: it ASSIGNS
`c[0] = c_fix + (c_eq - c_fix)*w_norm`, a re-pin onto the PRESCRIBED initial humidity, and ADDS
`c_eq*weight` at levels 1..3. `Evaporation.y` is computed in the same loop and read by the print,
the VTK and nothing else. **So `P - E` = 461 mm/a is not a water-budget non-closure; it is the
difference between a real flux and a bulk-formula diagnostic that does not drive anything.**

**FINDING 2: THE WHOLE COLUMN WATER IS A RESIDUE OF TWO 5e+06 mm/a TERMS.** The evaporation re-pin
injects +5.0e+06 into the surface band and `RungeKutta` removes -7.8e+06, with the scalar
de-checkerboard filters returning +2.5e+06. **Every one of these is ~5000x the precipitation**, and
the NET is +1.6e+05 — a **2 %** residual of terms that individually dwarf every physical flux in
the model. One iteration is 0.2 s, which is why per-call adjustments convert into annual rates
this large; the point is not the absolute size but that **the model's water is set by the
difference between two numerical re-pins, and a 0.01 % asymmetry between them is 500 mm/a.** So
"where does the missing 500 mm/a come from" has no answer of the form "this term supplies it".

**FINDING 3: THE MICROPHYSICS IS DISCONNECTED FROM THE COLUMN WATER — 0.69 mm/a AGAINST 983.6 OF
RAIN.** The ice schemes' bucket is **0.0000**, which is correct and is the first thing the table
shows: they write the RATE arrays `S_v`/`S_c`/`S_i`/`S_g`, which reach the water only through
`rhs_c`/`rhs_cloud`/`rhs_ice`/`rhs_g` in the RK4. Integrated over the column:

| the scheme's rate arrays, mm/a | vapour+cloud+ice+graupel | rain+snow | sum |
|---|---|---|---|
| **as RK4 applies them** (`S * r_humid`) | **+0.69** | **-0.69** | **-0.00** |
| the same rates at `L/u_0` | **+1926.0** | **-1926.0** | **0.0** |

**The rates conserve EXACTLY** — the sum is zero to the printed digit, so the schemes are
self-consistent and this is not a microphysics bug. What RK4 then applies is **0.69 mm/a of column
water while 983.6 mm/a of precipitation leaves the ground.**

**AND THE COEFFICIENT IS THE SUSPECT, READ OFF TWO ADJACENT LINES.** `RHS_Atm_Turb.cpp:1296-1307`
adds `coeff_trans * S_x * r_humid` with `coeff_trans = 1.0`; the convective moisture source on the
very next line gets `coeff_MC_q = ndimLength()/(u_0*c_0)` (`:374`, `:1298`). `S_v` is a rate in
**kg/(kg·s)** — `TwoCatIceScheme.h:571` says so on the assignment — and `rhs_c` is `d(c)/dt_nd`
with `c` in kg/kg, so reaching a non-dimensional tendency needs the factor **`L/u_0` = 2003 s**.
It is given `r_humid` instead, a DENSITY of ~1.2 kg/m³. The ratio is **~1670 at the surface** and
**2800 mass-weighted**, which is exactly the 0.69 -> 1926 in the table. *Same shape as
`ATM_BUOY_CONSISTENT`, where the buoyancy was 5e+05 too small for the same reason, and as the
ocean's `buoy_nd`.*

**READ THE 1926 AS A SCALE, NOT AS A REPAIR.** It is the same rates under the neighbouring
convention, printed so the factor is a measurement rather than a comment. **No knob is written and
nothing is flipped**: this tree flips defaults on measurements, and what has been measured is the
size of the discrepancy, not what the model does when it is removed. The arm is one knob on that
coefficient — and it must be expected to change the precipitation, because the same rates build
the ground flux in PHYSICAL units (`P_x[i-1] = P_x[i] + rho*S_x*dz`, seconds) while the column
debit does not.

**FINDING 4: `SaturationAdjustment` DOES NOT CONSERVE TOTAL WATER.** +5.5e+05 mm/a, essentially
all of it aloft, where `d_cnd + d_dep = d_q_v` — the identity this file cites as the reason the
fractional adjustment is safe — makes it exactly zero. It is 10 % of the evaporation term, so it
is not the largest thing here, but it is a term that is supposed to be structurally absent.
**ATTRIBUTED 2026-09-08 AND IT IS ONE CLIP**: the evaporation is bounded by the TOTAL condensate
and then split by TEMPERATURE, so the half taken from the phase that is not there is created from
nothing. 100.0 % of the term, repaired behind `ATM_SATADJ_PHASE`; see the subsection below.

**WHAT THE TABLE CANNOT SPLIT, AND IT SAYS SO RATHER THAN IMPLYING IT CAN.** The `RungeKutta`
bucket is transport + the microphysics S-terms + the `std::max(0.0, ...)` floor that every RK4
stage applies to `c`, `cloud`, `ice` and `gr` (`RungeKutta_Atm_Turb.cpp:188` and its fifteen
siblings) — a water SOURCE of exactly the shape that manufactured 8129 mm/a in the microphysics
before 2026-09-01. The S-term part is now printed (0.69 mm/a), so the remaining -7.85e+06 is
transport and that floor together, and separating them needs a second instrument.

**AND THE RAIN/SNOW ROW IS NOT THE GROUND FLUX.** `dP_rain` omits `S_r_cri`
(`TwoCatIceScheme.h:613`, whose own comment says *"in S_r, NOT in dP_rain"*) and `dP_snow` omits
`S_s_dep`, `S_i_cri` and `S_r_cri`, each for a stated double-counting reason. So
`SUM(rho*(S_r+S_s)*dz)` and `P(ground)` are different quantities and differ in SIGN here. The row
is a CONSERVATION CHECK on the six arrays, and it passes.

**WHAT THIS IS AND IS NOT.** It IS: a closed, stage-attributed water budget on a spun-up field,
with `unattributed` at exactly zero; the `P - E` line reinterpreted; the microphysics measured as
disconnected from the water by a factor of ~2800 with a named coefficient; and two
non-conservations (the saturation adjustment, the filters) sized for the first time. It is **NOT**
a repair, and the window is **2 s of physical time** — the two windows measured agree to ~2 %, but
a rate quoted from ten iterations is not a climate. Nothing is flipped.

### `SaturationAdjustment`'s non-conservation is ONE clip, and the clip is 100 % of it

**`ATM_SATADJ_DIAG=1` (print-only, default off) AND `ATM_SATADJ_PHASE=1` (the repair, default 0),
2026-09-08; off-branch BYTE-IDENTICAL over 20 of 21 files at 1 thread.** The column water budget
charges this routine **+5.5e+05 mm/a**, essentially all aloft, in a routine whose own header says
total water is conserved by the loop — `d_cnd + d_dep = d_q_v`. **That identity holds for the
RATES. What is WRITTEN passes through four clips**, and one of them is not a safety net:

    if (d_q_v > 0) { max_evap = q_c_b + q_i_b; if (d_q_v > max_evap) d_q_v = max_evap; }
    d_cnd = d_q_v * CND;   d_dep = d_q_v * DEP;          // split by TEMPERATURE
    q_v_b += d_q_v;                                       // vapour gains in full
    q_c_b  = max(0, q_c_b - d_cnd);                       // condensate loses what it has
    q_i_b  = max(0, q_i_b - d_dep);

**AVAILABILITY IS ENFORCED ON THE SUM AND THE SPLIT IGNORES IT.** A cell whose condensate is in
the phase the temperature does NOT select — liquid in a cold cell (`CND` ~ 0), ice in a warm one —
evaporates out of an empty reservoir: `q_v` gains `d_q_v` in full and nothing loses it. A water
source with no term behind it, largest exactly where the budget said the non-conservation lives.

**THE INSTRUMENT CHARGES EVERY MECHANISM IN THE ROUTINE AND CLOSES AS AN IDENTITY**, in
`ColumnWaterBudget`'s own units (cos-lat weighted, times the layer mass `rho*dz`, so a row is
[mm] of column water per call and the two instruments are directly comparable). Iterations
601-620 from `output_cwb/atm_restart_0Ma_600.bin`, 24 threads, per call:

| `adjustSaturation` | entry_clip | **phase_split** | cold_delete | total | unattributed |
|---|---|---|---|---|---|
| mm/call | 0.0 | **+7.8328e-03** | 6e-21 | +7.8328e-03 | **+1.2e-16** |

| `clampAndFade` | neg_clip | supersat | cap | **fade** | total |
|---|---|---|---|---|---|
| mm/call | 0.0 | **0.0** | 0.0 | **-8.3310e-04** | -8.3310e-04 |

**THE PHASE SPLIT IS 100.0 % OF IT.** The entry `max(0, .)` never fires, the 0.05 kg/kg condensate
cap never fires, the negative clips never fire, and the always-on supersaturation removal is
**exactly** conservative as its comment claims. `cold_delete` is 1e-21 only because `ATM_ICE_COLD`
is on by default and freezes rather than deletes — on the pre-2026-08-31 branch it was a second,
larger term.

**CROSS-CHECKED AGAINST THE INDEPENDENT INSTRUMENT, WHICH IS WHAT MAKES IT AN ATTRIBUTION RATHER
THAN A PLAUSIBLE STORY.** Five calls fall in the CWB window (`moist_stride` = 2 over 10
iterations), and 5 x 6.9997e-03 mm x (365*8.64e4 / 2.003 s) = **5.51e+05 mm/a** against
`ColumnWaterBudget`'s own `SaturationAdjust` row of **5.5007e+05**. To 0.2 %.

**THE REPAIR MOVES THE UNAVAILABLE HALF TO THE OTHER PHASE RATHER THAN DROPPING IT** — the total
IS available by construction — and then sets `d_q_v` to what was actually taken. The latent-heat
line consumes the same corrected pair, so **the energy follows the mass**: evaporating ice absorbs
`ls`, not `lv`, which the shipped split got wrong in the same cells.

| same checkpoint, same window, 24 threads | shipped | **`ATM_SATADJ_PHASE=1`** |
|---|---|---|
| `phase_split`, mm/call | +7.8328e-03 | **0.0000e+00 exactly** |
| `adjustSaturation` total, mm/call | +7.8328e-03 | **+1.0e-17** |
| **CWB `SaturationAdjust`, mm/a** | **+5.5007e+05** | **-3.9815e+04** |
| CWB NET, mm/a | +1.7584e+05 | +1.6688e+05 |

**AND THE RESIDUAL IS THE COLD FADE AND NOTHING ELSE**: -5.0605e-04 mm/call x 5 x 1.574e+07 =
-3.98e+04 mm/a, to the digit. After the repair this routine's entire non-conservation is ONE NAMED
SINK — `clampAndFade`'s `cloud *= alpha` below `t_00`, which removes liquid without moving it to
ice. That is the next question rather than this one.

**WHAT IT DOES TO THE MODEL, at 20 iterations = 4 SECONDS, so a local response and not a climate:**

| | shipped | repaired | NASA |
|---|---|---|---|
| Precip mm/a | 1029.1 | 1032.7 | 978.3 |
| **pattern r** | +0.461 | **+0.465** | |
| centred RMS | 1515.5 | 1504.8 | |
| land / ocean | 830.2 / 1107.8 | **810.8** / 1120.5 | 782.3 / 1055.8 |
| **35-65 deg** | **157.8** | **165.0** | 981.1 |
| **65-90 deg** | **7.3** | **11.1** | 364.2 |
| precipitable water | 30.3 | 30.2 mm | |

**THE FROM-SCRATCH ARM IS RUN, AND IT IS A SEVENTH CANCELLING PAIR** (2026-09-08,
`output_sp600ctl` / `output_sp600on`; `config_accept.xml` defaults, `nm` = 600 from scratch, moist
physics from iteration 0, 24 threads, ONE pinned binary, 64 min per arm; both exit 0 with **zero
NaN**, `max w_u` 30.8047 against the +-100 clamp in both).

**THE CONTROL IS ALSO THE OFF-BRANCH CHECK AND IT REPRODUCES `output_twctl` TO THREE FIGURES** —
Precip **997.7** against the recorded 998.4, `r` **+0.457** identical, bands **3430.1 / 270.3 /
156.6 / 7.5** against 3432.2 / 271.0 / 156.6 / 7.5 — on a binary that has since gained
`ATM_MICRO_NDIM`, `ATM_CWB_DIAG`, `ATM_SATADJ_*`, `ATM_RADIATION_MODE` and the face-divergence
probe, none of which touches the default branch.

**THE MANUFACTURED WATER IS 7.7 % OF THE RESERVOIR OVER 120 SECONDS.** Cumulative over 301 calls:
`phase_split` **+2.3639 mm** of column water in the control against **+2.4e-15 mm** repaired, on a
precipitable water of 30.3 mm. The CWB row goes **+5.4877e+05 -> -3.3183e+04 mm/a**.

| iteration 600 | control | **`ATM_SATADJ_PHASE=1`** | NASA |
|---|---|---|---|
| **Precip mm/a** | **997.7 (+2.0 %)** | **947.3 (-3.2 %)** | 978.3 |
| **pattern r** | +0.457 | **+0.459** | |
| **centred RMS** | 1464.3 | **1405.5 (-4.0 %)** | |
| **sigma model/NASA** | 2.39 | **2.29** | 1.00 |
| 0-15 deg | 3430.1 | **3241.9 (-5.5 %)** | 1487.0 |
| 15-35 deg | 270.3 | 255.9 | 761.4 |
| **35-65 deg** | 156.6 | **159.9 (+2.1 %)** | 981.1 |
| **65-90 deg** | 7.5 | **10.1 (+35 %)** | 364.2 |
| land / ocean | 804.1 / 1074.3 | 753.5 / 1024.1 | 782.3 / 1055.8 |
| **P/E** | 1.96 | **1.88** | 1.00 |
| precipitable water | 30.3 | 30.2 mm | |

**EVERY SHAPE METRIC IMPROVES AND THE GLOBAL MEAN OVERSHOOTS.** The centred RMS falls 4 %, sigma
moves toward 1 for the first time since the flip of 2026-09-01, the tropical spike falls 5.5 %,
**both starved bands rise**, and `P/E` moves toward closure. And the mean goes from +2.0 % of NASA
to **-3.2 %**, because **about 5 % of this model's precipitation was the manufactured water**.
*That is the seventh occurrence of the cancelling-pair pattern in this file, and the rule recorded
against the last one applies here:* **"the global mean was never the problem and is not the target.
Quote `r`, `sigma` and the four bands, or quote nothing."** By that rule this is an improvement; by
the mean alone it is a 5 % regression, and both statements are about the same run.

**AND IT PUTS A KNOWN FITTED CONSTANT BACK IN PLAY, WHICH IS THE REASON NOT TO FLIP IT ALONE.**
`ATM_RH_MIN_PTOP` = 475 was chosen because it was *predicted from the curve and then confirmed* to
land on NASA — at 992 mm/a, on the branch that carried this source. Remove 5 % of the
precipitation and that fit no longer sits where it was fitted. **A flip of `ATM_SATADJ_PHASE`
implies a re-look at `ATM_RH_MIN_PTOP`**, in the same way `ATM_ICE_LIMIT_ARRIVING` and
`ATM_RAIN_AREA` had to be flipped as a pair.

**Every scored quantity improves, and the two STARVED bands move the right way** — which is
coherent with where the spurious source was: cold cells holding liquid, i.e. mid and high
latitudes aloft.

**FLIPPED ON BY DEFAULT 2026-09-09, AT THE USER'S INSTRUCTION, AND ALONE — `ATM_RH_MIN_PTOP` WAS
SWEPT IN THE SAME STEP AND DELIBERATELY NOT MOVED.** The paragraph above says a flip of this knob
implies a re-look at `ATM_RH_MIN_PTOP`, because 475 was fitted to land on NASA on the branch that
carried this source. The re-look was done and its answer is to leave it: **raising `PTOP` buys the
mean back and hands the whole shape gain back with it.** Four arms, `nm` = 100 from scratch, one
pinned binary `cli/atm_ptop`, `config_accept.xml` defaults, 24 threads, all exit 0 with zero NaN:

| arm | `SATADJ_PHASE` | `RH_MIN_PTOP` | Precip | **r** | **centred RMS** | **sigma** | 35-65 | 65-90 | land | ocean |
|---|---|---|---|---|---|---|---|---|---|---|
| control | 0 | 475 | **975.8 (-0.3 %)** | +0.456 | 1432.1 | 2.33 | 157.1 | 7.6 | 766.3 | 1058.7 |
| **the flip** | **1** | **475** | **931.8 (-4.7 %)** | **+0.457** | **1378.6** | **2.25** | **160.4** | **10.2** | 713.8 | 1018.2 |
| | 1 | 500 | 1028.4 (+5.1 %) | **+0.462** | 1516.5 | 2.48 | 161.2 | 10.2 | **794.4** | 1121.0 |
| | 1 | 525 | 1098.7 (+12.3 %) | +0.456 | 1641.9 | **2.66** | 162.1 | 10.2 | 848.8 | 1197.6 |
| *NASA* | | | *978.3* | | | *1.00* | *981.1* | *364.2* | *782.3* | *1055.8* |

**THE MEAN AND THE SHAPE POINT IN OPPOSITE DIRECTIONS ALONG THIS KNOB, AND THE SHAPE IS THE ONE
THAT MATTERS BY THIS FILE'S OWN RULE.** `PTOP` = 500 recovers the mean and overshoots it, at
**sigma 2.25 -> 2.48 and centred RMS 1379 -> 1517 — both worse than the control ever was**; 525 is
worse again on both. The mechanism is the one the original `PTOP` sweep recorded: above ~500 hPa
the ice is saturated, so everything the floor adds lower down is LIQUID, and tropical liquid is
exactly the amplitude error `sigma` measures. **`r` is the one metric that prefers 500 (+0.462) and
it should be discounted here** — a pattern correlation is insensitive to amplitude, so it can
improve while the field's variance runs away from NASA's, which is what `sigma` and the RMS say is
happening; and `r` falls back to +0.456 at 525, so it is not monotone either.

**AND THE `nm` = 100 AND `nm` = 600 PAIRS AGREE ON EVERY METRIC'S DIRECTION**, which is the
cross-check that decided it: mean down, `r` up, centred RMS down, `sigma` down, both starved bands
up, `P/E` toward closure, at 20 seconds of physical time and at 120. **`ATM_SATADJ_PHASE=0`
restores the shipped branch exactly**, and the `[RUN CONFIG]` banner now prints `SATADJ_PHASE`
with a `*` when it is compiled-in.

**WHAT THE FLIP DOES NOT CLAIM.** The mean is now **-3.2 % of NASA at 600 iterations** where the
old branch was +2.0 %, and by the mean alone that is a regression — both statements are about the
same run and this file's rule picks the shape. The land/ocean split moves the WRONG way
(766/1059 -> 714/1018 against 782/1056), which is the one scored quantity that does not improve
and is recorded here rather than left out. And the residual non-conservation in this routine is
now ONE named sink, `clampAndFade`'s `cloud *= alpha` below `t_00`, at **-3.98e+04 mm/a**.

### ★ THE COLD FADE, CLOSED: `SaturationAdjustment` CONSERVES MASS EXACTLY, AND IT BUYS NOTHING

**AND THE ONE-LINE DESCRIPTION OF THE DEFECT ABOVE IS WRONG — IT IS NOT "BELOW `t_00`"**
(2026-09-20). `alpha = 1/(1 + exp(-(T - t_00)/fade_K))` is a SIGMOID with a 5 K half-width, not a
step, so it bites far above the homogeneous-freezing point. Share of the removal by temperature,
measured on `output_mn_ctl`'s own 87E slice at iteration 520 — no run:

| band | below `t_00` | `t_00`..+5K | +5..+10K | **-27..-17 C** | **-17..0 C** | **above 0 C** |
|---|---|---|---|---|---|---|
| share | 7.5 % | 7.6 % | 17.1 % | **38.4 %** | **26.8 %** | **2.6 %** |

**92.5 % OF IT HAPPENS ABOVE `t_00`, WHERE SUPERCOOLED LIQUID IS ENTIRELY ORDINARY, AND 2.6 %
HAPPENS ABOVE 0 C, WHERE IT IS NOT EVEN SUPERCOOLED** — because the sigmoid never reaches 1 (at
0 C `alpha` = 0.99939, so it deletes 0.06 % of the cloud EVERY call at EVERY temperature, for
ever). **It is a global exponential decay on cloud water wearing a phase transition's name**, and
it is a SECOND, redundant phase device on top of a correct one: `adjustSaturation`'s CND/DEP split
already ramps over `(T - t_00)*t_range_inv`, the whole mixed-phase range. Below `t_00` it has
almost nothing left to act on — that routine's hard freeze has already moved the cloud to ice, and
in a spun-up field the ice/liquid ratio there is **84:1**.
*Its original purpose is spent: it was the containment for the NZ Alps cold-zone supersaturation
runaway, and the always-on supersaturation removal beside it is that defect's ROOT FIX — its own
comment says it acts "for EVERY cell, independent of the alpha fade". On the current default the
`supersat` bucket reads exactly 0.*

**`ATM_SATADJ_FADE=<0|1|2>`, DEFAULT 0 = SHIPPED and byte-identical** (13 of 14 files against the
pre-knob binary at 1 thread; the 14th is `RUN_CONFIG.txt`, differing by the new banner token
alone). **1** = freeze it — same cells, same `alpha`, liquid -> ice with the latent heat of fusion
following the mass ((`ls`-`lv`)/`cp_l` = 308.5 K per kg/kg); conserves MASS only. **2** = do not
fade; conserves mass AND phase. **Both `want_differ` controls PASS at `nm` = 20** (13 files differ
each), so the off-branch pass is not a no-op.

**THREE ARMS, 600 FROM SCRATCH, ONE PINNED BINARY `cli/atm_sf`, 8 threads each and all three
concurrent** (`output_sf_ctl` / `sf_frz` / `sf_off`, 2 h 26 min; all exit 0, **zero NaN** through
155/357/483, `converged` = 1 in all three). Two repair modes rather than one because `frz - ctl`
is the MASS and `off - frz` is the PHASE; reading only `off - ctl` would charge the whole
difference to conservation.

**THE BUDGET NOW SHUTS COMPLETELY**, `ATM_SATADJ_DIAG` at call 301:

| | `fade` per call | cumulative, 301 calls |
|---|---|---|
| **shipped** | **-4.2147e-04 mm** | **-0.1263 mm** |
| **`=1` freeze** | -3.2e-18 | +8.5e-17 |
| **`=2` no fade** | **+0.000000e+00 exactly** | +9.9e-26 |

Every bucket in the routine — `entry_clip`, `phase_split`, `cold_delete`, `neg_clip`, `supersat`,
`cap`, `fade` — is now zero with `unattributed` zero. **`SaturationAdjustment` conserves total
water exactly, for the first time.**

**AND THE CLIMATE IS A NULL.**

| iteration 600 | `sf_ctl` | `sf_frz` | `sf_off` | NASA |
|---|---|---|---|---|
| Precip mm/a | 950.64 | 950.25 | 950.09 | 978.3 |
| pattern r / sigma | +0.459 / 2.29 | +0.458 / 2.30 | +0.460 / 2.30 | |
| 0-15 / 15-35 | 3254.2 / 256.6 | 3256.5 / 252.5 | 3251.5 / 256.5 | 1487.0 / 761.4 |
| **35-65 / 65-90** | **159.9 / 10.1** | **160.7 / 10.3** | **160.3 / 10.3** | 981.1 / 364.2 |
| precipitable water | 30.24 | 30.24 | 30.24 mm | |
| **`max u` / `max w`** | **0.025303 / 26.479355** | **identical** | **identical** | |

Precipitation moves **0.06 %** — at the documented fixed-thread-count non-determinism — and the
velocity extrema are identical to every digit in all three arms.

**THE CONDENSATE DOES RESPOND, EXACTLY AS EACH MODE IS BUILT TO**, which is what separates a null
from a dead knob. In the cold zone (T < -17 C) of the 87E slice:

| | `sf_ctl` | `sf_frz` | `sf_off` |
|---|---|---|---|
| cloud **liquid** | 1.30465 | 1.30833 (+0.3 %) | **1.39902 (+7.2 %)** |
| cloud **ice** | 4.14835 | **4.25000 (+2.4 %)** | 4.15937 (+0.3 %) |

**Mode 1 puts the water in ice and mode 2 leaves it liquid**, and globally mode 1 raises `CloudIce`
**+2.1 %** against mode 2's **+0.19 %** — an 11x difference. That is the pre-registered
discriminator and it argues **for mode 2**: mode 1 manufactures ice at -10 to -25 C, which is the
band `ATM_RH_CRIT_ICE` was calibrated in.

**★ AND THE COMPARISON WITH B+1 IS THE FINDING, BECAUSE IT IS COUNTERINTUITIVE.**

| | term corrected | rate | 35-65 deg |
|---|---|---|---|
| **B+1** `ATM_MICRO_NDIM` | microphysics source coefficient | 1712 mm/a | **+14.6 %** |
| **B+2** the cold fade | a water sink | **3.3e+04 mm/a, 20x larger** | +0.5 %, nothing |

**SIZE IN THE WATER BUDGET DOES NOT PREDICT IMPACT.** B+1's term scales `S_v`/`S_c`/`S_i`/`S_g` —
the rates that feed autoconversion AND the ground flux, i.e. the PRECIPITATION-FORMING pathway.
The fade acts on cloud water where condensation replaces it within the call: it is **0.6 % of the
~5e+06 mm/a condensation/evaporation cycle that buffers the condensate**. That distinction, not
magnitude, is what separated them.
*⚠ And the "36x the precipitation" framing this file reached for first is the less explanatory
one. It is true as a RATE; integrated over the run the fade removes **0.1263 mm** against a
30.2 mm reservoir — **0.42 %**, continuously resupplied. The second number is the one that
predicts the null.*

**THREE OF THE FOUR PRE-REGISTERED EXPECTATIONS WERE WRONG**, recorded because this file records
them: (1) "both repairs raise the cloud water" — mode 1 LOWERS it (-0.14 %), because it converts
liquid rather than adding condensate; (2) the IWP discriminator was right and fired; (3)
"precipitation rises in both" — both FELL, by 0.04 % and 0.06 %, noise either way; (4) stability,
right.

**DEFAULT STAYS 0.** The defect is real and is now closed behind a knob; what is measured is that
closing it costs nothing and buys nothing at 600 iterations. **If it is ever flipped it should be
MODE 2**, on the ice argument above, and it carries the same `ATM_RH_MIN_PTOP` coupling every
precipitation-moving flip in this tree carries — though at 0.06 % that coupling is currently moot.


### ★ B+3 MEASURED: the injection and the removal were a CANCELLING PAIR, and the model barely notices

**`ATM_EVAP_FLUX=<0|1>`, DEFAULT 0 = SHIPPED and byte-identical.** The off-branch check is a CHAIN
check against `cli/atm_sf`, two binary generations back, so it clears `ATM_SATADJ_FREEZE_LATENT`
and `ATM_EVAP_FLUX` at once: **13 of 14 files identical**, the 14th differing by exactly the two
new banner tokens. The `want_differ` control passes (12 files differ).

**THE DEFECT.** `waterVapourEvaporation` computes a real bulk evaporation -- Dalton, Meyer or
Rohwer, in mm/d, into `m.Evaporation.y` -- and **does not use it**: that array reaches the print,
the VTK, and nothing that drives the model. What moistens the air is `c_eq`, the humidity at which
evaporation would BALANCE precipitation, as a relaxation at `i` = 0 and an ABSOLUTE ADDITION at
`i` = 1..3. **A humidity PRESCRIPTION wearing a flux's name.** `ColumnWaterBudget` charges the
stage **+5.4454e+06 mm/a**, 100 % of it in the surface band, against the active model's own E of
**502.9 mm/a** -- a factor of **~10 800** -- and **30.8 % of ocean cells sit ON the `c_sat_i` cap**,
which is the `ATM_EVAP_SPREAD` note's "ratchets to saturation rather than reaching an equilibrium"
measured rather than argued.

**IT IS THE MOISTURE TWIN OF `omega_teq`, AND WORSE.** That relaxation is 0.20 per ITERATION
against a 3293 s surface flux -- 3290x too fast, "by construction rather than by tuning". Here
`w_norm` = 0.6439 per iteration is an e-folding of **0.97 iterations = 0.194 s**, against a bulk
flux needing ~1e5 iterations to move the bottom layer's humidity by O(1).

**LEVEL 0 IS DELIBERATELY NOT TOUCHED**, applying the 2026-09-06 decision: level 0 is a PRESCRIBED
SKIN, a surface flux belongs at the first AIR level, and level 0 is not RK4-integrated
(`i` = 1..im-2) so removing its relaxation would leave it unconstrained rather than physical. Same
choice as `ATM_SFC_FLUX` for sensible heat and `HYD_SFC_FLUX` in the ocean.

**PAIR, 600 FROM SCRATCH, ONE PINNED BINARY `cli/atm_ef`, 12 threads each and concurrent**
(`output_ef_ctl` / `ef_on`, 100 min; both exit 0, **zero NaN** through 155/357/483).

**THE KNOB ENGAGES EXACTLY AS DESIGNED, AND THAT IS INDEPENDENT OF THE CLIMATE RESULT:**

| per call, ocean | `ef_ctl` | `ef_on` |
|---|---|---|
| injected into levels 1..3 | 1.246e-01 mm | **2.232e-06 mm** (55 800x smaller) |
| cells on the `c_sat` cap | **30.78 %** | **0.00 %** |

**★ AND THE COLUMN WATER BUDGET SHOWS WHY THE MODEL DOES NOT CARE.**

| CWB, mm/a | `ef_ctl` | `ef_on` |
|---|---|---|
| **evaporation** | **+5.4454e+06** | **-7.3712e+04** (74x smaller AND sign-flipped) |
| **RungeKutta** | **-7.7134e+06** | **-2.1868e+06** (3.5x smaller) |
| damp_wiggles(q) | +2.5245e+06 | +2.4754e+06 |
| **NET** | **+1.6160e+05** | **+1.5622e+05 (-3.3 %)** |

**THE 5.4e+06 INJECTION AND THE 7.7e+06 REMOVAL WERE A NEAR-CANCELLING PAIR.** Delete the
injection and the removal shrinks by almost as much, leaving the NET -- the model's actual water --
**3.3 %** lower. This is the B+4 finding *"the whole column water is the 2 % residue of two
~5e+06 terms"* demonstrated by deleting one of the two, rather than inferred from their sizes.

**THE CLIMATE IS ESSENTIALLY A NULL, AND MY PRE-REGISTERED "LARGE DRYING" WAS WRONG.**

| iteration 600 | `ef_ctl` | `ef_on` | NASA |
|---|---|---|---|
| **Precip mm/a**, high parity | 947.7 | **940.2 (-0.8 %)** | 978.3 |
| Precip, low parity | 900.5 | 887.7 (-1.4 %) | |
| pattern r / sigma | +0.458 / 2.29 | +0.458 / 2.29 | |
| centred RMS | 1406.2 | 1402.1 | |
| 0-15 / 15-35 | 3244.1 / 255.3 | 3227.1 / 251.1 | 1487.0 / 761.4 |
| **35-65 / 65-90** | **159.9 / 10.1** | **154.9 (-3.1 %) / 7.8 (-23 %)** | 981.1 / 364.2 |
| land / ocean | 755.0 / 1024.0 | 754.0 / 1013.9 | 782.3 / 1055.8 |
| precipitable water | 30.2 | 30.2 mm | |
| **E (active, Meyer)** | **502.9** | **707.0 (+40.6 %)** | |
| **P - E** | **421.3** | **206.6 (-51 %)** | 0 |

Removing a moisture source **10 800x** the flux costs **0.8 %** of the precipitation. The whole
column dries only **2.2-2.7 % at every level**, uniformly, and precipitable water does not move at
all. *⚠ Re-checked 2026-09-22 (the printed PW was frozen): live PW moves -0.68 %, over the ocean
only — land is identical to four figures.*

**AND IT MOVES THE STARVED BANDS THE WRONG WAY**, which is the sharpest contrast with B+1: 35-65
deg **-3.1 %** and 65-90 deg **-23 %**, where `ATM_MICRO_NDIM` gave +14.6 % and +101 %. Two
water-budget repairs of comparable size, opposite signs on the bands.

**`P - E` HALVES, AND THAT IS NOT THE IMPROVEMENT IT LOOKS LIKE.** 421.3 -> 206.6 mm/a, because E
rises 40.6 %. But B+3 is the item that established `P - E` compares a FLUX with a DIAGNOSTIC that
drives nothing -- so a knob that changes the diagnostic moves the gap without closing a budget.

**WHY E RISES IS ONLY PARTLY ACCOUNTED FOR, AND THE FIRST EXPLANATION WAS MEASURED AND REFUTED.**
Both formulas rise ~40 % (Dalton 528.0 -> 737.4, Meyer 502.9 -> 707.0), so the common factor --
the saturation deficit -- is what moved. Measured over the 43 602 OCEAN cells at level 0: surface
RH **87.43 % -> 85.34 %** and the mean deficit **3.7826 -> 4.2399 hPa, +12.1 %**, against
**+14.9 %** predicted from the 2.15 % humidity fall at that RH -- so the deficit mechanism is
confirmed in direction and size. **But +12.1 % is a third of the +40.6 % in E, and the remainder
is NOT explained.** It is not the wind: `max u`, `max v` and `max w` are identical to six digits.
Part of the gap is a timing mismatch in the comparison -- the slice is iteration 520 and the E
print is iteration 600 -- and the rest is open.
*The first attempt at this used a one-longitude land+ocean RH of 51.5 %, which predicts +2.3 % and
looked like a refutation of the mechanism. It was the wrong statistic, not the wrong mechanism.*

**DEFAULT STAYS 0**, and here the reason is not caution. The repair is correct -- a computed flux
should drive the model rather than be discarded -- but at this integration length a physical
evaporation is ~1e5 iterations from acting, so `ATM_EVAP_FLUX=1` does not give the model a working
surface moisture flux: **it removes the prescription and puts almost nothing in its place**, and
the near-surface humidity is then held up by transport and by the level-0 skin alone. That is the
same wall as `ATM_HYDRO_PGF`'s `1/f`, `HYD_SFC_FLUX` and `surf_drag`. What is settled is the
SIZE of the prescription (10 800x), that it is a near-cancelling pair with the RK4 removal, and
that the model's precipitation barely rests on it.

### `ATM_SATADJ_FREEZE_LATENT`: the other freezing site had no energy, and there is nothing left to freeze

**`adjustSaturation`'s hard cold freeze releases NO LATENT HEAT** (2026-09-20). Under
`ATM_ICE_COLD` — the DEFAULT — the `if (T < t_00)` block sits AFTER the Newton write-back and does
`ice += cloud; cloud = 0;` without ever touching `t_row[k]`. A phase change with no energy
attached.

**IT IS NOT A DOUBLE COUNT, AND THAT HAD TO BE CHECKED BEFORE IT COULD BE CALLED A DEFECT.** The
Newton loop charges `T -= lv_over_cp*d_cnd + ls_over_cp*d_dep` — `lv` for vapour<->LIQUID, `ls` for
vapour<->ICE. Liquid -> ice appears in neither. Below `t_00` the CND/DEP split already sends all
FRESH condensation straight to ice at `ls`, so what this block freezes is PRE-EXISTING liquid,
charged `lv` when it formed. `lv + lf = ls` closes the cycle exactly.

**`ATM_SATADJ_FREEZE_LATENT=<0|1>`, DEFAULT 0 = SHIPPED and byte-identical** (13 of 14 at 1 thread
against `cli/atm_sf`; the 14th is the banner token alone). **The `want_differ` control PASSES** —
6 of 14 files differ at `nm` = 20 from scratch, including BOTH momentum budgets, so a pure
thermodynamic repair at the cirrus level reaches the dynamics through buoyancy inside 4 s of
physical time. That control mattered: this knob could easily have touched nothing.

**AND ON A SPUN-UP FIELD IT IS A NULL, FOR A REASON THAT IS ARITHMETIC** (`output_fl_ctl` /
`fl_on`, 600 -> 700 from `output_mn_ctl/atm_restart_0Ma_600.bin` md5 `082f884e`, 12 threads each,
both exit 0 with zero NaN). Every printed metric is **identical to the digit** — Precip 959.8,
`r` +0.460, cRMS 1419.0, sigma 2.32, all four bands — and the only slice array that differs is
`PsiMerid`, by 1.5e-05 on values of ~1e+08, a relative **1e-13**.

**THE POPULATION IT CAN ACT ON HOLDS 0.050 % OF THE CLOUD.** On the spun-up 87E slice, 1618 cells
sit below `t_00` and carry **0.019 of 38.19** units of cloud liquid, against 1.59 of ice there — a
ratio of **84:1**, because `adjustSaturation`'s own freeze has already done the work and what is
left is the tail. If ALL of it froze the warming would be **0.0036 mK per cold cell**, four orders
below anything the model prints.

**SO THE KNOB IS CORRECT, CONNECTED AND NEGLIGIBLE, AND THE THREE CLAIMS ARE INDEPENDENT.**
Connectivity is established at 1 THREAD, where this model IS reproducible and the off-branch check
is bit-exact; the null is established at 12 threads on a spun-up field, where the difference sits
below the documented non-determinism. **Do not read the 12-thread null as evidence the knob does
nothing** — the 1-thread control says otherwise. **Default stays 0.**

### The knob is written and swept: `ATM_MICRO_NDIM`, a 2783x coefficient correction that moves the precipitation 0.5 %

**`ATM_MICRO_NDIM=<strength>`, default 0.0 = shipped, off-branch BYTE-IDENTICAL over 20 of 20
written files at 1 thread** against a binary built before either this knob or `ATM_CWB_DIAG`
existed (the 21st, `RUN_CONFIG.txt`, differs only in the output path). It blends the coefficient
on the four microphysics source terms in `RHS_Atm_Turb.cpp`:

    coeff_micro = r_humid + s * (L/u_0 - r_humid)

so `s` = 0 is exactly `r_humid` and `s` = 1 is exactly `L/u_0` = **2002.9 s**, the advective unit
the model prints in its own `[TIMESCALES]` banner.

**IT DELIBERATELY DOES NOT MATCH `coeff_MC_q`, AND THAT IS THE ONE DESIGN DECISION IN IT.** The
neighbouring convective moisture source uses `ndimLength()/(u_0*c_0)`, and `ndimLength()` returns
`L_atm` = 400 unless `ATM_LENGTH_NDIM` is set — which is the "40x too weak" defect that knob
exists to fix and whose own comment names `coeff_MC_*` among the terms left behind. Matching a
neighbour that is itself 40x wrong would not be a repair. Same exception, same reason, as
`HYD_BAROCLINIC_PGF` using `R_Earth` rather than the ocean's broken `inv_rm`.

**A STRENGTH RATHER THAN A FLAG**, because the endpoint is a factor of ~2800 on a term feeding
`c`, `cloud`, `ice` and `gr`, and the response is strongly non-linear in `s` (`L/u_0 >> rho`, so
`s` = 0.001 is already 2.7x and `s` = 0.01 is ~18x).

**FIVE ARMS, 600 -> 620 from `output_twctl/atm_restart_0Ma_600.bin`, `config_accept.xml` defaults,
24 threads, one pinned binary, ALL EXIT 0 WITH ZERO NaN:**

| `s` | coefficient | Precip mm/a | P_rain | P_snow | pattern r | sigma | PW mm | `max w_u` |
|---|---|---|---|---|---|---|---|---|
| **unset** | 1x | **1029.1** | 1030 | 2.436 | +0.461 | 2.47 | 30.3 | 30.804076 |
| 0.001 | 2.7x | 1029.1 | 1030 | 2.436 | +0.461 | 2.47 | 30.3 | 30.804076 |
| 0.01 | ~18x | 1029.1 | 1030 | 2.436 | +0.461 | 2.47 | 30.3 | 30.804076 |
| 0.1 | ~170x | 1029.1 | 1030 | 2.432 | +0.461 | 2.47 | 30.3 | 30.804076 |
| **1.0** | **~2783x** | **1034.3** | 1036 | 2.421 | **+0.460** | 2.47 | 30.3 | 30.804076 |
| *NASA* | | *978.3* | | | | | | |

**IT IS STABLE AT FULL STRENGTH AND IT IS CONNECTED, AND THE SECOND NEEDED ITS OWN TEST BECAUSE
THE SWEEP LOOKS LIKE A DEAD KNOB.** Four of the five arms agree to every printed digit, `max w_u`
included, which is exactly the signature of a knob that is not wired up. A 1-thread pair at
`s` = 1.0 against unset settles it: **every written file differs after two iterations and every
iteration-0 file is identical.** So the small-`s` nulls are physical.

**THE CORRECTION IS 2783x AND THE INSTRUMENT MEASURES IT DIRECTLY**, `ATM_CWB_DIAG` on both arms:

| microphysics rate arrays, mm/a | vap+cld+ice+grp | rain+snow | sum |
|---|---|---|---|
| **shipped** (`S * r_humid`) | **0.69** | -0.69 | -0.00 |
| **`ATM_MICRO_NDIM=1.0`** | **1920.18** | -1920.18 | **0.00** |
| *the same rates at `L/u_0`, printed independently* | *1920.2* | *-1920.2* | *0.0* |

At `s` = 1 the applied row equals the `L/u_0` row to the digit, which is the arithmetic check that
the blend reaches its endpoint, and **the conservation check still closes at 0.00** — correcting
the coefficient does not break the schemes' mass balance, because it scales every rate together.

**AND A 2783x CORRECTION MOVES THE MODEL'S HEADLINE OUTPUT BY 0.5 %, UPWARD.** Precipitation
1029.1 -> 1034.3, pattern r 0.461 -> 0.460, centred RMS 1515.5 -> 1516.2, sigma 2.47 both, land
830.2 -> 829.7 and ocean 1107.8 -> 1115.3 (NASA 782.3 / 1055.8), precipitable water 30.3 both. The
stage table barely moves: evaporation 5.0008e+06 -> 4.9902e+06, `RungeKutta` -7.8455e+06 ->
-7.8441e+06, NET 1.5578e+05 -> 1.5087e+05.

**THE DIRECTION IS UP, AND THAT FOLLOWS FROM THE BUDGET RATHER THAN CONTRADICTING IT.** The net
q-side term is POSITIVE — the schemes net-ADD to vapour+cloud+ice, because `S_ev` dominates — so
amplifying it adds water. *Anyone expecting a 2800x sink to dry the model out has the sign of the
net term backwards.*

**AND THE NULL IS THE SAME WALL AS `ATM_HYDRO_PGF`'s `1/f`, PREDICTABLE WITHOUT RUNNING
ANYTHING.** 1920 mm/a against a 30.7 mm reservoir is an e-folding of **5.8 days = 2.5e+06
iterations**; these arms are 20 iterations = **4.0 seconds**, i.e. **1.6e-05 of one e-folding**.
The reservoir duly does not move (30.7252 -> 30.7248 mm). **What the 0.5 % shows is that the term
acts LOCALLY on a timescale the run can see even though it cannot drain the column** — the
precipitation response is ~500x the reservoir response — and the corrected term is still only
**0.02 %** of the `RungeKutta` bucket, so it cannot compete with the evaporation/transport cycle
even when it is right.

**DEFAULT STAYS 0.0**, for the reason this tree always gives: what has been measured is 20
iterations, the drawdown this correction implies is 2.5e+06 iterations away, and its sign over a
long run is not what its sign over four seconds is. **And it does NOT close the `P - E` gap**
(461.3 -> 462.9 mm/a), which is correct and expected: the section above establishes that `P - E`
is not a budget statement in this model.

#### ★ 600 FROM SCRATCH: THE STORM-TRACK BAND MOVES 14.6 %, WHICH NOTHING DYNAMICAL HAS EVER DONE

**THE 20-ITERATION ARM ABOVE WAS A RESTART FROM A CHECKPOINT WHOSE CONFIGURATION IS NO LONGER THE
DEFAULT** (`output_twctl`, 2026-09-03 — before the four defaults flipped on 2026-09-12 and before
the 2026-09-14 `ATM_BUOY_CONSISTENT` revert), and its own write-up said the sign over a long run
was unknown. Run properly (2026-09-20, `output_mn_ctl` / `output_mn_on`, `config_accept.xml`
defaults, `nm` = 600 **from scratch**, moist physics from iteration 0, ONE pinned binary
`cli/atm_mn`, 12 threads each and both arms concurrent, 102 min; `ATM_CWB_DIAG=1` on both). Both
exit 0 with **zero NaN**, straight through **155, 357 and 483**, and `converged` = 1 in both.
The two `[RUN CONFIG]` banners differ in `MICRO_NDIM` and the output path and **nothing else**.

**THE CONTROL IS ALSO THE OFF-BRANCH CHECK AND IT REPRODUCES `output_sp600on` TO THREE FIGURES** —
Precip **947.7** against the recorded 947.3, `r` **+0.458** against +0.459, sigma **2.29** both,
35-65 deg **159.9** against 159.9 — on a binary that has since gained the `ATM_BUOY_CONSISTENT`
revert, `ATM_BUOY_TREF` and `ATM_MC_T_NDIM`.

| iteration 600 | control | **`ATM_MICRO_NDIM=1.0`** | NASA |
|---|---|---|---|
| **Precip mm/a**, high parity | 947.7 | **986.9 (+4.1 %)** | 978.3 |
| Precip, low parity | 895.6 | 936.6 (+4.6 %) | |
| bias vs NASA | -3.1 % | **+0.9 %** | |
| **pattern r** | +0.458 | **+0.455** | |
| centred RMS | 1406.2 | 1407.2 | |
| **sigma** | **2.29** | **2.29** | 1.00 |
| 0-15 deg | 3244.1 | **3267.5 (+0.7 %)** | 1487.0 |
| **15-35 deg** | 255.3 | **333.0 (+30.4 %)** | 761.4 |
| **35-65 deg** | **159.9** | **183.2 (+14.6 %)** | **981.1** |
| **65-90 deg** | **10.1** | **20.3 (+101 %)** | **364.2** |
| land / ocean | 755.0 / 1024.0 | 757.5 / **1077.7** | 782.3 / 1055.8 |
| precipitable water | 30.2 | 30.2 mm | |
| **`max u-component`** | **0.025767** | **0.025767** | identical, same cell |
| `max v` / `max w` | 2.279598 / 26.483400 | 2.279457 / **26.483400** | |
| max temperature | 34.674515 | 34.674485 | 7th digit |
| mean KE / `converged` | 36.4 / **1** | 36.4 / **1** | |

**THE INSTRUMENT CONFIRMS THE ENDPOINT EXACTLY**, which is what makes this a connection test and
not a sweep: `ATM_CWB_DIAG`'s microphysics row goes *as RK4 applies them* **0.62 -> 1712.05 mm/a**
and lands on its own independent *the same rates at `L/u_0`* reference row of **1712.0**, to the
digit. The conservation check stays at **sum 0.00** and `unattributed` at **exactly 0.0000** in
both arms, so correcting the coefficient does not break the schemes' mass balance — it scales
every rate together.

**★ THE 35-65 DEGREE BAND MOVES, AND IT SATURATES RATHER THAN DRIFTING.** Over iterations 20 ->
600 the control runs **159.0 / 160.4 / 160.0 / 159.9** — the frozen number this file has now
recorded six times — and the knob runs **159.0 -> 183.6 by iteration ~450, then flat to 183.2**.
65-90 deg does the same: **8.2 -> 20.2 by ~500, then flat.** That is an equilibrated response at
a new value, not a trajectory still in motion, and it is the opposite shape from the global mean,
which is **still climbing at 600** (+1.0 % at iteration 120, +2.0 % at 300, +3.0 % at 450,
+4.1 % at 600).

**AND THE CIRCULATION IS NOT INVOLVED, WHICH IS THE POINT.** `max u-component` is **identical to
six figures at the same cell**, `max w` identical, `max v` and max temperature agree to six and
seven digits, `HumidityRel` and `WaterVapour` move **0.07 % and 0.01 %** in the slice mean, and
the total column water path is **30.6645 against 30.6649 mm**. So a precipitation band moved
14.6 % with the velocity, temperature and vapour fields standing still.
**THIS IS THE COMPLEMENT OF *no dynamical change can move a precipitation band in this tree*, NOT
A CONTRADICTION OF IT.** That rule is about ADVECTIVE displacement — 600 iterations is 120 s and a
parcel moves 36 m — and it has always been a statement about what *dynamics* can reach in an
affordable run. A local rate law does not need to move a parcel. **Score dynamics knobs on
circulation quantities and microphysics knobs on precipitation**; the two halves of that rule are
now both measured.

**TWO REPAIRS HAVE EVER MOVED THE STORM-TRACK BAND AND BOTH ARE WATER-CONSERVATION REPAIRS.**
`ATM_SATADJ_PHASE` took it 156.6 -> 159.9 (**+2.1 %**) and this takes it 159.9 -> 183.2
(**+14.6 %**, seven times larger), and they COMPOSE — the control here already carries
`SATADJ_PHASE=1` as a default. Against the dynamical arms in this file — `ATM_TW_BALANCE`'s
71 %-stronger jet relocated INTO the band moved it **0.013 %**, the Shapiro strength sweep gave
156.6 in both arms, 600 iterations of free drift gave -0.1 % — that is a different class of lever
and it is the class this tree had concluded was exhausted.

**⚠ AND IT CORRECTS THIS FILE'S OWN STANDING ATTRIBUTION.** *The moisture transport, measured*
concludes: *"it is not reachable by a microphysics constant — that work is done, and it is what
made the land/ocean partition right"*. The 7 %-of-requirement moisture SUPPLY at 35-65 deg is
measured and stands; what does not stand is the inference that the band is therefore closed to
microphysics. **It is not the supply that was limiting what falls out of the column.**

**WHAT IT DOES NOT DO, AND THE LIMITS ARE THE USUAL ONES.** `r` moves **-0.003** and sigma not at
all, because both are dominated by the tropical spike (3267 against 1487) which is unchanged; the
band gains are real and small in absolute terms — +23 mm/a against a 821 mm/a shortfall, i.e.
**2.8 % of the gap closed**. The ocean overshoots (1024 -> 1077.7 against NASA 1055.8) while land
barely moves. 600 iterations is **120 s** and the mean has not equilibrated. And the reservoir
cannot drain on any affordable run — 1712 mm/a on 30.7 mm is 2.5e+06 iterations — so what is
measured is the fast LOCAL response, as it was at 20 iterations.

**⚠ A "FACTOR OF 5" IN THE CLOUD WATER IS ONE CELL, AND THE FIELD MOVES 6 %.** The printed
`max cloud water` goes **0.169157 -> 0.851894 g/kg** at 24N 74W, 0 m — a coastal surface cell, this
tree's known pathology locus. On the 87E zonal slice at iteration 520 the MEANS are
`CloudWater` **+5.8 %**, `CloudIce` **-1.2 %**, `CloudGraupel` **0.0 %**. *The max is one cell, and
this file's own rule — read `Psi(ground)` as an rms and never as a max — applies to condensate
too; the 5x was read as a field change here before the slice was opened.*

**FLIPPED ON BY DEFAULT 2026-09-21, AT THE USER'S INSTRUCTION, AND ALONE.** What is settled:
correct physics derived rather than quoted, connected, endpoint-verified by an independent
instrument, stable from scratch through all three failure points, byte-identical off, and the
largest movement of the starved bands this tree has produced. **`ATM_MICRO_NDIM=0.0` restores the
shipped branch exactly**, and the `[RUN CONFIG]` banner now prints `MICRO_NDIM=1.0*`.
**⚠ THE KNOB IS READ IN THREE PLACES AND ALL THREE DEFAULTS MOVED TOGETHER** —
`RHS_Atm_Turb.cpp:1448` (the physics) and `ColumnWaterBudget.h:281` and `:371`. Flipping only the
physics would leave `ATM_CWB_DIAG` reporting `r_humid` while RK4 applies `L/u_0`: *an instrument
lying about the one quantity it exists to measure*, which is this tree's most frequent defect
class and would have been invisible to a byte check.

### The `ATM_RH_MIN_PTOP` coupling is measured and the two knobs are SEPARABLE

The flip was held back by one thing: **`ATM_RH_MIN_PTOP` = 475 was FITTED to land on NASA on the
branch that does NOT carry this correction**, and `ATM_MICRO_NDIM` moves the mean -3.1 % ->
+0.9 %. Re-swept 2026-09-21, `nm` = 600 **from scratch**, four arms, one pinned binary
(`cli/atm_mn`, so `output_mn_on` IS the 475 arm), 3 x 8 threads concurrent, all exit 0 with zero
NaN through 155/357/483. **AND THE SWEEP RUNS DOWNWARD**, reversing 2026-09-09: with the
correction on the mean is already +0.9 %, so nothing needs buying back, and the question is
whether LOWERING `PTOP` — taking the RH floor off the liquid deck — cuts the tropical spike
without giving back the bands.

| `PTOP` | Precip | bias | `r` | cRMS | **sigma** | 0-15 | 15-35 | **35-65** | **65-90** | land / ocean |
|---|---|---|---|---|---|---|---|---|---|---|
| **425** | 806.5 | **-17.6 %** | 0.407 | 1199 | **1.87** | 2545 | 335.4 | **182.1** | **20.3** | 603.0 / 887.0 |
| 450 | 895.5 | -8.5 % | 0.447 | 1281 | 2.07 | 2894 | 340.2 | **182.5** | **20.3** | 687.5 / 977.9 |
| **475** | **986.9** | **+0.9 %** | 0.455 | 1407 | 2.29 | 3268 | 333.0 | **183.2** | **20.3** | **757.5 / 1077.7** |
| 500 | 1091.6 | +11.6 % | **0.461** | 1554 | 2.53 | 3673 | 342.1 | **184.0** | **20.3** | 839.0 / 1191.6 |
| *NASA* | *978.3* | | | | *1.00* | *1487* | *761.4* | *981.1* | *364.2* | *782.3 / 1055.8* |

(High parity. Low: 716.1 / 831.4 / 937.9 / 1032.8, sigma 1.81 / 2.05 / 2.29 / 2.52.)

**★ THE BANDS ARE INVARIANT, WHICH IS THE RESULT.** 35-65 deg moves **1.0 %** across the entire
sweep and 65-90 deg reads **20.3 in all four arms, identical to the digit** — against the
control's 159.9 and 10.1. So `PTOP` is not a storm-track lever in either direction, B+1's gain is
untouched by it, and **the fitted constant does not have to move.**

**★★ AND SIGMA CARRIES NO SHAPE INFORMATION ALONG THIS KNOB — it is the global mean in disguise.**
Sigma does improve downward, 2.53 -> **1.87**, the best this tree has produced. But
`sigma/sigma(500)` reads **0.739 / 0.818 / 0.905** against `mean/mean(500)` of
**0.739 / 0.820 / 0.904** — *the two agree to 0.3 % at every point.* The model is not
redistributing the tropical spike, it is drying UNIFORMLY, and the normalised spike
(0-15 / global) barely moves: 3.365 -> 3.156 against NASA's 1.520. **So along this knob "quote
sigma, not the mean" is the same number twice**, and this file's own rule has to be read with
that caveat: *sigma is scale-free only against changes that are not a pure scaling.*

**WHAT DECIDED IT, THEREFORE, IS `r` AND THE LAND/OCEAN PARTITION — the two genuinely scale-free
scores.** `r` by parity mean **degrades** downward (0.468 / 0.465 / 0.457 / **0.443** for
500/475/450/425). And the partition at 475 is **757.5 / 1077.7 against NASA's 782.3 / 1055.8** —
within 3 % and 2 %, the best this configuration has produced, on a diagnostic nothing was tuned
against — where 425 gives 603.0 / 887.0 (**-23 % and -16 %**) and even the scale-free land/ocean
RATIO breaks (0.680 against 0.703 for the other three; NASA 0.741). **`ATM_RH_MIN_PTOP` stays
475.**

*Two by-products.* The radiation moves WITH the drying and not independently — cloud LW forcing
29.48 -> 28.34 toward Earth's ~25, all-sky OLR 234.5 -> 235.5 toward ~240, clear-sky flat at
263.8-264.0 — so that gain is bought at 18 % of the precipitation and is not free. And
**precipitable water is 30.1 / 30.2 / 30.2 / 30.3 across a 35 % range of precipitation** *(frozen
values; live 30.69 / 30.74 / 30.80 / 30.86, a 0.6 % span — re-checked 2026-09-22, holds)*, so
`PTOP` is purely a CONVERSION-EFFICIENCY lever, the same signature as the post-600 drift.

## The radiation scheme is a DIAGNOSTIC: `radiation_mode` 5 throws away every temperature it computes

**THE REPAIR FOR "THE SOLVER HAS NO FIXED POINT" HAS NOW BEEN RUN IN THE FULL MODEL, WHICH IT
NEVER HAD, AND IT CANNOT MATTER — FOR A REASON THAT IS STRUCTURAL AND NOT A TIMESCALE**
(2026-09-06). `ATM_RAD_EQUIL` + `ATM_SW_INSOL` are verified OFFLINE against a 200 000-sweep Jacobi
at `max|dT|` = 0.000000 and have stayed default 0 "pending model arms". Three arms, 600 -> 700 from
`output_twctl/atm_restart_0Ma_600.bin`, 24 threads, one pinned binary, all exit 0 with **zero NaN**:

| | control | **`RAD_EQUIL` + `SW_INSOL`** | `RAD_EQUIL` alone |
|---|---|---|---|
| TOA incoming | 151.3 W/m2 | **340.3** | 151.3 |
| planetary albedo | 0.309 | 0.311 | 0.309 |
| **SW absorbed at the surface** | **104.6 W/m2** | **234.3** | 104.6 |
| **max surface T** | **34.68 C** | **33.92 C** | **33.87 C** |
| min T | -56.50 | -56.50 | -56.50 |
| P / E / (P/E) | 1014.6 / 512.5 / 1.98 | 972.4 / 497.1 / 1.96 | 1000.7 / 502.9 / 1.99 |

**THE PAIR MORE THAN DOUBLES THE ABSORBED SHORTWAVE — +130 W/m2 — AND THE SURFACE GETS 0.76 K
COLDER.** And the half arm, which carries the CONTROL's shortwave, lands within 0.05 K of the pair.
**So the 130 W/m2 contributed essentially nothing**, and what little moved tracks the solver change,
not the energy.

**THE CAUSE, READ OFF THE SOURCE AND NOT INFERRED.** In `radiation_mode` 5 the in-loop block
(`cAtmosphereModel.cpp:1841`) does three things:
1. `apply_co2_perturbation(false)` builds `t_eq` = **Scotese baseline + CO2 perturbation**
   (`:887`, `t_eq = t_eq_base + dpert`). **MLR is not in it.**
2. `cloud_radiation_diag()` saves `t`, runs `MultiLayerRadiation::run()` — which writes `t` — and
   then **RESTORES the saved `t`**, twice, once after the clear-sky pass and once after the cloudy
   one. The comment on the second is *"restore dynamical t (radiation.x kept cloudy)"*. Only the
   diagnostic flux survives.
3. `apply_teq_relaxation()` relaxes `t` onto that prescribed `t_eq` at `omega_teq` = 0.20 per
   iteration.

**SO THE MODEL'S TEMPERATURE IS PRESCRIBED AND THE RADIATION IS A DIAGNOSTIC. Every temperature
`MultiLayerRadiation` computes is deleted on the same call.** No radiation change — the solver, the
shortwave, the band constants, the cloud optics, the optical depths — can move this model's
temperature by any route, at any run length.

**AND THAT CORRECTS THIS FILE'S OWN ATTRIBUTION.** The paragraph *"THE TEMPERATURE IS ALSO NOT
REACHABLE BY THE RADIATION KNOBS AT THIS `nm`"* explains the same null by the cadence and the run
length — *"MLR reaches `t` only through `t_eq` on a `teq_refresh_stride` = 20 cadence, and 100
iterations is 20 seconds"*. **MLR does not reach `t` through `t_eq` at all**: `t_eq` is Scotese plus
a CO2 perturbation and never sees MLR's output. The run length is irrelevant, and *"the INITIAL
profile is the only lever on this timescale"* is true for a reason that has nothing to do with the
timescale. **Ninth instance in this tree of a null attributed to a timescale that is structural** —
the same shape as `ATM_SFC_FLUX`, where the timescale argument was real but was not the only thing
going on.

**WHAT THAT MEANS FOR THE WHOLE RADIATION CHAIN.** `ATM_RAD_EQUIL`'s exact sweep, `ATM_SW_INSOL`'s
correct insolation, the `eps_dry`/`co2_band` sweeps, `ATM_TAU_PBROAD`, the OLR work, the cirrus and
`cwp_cap_col` findings — **all of it is diagnostic under `radiation_mode` 5**, and none of it can
be judged by a temperature or a precipitation response. That is not a reason to distrust those
measurements; the fluxes, optical depths and OLRs are real and were measured on the model's own
field. It is a reason to stop expecting them to move a climate, and to say so when quoting them.

**AND `warnIfHalfRepaired()` IS RIGHT ABOUT THE SCHEME AND IRRELEVANT TO THE MODEL.** Offline, one
of the pair alone is the worst of the four arms — the shortwave alone diverges to 140.92 K with an
inverted lapse. In the model the half arm is indistinguishable from the pair (33.87 vs 33.92 C),
because the branch it damages is one whose output is discarded. Keep the warning; it protects the
harness.

**THE PREREQUISITE FOR ANY OF THIS MATTERING IS NOT A RADIATION FIX.** It is a prognostic
temperature — either `radiation_mode` 1/2, which DO feed MLR into `t_eq`/`t`, measured against
mode 5 on the same checkpoint, or removing the relaxation from the free troposphere
(`ATM_TEQ_SKIN_ONLY`, written 2026-09-06 and **not** flippable for the reason recorded there: those
levels are the scaffold that makes the CO2 signal persist). **Nothing was flipped here.** The three
arms are recorded because "the repair has never been run in the model" was true and is no longer.

### And the model CAN be run with radiation in the loop: `radiation_mode` 2 is stable

**`radiation_mode` WAS A HARD-CODED `constexpr int = 5` AND THEREFORE UNTESTABLE.**
`ATM_RADIATION_MODE=<0..5>` (2026-09-06, default 5 = shipped, **byte-identical unset over 13 files
at 1 thread**) makes it settable; every use is a runtime comparison in one translation unit.
Three arms, 600 -> 700 from `output_twctl/atm_restart_0Ma_600.bin`, 24 threads, one pinned binary,
**all exit 0 with zero NaN** — including mode 2, which was the one expected to fail.

| | **5 (shipped)** | **1** | **2** |
|---|---|---|---|
| how MLR reaches `t` | **it does not — discarded** | `t_eq` := MLR's RE, carried by the in-RHS Held-Suarez term | **`t` blended toward MLR at `omega_rad` = 0.05/iter** |
| `apply_teq_relaxation` (Scotese pin) | **every iteration** | not called | not called |
| mean T, surface (i=0) | 15.603 C | 15.011 | **13.548** |
| mean T, i=1 | 12.875 | 12.544 | 11.858 |
| mean T, i=10 / i=20 / i=30 | 12.781 / 5.590 / -16.873 | 12.503 / 5.386 / -17.087 | **12.557 / 5.568 / -16.751** |
| max surface T | 34.674 | 33.682 | 33.549 |
| min T, and where | -56.500, **the lid** | -56.501, 14.6 km | **-57.424, 80S at the GROUND** |
| P / E / (P/E) | 1014.6 / 512.5 / 1.98 | 1151.1 / 524.2 / 2.20 | 1045.3 / **427.4** / 2.45 |

**MODE 2 IS STABLE, WHICH IS THE ANSWER TO THE QUESTION UNDER THE WHOLE RADIATION CHAIN.** Both
modes take a ONE-TIME step at the first checkpoint and are then flat: over the following eighty
iterations the max surface T drifts **-0.004 K in mode 1 and -0.002 K in mode 2**. The offline
harness reaches NaN in five passes and the `RAD_EQUIL`-alone arm gives a 219 K snowball; blended at
5 % per iteration alongside the dynamics, the same scheme does not run away. **This model can be
run with its radiation driving the temperature.**

**READ MODE 1 AS THE CONTROL FOR MODE 2, NOT MODE 5.** Modes 1 and 2 differ from 5 in TWO ways:
both stop calling `apply_teq_relaxation`, so the Scotese prescription is gone, and only mode 2 adds
the radiative heating. Mode 1 is therefore the no-prescription control, and the RADIATION's own
effect is `2` minus `1`: **-1.46 K at the surface, -0.69 K at i=1, and +0.05 to +0.34 K through the
whole free troposphere** (i=10, 20, 30). So the radiation acts almost entirely at the SURFACE and
leaves the column within a few tenths — which is the shape the offline work predicted from the
other side, where the tridiagonal was found to fail below 3.7 km and to track grey RE above it.

**AND THE COLDEST POINT MOVES OFF THE LID.** In mode 5 the minimum is -56.500000 at 16 km, which is
`t_top_init` — a pin, not a temperature. In mode 2 it is **-57.424 at 80S on the GROUND**: for the
first time the coldest place in this model is the winter pole rather than the model lid.

**WHAT IT COSTS, AND IT IS NOT SMALL.** Evaporation falls **512 -> 427 mm/a (-17 %)** while
precipitation rises, so `P/E` goes 1.98 -> 2.45 and the non-closure widens from 502 to 618 mm/a.
Mode 1 widens it too (627). Removing the Scotese pin makes the water budget worse, and nothing here
says which of the two changes is responsible.

**WHAT THIS IS NOT.** 100 iterations is 20 seconds of physical time and the arms are flat because
the fast adjustment is over, not because a climate has equilibrated. Mode 5 remains the default and
nothing is flipped: mode 2 abandons the Scotese baseline the whole tree is calibrated against, and
its `omega_rad` = 0.05 per iteration is a numerical rate with no `dt`, exactly like `omega_teq`.
**What is settled is narrower and firmer than a default: the radiation is not structurally locked
out of this model — mode 5 locks it out, and mode 2 runs.**

## Both models drop half of `div(nu grad(phi))`, and their own `grad(nu)` was sitting there unread

**`dnuedr`, `dnuedthe` AND `dnuedphi` ARE COMPUTED AT EVERY CELL IN BOTH RHS FILES WITH FULL
BOUNDARY STENCILS — ONE-SIDED AT BOTH RADIAL ENDS, ONE-SIDED AT BOTH POLES, CENTRED IN THE
INTERIOR, ABOUT TWENTY LINES EACH — AND READ BY NOTHING** (2026-09-07, `e76b289`, found by the
second `-Wall -Wextra` sweep). Meanwhile the diffusion coefficients are LOCAL per-cell functions
of `nue`: `diffusion_vel_re = 1/re_turb + nue`, `diffusion_t_re` that over `pr_turb`, and the
tke/dis pair with their sigma scalings. **So both models form `nu(x)*grad^2(phi)` and drop the
`grad(nu).grad(phi)` half of `div(nu grad(phi))`.** Not a dormant path: both default to
`turb_model = k_omega_SST`, so `nue` is a live field.

**`ATM_NUE_GRAD=<strength>` / `HYD_NUE_GRAD=<strength>`, default 0.0, byte-identical off.**

    grad(nu).grad(phi) = dnuedr*dphidr*exp_2_rm + dnuedthe*dphidthe*inv_rm2
                                                + dnuedphi*dphidphi*inv_rm2sinthe2

added to `u`, `v`, `w`, `t`, `tke` and `dis` in each model.

**THE METRIC IS THE ONE ITS NEIGHBOURS USE, AND IN THE OCEAN THAT IS THE BROKEN ONE, DELIBERATELY.**
A physical gradient component here is `exp_rm*d/d(rad.z)`, `inv_rm*d/dthe`, `inv_rmsinthe*d/dphi`,
so the inner product of two gradients carries exactly the factors the second-derivative terms
beside it already carry. The ocean's is the 200-400 m metric (`HYD_METRIC_RADIUS` default 0) and
this term inherits it: **it CORRECTS the existing diffusion operator, so it must be scaled like
the operator, not like the physics.** That is the opposite of `HYD_BAROCLINIC_PGF`'s choice and
for the opposite reason — that term had to balance Coriolis, this one has to complete a Laplacian.

**THE SCALE FACTOR ON `grad(nu)` IS SET PER BRANCH, NOT ASSUMED.** `d/dnue` of the coefficient is
1 for velocity, `1/pr_turb` for `t`, and for tke/dis it is `1/sig`, `sig` or `1/blend(...)`
depending on which closure is active — **the k-omega branch uses the MULTIPLY convention where
the other two divide.** In the laminar branch `nue` is zeroed, so the factors stay 0.
(`grad(blend)` is neglected in the SST branch and the code says so.)

**WHAT IT IS NOT.** For the scalars `t`, `tke` and `dis` this completes `div(kappa grad(phi))`
EXACTLY. For the velocity components it is the leading variable-viscosity correction: the full
stress form `div(nu*(grad(u)+grad(u)^T))` also carries `grad(nu).grad(u)^T` plus spherical
curvature terms coupling `grad(nu)` to the components. What is added is the Laplacian form.
**`c`/`cloud`/`ice`/`gr`/`co2` and ocean salinity get NOTHING and correctly so** —
`diff_prec_re_inv` and `diff_co2_re_inv` are CONSTANTS with no `nue` in them, which is itself
worth knowing: **this tree diffuses moisture molecularly and heat turbulently.**

**CONNECTED AND STABLE AT FULL STRENGTH, AND CONNECTIVITY NEEDED ITS OWN CHECK**, because the
atmosphere's printed diagnostics do not move — Precip 1.029e+03, `r` +0.461, sigma 2.47, `max w_u`
30.804076 in both arms, **which is what a dead knob looks like**. Every field written after
iteration 0 differs in BOTH models while every iteration-0 file is identical. As rms relative
difference after 20 iterations at `s` = 1.0, 24 threads, all four arms exit 0 with zero NaN:

| | atmosphere | ocean |
|---|---|---|
| velocity | 5e-06 .. 1.3e-05 | 2.4e-04 .. 4.0e-04 |
| scalars | 2.9e-04, 8.1e-04 | 2.7e-05 |

**About 30x larger in the ocean, consistent with its sharper `nue` field.** Off-branch verified at
1 thread against the pre-change binary: atmosphere 600 -> 604, 20 of 21 byte-identical; ocean
300 -> 320, 15 of 15. **Defaults stay 0.0** — connected, correctly sized against its neighbours,
stable at full strength, and NOT shown to change a climate: 20 iterations is 4 s in the atmosphere
and 1.7 s in the ocean.

## Open risks

- **`ATM_CLOUD_FRAC`: the sub-grid cloud scheme is WRITTEN AND STRUCTURALLY RIGHT, AND IT IS NOT
  CALIBRATED. DO NOT FLIP IT.** (2026-08-29, default 0, off-branch unchanged.)

  Uniform-PDF (Smith / Sundqvist) closure, one parameter, the `H_crit` already present. Total
  water uniform over `[qbar - D, qbar + D]` with `D = (1 - H_crit)*q_sat`, cloud where
  `q_t > q_sat`:

      s   = qbar + D - q_sat = q_sat*(RH - H_crit)
      f   = clamp(s / 2D, 0, 1)
      q_c = f^2 * D        (f < 1),      qbar - q_sat   (f = 1)

  `f` = 0 exactly at `RH = H_crit`, `q_c` is the GRID-MEAN condensate so the in-cloud value
  `q_c/f` stays finite as `f -> 0`. Computed on the fly, no new field, so
  `sizeof(cAtmosphereModel)` is untouched and the stack-canary hazard does not apply.

  **WHAT WORKS.** On the shipped humidity it does exactly what it should to the STRUCTURE:
  cloudy cover **98.94 % -> 22.16 %** and the column path 1584 -> 4.59 g/m2. The pathology of
  "cloud in 99 % of columns over 38 of 41 levels" is gone.

  **AND `ATM_RH_PROFILE` GIVES A REALISTIC HUMIDITY**, which is the other half of the repair:

  | z | 0 m | 441 | 1368 | 3316 | 4988 |
  |---|---|---|---|---|---|
  | mean RH, shipped | 0.933 | 0.813 | 0.896 | 0.929 | 0.937 |
  | mean RH, `ATM_RH_PROFILE=1` | **0.719** | **0.610** | **0.601** | **0.485** | **0.392** |

  0.72 at the surface falling to 0.39 at 5 km, against Earth's ~0.8 falling to ~0.4-0.5. **That
  is the first physically-shaped humidity profile this model has had.**

  **WHAT DOES NOT WORK, AND IT IS UNRESOLVED.** Put the two together and the condensate
  vanishes rather than landing at the observed 50-100 g/m2:

  | `ATM_RH_CRIT` (with `RH_PROFILE` + `CLOUD_FRAC`) | 0.55 | 0.40 | 0.30 | 0.20 |
  |---|---|---|---|---|
  | column path g/m2 | 0.0006 | 0.0043 | 0.151 | **0.627** |

  **THE ~100x DISCREPANCY IS FOUND, AND IT IS A GRID-MEAN SATURATION ADJUSTMENT DESTROYING A
  SUB-GRID CLOUD.** The arithmetic was right and the sweep was measuring an already-destroyed
  field. Instrumented at both ends (`ATM_CLOUD_INIT_DIAG` now prints the same column path
  `ATM_CWP_CENSUS` reports, at init and again after the init adjustment):

  | | column path at init | after the init `SaturationAdjustment` | removed |
  |---|---|---|---|
  | shipped (near-saturated column) | 2547.42 | 1588.65 | 38 % |
  | `RH_PROFILE` + `CLOUD_FRAC` | **270.70** | **0.633** | **99.77 %** |

  **`initCloudIce` with the fractional closure produces 270.70 g/m2 — a physically sensible
  number, ~3x the observed 50-100 rather than 30x.** The scheme works. What follows it does not:
  `cAtmosphereModel.cpp:461` calls `SaturationAdjustment(*this).run()` **UNCONDITIONALLY at
  initialisation**, outside the `moist_phys_start_iter` gate, and it drives `q_v` toward
  `q_sat` on the GRID MEAN. A fractional scheme puts condensate exactly where the grid mean is
  SUBSATURATED, so a grid-mean adjustment evaporates precisely the cloud the closure created —
  a factor of **428**.

  **AN EARLIER TEST OF THIS WAS INVALID AND SAID SO WRONGLY.** Setting the moist gate to 300
  changed nothing (0.6266 vs 0.6288) and that was read as exonerating `SaturationAdjustment`.
  The gate governs only the IN-LOOP call; the init call at line 461 is ungated and is the one
  that does the damage.

  **SO THERE ARE THREE MUTUALLY-CONSISTENT WRONG CHOICES, NOT TWO**: a constant near-saturated
  RH, an `H_crit` of 0.80-0.98 that only such a column can exceed, and a grid-mean saturation
  adjustment that only such a column survives. The shipped model is self-consistent and every
  one of the three is wrong. Fix any one alone and the condensate collapses; the 38 % vs 99.77 %
  row above is that statement measured.

  **WRITTEN, AND THE CHAIN NOW CLOSES.** `SaturationAdjustment` targets the FRACTIONAL
  equilibrium under `ATM_CLOUD_FRAC`: with total water `q_t = q_v + q_c + q_i` — conserved by
  the loop, since `d_cnd + d_dep = d_q_v` — the target becomes `q_t - q_c_eq` with `q_c_eq` from
  the same uniform-PDF closure. It reduces EXACTLY to the shipped `q_s` when `H_crit` = 1
  (`D` = 0, `f` = 1), so the off-branch is unchanged BY CONSTRUCTION rather than by a guard, and
  measures so (1583.9636 against a 1583.9636 baseline). The entry test is widened too: a cell
  can now be cloudy while the grid mean is subsaturated, so admission cannot be conditioned on
  `q_v > q_sat` alone.

  **THE CONDENSATE NOW SURVIVES.** `nm = 20`, `ATM_RH_PROFILE` + `ATM_CLOUD_FRAC`:

  | `ATM_RH_CRIT` | at init | after init SatAdj | at the radiation | columns w/ cloud |
  |---|---|---|---|---|
  | 0.35 | 26.81 | 25.09 | **24.99** | 73 % |
  | 0.32 | 55.34 | 53.61 | **53.39** | 82 % |
  | 0.30 | 80.26 | 79.34 | **79.02** | 86 % |
  | 0.28 | 109.77 | 110.59 | **110.14** | 89 % |

  **Loss across the adjustment is 1.5 %, against 99.77 % before** — that single row is the
  repair. And the column path is now a CALIBRATABLE quantity that lands in the observed
  50-100 g/m2 at `ATM_RH_CRIT` ~ 0.30-0.32, instead of being forced there by `cwp_cap_col`
  dividing by 79 three modules downstream.

  **TWO CAVEATS ON READING THAT TABLE.** The last column is the fraction of COLUMNS carrying
  more than 5 g/m2, NOT satellite cloud cover — a column with `f` = 0.1 at a few levels counts
  as cloudy — so 86 % is not a claim of 86 % cloud cover and must not be compared with Earth's
  ~67 %. And `nm` = 20 is the INITIAL field: this is the condensate the model starts from, not
  one a spun-up circulation maintained.

  **ACCEPTED AND FLIPPED ON BY DEFAULT 2026-08-31.** Eleven defaults moved together, because
  every one of them is wrong alone: `ATM_RH_PROFILE` 0 -> 1, `ATM_RH_CRIT` 0.8 -> 0.30,
  `ATM_CLOUD_FRAC` 0 -> 1, `ATM_CWP_CAP` 20 -> DISABLED, `ATM_CLOUD_RAD_FRAC` 0 -> 1,
  `ATM_QC_CRIT` 0.5 -> 0.05 g/kg, `ATM_ICE_COLD` 0 -> 1, `ATM_T_FLOOR` 236.15 -> 216.65 K,
  `ATM_RH_MIN` 0 -> 0.65, `ATM_RH_MIN_LAT` 0 -> 1, `ATM_RH_MIN_PTOP` 0 -> 475 hPa.
  **Setting each variable back to the value above restores the old branch**, and both directions
  are verified at 24 threads: a clean environment reproduces the `c475` arm (OLR clear 263.404
  vs 263.396, cloudy 233.228 vs 233.227, temperature extremes bit-identical) and the full revert
  reproduces the shipped branch (precip 1048.56 vs 1048.54, OLR 273.08818164 vs 273.08818780,
  precipitable water 49.64 both, min T -37.151524 vs -37.151522) -- the residuals are the
  documented fixed-thread-count non-determinism, not a configuration difference.
  **TWO THINGS THE ACCEPTANCE DOES NOT CLAIM.** It is measured at `nm` = 100, which is 20
  SECONDS of physical time, so it is the initial field plus a short transient and not a spun-up
  climate. And the tropics are 100 % cirrus-covered against Earth's ~40 %, which comes WITH the
  configuration rather than being something left to tune: a zonally uniform floor cannot make
  longitudinally patchy cirrus.

  **AND THE FIRST LONG RUN SAYS THE PRECIPITATION IS NOT CONVERGED** (2026-08-31, restart from
  the accepted configuration's own iteration-100 state, run to 1000 at 24 threads, 41 + 51 min;
  no NaN anywhere, `max|w|` 18.5 -> 16.8 m/s against the +-100 clamp, so the old MoistConvection
  runaway does NOT return). Precipitation, high parity of the 2dt sawtooth:

  | iteration | 100 | 200 | 400 | 600 | 700 | 800 | 900 | 1000 |
  |---|---|---|---|---|---|---|---|---|
  | Precip mm/a | 992 | 988 | 979 | 1003 | 1021 | 1087 | 1141 | **1215** |
  | low parity | 335 | 331 | 337 | 331 | 374 | 429 | 546 | **713** |

  **FLAT TO ITERATION ~600, THEN RISING: +22 % on the high parity and +113 % on the low one over
  the last 400 iterations, and still climbing at the end.** The sawtooth is collapsing as the low
  parity catches up, which is what a growing signal does to a 2dt alternation.

  **THE CLOUD AND THE RADIATION ARE STABLE WHILE THE RAIN IS NOT**, and that is the shape of the
  problem: LWP 103.0 -> 107.5 -> 116.3 (+13 %), IWP 20.09 -> 20.30 -> 20.65 (+3 %), RH at 10.9 km
  44.4 -> 44.4 -> 44.5 %, precipitable water 30.27 mm unchanged *(frozen value; live ~+4 % over
the run, re-checked 2026-09-22)*, clear OLR 263.40 -> 263.33,
  all-sky 233.23 -> 233.07 at iterations 100 / 600 / 1000. **The precipitation is growing four
  times faster than the condensate that feeds it**, so this is a conversion-efficiency drift, not
  a moistening. `P_conv` also collapses over the same stretch, 0.32 -> **0.0196 mm/a**, while
  `P_rain` goes 970 -> 1197: the stratiform path is taking over from the convective one.

  **SO THE 992 mm/a THAT THE CONFIGURATION WAS ACCEPTED ON IS AN ITERATION-100 NUMBER, AND
  ITERATION 100 IS 20 SECONDS.** At 1000 iterations -- 200 seconds -- it is 1215, 24 % above
  NASA. Nothing here is spun up; the caveat recorded at acceptance is now measured rather than
  merely stated. **Do not quote the accepted configuration's precipitation without its iteration
  count.**

  **The paragraph below is the pre-acceptance record, kept because it is what the flip was
  judged against.** STILL DEFAULT OFF, ALL FOUR (`ATM_RH_PROFILE`, `ATM_RH_CRIT`, `ATM_CLOUD_FRAC`, and the
  fraction-aware adjustment they share). What has NOT been done: `cwp_cap_col` is still 20 and
  still divides the now-physical path by ~4, so it must be disabled in the same flip; the
  radiation still treats every column as overcast rather than weighting by `f`; and none of this
  has been run to a spun-up state or checked against the OLR.

  **So the state is: the humidity fix is measured and good, the closure is measured and
  structurally good, and the two together are NOT yet a working pair.** All three knobs
  (`ATM_RH_PROFILE`, `ATM_RH_CRIT`, `ATM_CLOUD_FRAC`) stay default OFF. The next step is the
  ~100x discrepancy above, not another sweep and not a flip.

  **THE FULL FLIP HAS NOW BEEN RUN TO `nm` = 400 WITH MOIST PHYSICS FROM ITERATION 0, AND IT
  DESTROYS THE PRECIPITATION. DO NOT FLIP IT** (2026-08-30, 24 threads,
  `ATM_RH_PROFILE=1 ATM_RH_CRIT=0.30 ATM_CLOUD_FRAC=1 ATM_CWP_CAP=off ATM_CLOUD_RAD_FRAC=1`,
  against the identical config shipped).

  | | shipped | full flip | Earth / NASA |
  |---|---|---|---|
  | column condensate path | 1583.2 g/m2 | **78.8** | 50-100 |
  | p05 / p50 / max | 213 / 1959 / 2298 | **1.0 / 86 / 200** | — |
  | levels carrying cloud | 38 of 41 | 18 of 41 | — |
  | precipitable water | 49.6 mm | **29.6** | ~25 |
  | **Precip mean** | **1046 mm/a** | **1.21 mm/a** | **978 (NASA)** |
  | P_rain mean | 805 | **0.0092** | — |
  | P_snow mean | 228.6 | 1.22 | — |
  | P_conv mean | 9.65 | **0.000** | — |
  | cloud LW forcing | 25.35 W/m2 | **9.05** | ~25 |
  | all-sky OLR | 247.7 | 266.5 | ~240 |

  **THE CONDENSATE AND THE HUMIDITY BOTH BECOME RIGHT AND THE MODEL STOPS RAINING.** 78.8 g/m2
  is in the observed band and 29.6 mm of precipitable water is better than the shipped 49.6, on a
  SPUN-UP field at iteration 400 -- the "`nm` = 20 is the INITIAL field" caveat above is
  discharged. *⚠ FALSE for the PW half (re-checked 2026-09-22): the printed PW was computed once at
  setup, so 29.6 and 49.6 are both INITIAL values. Today's default holds 30.6 mm at iteration 400.* And precipitation falls by **865x**, rain by **87 500x**, convective precipitation
  to exactly zero.

  **THE CAUSE IS A HARD THRESHOLD FITTED TO THE BROKEN CONDENSATE**, `TwoCatIceScheme.h:294`:

      constexpr double q_c_crit = 5.0e-4;            // 0.5 g/kg Kessler threshold
      if(m.cloud.x[i][j][k] > q_c_crit)
          S_c_au = c_c_au * (m.cloud.x[i][j][k] - q_c_crit);
      else S_c_au = 0.0;

  Under the flip the grid-mean cloud water at the profile peak is ~0.04 g/kg -- **twelve times
  below the threshold** -- so `S_c_au` is identically zero everywhere and no rain forms at all.
  Snow survives only because ice autoconversion has no threshold (`if(ice > 0.0)`). The
  threshold's own comment records that it was installed because without it "cloud~0 yet huge
  P_rain -> gross precip ~30x NASA": **it was fitted against the 20x-too-large condensate.**

  **SO THE SHIPPED 1046 mm/a IS A FIFTH CANCELLING PAIR** -- an over-large condensate feeding a
  threshold raised to compensate -- and it is the one that matters most, because it is the
  model's headline output and it currently matches NASA to 7 %.

  **TWO THINGS ARE WRONG WITH `q_c_crit` UNDER A FRACTIONAL SCHEME, AND ONLY THE SECOND IS A
  TUNING QUESTION.** (1) It is applied to the GRID MEAN. Autoconversion is an in-cloud
  microphysical process and must see `q_c/f`. **This is structurally the same defect as the
  grid-mean `SaturationAdjustment` fixed in `6d163a0`, one module downstream** -- the fractional
  correction was made in the adjustment and not in the microphysics that follows it. (2) 0.5 g/kg
  is defensible in-cloud and never occurs as a grid mean over a 1x1 degree box.

  **SO THE FLIP LIST IS INCOMPLETE, NOT MERELY UNCALIBRATED.** A fraction-aware autoconversion in
  the ice scheme is a PREREQUISITE, not a follow-up. Until it exists the flip cannot be judged:
  its condensate, humidity and cloud-cover fields are all better than the shipped ones and its
  precipitation is three orders of magnitude wrong.

  **AND THE CLOUD LW FORCING FALLS 25.35 -> 9.05 W/m2 FOR A SECOND, INDEPENDENT REASON: THE FLIP
  REMOVES THE HIGH CLOUD.** Per-level condensate, cos-lat mean g/m2:

  | z | 2163 m | 3316 m | 4988 m | 7412 m | 10927 m |
  |---|---|---|---|---|---|
  | shipped | 99.8 | 127.2 | 92.8 | 30.8 | **20.5** |
  | flip | 2.4 | 10.6 | 6.7 | 0.03 | **0.000** |

  Earth's ~25 W/m2 of LW cloud forcing is mostly cold high cloud; this leaves only low cloud,
  which radiates near surface temperature and forces almost nothing. `ATM_RH_PROFILE`'s
  Manabe-Wetherald profile falls too fast aloft for cirrus to form. That is a THIRD prerequisite,
  independent of the autoconversion one.

  **THE AUTOCONVERSION IS NOW FRACTION-AWARE (`3ea78e3`), IT BOUGHT x1850 ON RAIN, AND THE
  THRESHOLD IS NOW EXHAUSTED AS A LEVER** (2026-08-30, `nm` = 100, gate 0, 24 threads).
  Autoconversion is a LOCAL process, so the grid-mean tendency is `f*R(q_c/f)`. Only the
  NONLINEAR terms move under that transform -- `f*c*(q_c/f) = c*q_c` identically -- and every one
  that moved is nonlinear because it carries a threshold: TwoCat `S_c_au`/`S_ac`, ZeroCat `S_au`,
  OneCat `S_au`/`S_rim`/`S_shed`. `S_rim`, `S_shed`, `S_c_frz`, `S_i_au`, `S_nuc` are linear and
  correct as they stand.

  The structural repair alone takes rain **0.0092 -> 17.05 mm/a**. Then `ATM_QC_CRIT` (new,
  g/kg, default 0.5 = shipped):

  | `q_c_crit` g/kg | 0.20 | 0.15 | 0.10 | 0.05 | 0.02 | 0.01 | NASA |
  |---|---|---|---|---|---|---|---|
  | Precip mm/a | 140/370 | 159/441 | 181/510 | 207/563 | 214/618 | **222/638** | **978** |

  **AND IT SATURATES.** Twenty times lower buys 370 -> 638; the last five-fold gains 13 %. The
  curve flattens near **~650 mm/a, two thirds of NASA**, so the VALUE is spent -- the same shape
  as the `eps_dry`/`co2_band` sweep. **Two things are fixed at every point and are where the
  missing third lives: the condensate is 78.94 g/m2 in all six runs (the rain never draws the
  cloud down) and `P_conv` is 0.000 in all six against the control's 12.7.** So the residual is
  the dead convective scheme and the missing high cloud, NOT the microphysics constant. Default
  stays 0.5.

  **THE CONVECTIVE GAP IS THE DOWNDRAFT, AND THE SUSPECT NAMED HERE WAS WRONG** (`ATM_MC_DIAG=1`,
  new, print-only, default off, 2026-08-31). It walks the `P_conv` recurrence exactly and charges
  each level only the evaporation it could take, so `G - e_d - e_p = P_conv(ground)` is an
  IDENTITY — it closes against the model's own field to every printed digit (12.7029 vs 12.7029
  control, 0.2867 vs 0.2867 flip). `nm` = 100, gate 0, 24 threads, cos-lat global means mm/a:

  | iter 100 | control | flip |
  |---|---|---|
  | generation `g_p` | 28.28 | **357.79** |
  | `e_d` applied | 15.25 (53.9 %) | **357.51 (99.92 %)** |
  | `e_p` applied | 0.32 (1.1 %) | **0.0000 (0.00 %)** |
  | **ground** | **12.70** | **0.287** |

  **THE FLIP GENERATES 12.7x MORE CONVECTIVE PRECIPITATION THAN THE CONTROL AND THE DOWNDRAFT
  EVAPORATES 99.92 % OF IT.** `P_conv` = 0.287 is not a generation failure — convection fires and
  makes more rain than the shipped model does. `e_p`, sub-cloud evaporation, removes **0.00 %**.
  The drier sub-cloud air is real (RH 0.719 against 0.933) and it acts through the WRONG TERM:
  `e_d` is not a sub-cloud process, it runs at every level from the LFS down, and in BOTH arms
  the flux leaving cloud base already equals the flux at the ground. **All of the loss is
  in-cloud.**

  **AND THE TWO EVAPORATION TERMS ARE NOT WEIGHTED THE SAME WAY** — code-level, not yet measured.
  `e_p` carries the convective area fraction `sigma_p` (~0.045 here) and `e_d` carries nothing, so
  the same water is ~22x more evaporable by the downdraft term than by the sub-cloud one purely
  from a missing area weight; `e_d` has no dependence on `M_d` either, so a downdraft that does
  not exist still evaporates. The test is one knob.

  **THE MISSING HIGH CLOUD, AS AN ICE WATER PATH** (2026-08-31, measured from `output_mcd_ctl`
  and `output_mcd_flip`'s own written slices at iteration 100 — no re-run, two independent cuts):

  | column condensate g/m2 | control | flip | Earth |
  |---|---|---|---|
  | total, 87E cos-lat wt. | 1242 | **69.1** | ~80-120 |
  | total, 28N all longitudes | 1629 | **91.9** | |
  | **LWP** 87E | 1122 | **68.0** | **~50-80** |
  | **IWP** 87E | 119 | **1.15** | **~20-30** |
  | max cell `q_c` | 0.605 g/kg | 0.063 | grid mean over 1x1 deg |
  | levels carrying cloud | 36 of 41 | 20 of 41 | |

  **THE FLIP'S LIQUID IS RIGHT AND ITS ICE IS TWENTY TIMES TOO LOW.** 68 g/m2 of LWP against an
  observed 50-80, with a grid-mean peak of 0.063 g/kg implying a physical in-cloud value once
  divided by `f` ~ 0.2-0.3; the control's 1122 is 15-22x the observation and its 0.605 g/kg peak
  is an ordinary IN-CLOUD number carried as a grid mean. **IWP is the better handle on the
  missing cirrus than the LW forcing is, because it has an observational target**: 1.15 against
  20-30, with 10927 m at 0.00 g/m2 against the control's 9.10.
  And the control's ice is only ~4-6x too high where its liquid is 15-22x, **which is why its LW
  forcing lands at 25.35 W/m2 against Earth's ~25 — bought, not earned**, since `cwp_cap_col`
  then divides the whole column by ~79.

  **WHY NO CIRRUS FORMS ALOFT: FOUR BARRIERS, EACH HIDING THE NEXT, AND THE FIRST IS A DEAD
  STORE** (2026-08-31, `dd35c76`. New knobs `ATM_ICE_COLD`, `ATM_T_FLOOR`, `ATM_RH_MIN`, all
  default = shipped; `CloudFraction::hCrit` flattened; one unguarded fourth root in MLR. Shipped
  branch byte-identical at 1 thread, 20 of 20 files, after every step.)

  1. **THE ATMOSPHERE COULD NOT BE COLDER THAN -37 C.** `initTemperatureData` computed a soft
     asymptotic bound and **overwrote it on the next line** with `t = max(t_00, t_curr)`, so the
     comment promising the asymptote described code that never ran. **22.2 % of the initial air
     column sat at EXACTLY 236.15 K** -- every level from 2987 m up in some columns, 100 % of the
     lid -- and `t_top_init` snapshots the clamped lid so `BC_Atm` re-imposes it every iteration.
     At iteration 100 the coldest cell in the whole atmosphere was still exactly **-37.0000 C in
     every arm**. `t_00` is a PHASE-TRANSITION constant; the physical bound is a tropopause
     temperature (`ATM_T_FLOOR=216.65`).
  2. **ICE WAS DELETED BELOW -37 C IN FIVE PLACES**, one of which also deleted the water vapour
     (`InitValues_Atm.cpp`, `SaturationAdjustment` x3, `UtilsAtm.h`). Cirrus lives at -40 to
     -70 C. Below `t_00` liquid must FREEZE, not vanish; deposition must continue; vapour is not
     a condensate. `ATM_ICE_COLD` fixes all five.
  3. **`H_crit` TURNED BACK UP ABOVE 550 hPa** -- roots at p = 0 AND p = 1000, so 0.50 at 10.9 km
     and 0.68 at the lid, climbing exactly where RH falls. Flattened above the minimum.
  4. **AND THE BINDING CONSTRAINT WAS THE PRESCRIBED HUMIDITY, WHICH THE TEMPERATURE CANNOT
     REACH.** Manabe-Wetherald is linear in sigma and drives RH to ZERO at p -> 0: **0.16 at
     10.9 km against an observed 0.4-0.7 over ice.** Cooling cannot fix it -- the initial vapour
     is `c = RH*q_sat`, so `ATM_T_FLOOR` took 10.9 km from -34.1 C to -42.4 C and moved RH there
     **26.6 % -> 27.1 %**. `ATM_RH_MIN` floors the profile.

  **EACH OF 1-3 IS A NULL ALONE, BECAUSE EACH IS HIDDEN BY THE ONE BEFORE.** The ice cutoff
  cannot bite when the temperature floor is the SAME CONSTANT; the threshold cannot bite when the
  humidity is prescribed below it. `nm` = 100, gate 0, 24 threads, 87E section:

  | arm | LWP | IWP | >7 km | LW forcing | Precip |
  |---|---|---|---|---|---|
  | flip base | 67.98 | 1.15 | 0.035 | 9.02 | 577 |
  | + `H_crit` flat | 67.41 | 1.08 | 0.024 | 8.94 | 586 |
  | + `ATM_ICE_COLD` | 67.86 | 1.28 | 0.026 | 8.91 | 587 |
  | + `ATM_T_FLOOR` | 67.70 | 1.29 | 0.026 | 9.02 | 583 |
  | + `ATM_RH_MIN` 0.35 | 68.26 | 1.62 | 0.463 | 11.02 | 571 |
  | **+ `ATM_RH_MIN` 0.45** | **98.92** | **13.54** | **15.701** | **35.92** | **836** |
  | *Earth* | *50-80* | *20-30* | | *~25* | *978* |

  **ALL FOUR TOGETHER GIVE THIS MODEL CIRRUS FOR THE FIRST TIME**: `q_i` at 10.9 km 0.00000 ->
  **0.00280 g/kg**, condensate above 7 km 0.026 -> **15.70 g/m2**, IWP 1.29 -> **13.54** against
  an observed 20-30, precipitation 583 -> **836 mm/a** against NASA's 978. **0.45 IS PAST THE
  MARK AND IS NOT A CALIBRATION**: the LW forcing overshoots (35.9 against ~25) and the LWP
  leaves its band (98.9 against 50-80). Observed upper-tropospheric RH over ice is 0.4-0.7 and
  the answer is inside that range; do not fit it to the forcing.

  **THE `ATM_RH_MIN` SWEEP, AND IT BRACKETS AT 0.40-0.45** (2026-08-31, `nm` = 100, gate 0,
  24 threads, all four fixes on, 87E section; `ATM_RH_CRIT` = 0.30 throughout):

  | `ATM_RH_MIN` | LWP | IWP | >7 km | RH 7.4 km | RH 10.9 km | LW forc | OLR clear | OLR all-sky | Precip |
  |---|---|---|---|---|---|---|---|---|---|
  | 0 (unfloored) | 67.70 | 1.29 | 0.026 | 32.0 % | 27.1 % | 9.02 | 263.71 | 254.70 | 583 |
  | 0.35 | 68.26 | 1.62 | 0.463 | 35.5 % | 37.2 % | 11.02 | 263.39 | 252.37 | 571 |
  | **0.40** | **74.65** | **4.98** | **5.086** | **40.2 %** | **42.6 %** | **20.48** | **263.21** | **242.73** | **579** |
  | 0.45 | 98.92 | 13.54 | 15.701 | 45.6 % | 48.5 % | 35.92 | 263.03 | 227.11 | 836 |
  | **0.55** | **263.62** | **45.30** | **53.965** | 56.5 % | 60.3 % | **64.72** | 263.09 | **198.38** | **3908** |
  | *Earth* | *50-80* | *20-30* | | *40-70 %* | *40-70 %* | *~25* | *~265* | *~240* | *978* |

  **0.40 IS THE BEST SINGLE POINT AND NOTHING IN THIS TREE HAS EVER PUT THIS MANY QUANTITIES ON
  THEIR OBSERVED VALUES AT ONCE**: clear-sky OLR 263.2 against ~265, **all-sky OLR 242.7 against
  ~240**, LWP 74.7 inside the 50-80 band, and RH 40 / 43 % inside the observed 40-70 %. The LW
  forcing is 20.5 against ~25, low but the closest this model has been.

  **AND THE RESPONSE IS VIOLENTLY SUPER-LINEAR, SO THE USABLE RANGE IS NARROW.** `q_c = f^2*D`
  with `f = (RH - H_crit)/(2(1 - H_crit))` is QUADRATIC in the excess over `H_crit`, and the
  precipitation then compounds it through accretion. IWP goes 1.6 -> 5.0 -> 13.5 -> **45.3** and
  precipitation 571 -> 579 -> 836 -> **3908 mm/a, four times NASA**, for RH_MIN steps of 0.05.
  **0.55 is not "a bit more": it is a different climate.** Do not extrapolate off the top of
  this table.

  **THE THREE TARGETS DISAGREE, AND THAT IS THE NEXT FINDING RATHER THAN A TUNING PROBLEM.**
  Radiation wants 0.40; precipitation wants ~0.45-0.47 (836 at 0.45 against NASA's 978); IWP
  wants higher still (13.5 at 0.45 against 20-30). No single value satisfies all three, and the
  reason is structural: **`ATM_RH_CRIT` is ONE `H_crit` doing two jobs** -- setting the liquid
  deck below 550 hPa and the cirrus above it -- so buying ice costs liquid at a fixed exchange
  rate (LWP 74.7 -> 98.9 -> 263.6 as IWP goes 5.0 -> 13.5 -> 45.3). A separate upper-level
  critical humidity is the obvious next knob, and it is NOT written.

  **THE THRESHOLD SPLIT WORKS, IWP AND PRECIPITATION BOTH LAND, AND IT EXPOSES A NEW DEFECT:
  THE CIRRUS COVERS THE WHOLE GLOBE** (`ATM_RH_CRIT_ICE`, new, default 0 = disabled and verified
  byte-identical over 20 files at 1 thread; `608b3be`). Ramps `H_crit` from `critMid()` at
  550 hPa to `critIce()` at 300 hPa, flat above. All four earlier fixes on, `ATM_RH_MIN` = 0.40:

  | `ATM_RH_CRIT_ICE` | LWP | IWP | >7 km | high-cloud cover | LW forc | OLR all-sky | Precip |
  |---|---|---|---|---|---|---|---|
  | none (0.30) | 74.65 | 4.98 | 5.09 | 58.3 % | 20.48 | 242.7 | 579 |
  | 0.20 | 86.84 | 14.92 | 20.79 | 96.8 % | 42.51 | 220.7 | 738 |
  | **0.15** | 95.47 | **21.39** | 31.89 | 97.9 % | 51.17 | 212.1 | **931** |
  | 0.10 | 105.33 | **29.57** | 45.39 | 100.0 % | 58.61 | 204.8 | 1197 |
  | *Earth* | *50-80* | *20-30* | | *~20-25 %* | *~25* | *~240* | *978* |

  **THE DECOUPLING IS REAL.** RH aloft is 40.6 / 43.3 % at EVERY point -- the knob moves the
  threshold and not the humidity, by construction -- and ice is now much cheaper in liquid: the
  `ATM_RH_MIN` route needed LWP 98.9 to reach IWP 13.5, this reaches IWP 14.9 at LWP 86.8 and
  IWP 21.4 at 95.5. **IWP lands in the observed 20-30 band for the first time, and
  precipitation reaches 931 mm/a against NASA's 978 -- 95 %, from 59 % this morning.**

  **AND THE LW FORCING IS STILL 2x TOO LARGE AT THE RIGHT IWP, WHICH IS A NEW AND CLEANLY
  ISOLATED DEFECT.** 51.2 W/m2 at IWP 21.4 against Earth's ~25 at IWP 20-30. It is NOT the
  optical constants -- `k_liq` = 0.12 and `k_ice` = 0.055 m2/g are already phase-differentiated
  after Stephens (1978). **It is the COVER: the cirrus sits in 97.9 % of columns against Earth's
  ~20-25 %.** The model reaches the right total ice by spreading a thin cirrus over the entire
  globe, and a global thin cirrus forces about twice what a patchy realistic one does.

  **AND THE CAUSE IS THE REPAIR ITSELF, NOT SOMETHING IT UNCOVERED.** `ATM_RH_MIN` is a UNIFORM
  floor: every column is lifted to the same RH aloft, so every column sits the same distance
  above `H_crit` and every column makes the same cirrus. **This is the original "cloud in 99 % of
  columns" pathology reproduced one layer up** -- the shipped model got it from a constant-RH
  column, and this gets it from a constant-RH FLOOR. A flat floor cannot produce patchy cloud.
  The real fix is upper-level humidity carried by the circulation rather than prescribed, which
  is not a knob; until then read `ATM_RH_MIN` as a scaffold and do not tune the LW forcing
  against it.

  **A LATITUDE-DEPENDENT FLOOR, CONFINED TO THE UPPER TROPOSPHERE, AND THE MODEL NOW MAKES
  NASA-MATCHING RAIN FROM A PHYSICALLY SIZED CLOUD** (`ATM_RH_MIN_LAT`, `ATM_RH_MIN_PTOP`, both
  new and default off, each verified byte-identical over 20 files at 1 thread). `ATM_RH_MIN` sets
  the TROPICAL value; the subtropics and storm track follow at the observed ratios 1 : 0.45 :
  0.70 (annual-mean 300 hPa RH over ice ~0.60 / 0.27 / 0.42), via Gaussians at the equator and
  55 deg. `ATM_RH_MIN_PTOP=<hPa>` ramps the floor in over the 200 hPa below it.

  | arm | LWP | IWP | LW forc | OLR all | Precip | 0-15 | 15-35 | 35-65 | 65-90 | global |
  |---|---|---|---|---|---|---|---|---|---|---|
  | flat 0.40, ICE 0.15 | 95.5 | 21.4 | 51.2 | 212 | 931 | 100 % | 100 % | 100 % | 79 % | 97.9 % |
  | lat 0.65, unconfined | 208.0 | 22.1 | 30.9 | 232 | 1558 | 100 % | 18.2 % | 45.7 % | 0 % | 46.4 % |
  | lat 0.65, ICE 0.25 | 216.5 | 28.3 | 37.1 | 226 | 1549 | 100 % | 38.5 % | 82.8 % | 18.4 % | 66.7 % |
  | lat 0.65, PTOP 400 | **82.2** | 14.9 | **29.0** | **234** | 779 | 100 % | **13.0 %** | 45.7 % | 0 % | 44.8 % |
  | **lat 0.65, PTOP 500** | 113.5 | **21.2** | **30.4** | **233** | **1061** | 100 % | **18.2 %** | 45.7 % | 0 % | 46.4 % |
  | *Earth* | *50-80* | *20-30* | *~25* | *~240* | *978* | *~40 %* | *~15 %* | *~35 %* | *~30 %* | *~20-25 %* |

  **THREE SEPARATE LESSONS, IN ORDER.**
  (1) **A FLAT FLOOR PAIRED WITH A LOW ICE THRESHOLD CANNOT MAKE PATCHY CLOUD**, and neither can
  the latitude structure on its own: with `ATM_RH_CRIT_ICE` = 0.15 the threshold sits BELOW every
  latitude's floor, so cover stays 93-98 % however the floor is shaped. The two knobs have to be
  set so the SUBTROPICAL floor falls below `H_crit` and the tropical one well above it -- at the
  unsplit 0.30 the subtropics land at 0.31 and go essentially clear.
  (2) **THE FLOOR WAS NOT AN UPPER-TROPOSPHERIC FLOOR.** Manabe-Wetherald gives RH 0.665 at
  900 hPa and 0.589 at 800, so an unconfined 0.65 BINDS FROM 800 hPa UP -- through the liquid
  deck it was never meant to touch. That is the whole of LWP 208 and precipitation 1558.
  Confining it takes LWP 208 -> 82 and precipitation 1558 -> 779 while KEEPING the cover
  structure and the LW forcing.
  (3) **THE COVER STRUCTURE IS NOW RIGHT WHERE THE CIRCULATION HAS STRUCTURE AND WRONG WHERE IT
  DOES NOT.** Subtropics 18.2 % against ~15 % and mid-latitudes 45.7 % against ~35 % are good;
  the tropics saturate at **100 % against ~40 %** and the poles are **0 % against ~30 %**. The
  tropical failure is the same defect one axis over: **a zonally uniform floor cannot make
  longitudinally patchy cirrus**, and real tropical cirrus is convective and patchy in longitude.
  No prescribed profile can fix that.

  **THE `ATM_RH_MIN_PTOP` SWEEP, AND IT SEPARATES THE TWO PHASES CLEANLY** (lat floor 0.65,
  unsplit threshold, `nm` = 100, 24 threads):

  | `PTOP` hPa | LWP | IWP | LW forc | OLR all | Precip | 15-35 deg cover |
  |---|---|---|---|---|---|---|
  | 400 | **82.2** | 14.85 | 28.97 | 234.4 | 779 | **13.0 %** |
  | 450 | 94.7 | 18.48 | 29.83 | 233.5 | 897 | **15.6 %** |
  | **475** | 103.0 | **20.09** | 30.17 | 233.2 | **992** | 18.2 % |
  | 500 | 113.5 | **21.20** | 30.44 | 233.0 | **1061** | 18.2 % |
  | 550 | 135.2 | 22.02 | 30.74 | 232.7 | 1282 | 18.2 % |
  | unconfined | 208.0 | 22.08 | 30.90 | 232.4 | 1558 | 18.2 % |
  | *Earth* | *50-80* | *20-30* | *~25* | *~240* | *978* | *~15 %* |

  **THE ICE SATURATES BY 500 hPa AND THE LIQUID NEVER DOES.** IWP runs 14.9 -> 18.5 -> 21.2 ->
  22.0 -> 22.1 and the LW forcing 29.0 -> 29.8 -> 30.4 -> 30.7 -> 30.9, both flat from 500
  downward; LWP runs 82 -> 95 -> 113 -> 135 -> **208** and precipitation 779 -> 897 -> 1061 ->
  1282 -> **1558**, both still climbing at the end. **So the cirrus lives above ~500 hPa and
  everything the floor adds below that is liquid** -- which is exactly what the knob was written
  to separate, and it is the evidence that it does. Extending the floor below 500 hPa buys no
  ice and no radiation, only rain.

  **`PTOP` = 475 IS THE PRECIPITATION-OPTIMAL POINT AND IT WAS PREDICTED BEFORE IT WAS RUN.**
  Interpolating 897 (450) and 1061 (500) put NASA's 978 at ~475 with LWP ~104 and IWP ~20;
  measured, it gives **Precip 992.2 mm/a (+1.5 % on NASA), IWP 20.09 (inside the observed
  20-30), LWP 103.0**. That is the first time a value in this chain has been predicted from the
  curve and then confirmed, which is the difference between a sweep and a calibration. **The
  residual is the LIQUID**: even at `PTOP` = 400, where the ice is starved to 14.9, LWP is 82
  against a 50-80 band and the LW forcing 29.0 against ~25. No value of this knob removes that,
  and it is consistent with the tropics still being 100 % covered.

  **THE PRECIPITATION FIGURE IN THE PARAGRAPH BELOW IS PRE-FLIP AND STANDS ON 8129 mm/a OF
MANUFACTURED WATER** (measured 2026-09-01; see *The accepted configuration's 992 mm/a* above).
The same configuration under the 2026-09-01 defaults gives **975.8 mm/a with the floor injecting
0.20** — the radiation, cloud and humidity numbers in it are unaffected, only the precipitation
line is.

**THE BEST CONFIGURATION FOUND (2026-08-31), AND WHAT IT IS WORTH:** `ATM_RH_PROFILE=1
  ATM_RH_CRIT=0.30 ATM_CLOUD_FRAC=1 ATM_CWP_CAP=off ATM_CLOUD_RAD_FRAC=1 ATM_QC_CRIT=0.05
  ATM_ICE_COLD=1 ATM_T_FLOOR=216.65 ATM_RH_MIN_LAT=1 ATM_RH_MIN=0.65 ATM_RH_MIN_PTOP=475`
  gives **Precip 992 mm/a against NASA's 978 (+1.5 %)**, IWP 20.1 in the observed 20-30 band, LWP
  103 against 50-80, cloud LW forcing 30.2 against ~25, all-sky OLR 233 against ~240 and
  clear-sky 263 against ~265. **Every remaining bias has the same sign and about the same size**
  -- LWP +29 %, LW forcing +21 %, precipitable water +21 % (30.3 mm against ~25), all-sky OLR
  -3 % -- which is one excess of low liquid cloud and vapour, not four independent errors, and it
  traces to the tropics still being 100 % covered. **The shipped model matches NASA too -- from a condensate 20x too
  large, cloud in 98.9 % of columns, and a `cwp_cap_col` dividing the column by 79.** The
  difference is that this one does it from a physically sized cloud field. **It is still not a
  prediction**: `ATM_RH_MIN_LAT`'s Gaussians know nothing about where THIS model's ITCZ is, so
  the cover agreement is assumed. Read the whole set as a scaffold that makes the microphysics
  testable, not as a tuned climate.

  **AND LOWERING THE FLOOR EXPOSED A NaN IN THE SHIPPED RADIATION.** `MultiLayerRadiation.h`
  inverts `sigma T^4` as `pow(rad/sigma, 0.25)` **unguarded**, while the identical expression 75
  lines earlier carries `max(1.0, ...)`. The Thomas back-substitution returns a NEGATIVE emission
  on a cold, optically thin column, so the model NaNs at initialisation inside
  `apply_co2_perturbation`, before the time loop. Latent on the shipped branch **only because the
  temperature was clamped at -37 C**. Guarded. This is item 3 again: the solver is not
  energy-closed, so nothing prevents a negative emission.

  **THE TEMPERATURE IS ALSO NOT REACHABLE BY THE RADIATION KNOBS AT THIS `nm`.** `ATM_RAD_EQUIL=1
  ATM_SW_INSOL=1361` as a full-model arm moved the cloud LW forcing 8.94 -> 49.5 W/m2 and left
  the profile **unchanged** (-28.0 vs -28.1 C at 9 km): MLR reaches `t` only through `t_eq` on a
  `teq_refresh_stride` = 20 cadence, and 100 iterations is 20 seconds. The INITIAL profile is the
  only lever on this timescale -- which is what makes `ATM_T_FLOOR` the temperature fix and not
  `ATM_RAD_EQUIL`.

  **RAW SUMS OF `e_d` AND `e_p` ARE NOT A BUDGET.** They are a DEMAND that the `max(0, ...)`
  truncates at every level: summed raw they read 45 000 % of generation with a compensating
  negative clamp, which says only that the demand is large. The unmet remainder is reported
  separately (753x generation under the flip, 2747x in the control).

  *The two figures per point are the two PARITIES*: `printDataAtm` runs every iteration while
  `moist_stride` = 2 runs the ice scheme every other one, so precipitation carries a 2dt
  sawtooth -- **x1.22 in the control, x2.5 under the flip**. Quote both or neither, and do not
  fit a constant against one parity.

  **A NOTE ON HOW THIS WAS FOUND, BECAUSE IT IS THE FAMILY'S OWN PATTERN AGAIN.** The arm was
  first written up here on the condensate and the OLR alone and called a success. The
  precipitation was never looked at -- in a model named ATOM_Precipitation -- and the user found
  it by opening `output_cd400_on` and seeing no rain. Sixth occurrence of "the answer was in
  output nobody opened", and the first where the model's PRIMARY diagnostic was the one skipped.
  **Check `Precip mean` against the NASA line before calling any moisture change an improvement.**


- **THE CONDENSATE IS 20-30x TOO LARGE BECAUSE THE INITIAL HUMIDITY IS NEAR-SATURATED AT EVERY
  LEVEL, AND THE CLOUD SCHEME ONLY WORKS BECAUSE OF IT** (2026-08-29). Traced end to end with
  two new print-only instruments, `ATM_CWP_CENSUS` and `ATM_CLOUD_INIT_DIAG`.

  **The column path and where it sits.** 1584 g/m2 cos-lat mean against an observed ~50-100,
  **98.9 % of columns cloudy**, spread over **38 of 41 levels**, peaking at 127 g/m2 in the
  single level at 3316 m. But the PER-CELL values are ordinary — max cloud water 0.72 g/kg,
  ~0.25 g/kg at the profile peak, max vapour 30.2 g/kg. **Nothing is too wet in any one cell;
  cloud simply exists everywhere.**

  **The humidity is the cause.** `initWaterWapour` sets `c = RH_init*q_sat` with `RH_init`
  **constant in height** (0.60 land / 0.75 ocean) and then multiplies by **1.25** — a fudge whose
  own comment says it "gives a nice cloud around 1 km height". So the ocean column stands at
  **RH = 0.9375 from the surface to the lid.** Measured:

  | z | 82 m | 819 | 1368 | 2163 | 3316 | 4988 |
  |---|---|---|---|---|---|---|
  | mean RH | 0.700 | 0.860 | 0.896 | 0.914 | 0.929 | **0.937** |
  | `H_crit` | 0.983 | 0.934 | 0.899 | 0.859 | 0.823 | 0.801 |
  | cells RH > 0.8 | 70 % | 86 % | 90 % | 93 % | 98 % | **100 %** |
  | cells with cloud | 15 % | 50 % | 90 % | 92 % | 92 % | 78 % |

  **RH RISES with height where Earth's falls** (~80 % in the boundary layer to 40-60 % aloft),
  while `H_crit` FALLS. They cross at ~1.4 km and above that essentially every cell condenses.
  `cloud/cloud_max` is 0.47-0.60 at the peak, so the amount is set by the supersaturation and
  not by the ceiling — the field is a faithful response to the humidity.

  **AND THE TWO CONSTANTS ARE A TUNED PAIR — THE CANCELLING-ERROR PATTERN A THIRD TIME.**
  `ATM_RH_PROFILE=1` (default 0, bit-identical) replaces the constant column with
  Manabe-Wetherald `RH(sigma) = RH_s*(sigma - 0.02)/0.98` and drops the 1.25. Alone it takes the
  column path **1584 -> 0.0006 g/m2**: no cell reaches `H_crit` any more. Lowering the threshold
  with it (`ATM_RH_CRIT`, default 0.8 = shipped) barely helps —

  | `ATM_RH_CRIT` | 0.8 | 0.55 | 0.45 | 0.35 |
  |---|---|---|---|---|
  | column path g/m2 | 0.0006 | 0.0006 | 0.0006 | **1.90** |

  — still ~50x BELOW the target. **The reason is structural and it is the real finding.**
  `cloud_max[i]`, the scheme's ceiling, is itself the horizontal MEAN of `max(0, c - 0.74*q_sat)`
  over the level. In a realistic atmosphere the grid-mean supersaturation is essentially never
  positive, so `cloud_max` collapses to its 1e-4 floor and almost no cloud forms at any
  threshold. **The scheme diagnoses cloud from GRID-MEAN supersaturation, and real cloud forms
  from SUB-GRID variability** — parts of a cell saturated while the mean is not. That is exactly
  what a fractional (Sundqvist/Smith) scheme supplies and what this model has never had.

  **So the chain is: no sub-grid cloud scheme -> the only way to get cloud is to saturate the
  whole column -> the 1.25 fudge does that -> the condensate comes out 20-30x too large ->
  `cwp_cap_col` = 20 divides it by 79 three modules downstream.** Every link is now measured.
  **The repair is a cloud FRACTION, not a re-tune**: nothing in the existing scheme can produce
  a realistic condensate field from a realistic humidity field, so `ATM_RH_PROFILE` must not be
  flipped until the fractional scheme exists. Both knobs stay default OFF and both are
  bit-identical unset (verified: 1583.96 either way).


- **THE TWO MISSING INSTRUMENTS ARE IN, AND BOTH ANSWERED ON FIRST LIGHT** (2026-08-29,
  print-only, verified: physics bit-identical, the only log difference is the new lines).

  **(1) `div(rho u)/rho` is printed alongside `div(u)` at every existing call site.** This file
  said the metric question "is NOT DECIDABLE BY MORE A/B RUNS -- the prerequisite is the
  `div(rho u)/rho` print, not another arm", and the print did not exist. Formed term for term as
  the anelastic Poisson source forms it (`div_src += aux_u * dlnrho[i] * exp_rm`), from the base
  state `densities()` builds, so it prints on BOTH branches and measures what the SHIPPED solver
  leaves behind. First reading, after the initial projection: `div(u)` rms **3.013e-03**,
  `div(rho u)/rho` rms **3.570e-03** — **mass/volume = 1.185**. The mass divergence is 18.5 %
  larger than the volume one, which is the quantity `Psi(ground)`'s non-closure is made of.

  **(2) `div(u)` is now reported EITHER SIDE of `project_velocity_in_loop`.** This file recorded
  that "'the projection zeroes `div(u)` and one time step puts all of it back' and 'the
  projection never reduces `div(u)` at all' have the IDENTICAL signature, and they are different
  defects." A pre/post pair inside one call separates them. At `ATM_PROJECT_IN_LOOP=10`:

  | iter | pre | post | change |
  |---|---|---|---|
  | 1 | 3.013e-03 | 2.748e-03 | **-8.8 %** |
  | 2 | 2.149e-03 | 1.856e-03 | -13.6 % |
  | 3 | 1.951e-03 | 1.675e-03 | -14.1 % |

  **BOTH READINGS WERE WRONG.** The projection does not zero `div(u)` — it removes **9-14 %** of
  it — and it does not fail to act either. And the time step does NOT put it back: post of one
  call is 2.748e-03 while pre of the next is 2.149e-03, i.e. LOWER. **That is why
  `ATM_PROJECT_IN_LOOP` is a null on `Psi(ground)`**: one call dents the divergence by a tenth,
  and `Psi(ground)` is a domain-scale integral of what remains.
  *Caveat*: `nm = 3`, 8 threads, inside the initial transient where the field is still settling,
  so the trend across iterations is spin-up and not a projection result. The pre/post PAIR is
  the clean measurement — it is self-contained within a single call — and it is what settles the
  ambiguity. Re-read the trend on a spun-up run before quoting it.


- **`moist_phys_start_iter` IS 0 SINCE 2026-08-29, AND THE GATE NEVER WORKED.** It was installed
  to defer a MoistConvection/ice-scheme runaway; the recorded blow-up is at **iteration 309 —
  nine iterations AFTER the gate released at 300** (Patagonian Andes, 49S 72W). So the gate did
  not prevent the runaway, it deferred it onto a WORSE field: activating stiff microphysics onto
  a spun-up high-CAPE circulation with a Patagonian jet is what ignited it. It was cured at
  source instead — `MCv_max` 0.5 -> 0.05, the `S_*` and `MC_*` cap passes, and `damp_wiggles` on
  `MC_t`/`MC_v`/`MC_w`. **Validated here before the flip**: `nm = 400`, gate 0, 24 threads —
  400 iterations, **no NaN**, straight through 300-320, `max|w|` **19.83 m/s** against the +-100
  clamp (`max|v|` 2.79, `max|u|` 0.028), `residuum_atm` smooth and bounded 23.55 -> 23.63.
  Set `<moist_phys_start_iter>300</...>` to restore the old branch.
  **What it was silently doing**: with `nm` <= 300 the moist block never executes, and that is
  every A/B config in this tree — so `SaturationAdjustment`, the ice scheme and `MoistConvection`
  have not run in ANY recorded measurement here, `damp_wiggles(t)` included (it sits inside the
  same block).

- **BUT THE GATE IS NOT WHY THE CLOUD CONSTANTS WERE FITTED TO AN INITIAL CONDITION — THE RUN
  LENGTH IS** (`ATM_CWP_CENSUS=1`, new, print-only). Two arms at `nm = 100`, 24 threads, the
  cos-lat-weighted column condensate path in g/m2:

  | arm | mean | p05 | p50 | p95 | max | cloudy (>5 g/m2) |
  |---|---|---|---|---|---|---|
  | gate 300 (no moist physics at all) | 1587.5 | 214.6 | 1967.2 | 2258.3 | 2309.2 | **98.94 %** |
  | gate 0 (moist physics from iter 0) | 1583.3 | 213.6 | 1960.7 | 2252.0 | 2299.1 | **98.94 %** |

  **0.27 % apart.** Turning the moist physics on changes the condensate field by almost nothing,
  because 100 iterations is **20 seconds of physical time** — `SaturationAdjustment` is
  instantaneous and the field arrives already adjusted, while every rate-based process carries
  `dt` and cannot act. This REFUTES the prediction that motivated the census (that arm B would
  differ materially and so `cwp_cap_col` was a fit to the wrong field). The field is the same
  either way; it is `initCloudIce`'s, and the run is too short for anything to move it.

- **AND THE CENSUS FOUND SOMETHING LARGER THAN THE MISSING CLOUD FRACTION.** The column
  condensate path is **1587 g/m2 in 99 % of columns**, against an observed overcast LWP of
  ~100 g/m2 and a global mean nearer 30-50. `cwp_cap_col` = 20 divides that by **79**. So the
  cap is not merely standing in for a cloud fraction, as its own note says — it is compensating
  for a condensate field **20-30x too large covering essentially the whole globe**, and a cloud
  fraction diagnosed from that field would be 1.0 everywhere. The p05 is 214 g/m2: even the
  driest 5 % of columns are twice a realistic overcast column. **The defect is upstream of the
  radiation, in `initCloudIce` and the moist physics, and re-tuning any cloud constant before it
  is fixed is fitting to a field that is wrong by more than the constant.**


- **THIS TREE HAD NO DRY CONVECTIVE ADJUSTMENT, SO NOTHING COULD REMOVE A SUPERADIABATIC LAYER**
  (`ATM_CONV_ADJ`, default off, ported from ATHAD 2026-08-27). No such file, no call site, only
  `MoistConvection.h`. Measured over 100 iterations at 24 threads: at iteration 0 the surface
  layer is STABLE (-3.93 K/km, `brunt_N2` < 0 in **0.000** of columns); by iteration 20 the
  lowest 39 m runs at **-18.05 K/km, twice the dry adiabat**, with `brunt_N2` < 0 in 59 % of
  columns at i = 0 and i = 1 and 0 % at i = 2 — one unstable layer, exactly the
  surface-to-first-level step. It is manufactured by the TIME LOOP: the surface warms +0.76 K
  over the run while the air above warms +0.15 K, and nothing mixes them.
  **With the adjustment on**: surface lapse **-19.45 -> -9.76 K/km** against a -9.8 dry adiabat,
  `brunt_N2` median at i = 0 **-2.69e-04 -> -1.0e-07** and at i = 1 -4.75e-05 -> **+6.09e-05**
  (frac<0 0.587 -> **0.006**), i = 3 and above unchanged to four figures. **Enthalpy drift
  3.07e-16**, machine precision; 67.3 % of columns adjust, worst column 2 sweeps of an allowed
  64. `Psi(ground)` -0.02 %, `max|Psi|` -0.3 %, radiation extremes +0.11 % / -0.55 %.
  **READ THE MAGNITUDE, NOT THE FRACTION**: `frac<0` at i = 0 stays 0.590 while the value falls
  to -1e-07 — that residual is the `tol_nd` tolerance on a layer that is now neutral by
  construction, so the fraction counts round-off there. **And max/min temperature are
  BIT-IDENTICAL between the arms** (35.065051 / -37.203979) while the median surface profile
  moves 0.3 K — the extremum is a false null, again.
- **`ATM_SFC_COUPLED` WAS WRITTEN, MEASURED AND REMOVED, and the lesson is worth more than the
  knob.** It solved the surface energy balance together with a neutral-lapse constraint, to cure
  the same `brunt_N2` < 0. It never fired: at setup the column is stable, so the guard correctly
  declined, and the two arms were identical at iteration 0. **`MultiLayerRadiation` is called
  seven times, ALL at lines 713-889, while the iteration loop starts at line 985 — MLR never runs
  inside the loop and cannot maintain anything at iteration 100.** Check where a routine is
  CALLED before attributing a standing feature to it.
  **THAT PARAGRAPH IS WRONG, AND IT BROKE ITS OWN RULE** (2026-08-28). Lines 711-892 are LAMBDA
  DEFINITIONS — `refresh_radiative_teq`, `apply_radiative_heating`, `refresh_radiation_diag`,
  `cloud_radiation_diag` — and the CALL SITES are at **1463-1471, inside the loop**. The active
  `radiation_mode` is **5** (the run log prints it), which calls `cloud_radiation_diag()`, and
  that runs MLR, **every `teq_refresh_stride` = 20 iterations**. So MLR does run in the loop, on a
  20-iteration cadence — which is exactly the cadence of the `epsilon` step measured between
  iterations 20 and 40. The sentence above told the next reader to check where a routine is
  CALLED, and was itself written from where one is DEFINED.
  **`ATM_SFC_COUPLED`'s "it never fired" needs re-examining on that basis**; the guard-declined-
  at-setup half of it stands, the "MLR cannot maintain anything" half does not.
- **`brunt_N2 < 0` AT `i = 0` IS THE OCEAN MASK, AND IT IS A BOUNDARY-CONDITION GAP**
  (2026-08-28). Measured at iteration 100 on the level-0 radial slice:

  | | cells | `P(N2 < 0)` | median `N2` |
  |---|---|---|---|
  | ocean | 43 602 (66.73 %) | **0.9998** | **-3.70e-04** |
  | land | 21 739 (33.27 %) | **0.0049** | **+2.11e-04** |

  43 593 of the 43 700 unstable cells are ocean and 107 are land. **The "59 % of columns"
  recorded above was always the ocean fraction** — the number was in the file for a day and
  nobody matched it to the mask.

  Four facts, and the last is the defect:
  1. **Level 0 is not prognostic**: `RungeKutta_Atm_Turb.cpp:111` is `for(int i = 1; i < im-1;)`.
  2. **`t` has NO radial BC at `i = 0`.** `bcRadius` carries three pattern lists —
     `both_cubic`, `vn_bot_cubic_top`, `cubic_bot_vn_top` — and `t` is in **none** of them,
     while `p_stat`, `r_humid`, `cloud`, `ice` and `tke` all get one. `t` has explicit special
     handling at the LID (`pin_t_top`) and nothing at the bottom.
  3. **The mechanism meant to cover that is a self-assignment over ocean.** `BC_Atm.h:433`,
     documented as "copy surface-level (`i_mount`) values down to the i=0 reference layer … so
     surface fluxes see the correct surface state", is `t.x[0] = t.x[i_topography]`. Over land
     `i_topography > 0` and it does real work — which is why **land is stable**. Over ocean
     `i_topography == 0` (`FileIO_Atm.cpp:488`) and it reads `t.x[0] = t.x[0]`.
  4. **So level 0's only coupling to the air above is a Shapiro smoother**, `damp_wiggles(t,…)`
     at `cAtmosphereModel.cpp:1113`, whose `along_i` pass starts at `i_surf`. Not a physical
     mixing process. Level 0 drifts **+0.786 K** over 100 iterations while the air above moves
     +0.15 K.

  **The stencil explains why it is ONE layer.** `N2` at `i = 0` is one-sided on `theta[0],
  theta[1]`; at `i = 1` it is centred on `theta[0], theta[2]`; at `i = 2` it is centred on
  `theta[1], theta[3]` — the first stencil that does not see level 0. **The 59/59/0 pattern is
  one bad value read by two stencils, not two unstable layers.**

  **THE MODEL HAS NOT DECIDED WHETHER OCEAN LEVEL 0 IS THE OCEAN OR THE AIR.** If it is a
  prescribed SST skin then `N2 < 0` there is PHYSICALLY CORRECT — a heated surface is
  superadiabatic against the air — and the repair is to apply the bulk flux to level 1. If it is
  the lowest air level it needs RK4 and a flux BC. It is currently neither.
  **This reframes `ATM_CONV_ADJ`**: its -19.45 -> -9.76 K/km is a palliative mixing away a
  boundary-condition gap, not a missing convection scheme.

  **THE ATTRIBUTION HAS BEEN RUN AND THE PARAGRAPHS ABOVE ARE WRONG ON THE MECHANISM**
  (`ATM_T0_ATTRIB=1`, 2026-08-29, default off and read-only: it snapshots levels 0 and 1 and
  differences them after every stage that can write `t`, cos-lat means in kelvin, cumulative,
  ocean and land separately). `nm = 100`, 24 threads, the default arm:

  | stage | ocean i=0 | ocean i=1 | land i=0 | land i=1 |
  |---|---|---|---|---|
  | `BC_Atm` | -0.0014 | -0.0940 | -30.8878 | +126.5407 |
  | `RungeKutta` | **0.0000** | **-16.7068** | 0.0000 | -206.2882 |
  | `teq_relaxation` | **+0.8605** | **+16.9771** | +31.5685 | +78.5385 |
  | every other stage | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
  | **NET** | **+0.8591** | **+0.1763** | +0.6807 | -1.2090 |

  **`apply_teq_relaxation` IS THE ONLY THING THAT WRITES OCEAN LEVEL 0.** It runs EVERY
  iteration in `radiation_mode` 5 (`cAtmosphereModel.cpp:1521`), loops from `i = 0`, and relaxes
  at `omega_teq` = **0.20 per iteration** — an e-folding of ~4.5 iterations. So "level 0 is
  unconstrained" is FALSE: it is Newtonian-relaxed onto `t_eq` harder than anything else in the
  model. `BC_Atm` contributes **-0.0014 K in 100 iterations** over ocean, which is the
  self-assignment measured rather than inferred, and `RungeKutta` is **exactly 0.0000**, which
  is `RungeKutta_Atm_Turb.cpp:111` measured rather than inferred. **`unattributed` is 0.0000, so
  the twelve hooks account for the whole field** — the instrument is closed, not sampled.

  **AND IT IS NOT A DRIFT. IT IS A ONE-TIME APPROACH THAT ARRIVES BY ITERATION 40.** Ocean i=0
  NET by checkpoint: **0.8153 / 0.8604 / 0.8588 / 0.8590 / 0.8591** at iterations 20 / 40 / 60 /
  80 / 100 — flat to four decimals for the last sixty iterations. The recorded "+0.786 K over
  100 iterations", read here and in the README as a secular drift, is a STEP: level 0 starts
  ~0.86 K below `t_eq.x[0]` and relaxes onto it. What put it below is the CO2 perturbation —
  `[co2-perturb DIAG]` prints the surface `t_eq` shift as **+1.075 K at build and 1.169-1.179
  thereafter**, i.e. the target moves +0.10 K over the whole run and level 0 tracks it. Ocean
  i=1 is the one that genuinely drifts, and only just: 0.1726 -> 0.1763, +0.0037 K per 20
  iterations, still rising.

  **THE SUPERADIABATIC LAYER IS `t_eq` RELAXED ONTO A LEVEL THE DYNAMICS CANNOT REACH.** Level 0
  has no RK4 term at all, so it equilibrates EXACTLY onto its target and stays there. Level 1
  has a dynamics term of **-16.71 K cumulative** that the relaxation (+16.98) must fight, so it
  settles BELOW its own target — two terms ~95x the +0.176 net. The step between the two levels
  is precisely the amount by which the dynamics hold level 1 off a target level 0 is free to sit
  on. **So the defect is not a missing boundary condition and a Dirichlet pin would not remove
  it**: pinning level 0 to `t_eq.x[0]` is what the relaxation already achieves. The defect is
  that a surface-trapped CO2 perturbation is applied to `t_eq` at a level with no dynamics, and
  the level above it cannot follow.

  **TWO CORRECTIONS TO THE PARAGRAPHS ABOVE, AND THE SECOND IS THE FAMILY'S OWN RULE AGAIN.**
  (1) "Level 0's only coupling to the air above is a Shapiro smoother, `damp_wiggles(t)`" is
  wrong twice: the actual writer is the relaxation, and **`damp_wiggles(t)` DOES NOT RUN AT ALL
  in these runs** — it sits behind `moist_phys_active` and `moist_phys_start_iter` is **300**
  against `nm` = 100, so every measurement in this bullet, and every `brunt_N2` and
  `ATM_CONV_ADJ` figure recorded beside it, comes from a DRY run in which that smoother never
  fired. (2) The mechanism was written from the control flow rather than from a measurement, for
  the third time in this file. The instrument cost one build and two runs.

  **WHAT SURVIVES.** The ocean/land split, the stencil argument for why it is one layer, and the
  reframing of `ATM_CONV_ADJ` as a palliative all stand — it palliates a target inconsistency
  rather than a boundary-condition gap.

  **`ATM_SFC_FLUX` IS NOW MEASURED, IT IS A NULL, AND THE REASON IS THAT A 100-ITERATION RUN IS
  TWENTY SECONDS LONG.** `ATM_SFC_FLUX=15`, `nm = 100`, 24 threads, against the arm above:
  ocean i=1 `RungeKutta` **-16.7068 -> -16.6464** (+0.36 %), `teq_relaxation` 16.9771 -> 16.9209,
  NET **0.1763 -> 0.1808**, i.e. **+0.0045 K on a 0.68 K step**. Ocean i=0 unmoved (0.8591 ->
  0.8590). The relaxation absorbs **93 %** of everything the flux adds, in the same iteration.

  **THE TIMESCALES, NOW PRINTED BY THE MODEL AT EVERY RUN** (`[TIMESCALES]`, unconditional —
  ATHAD's item 47 names the missing duration as an open risk and this tree inherited the gap):

  | | value |
  |---|---|
  | advective unit `metricShellLength()/u_0` | 16024 m / 8 m/s = **2002.9 s** |
  | one iteration, `dt_visc` = 1e-4 | **0.2003 s** |
  | `nm = 100` | **20.03 s of physical time** |
  | `nm = 400` (the shipped default) | 80 s |
  | `omega_teq` = 0.20 **per ITERATION** | e-folding **1.001 s** |
  | `ATM_SFC_FLUX` c_H = 15 W/m2/K | **3293 s (0.92 h)** |

  **`omega_teq` CARRIES NO `dt` AND THEREFORE NO TIMESCALE.** Every physical term in `rhs_t` is
  multiplied by `dt` and scales with the step; the relaxation is a fixed fraction per iteration
  and does not. At 0.20 it is a **1-second** process competing with a **3293-second** surface
  flux — **3290x faster, by construction rather than by tuning.** The run reaches
  `1 - exp(-20.03/3293)` = **0.605 %** of the skin-air difference; the measured NET change is
  0.0045/0.70 = **0.64 %**. Prediction and measurement agree to 6 %, which is what says the knob
  is correctly implemented and correctly scaled and simply has no time to act.

  **SO ITEMS 1 AND 2 ARE ONE DEFECT AND NEITHER IS REACHABLE BY A SURFACE KNOB AT THIS `nm`.**
  Nor by a larger one: one hour of physical time is 17 973 iterations and one day is 431 000, at
  ~20 s of wall clock each. **The lever is `dt`, or the relaxation, not the iteration count.**

  **AND IT EXPLAINS `radiation_mode` 5's OWN DESIGN.** The code comment at
  `cAtmosphereModel.cpp:733` records that the in-RHS Held-Suarez term at its PHYSICAL strength
  (`k_a` = 1/4 day) "enters as ~1e-8/iter, never imposes `t_eq`" — which is exactly this
  arithmetic — so it was replaced by a per-iteration numerical fraction to make the CO2 signal
  persist. **The relaxation is a workaround for the run being twenty seconds long, and it is now
  the thing that dominates every surface diagnostic in this tree.** Read `ATM_CONV_ADJ`'s
  -19.45 -> -9.76 K/km in that light: a convective adjustment mixes to neutral INSTANTANEOUSLY,
  with no `dt` and no timescale, which is why it is the only surface treatment that has ever
  moved this layer.

- **`Q_Sensible` IS WRITTEN AND READ BY NOTHING** (`RHS_Atm_Turb.cpp:513`), **AND IT IS NOT THE
  SURFACE FLUX — an earlier version of this bullet ran two different quantities together.**
  The array is `coeff_S * lap(T)`, the CONDUCTIVE heat-flux divergence, computed at every
  interior cell; adding it anywhere would double-count the thermal diffusion `diffusion_t_re`
  already applies. The surface bulk flux is a SEPARATE term, `c_H*(T_s - T_air1)` with
  `c_H = 15 W/m2/K` at `MultiLayerRadiation.h:425`, which the surface balance debits and nothing
  credits to the air. Both are real defects; only the second one bears on the instability above,
  and **MLR's copy of it is refreshed only every 20 iterations** (`radiation_mode` 5 ->
  `cloud_radiation_diag()` at `cAtmosphereModel.cpp:1471`; an earlier version of this bullet said
  MLR never runs in the loop at all, which was wrong) — so the flux still has to be formed in the
  loop from the live `t.x[0]`/`t.x[1]` if it is to act every step.

- **THE RADIATION COLUMN STARTED AT LEVEL 0, WHICH IS THE GROUND ONLY OVER OCEAN**
  (`ATM_RAD_TOPO`, default off, 2026-08-27). `MultiLayerRadiation` had
  `const int i_mount = 0;  // surface / bottom layer`. Over topography levels
  `0 .. i_topography-1` are rock, and `ThermoAtm`'s barometric loop writes a real `p_stat` into
  every one of them — so they carry MASS, `dp` is positive through the rock and enters `sum_dp`,
  and since each layer's optical depth is `tau_dry*dp_i/sum_dp`, **every air layer over every
  mountain was diluted by the rock beneath it**. `tau_layer`/`tau_above` were wrong ABOVE the
  ground, not merely inside it; the surface energy balance, `e_surf`, `epsilon_2D` and `T_air1`
  were all placed at sea level. **This is the family's Earth-constant pattern with TERRAIN in
  place of a number.** Off-branch bit-identical. With it on at 4 iterations: `epsilon_2D` max
  relocates from Angola to **29N 88E, the Himalaya** (0.088 -> 0.119), `tau_layer` max +25 % and
  also to the Himalaya, `tau_above` max -2.7 %, `radiation` min 95.2 -> 111.2 W/m2.
  **THE HEADING BELOW SAYS THIS WAS FLIPPED ON AND IT WAS NOT** (checked 2026-09-02 against
  `MultiLayerRadiation.h:293` and against the `[RUN CONFIG]` banner of every run in
  `output_rsfull100/`: `RAD_TOPO=0*`). The evidence in it stands; only the flip did not happen.

  **THE ARGUMENT FOR FLIPPING IT ON, 2026-08-28, AND THE LONGER RUN IS WHY — THE 4-ITERATION COMPARISON WAS
  TAKEN BEFORE THE DEFECT APPEARS.** Off branch, `nm = 100`, level-0 radial slice:

  | iter | max `epsilon_2D` | at | max `tau_layer` | at |
  |---|---|---|---|---|
  | 20 | 0.08805 | 17S 12E — **Angola** | 0.12070 | 20S 68W |
  | **40** | **0.66300** | **28N 88E — Himalaya** | **7.59045** | **28N 88E** |
  | 100 | 0.67683 | 28N 88E | 7.88527 | 28N 88E |

  Between iterations 20 and 40 there is a STEP — `epsilon_2D` x7.5, `tau_layer` **x63** — and the
  maximum relocates to the Himalaya permanently. The recorded off-branch figure (0.088, Angola)
  reproduces exactly at iteration 20, so the old measurement was not wrong; **it was taken at 4
  iterations, before the thing the knob repairs exists.** At iteration 100 the off branch is
  **7.7x** the number the knob was judged against.

  **THE MECHANISM, READ OFF THE HIMALAYA COLUMN AT 28N (`k = 88`), ITERATION 100:**

  | lvl | `p_stat` | `Epsilon` | `tau_layer` | `q_v` |
  |---|---|---|---|---|
  | 0 | 951.2 | **0.67683** | **7.88527** | **7.295** |
  | 1 | 946.7 | 0.01778 | 7.88527 | **0.000** |
  | 2 | 941.7 | 0.01862 | 7.88527 | 0.000 |

  ocean at the same latitude: `Epsilon` 0.0217, `tau_layer` 0.0220, `q_v` 12.8.
  `tau_layer` is CONSTANT through the rock because of the fill at `MultiLayerRadiation.h:485`
  (applied on both branches), so the plotted value is the ground value replicated downward and
  the excess is in the ground value itself — 360x the ocean's. `Epsilon` is NOT filled off-branch,
  so its 0.677 is MLR's own level-0 value, 38x the cell above it.
  **THAT PARAGRAPH WAS WRONG AND THIS ONE REPLACES IT** (2026-08-30, measured). It read: "The
  cause is `q_v` = 7.295 at level 0 and exactly 0.000 in every rock level above. `BC_Atm` Pass 3
  copies the mountain-top humidity down (`c.x[0] = c.x[i_mount]`) while the rock is dry, so in
  `tau_i = tau_dry*dp_i/Sum(dp) + tau_wv*vp_i/Sum(vp)` with `vp_i = c_i*dp_i`, level 0 holds
  essentially the whole sub-surface vapour path and collects a large share of the water-vapour
  optical depth." **It does not. It holds about 1.3 %.**

  `vp_i = c_i*dp_i` and level 0 is the THINNEST layer in pressure -- 4.55 hPa on a Tibet column,
  against 30-64 hPa for the real air above the mountain -- so 7.46 g/kg over 4.55 hPa is a small
  path however dry the rock is. Measured on `output_moist0`'s own written slices at iteration 400,
  as level 0's share of its column:

  | slice | land columns | dry | **water vapour** | condensate |
  |---|---|---|---|---|
  | 87E (`zonal_87`, all latitudes) | 77 | 0.54 % | **1.47 %** (max 3.60) | 0.71 % (max 6.6) |
  | 28N (`longal_62`, all longitudes) | 148 | 0.45 % | **1.27 %** (max 2.78) | 0.28 % (max 2.54) |

  **225 land columns, two independent slices, and the largest water-vapour share anywhere is
  3.6 %.** Nothing here can make `tau_layer` = 7.9.

  **AND ON THE BRANCH WHERE THE 7.9 WAS MEASURED, LEVEL 0 IS NOT IN THE COLUMN AT ALL.** With
  `ATM_RAD_TOPO=1`, `i_mount = i_topography > 0` over land and every loop starts there, so the
  Pass-3 copy cannot reach the radiation by construction. The refuted mechanism was proposed for
  the one branch on which it is structurally impossible.

  **THE REAL CAUSE IS `cwp_cap_col`, AND THIS BULLET ALREADY SAID SO TWO PARAGRAPHS EARLIER.** The
  `tau_dry` note above records it: "The driver is `tau_cloud` ... `cwp_cap_col` caps the COLUMN
  condensate path, and with the rock excluded that same 250 g/m2 is shared among fewer, thinner
  air layers -- same column total, larger per-layer `LWP_i`, and `eps_i = 1-exp(-tau_i)`
  saturates." Two contradictory explanations stood in the same bullet for two days and the
  register carried the wrong one forward as its own item 9. **`BC_Atm` Pass 3 needs no change; it
  is doing its documented job of giving surface-flux code the surface state at level 0.**
  **`ATM_RAD_TOPO=0` restores the sea-level column exactly.** The band constants are still tuned
  on the old branch — that caveat stands and is now the argument for re-checking them, not for
  leaving the radiation at sea level over every mountain.
- **`brunt_N2`'s +-0.03 to 0.047 s^-2 "boundary-layer" extrema were THE TERRAIN** — the centred
  difference at the first air level straddled it. Repaired unconditionally; ocean columns
  bit-identical. Extremes are now -0.00068/+0.0051, and the old ones sat on the Andes
  (14S 71W) and the Himalaya (29N 87E). **`ba5f542`'s note that they appear "every time" is
  retired.**
- **`p_dyn` CARRIES A GRID-SCALE MODE, AND HERE IT IS A SPIN-UP TRANSIENT** (2026-08-27). The
  Poisson operator is the compact 7-point Laplacian at `dr` while `div_src` and the Step-3
  gradient correction are `2*dr` central differences, which annihilate the Nyquist mode exactly.
  Measured here at pressure solve: per-axis Nyquist share **0.443 / 0.331 / 0.660**, absolute
  ~1.6e-06 on all three — **near-isotropic**, unlike ATHAD's k-only 0.961.
  **IT DOES NOT DECAY, AND THE RATIO SAID OTHERWISE.** Over 100 iterations the global index falls
  0.63 -> 0.0384, which was first written up here as a spin-up transient. **That was wrong.** The
  denominator, rms `p_dyn`, grows **24x** over the same run and the ABSOLUTE amplitude RISES:
  2.990e-06 (diagnostic 1) -> 3.735e-06 (13) -> **4.454e-06** (25). The per-axis measure agrees
  once the first transient is past — zonal Nyquist 4.34e-05 -> 1.98e-06 by diagnostic 5, then
  back UP to 3.62e-06, while the zonal anomaly grows faster, so the share falls 0.34 -> 0.19.
  **The stripes leave the plot because the smooth field grows around them, not because the noise
  dies.** *Caveat*: neither instrument isolates the Nyquist mode from smooth curvature — both are
  second differences — so a growing smooth field contaminates them; the share is the more
  trustworthy. The global index is normalised by rms `p_dyn` and **cannot be compared between
  trees**, because that denominator differs by seven orders; read the per-axis absolutes.
- **`Psi` DOES NOT CLOSE AT THE GROUND, IT IS WRITTEN BY THE INITIAL CONDITION, AND THE ATHAD
  LEVER IS ALREADY MEASURED INERT HERE** (2026-08-27, the first runs with `Psi` as a field).
  Measured by item 68's method — **`Psi(ground)` as an RMS over latitude, never as a max**:

  | iter | `Psi(ground)` rms | `Psi(lid)` rms | ground_rms / max\|Psi\| |
  |---|---|---|---|
  | 1 | 1.5629e+11 | **0.0000e+00** | 0.407 |
  | 3 | 1.5771e+11 | 0.0000e+00 | 0.414 |
  | 20 | 1.6225e+11 | 0.0000e+00 | 0.427 |
  | 100 | 1.6657e+11 | 0.0000e+00 | 0.401 |

  **`Psi(lid)` = 0 IS THE INTEGRATION CONSTANT, NOT A RESULT, and the "lid closes / ground does
  not" framing gave it weight it never had.** `MinMax_Atm.cpp:232` integrates DOWNWARD from the
  lid with `psi[im-1] = 0` by construction, so that column of the table is arithmetic and is
  identical in every arm ever run. **All of the content is in `Psi(ground)`**, which is therefore
  identically the whole-column integral `2*pi*a*cos(phi)*INT(rho*vbar dz)` — not a value AT
  `i = 0` but a TOTAL, reported at `i = 0`. It does not vanish, and it must.
  **It is NOT a boundary-cell artefact**: rms\|Psi\| decays
  smoothly through the whole depth — 1.666e+11 at 0 m, 1.598e+11 at 236 m, 1.269e+11 at 2163 m,
  7.05e+10 at 6088 m, 3.29e+07 at 14567 m — so it is a column-wide offset, not a spike at `i = 0`.

  **AND IT CANNOT BE RELOCATED OR RESOLVED AWAY. TWO TEMPTING NON-CURES, BOTH RULED OUT**
  (2026-08-28):

  1. **Pushing the offset up the column by reshaping the initial `v(z)` cannot work.**
     `Psi(ground)` is a definite integral, so it is INVARIANT to any vertical redistribution of
     `v` that preserves `INT(rho*v dz)`. The profile can be reshaped so `Psi` is near-zero
     through most of the depth with the whole discrepancy in one thin layer, and the ground
     value will not move by one digit. There is no "where" for a total to live. The only initial
     condition that moves it is one that changes the column integral — which is `ATM_V_MASSBAL`.
     Re-integrating UPWARD from the ground instead is the cosmetic version: it relabels which end
     carries the constant, changes no velocity, and destroys the instrument.
  2. **Increasing `im` cannot close it either — the defect is in the INTEGRAND, not the
     quadrature.** Checked directly, by re-integrating the written field with a cubic spline on
     the SAME 41 levels (nodal `rvbar` recovered from the `psi` differences; the back-out is
     marginally stable, so the lid anchor was swept over its plausible range and the three
     anchors agree to three decimals):

     | field | trapezoid (model) | cubic spline | change |
     |---|---|---|---|
     | shipped, iter 20 | 1.622498e+11 | 1.619763e+11 | **-0.169 %** |
     | shipped, iter 100 | 1.665711e+11 | 1.663176e+11 | **-0.152 %** |
     | `ATM_PROJECT_IN_LOOP=200`, iter 100 | 1.665490e+11 | 1.662955e+11 | -0.152 % |
     | `ATM_V_MASSBAL=1`, iter 100 | 4.793468e+10 | 4.777011e+10 | -0.343 % |

     **Quadrature is ~0.15 % of a 40 % non-closure.** In ABSOLUTE terms it is ~1.6e8-2.5e8 kg/s
     in every arm — so even the residual `ATM_V_MASSBAL` leaves is **200x larger than the
     discretisation error**, and refining the grid cannot reach that either.
     The reason is visible in the source without running anything: `VelocityInitializer.h:55`
     sets the 15N Hadley column with `init_v_or_w(m.v, 75, -3.0, 4.0)` — tropopause **-3.0**,
     surface **+4.0**. For the linear ramp the CONTINUOUS integral is `H*(v_s+v_t)/2`,
     proportional to `+4.0 - 3.0 = +1.0`, nonzero before any grid exists. More levels converge
     the sum to that nonzero limit. **`ATM_V_MASSBAL` removing 94.8 % by changing `v` on the SAME
     grid with the SAME quadrature is the other half of the same proof.**
     *Caveat worth keeping*: this tree's stretch is the family's worst (`zeta` 3.715, spread
     23.21x, 38.9 m bottom layer), so a real trapezoid error could hide near the surface — the
     measurement above is what bounds it at 0.15 %, and it is a bound, not an argument.

  **At iteration 1 it is already 93.8 % of its iteration-100 value** (ATHAD item 68 measured
  98.7 %), so it is written by the initial velocity profile and the dynamics only add 2.7 % over
  the next 99 iterations.

  **AND `Psi_max` MIGRATES ONTO THE DEFECT.** At iterations 1-3 it is at 45N / 1729 m — the real
  circulation — and by iteration 20 it is at 15N / **0 m** and stays there to 100. The interior
  circulation decays (this tree's jet spin-down) while the ground offset does not, so the same
  scalar reports the circulation early and the defect later. **Any `Psi_max` comparison that
  straddles that crossover is comparing two different quantities.**

  **THE INITIAL PROJECTION IS EXONERATED, AND IT IS `VelocityInitializer`** (`ATM_PSI_PROJ_DUMP=1`
  writes the streamfunction either side of `project_initial_velocity` as iterations -1 and -2):

  | stage | `Psi(ground)` rms | `Psi(lid)` rms |
  |---|---|---|
  | before the projection | 1.5543e+11 | 0.0000e+00 |
  | after the projection | 1.5541e+11 | 0.0000e+00 |

  **-0.0143 %.** The projection does not remove the non-closure; it does not touch it. So the
  offset is written by `VelocityInitializer`'s analytical Hadley/Ferrel profile and survives
  intact. **This also explains why `ATM_PROJ_SWEEPS` is inert here** where ATHAD got 52.5 % from
  it (-0.04 % at 10x, -0.07 % at 100x in the knob table above): upstream the projection cannot
  see this mode at all, so sweeping harder changes nothing.

  **AND IT CONTRADICTS THE COMMENT AT THE CALL SITE**, which says the projection "lets the time
  loop start from a clean div v = 0 state with the solenoidal part of the prescribed flow
  intact". For this quantity that is false.

  **AND `u` AT BOTH WALLS IS EXACTLY ZERO, WHICH CLOSES THE ARGUMENT.** `BC_Atm.h:679` sets
  `u.x[im-1] = 0` and `:697` sets `u.x[0] = 0` (with `un` in lockstep), both unconditional -- the
  latter carries a comment recording that leaving it unconstrained drove +-100 m/s coastal
  blowups. Verified in the written field at iteration 100, not merely in the assignment:
  `max|u|` = **0.000000e+00** at `i = 0` and at `i = im-1`, against ~7e-03 one cell in.

  So: for a zonally symmetric field with no mass flux through top or bottom, `div(rho v) = 0`
  forces the column-integrated meridional flux constant in latitude and zero at the poles, hence
  `Psi(ground) = 0`. Both walls are shut, and it is 1.55e+11 anyway. **The field is not
  divergence-free, and this is item 72 / item 86's non-adjoint projection with a physical
  consequence attached at last**: the residual divergence integrates to a **spurious net
  meridional mass transport, ~40 % of the Hadley cell's own strength**.

  **THE CAUSE IS THE PRESCRIBED PROFILE, AND `ATM_V_MASSBAL` REMOVES 94.8 % OF IT AT
  INITIALISATION AND 71.2 % AT ITERATION 100** (**DEFAULT ON since 2026-08-28**; `=0` restores
  the old branch, verified at iteration 100: `Psi(ground)` 1.6657e+11 and `max|Psi|` 4.1568e+11,
  the recorded values to five figures). `VelocityInitializer::init_v_or_w`
  builds `v` as a **linear ramp in height** from `coeff_sl` at the surface to `coeff_trop` at the
  tropopause, then a linear decay to the lid. Nothing constrains `INT(rho*v*dz) = 0`, or even
  `INT(v*dz) = 0`: for a linear ramp the volume integral is `H*(v_s+v_t)/2`, zero only if the two
  hand-set endpoints are exact opposites, and the mass integral needs something different again
  because rho decays roughly exponentially while the ramp is linear in z. At 15N the column runs
  +3.67 m/s at the ground against -0.54 m/s at 7.4 km — the poleward branch in the dense lower
  6 km, the return in thin air — and `INT(v*dz)` is **+9151 m^2/s**, so it fails to close in
  VOLUME as well. Two defects stacked, and the density weighting would still be wrong if the
  endpoints were opposites.

  **This is the family's rho-blindness one file upstream of where it was already caught**:
  `MinMax_Atm.cpp`'s `const double rho = r_air` was the DIAGNOSTIC version (`dabbc94` in ATHAD,
  `ede4810` here). The instrument was corrected; the thing it measures never was.

  The repair is the initial-condition analogue of ATHAD's `initBalancedState` — impose the
  constraint rather than hope the projection removes it. Per fluid column subtract the
  density-weighted column mean, `v <- v - INT(rho*v*dz)/INT(rho*dz)`, which zeroes the column
  mass flux while shifting the profile by a single constant, so the SHEAR defining the cell is
  untouched. 65 341 columns, largest correction 2.6e-01 non-dim.

  | iter | ground rms off | ground rms on | change | max\|Psi\| off | max\|Psi\| on |
  |---|---|---|---|---|---|
  | init | 1.5543e+11 | 8.0210e+09 | **-94.8 %** | | |
  | 20 | 1.6225e+11 | 3.1714e+10 | -80.5 % | 3.7984e+11 | 2.0371e+11 |
  | 100 | 1.6657e+11 | 4.7935e+10 | **-71.2 %** | 4.1568e+11 | 1.6077e+11 |

  **IT IS NOT A CURE AND THE RESIDUAL IS RISING MONOTONICALLY** — 8.02e+09 at initialisation to
  4.79e+10 at iteration 100, still climbing. **No limit is claimed; this file has been caught
  extrapolating that shape.** So the initial profile is the DOMINANT source but not the only one:
  the dynamics regenerate the offset, which is what a projection that converges to a
  non-divergence-free fixed point would do. Two further caveats: the residual is ~5 % even at
  initialisation, because `Psi` uses the ZONAL MEAN `rvbar` whose fluid-cell count varies with
  height where `i_topography` varies with `k`, so a per-column balance is not exactly a
  zonal-mean balance; and `Psi_max` still migrates onto the ground by iteration 100, though at
  iterations 20-80 it sits at 3.7-5.5 km — **the real circulation, which the control never
  showed after iteration 3.**

  **That makes `Psi(ground)` an INTEGRATED instrument for the projection residual** -- and a far
  more legible one than the local `div(u)` rms, which is what this tree and ATHAD have been
  reading. It is also why `ATM_PROJ_SWEEPS` cannot help: sweeping harder converges the solver to
  the same non-divergence-free fixed point item 72 measured as bit-identical under 64x. Operator weights differ too: **`c_phi/c_r` = 0.0322 here against
  0.59 in ATHAD**, a 16 km shell over a 6370 km radius against a 300 km one — so "the horizontal
  directions are weakly constrained" is plausibly true HERE and was measured false there.

- **The meridional streamfunction does not close at the ground, and it is not the solver.**
  `Psi(ground)` must be zero; its RMS over latitude is **42 % of the interior maximum**, and
  `ATM_PROJ_SWEEPS` at 10x and 100x moves it 0.04 % and 0.07 % with the knob verified connected.
  In ATHAD roughly half that non-closure was projection convergence and the rest structural;
  **here it looks like all-structural**, which makes this tree a CLEANER specimen of ATHAD item
  72's non-adjoint collocated stencil (Rhie-Chow named as the un-done repair) than ATHAD itself.
- **`ATM_METRIC_EXACT` does not damp the vertical wind, it produces a DIFFERENT one from
  iteration 0.** RMS ratios 0.611/0.537 on two orthogonal slices, **p50 ratios 0.460/0.597**,
  every level 0.50-0.69 — which the first two write-ups read as a halving. It is a relocated
  structure, not a damped one. `Psi` is built from the MERIDIONAL wind and KE from the
  horizontal components; a RADIAL metric governs the vertical one, and neither instrument
  reads it.
  **THE ATTRIBUTION ARM HAS BEEN RUN, AND THE QUESTION HAS NO ANSWER** (`ATM_METRIC_NOCURV`,
  `6d4c68c` 2026-08-26 — an earlier version of this bullet said it had NOT been run, and that
  line was two days stale). Difference RMS against legacy, zonal / longitudinal: Jacobian only
  **92.7 % / 83.1 %**, curvature only **72.8 % / 65.3 %**, **both together 60.8 % / 51.8 %** —
  the combined change is SMALLER than either piece alone, so the two halves partially cancel
  and there is no additive split to attribute. The test's own premise failed too: the arms
  already differ **at iteration 0** by 95 % of the field, because `project_initial_velocity`
  uses `exp_rm` in the Poisson operator AND in the gradient correction, so the metric acts
  through the INITIAL PROJECTION first and no arm ever started from a shared state.
  **NOT DECIDABLE BY MORE A/B RUNS** — it is a physics judgement about which field is right,
  and the prerequisite is the `div(rho u)/rho` print in the next bullet, not another arm.
  This is why the default is off; the full record is in the README.
- **No `div(rho u)/rho` diagnostic.** ATHAD prints it every iteration and judges the projection
  by it; here closure has to be computed from `meridional_streamfunction_*.csv`. Porting that
  print is the obvious next instrument.
- **`max epsilon` SITS OVER ANTARCTICA AND TIBET, WHERE THERE IS ALMOST NO CLOUD, AND
  `cwp_cap_col` IS WHY: IT INVERTS THE RANKING OF WHICH COLUMNS ARE OPTICALLY THICK**
  (2026-08-30, measured from `output_moist0`'s own written slices — `nm` = 400, moist gate 0,
  24 threads, no re-run needed).

  The full-field `max epsilon` print puts the maximum at **73S 35E, 2986 m** in 38 of 42 prints
  and at 14S 71W (the Andes) in the other two — high terrain both times, and both far from the
  tropical cloud decks. Read off the 87E cross-section (`0Ma_smooth_Atm_zonal_87_400.vtk`, which
  cuts Tibet) at iteration 400:

  | column | eps-max cell | `q_c` | `q_i` | `q_v` | **Epsilon** |
  |---|---|---|---|---|---|
  | Antarctica 71S | i=23, 2.99 km | 0.011 g/kg | 0.022 | 0.12 g/kg | **0.5927** |
  | Tibet 28N | i=28, 4.99 km | 0.070 | 0.005 | 7.5 | **0.5256** |
  | ocean 10S | i=24, 3.32 km | **0.560** | 0.000 | 11.3 | 0.2487 |

  **The ranking is inverted.** Seventeen times less condensate, twice the emissivity. Within the
  Tibet column it is worse still: level 27 carries 0.244 g/kg at `eps` = 0.0195 while level 28
  carries 0.070 g/kg at `eps` = 0.526 — more cloud, 27x less emissivity.

  **THE INVERTER IS `cwp_cap_col`, AND IT IS A PER-COLUMN NORMALISER.**
  `cloud_scale = cwp_cap_col/cwp_raw` rescales EVERY column to the same 20 g/m2, so a column is
  divided by its own wetness:

  | column | `cwp_raw` | `cloud_scale` | levels w/ condensate | fattest level's share | **path the radiation sees** |
  |---|---|---|---|---|---|
  | Antarctica 71S | 30.1 g/m2 | **0.665** | 9 | 36 % | **7.16 g/m2** |
  | Tibet 28N | 528 | 0.0379 | 16 | 40 % | **8.00** |
  | ocean 10S | 2007 | **0.00997** | 26 | 8.8 % | **1.76** |

  The Antarctic column holds **67x less water** and is divided by 1.5 against the tropics' 100,
  so its thickest layer ends up with **4.1x more optical depth**. A dry polar column also
  concentrates what it has into a few levels at the terrain top (36 % in one) where a tropical
  column spreads it over 26 (8.8 %), which compounds the inversion.

  **AND THE RADIATION IS FAITHFUL TO THE SCALED FIELD, WHICH IS THE PROOF.** Over all 4418
  condensate-bearing cells of that cross-section, `corr(Epsilon, RAW layer path)` = **0.689**
  while `corr(Epsilon, SCALED layer path)` = **0.794**. The scheme is not misreading the cloud;
  the cap has already deleted the relationship between how much cloud a column holds and how much
  the radiation sees.

  For Antarctica the arithmetic closes independently: `tau_layer` = 0.898 there, of which the dry
  share is `dp/Sum(dp)` = 26.4/818.6 -> **0.037** and the vapour term is ~0.0001 (`e_surf` =
  0.157 hPa, so `tau_wv` = 0.003 for the WHOLE column). Essentially all of the 0.898 is
  `tau_cloud`, from 0.033 g/kg of condensate.

  **THIS IS A DIFFERENT MECHANISM FROM THE HIMALAYA `tau_layer` = 7.9 RECORDED BELOW.** That one
  is water vapour — `BC_Atm` Pass 3 copying mountain-top humidity into dry rock — and it is on
  the `ATM_RAD_TOPO=1` branch. This one is condensate, on the shipped `ATM_RAD_TOPO=0` branch, and
  the two were being run together. `q_v` at the Antarctic maximum is 0.12 g/kg; there is no
  vapour artefact to blame.

  **`ATM_RAD_COLDIAG=1`** (new, print-only, default off) prints the max-epsilon cell's four
  optical-depth terms with their percentages, its `q_v`/`q_c`/`q_i`/p/T, its cloud fraction, and
  its column `cwp_raw`/`cloud_scale`. Every number above took slice extraction; from now on it is
  one line in the log. **Fifth instrument-shaped defect in this tree** — `Results_Atm.cpp:40` has
  been printing `max epsilon` and its height all along, and a location is not an attribution.

  **CONSEQUENCE FOR THE FLIP.** `ATM_CWP_CAP` must go off in the same step as `ATM_CLOUD_FRAC` —
  already recorded — but the reason is stronger than "it divides the path by 4". It makes the
  radiation's geography wrong: with the cap on, the optically thickest cell on the planet is over
  the East Antarctic plateau.

- **THE CLOUD OPTICAL DEPTH SATURATES ALOFT ON THE SHIPPED BRANCH, AND `ATM_CLOUD_TAU_MAX` IS
  DEFAULT ON SINCE 2026-08-28.** `cwp_cap_col` caps the COLUMN condensate path; it does not bound
  a LAYER, and the two are different constraints. Full-field `max epsilon` at iteration 100:

  | arm | max `epsilon` (all levels, all latitudes) | where |
  |---|---|---|
  | shipped, no ceiling | **0.999624** | 28N 88E, **4988 m** |
  | shipped + ceiling (**the default**) | **0.885490** | 20N 53E, 3316 m |
  | `ATM_RAD_TOPO=1`, no ceiling | 0.999747 | 28N 88E, 0 m |
  | `ATM_RAD_TOPO=1` + ceiling | **0.891525** | 35N 84E, 0 m |

  **No cell anywhere exceeds 0.892 with the ceiling on, on either branch.** A near-blackbody layer
  is the pathology the de-saturation split (`MultiLayerRadiation.h:169`) exists to prevent — it
  pins the emission level and collapses the OLR — and it was present in the SHIPPED model at
  ~5 km, with `ATM_RAD_TOPO` off. The topo branch does not create it; it moves it to the ground
  where a level-0 diagnostic finally showed it. Flipped on top-of-atmosphere evidence: clear-sky
  OLR **bit-identical** at 180.33882 W/m2, cloudy +0.053. `ATM_CLOUD_TAU_MAX=0` disables.
  The knob scales `LWP_i` AND `IWP_i` together so the LW `tau_cloud` and the SW albedo bump see
  the same condensate — capping one and not the other is the imbalance `cwp_cap_col`'s own note
  warns about.

- **`Results_Atm.cpp:40` HAS BEEN PRINTING THE FULL-FIELD `max epsilon`, WITH ITS HEIGHT, IN EVERY
  RUN LOG.** The table above took three rounds of slice extraction — level 0, then one longal cut,
  then a proposal to run 70N/70S arms — to reach a number already in the logs being grepped.
  **Third occurrence of this pattern in the family**: ATHAD item 68 ("every number in this item
  came from re-reading VTK files that had been sitting in `output_Hadean/` unexamined") and item
  72 ("the model has been printing this residual in every run log all along"). **A level-0
  diagnostic cannot answer a column question**, and reaching for the existing print costs nothing.

- **THE "OLR" WAS THE LID TEMPERATURE, NOT AN OUTGOING FLUX — AND THE GREENHOUSE WAS NEVER 60 W/m2
  WRONG** (2026-08-28). `cloud_radiation_diag` printed `radiation.x[im-1]`, the TOP LAYER's own
  emission, as "cos-lat-mean top radiation". It read ~180 W/m2 against Earth's ~240 and was cited
  all day as a 60 W/m2 model error. It is **sigma*T_lid^4**: the lid sits at **236.15 K** and
  `sigma*236.15^4 = 176.3 W/m2`. The instrument was measuring the lid pin.

  **The proof is one line of the new print**: zeroing cloud takes the column optical depth from
  **28.10 to 2.18** — twenty-six optical depths — and moves that "OLR" by **2.7 W/m2**. A real OLR
  moves by tens.

  `column_olr()` integrates the upward flux properly, as the mirror of the `L_down` sum MLR
  already does — each layer's emission attenuated by the layers above, plus the ground through the
  whole column, starting at `i_topography` so it never integrates through rock:

  | | model | Earth |
  |---|---|---|
  | column tau, clear | **2.18** | ~1.5-2 |
  | column tau, cloudy | **28.10** | — |
  | **OLR clear** | **273.89** | ~265 |
  | **OLR all-sky** | **193.31** | ~240 |
  | **cloud LW forcing** | **80.59** | **~25** |

  **THE CLEAR-SKY RADIATION IS ESSENTIALLY RIGHT**, 273.9 against ~265, which confirms the
  de-saturation split's own claim of "OLR ~263" and vindicates `eps_dry`, the Bignami 0.0056 and
  `co2_band_scale`. **THE WHOLE DEFECT IS CLOUD**: 26 of the 28 optical depths, and a longwave
  forcing **3.2x** Earth's. `cwp_cap_col = 250 g/m2` is still 2.5x the observed ~100, and there is
  **no cloud fraction at all** — every column is treated as fully overcast.

  **AND THIS REVERSES TWO THINGS SAID EARLIER THE SAME DAY.** "Re-tuning `cwp_cap_col` would not
  move the OLR" was based on the broken instrument and is **wrong** — it is now the single lever
  that matters. And the standing objection to `ATM_RAD_TOPO`, that it costs 0.54 W/m2 of OLR in a
  model already 60 low, is **void**: that 0.54 was a change in the lid layer's emission, and the
  model is not 60 low. **Fourth instrument-shaped defect in this tree** after `Psi`'s constant
  density, `Q_Sensible`, and `brunt_N2`'s terrain extrema: computed, printed, trusted, and
  measuring something other than its name.

- **THE CLEAR-SKY OLR EXCESS IS THE TEMPERATURE PROFILE, NOT THE BAND CONSTANTS — AND THE TWO
  ERRORS HAVE OPPOSITE SIGNS** (2026-08-28). Clear-sky OLR is 273.9 against Earth's ~265, a
  +9 W/m2 excess. It decomposes into two larger errors that partly cancel:

  | | OLR clear | vs Earth |
  |---|---|---|
  | constants on a CORRECT column (`test/rad_selftest`, US-standard, CO2 380) | **255.0** | **-10** |
  | the model's own atmosphere | **273.9** | **+9** |
  | difference — the profile | **+18.9** | |

  **So the constants UNDER-produce on a correct column** — 255.0 against Earth's ~265 and against
  the de-saturation note's own claim of "~263" — and the model's profile more than cancels it.
  Tuning `eps_dry` or `co2_band_scale` to remove the +9 would push a column that is already
  10 W/m2 too transparent further wrong.

  **THE PROFILE BIAS GROWS WITH HEIGHT AND PEAKS AT THE EMISSION LEVEL**, model minus US-standard
  at 28N, iteration 100:

  | z | 0 m | 612 m | 2160 m | 6079 m | **9908 m** | 13220 m |
  |---|---|---|---|---|---|---|
  | model - std | +7.67 | +7.59 | +11.43 | +15.76 | **+18.75** | +19.57 |

  Lapse rate **5.38 K/km against 6.50** standard. The photosphere sits at ~9.9 km (`tau_above` = 1),
  which is exactly where the bias is largest, so the column emits from a level **18.75 K too warm**.
  **AND THE RADIATION SCHEME ITSELF PRODUCES THAT BIAS**: the offline harness, given a US-standard
  column, returns **241.41 K at 9923 m against the 223.7 K it was handed** — +17.7 K, matching the
  full model's +18.75 almost exactly. It is the scheme's own radiative equilibrium, not something
  the dynamics did to it. **`ATM_CONV_ADJ` WAS THE OBVIOUS LEAD AND IS NOW A MEASURED NULL ON IT**
  (`nm = 100`, same binary, current default): tropospheric lapse **5.381 -> 5.362 K/km**, 0.35 %,
  and the profile above 82 m is unchanged to **+0.002 K at every level** — including +0.002 K at
  9908 m, the emission level carrying the whole +18.75 K bias. Clear-sky OLR moves
  273.899 -> 273.791, **-0.11 W/m2**. The adjustment touches level 0 only (-0.191 K).
  **The reason is structural and was predictable**: the scheme mixes where `brunt_N2 < 0`, i.e.
  SUPERadiabatic layers, and this troposphere has the opposite defect — at 5.38 K/km it is far
  MORE stable than the 6.5 moist or 9.8 dry adiabat, so there is nothing for it to act on. A
  convective adjustment cannot steepen a profile that is already too stable.
  **So the warm-aloft bias is the radiation scheme's own equilibrium**, which the offline harness
  shows independently: handed a US-standard column it returns +17.7 K at 9923 m unaided.

  **AND IT IS NOT REACHABLE BY THE CLEAR-SKY CONSTANTS. SWEPT IN THE HARNESS**
  (`ATM_EPS_DRY`, `ATM_CO2_BAND`, both default to the shipped values, ~0.07 s per case):

  | case | T_sfc | T(9.9 km) | lapse K/km | OLR |
  |---|---|---|---|---|
  | **US-standard / Earth** | **288.15** | **223.75** | **6.49** | **~265** |
  | shipped 0.684 / 0.17 | 280.76 | 241.41 | 3.97 | 255.0 |
  | `eps_dry` 0.50 | 276.46 | 242.49 | 3.42 | 271.0 |
  | `eps_dry` 0.95 | 292.66 | 234.50 | 5.86 | 182.5 |
  | `co2_band` 0.0 | 261.50 | 243.15 | 1.85 | 251.4 |
  | `co2_band` 1.40 | 293.23 | 232.52 | 6.12 | 165.2 |

  **LAPSE RATE AND OLR ARE LOCKED IN OPPOSITION, AND EARTH IS OFF THE CURVE.** Every setting that
  steepens the lapse toward 6.5 collapses the OLR: 6.12 K/km costs **165 W/m2**. Earth has BOTH
  6.49 and 265, and no combination of these two constants comes near it. The constants move the
  profile's OFFSET — the surface spans 261-293 K — and barely its SLOPE aloft, where 9.9 km stays
  in 232-243 K against a standard 223.75 across the entire sweep. **Tuning them is exhausted.**

  **THE STRUCTURAL READING, and it closes the `ATM_CONV_ADJ` null above.** This scheme computes
  RADIATIVE equilibrium; Earth's troposphere is in radiative-CONVECTIVE equilibrium. Earth's
  radiative equilibrium is strongly UNSTABLE near the ground (~15 K/km), which is what triggers
  convection and lets it set 6.5. This scheme's is **3.97 K/km — far too STABLE**, so there is
  nothing for a convective adjustment to mix, which is exactly what `ATM_CONV_ADJ=1` measured.
  **The lead is the optical-depth weighting**: `tau_i = tau_dry*dp_i/Sum(dp)` distributes by MASS
  alone, with no pressure broadening, whereas real LW absorption goes roughly as `p*dp` and so
  concentrates optical depth near the surface — which is what makes a real radiative equilibrium
  steep at the bottom. Mass-only weighting spreads it too evenly and flattens the profile.
  **TESTED AND REFUTED** (`ATM_TAU_PBROAD`, exponent on `(p_i/p_0)`, default 0 = shipped and
  bit-identical, column total renormalised so it redistributes rather than adds):

  | pbroad | T_sfc | T(9.9 km) | lapse K/km | OLR |
  |---|---|---|---|---|
  | 0 (shipped) | 280.76 | 241.41 | 3.97 | 255.0 |
  | 0.50 | 282.30 | 241.97 | 4.06 | 271.0 |
  | 1.00 | 283.45 | 242.87 | 4.09 | 282.7 |
  | 2.00 | 284.98 | 244.30 | 4.10 | 296.3 |

  The lapse moves **3.97 -> 4.10 K/km across the whole range, 3 %**, and the upper troposphere gets
  **WARMER** (241.4 -> 244.3), the opposite of the prediction. The knob is plainly connected — OLR
  swings 255 -> 296 — it simply does not act on the profile's slope.

  **AND THAT PAIRS INTO SOMETHING SHARPER: THE TOTAL OPTICAL DEPTH MOVES THE LAPSE, ITS VERTICAL
  DISTRIBUTION DOES NOT.** `co2_band` 0 -> 1.4 swings the lapse 1.85 -> 6.12; `pbroad` 0 -> 2 pins
  it at 4.0-4.1. That is backwards for a radiative-transfer scheme, where the profile follows
  `tau(z)` directly. Checked against the grey analytic form `sigma*T^4 = A(1 + 3*tau/2)`,
  normalised at the lid:

  | level | `tau_above` | `sigma T^4` | grey prediction | ratio |
  |---|---|---|---|---|
  | 40 | 0.000 | 176.3 | 176.3 | 1.000 |
  | 35 | 0.814 | 196.1 | 391.7 | **0.501** |
  | 30 | 3.851 | 277.1 | 1195.0 | **0.232** |
  | 20 | 22.148 | 376.9 | 6034.4 | **0.062** |

  **The temperature barely responds to the optical depth it sits under.** *Caveat, and it matters*:
  that table is the FULL MODEL's `t`, which dynamics also shape, so a departure from pure
  radiative equilibrium is partly expected. What is not explained by dynamics is the OFFLINE
  harness — no dynamics at all — returning the same flat 3.97 K/km from a US-standard input.
  **THE TRIDIAGONAL SOLVE HAS NOW BEEN READ AND TESTED, AND IT IS EXONERATED ABOVE 3.7 km AND
  GUILTY BELOW IT — AND THE SCHEME HAS NO RADIATIVE EQUILIBRIUM AT ALL** (`test/rad_iterate`,
  2026-08-29, ~1 s per pass, no model change).

  **1. THERE IS NO FIXED POINT.** `rad_selftest` calls the scheme ONCE and reports what comes
  back; that answers "does it run", not "what is its equilibrium". Applied REPEATEDLY to its own
  output on a US-standard column it DIVERGES:

  | pass | T(0 m) | T(2163) | T(6088) | T(9923) | lapse 0-9.9 km | OLR |
  |---|---|---|---|---|---|---|
  | input | 288.15 | 274.09 | 248.58 | 223.65 | 6.500 | — |
  | 1 | 280.76 | 280.05 | 260.04 | 241.41 | **3.965** | 255.01 |
  | 2 | 268.31 | 281.23 | 264.31 | 247.76 | 2.070 | 256.57 |
  | 3 | 243.81 | 278.49 | 264.37 | 249.31 | **-0.554** | 240.87 |
  | 4 | 193.67 | 270.63 | 259.89 | 246.35 | -5.309 | 207.82 |
  | 5 | **NaN** | 254.36 | 249.10 | 237.64 | NaN | NaN |

  The surface collapses at an ACCELERATING rate (-7.4, -12.5, -24.5, -50.1 K) and the lapse
  inverts by pass 3. **So "the radiation scheme's own radiative equilibrium" names something that
  does not exist**, and the 3.97 K/km is ONE STEP of a divergent map applied to a US-standard
  column — not a converged state. Every constant ever fitted against a single pass was fitted
  against a transient. (Not yet separated: how much of the divergence is the tridiagonal and how
  much the surface-balance override bolted on beside it.)

  **2. AGAINST ANALYTIC GREY RE ON THE SCHEME'S OWN `tau_above`, THE SOLVE IS RIGHT ALOFT.**
  `sigma*T^4 = (F/2)(1 + 3*tau/2)` with F = the scheme's own OLR — not fitted, not normalised, so
  the lid value is a PREDICTION:

  | z [m] | 16023 | 9923 | 6088 | 3678 | 2163 | 1211 | 613 | 82 | 0 |
  |---|---|---|---|---|---|---|---|---|---|
  | `tau_above` | 0.000 | 0.355 | 0.686 | 1.014 | 1.305 | 1.547 | 1.739 | 1.961 | 2.003 |
  | model | 219.52 | 241.41 | 260.04 | 272.43 | 280.05 | 283.92 | 284.45 | 277.40 | 280.76 |
  | grey | 217.76 | 242.29 | 259.91 | 274.38 | 285.57 | 293.95 | 300.14 | 306.83 | 308.06 |
  | **model - grey** | +1.76 | -0.88 | +0.13 | -1.95 | **-5.52** | **-10.04** | **-15.68** | **-29.43** | -27.30 |

  Within ~2 K over the whole column above 3.7 km, including an unfitted lid. **The tridiagonal
  solve is doing grey radiative transfer correctly where the optical depth is thin.**

  **3. BELOW 3.7 km IT FAILS, AND IN THE LOWEST 800 m IT INVERTS THE PROFILE.** The model peaks
  at **284.64 K at 819 m** and falls DOWNWARD to **277.40 K at 82 m**, where grey RE requires a
  monotone rise to 308.06 K at the ground. That is 16 K of error OF THE WRONG SIGN in the bottom
  800 m, and the surface-balance override then puts 280.76 K underneath it — **a superadiabatic
  surface step manufactured by the radiation scheme itself**, in a harness with no dynamics.

  **4. SO TWO CONCLUSIONS RECORDED ABOVE ARE WRONG.**
  **(a) The +18.75 K warm-aloft bias is NOT a solver defect.** Grey RE on the scheme's own tau is
  **+18.64 K above US-standard at 9.9 km** (242.29 against 223.65) and the scheme returns
  241.41 — it reproduces grey RE there to 0.88 K. The bias is the ABSENCE OF CONVECTION and
  nothing else, which is what a radiative-equilibrium scheme is supposed to give.
  **(b) "This scheme's radiative equilibrium is 3.97 K/km — far too STABLE, so there is nothing
  for a convective adjustment to mix" IS AN ARTEFACT OF THE BOTTOM FAILURE.** The scheme's OWN
  grey equilibrium over 0-2163 m is (308.06 - 285.57)/2.163 = **10.40 K/km — SUPERADIABATIC**,
  against a 9.8 dry adiabat. There is a great deal for a convective adjustment to mix; it is
  hidden by a solver that flattens the bottom 3.7 km. **`ATM_CONV_ADJ`'s measured null was taken
  on a profile made flat by a solver defect, not by physics, and the convective route to Earth's
  6.5 K/km is REOPENED.**

  **THE WHOLE MATRIX IS WRONG, NOT ITS BOTTOM, AND POINT 4(a) ABOVE IS RETRACTED**
  (`ATM_RAD_EQUIL`, default 0, 2026-08-29). The grey comparison in point 2 used the Eddington
  **3/2 diffusivity factor** and this scheme has none, so it was the wrong yardstick, and it
  exonerated the solve aloft when it should not have. Two REFERENCE-FREE tests replace it.

  **(i) THE OUTPUT DOES NOT SATISFY THE BALANCE THE SCHEME IS WRITTEN TO SOLVE.** For an air
  layer, absorbed = emitted is `eps_i*(U_i + D_i) = 2*eps_i*B_i`, i.e. **`B_i = (U_i + D_i)/2`
  with `eps` cancelling** — no optical-depth assumption, no diffusivity factor, nothing external.
  Sweeping U and D from the scheme's OWN epsilon and OWN output:

  | z [m] | 16023 | 9923 | 6088 | 2163 | 1368 | 613 | 82 |
  |---|---|---|---|---|---|---|---|
  | residual W/m2 | +3.76 | -17.69 | -45.52 | -76.48 | **-79.97** | -72.69 | -28.06 |
  | as dT [K] | +1.55 | -5.75 | -12.25 | -16.81 | **-16.95** | -15.08 | -5.99 |

  The output is too WARM against its own balance at every level below 10 km, peaking at
  **-80 W/m2 (-17 K) at 1.4 km**. Which is also why iterating it DIVERGES: the balance wants it
  colder, and each pass overshoots.

  **(ii) SOLVED TO CONVERGENCE, THE SAME BALANCE GIVES A COMPLETELY DIFFERENT PROFILE.** Jacobi
  on the scheme's own epsilon and shortwave, 200 000 sweeps, validated by a TOA closure of
  **+0.000 W/m2** that is enforced nowhere in the iteration:

  | z [m] | 16023 | 9923 | 6088 | 2163 | 819 | 82 | 0 |
  |---|---|---|---|---|---|---|---|
  | scheme | 219.52 | 241.41 | 260.04 | 280.05 | 284.64 | 277.40 | 280.76 |
  | **correct** | **193.91** | **207.03** | **218.47** | **235.72** | **244.22** | **250.48** | **269.85** |
  | diff | -25.61 | -34.38 | -41.57 | -44.32 | -40.41 | -26.93 | -10.91 |

  Wrong by **25-44 K at EVERY level**, not only below 3.7 km. And the correct answer aloft is
  **16.6 K COLDER than US-standard** at 9.9 km, not warmer — which is what radiative equilibrium
  should be, since convection warms the upper troposphere relative to it. **So the "+18.75 K
  warm-aloft bias" IS a solver defect after all**, and 4(a)'s exoneration was an artefact of the
  3/2 yardstick.

  **(iii) POINT 4(b) STANDS AND IS STRENGTHENED.** Correctly solved, the lower troposphere is
  **15.78 K/km over the bottom 2 km** from the shipped shortwave and **19.93 K/km** from a
  realistic one — hugely superadiabatic against a 9.8 dry adiabat. This file's own structural
  reading ("Earth's radiative equilibrium is strongly UNSTABLE near the ground (~15 K/km), which
  is what triggers convection... This scheme's is 3.97 K/km — far too STABLE") had the physics
  exactly right and the attribution exactly wrong: **it is the solver, not the scheme's physics.**
  `ATM_CONV_ADJ`'s null was measured on a profile the solver flattened.

  **THE REPLACEMENT IS EXACT, AND CHEAPER THAN WHAT IT REPLACES.** `U[i]` crosses the interface
  BELOW layer i and `D[i]` the one ABOVE it, so `U[i] - D[i]` is not a net flux at one level —
  the net at layer i's upper interface is `U[i+1] - D[i]`, and radiative equilibrium holds THAT
  constant at F. Eliminating B and D from the transfer step gives a single downward sweep:

      U[i+1] = U[i] - eps_i*F/(2 - eps_i)
      B_i    = U[i] - F/2 - eps_i*F/(2*(2 - eps_i))

  from `U` above the lid = F = absorbed shortwave, with `B` at the ground = `U[i_mount+1]`
  because a blackbody surface does not attenuate its own emission. The `eps/(2 - eps)` is the
  layer's opacity to its own emission; assuming `eps/2` costs 2.23 K, which is how it was caught.
  **Verified against the 200 000-sweep Jacobi at max |dT| = 0.000000 K.** O(im) and
  non-iterative, against the shipped O(im^2) `CC` construction.
  **And it gives the scheme a fixed point**: `ATM_RAD_EQUIL=1` converges and is EXACTLY
  stationary thereafter (`max|dT|` = 0.0000), where the shipped path reaches NaN in five passes.
  Off-branch bit-identical — `rad_selftest` reproduces 280.76 / 241.41 / 255.0.

  **IT MUST NOT BE FLIPPED ON, BECAUSE IT UNCOVERS A SECOND DEFECT: THE SHORTWAVE IS ~2.5x TOO
  LOW AND THE BROKEN SOLVER WAS MASKING IT.** `rad_equator_short` = **163.3 W/m2** against
  Earth's annual-mean equatorial TOA insolation of ~416 (global mean 341), `rad_pole_short` =
  100.0 against ~173. The shipped scheme emits 255 W/m2 while absorbing 150 — **a 105 W/m2 TOA
  imbalance that was invisible because the solve was never energy-closed.** Correct the solver
  alone and the ice-albedo feedback runs away:

  | equatorial SW | converges | surface | lapse 0-2.2 km | lapse 0-9.9 km | OLR |
  |---|---|---|---|---|---|
  | 163.3 (shipped) | pass 3 | **219.12 — snowball** | 12.81 | 5.14 | 65.3 |
  | **416 (Earth)** | **pass 1** | **340.92** | **19.93** | **7.998** | **382.7** |

  340.9 K with a strongly superadiabatic lower troposphere is the textbook Manabe-Strickler
  radiative equilibrium. **Two errors have been cancelling: a solver biased warm and a shortwave
  forcing 2.25x too weak.** Fixing either alone makes the model worse, which is the family's
  `mue_ch4` pattern (ATNEPT item 2) a third time.

  **THE SHORTWAVE IS NOW FIXED TOO, AND THE PARABOLA WAS THE WRONG SHAPE RATHER THAN THE WRONG
  SCALE** (`ATM_SW_INSOL=<S0>`, default 0 = off, bit-identical; 1361 = Earth). `parabola(x) =
  x^2 - 2x` on `j/j_half` is a quadratic in LATITUDE; the annual-mean insolation is exactly a
  quadratic in SIN(latitude),
  `S(phi) = (S0/4)*(1 - 0.477*P2(sin phi))`, where the 0.477 is the obliquity's second Legendre
  coefficient — **solar geometry, not a fit**. Cos-lat means:

  | | equator | pole | global mean | rms vs true |
  |---|---|---|---|---|
  | true annual-mean | 421.4 | 178.0 | **340.3** | — |
  | shipped 163.3 / 100.0 | 163.3 | 100.0 | **151.3** | 198.3 |
  | true endpoints in the parabola | 416 | 173 | 370.0 | 39.7 |
  | best-fit parabola | 404.9 | **63.6** | 340.3 | 16.7 |

  **The two constants cannot both be right in the parabolic form**: the true endpoints overshoot
  the integral by 8.7 % because the parabola is too flat in mid-latitudes, and a least-squares
  parabola gets the integral right only by driving the pole to 63.6 W/m2 against a true 178. In
  the correct form there are no free constants at all, only `S0`. `rad_equator_short` /
  `rad_pole_short` are ignored on this branch and restore the old profile exactly when it is off.

  **THE FOUR ARMS, AND WHY THE TWO KNOBS ARE A PAIR** (US-standard column, iterating the scheme on
  its own output, `test/rad_iterate`):

  | arm | pass 1 | fixed point | lapse 0-9.9 km | TOA closure |
  |---|---|---|---|---|
  | shipped | 280.76 | **NaN by pass 6** | 3.965 | never closes |
  | `ATM_SW_INSOL` only | 297.08 | **140.92, still falling** | 5.490 | — |
  | `ATM_RAD_EQUIL` only | 269.85 | 219.12 — snowball | 6.331 | +0.000 |
  | **BOTH** | **342.02** | **342.02, stationary from pass 2** | **8.024** | **+0.000** |

  **FIXING THE SHORTWAVE ALONE IS WORSE THAN SHIPPING NEITHER** — it diverges to 140.92 K with an
  INVERTED lapse of -11.7 K/km. Together they converge in ONE pass, are exactly stationary
  thereafter, close the top of atmosphere to +0.000 W/m2 with closure enforced nowhere, and give
  a lower troposphere of **19.998 K/km over the bottom 2 km**. That is clear-sky
  Manabe-Strickler radiative equilibrium, and it is what a convective adjustment is supposed to
  find and mix. **`MultiLayerRadiation::warnIfHalfRepaired()` prints a loud warning if exactly
  one of the two is set**, because that arm is the worst of the four and looks like a repair.

  **STILL OPEN, AND NOT CHASED HERE**: the scheme has no atmospheric shortwave absorption and no
  Rayleigh scattering, so with `albedo_equator` = 0.1 it absorbs 387.7 W/m2 at the equator
  against Earth's ~316 — the albedo constants are a SURFACE albedo doing a PLANETARY albedo's
  job. That is the next thing in this chain, and it is why 342.02 K should be read as "the
  scheme's clear-sky RE, correctly solved" rather than as a claim about Earth.
  *Side note, not the same quantity*: the SURFACE lapse at 28N is **194.65 -> 188.74 K/km** — a
  7.6 K jump across the 39 m from level 0 to level 1, the boundary-condition defect above, which
  the adjustment dents by 3 %. Do not confuse it with the tropospheric lapse; they move
  independently and only the tropospheric one bears on the OLR.

- **`test/rad_selftest` SEGFAULTED FROM 2026-08-26 TO 2026-08-28 AND NOBODY RAN IT.**
  `MultiLayerRadiation` gained `tau_above` / `tau_layer` with the ported instruments and also
  reads `i_topography` and `short_wave_radiation`; none of the four were allocated in the harness,
  so the first write past an unallocated `Array` took the process down (exit 139). **The offline
  reference column — the thing the band constants were fitted against — was unrunnable for the
  whole period in which those constants were being argued about**, including a full afternoon of
  this session. Repaired by allocating everything the scheme touches.

- **Read `Psi(ground)` as an RMS over latitude, never as a max.** The max sits inside one cell,
  so a change elsewhere reads as bit-identical while the field moves. ATHAD item 68's trap.
- **Thread count still changes results in the last digits.** OpenMP reduction order is not
  associative; a tropical precipitation probe differs 4e-6 between 2 and 4 threads. State the
  thread count with any number quoted from here.

- **`OneCatIceScheme`'s `S_nuc` WAS COMPUTED AND NEVER READ, AND `tau_s` WAS TUNED AGAINST IT —
  FIXED BY DELETION 2026-09-06, AND THE HISTORY IS WHY.** `:191` assigned
  `S_nuc = eps_t/tau_s * cloud` and the snow source at `:273` was
  `thr.S_i_au + thr.S_d_au + S_rim + S_frz - S_melt`, with `S_nuc` absent. `:31` still called it
  *"the sole snow seed"* and sized **`tau_s` = 4.0e4** on that basis, and three further comments
  reasoned about it as live.

  **THE FIRST WRITE-UP CALLED THE REPAIR A CHOICE — delete it, or wire it back into `S_s` — AND
  THE HISTORY SETTLES IT AS DELETION.** Until `633e9c6` the budget read
  `S_c = S_c_c - S_au - S_ac - S_nuc - S_rim - S_shed` against `S_s = S_nuc + S_rim + S_dep`: a
  properly conserving pair. That commit routed snow through the bounded ice reservoir instead and
  **removed BOTH sides together**, which is why the code conserves mass today. Two consequences
  follow, and each on its own rules the term out:

  1. **The pathway it stood for is still here, in two steps.** `SaturationAdjustment.h:252`
     partitions condensate into `ice` by the ice fraction and `:261` freezes cloud water outright
     below the homogeneous-freezing floor; the throttle then turns that ice into snow through
     `S_i_au` (aggregation) and `S_d_au` (depositional autoconversion), both bounded. Re-adding
     `S_nuc` runs the SAME cloud-water-to-frozen-precipitation conversion a second time, in
     parallel.
  2. **Re-adding it to `S_s` alone — the naive reading of a compiler "set but not used" — would
     create snow from nothing**, because the matching `- S_nuc` in `S_c` is gone.

  So nucleation is not missing from this scheme; a redundant second path to snow is. Deleted:
  `S_nuc`, the orphaned `S_dep`/`a_dep`/`b_dep` declarations, and `tau_s` — a constant fitted
  when `S_nuc` was the seed AND the scheme still had the unbounded `S_dep`, so doubly obsolete.
  The four stale comments are corrected and `:273` now carries a **do-not-restore note** giving
  this reasoning, because the next reader meets the same compiler warning.

  **VERIFIED**: the default branch is `CategoryIceScheme` = 2, so OneCat never executes, and a
  1-thread `nm` = 4 run before and after is byte-identical over all 13 written files.
  **AND THE LARGER DEFECT IT NAMED IS NOW FIXED: `S_i` WAS ASSIGNED NOWHERE, SO OneCat
  MANUFACTURED 567.5 mm/a OF WATER** (2026-09-07, `4fb2dda`). `m.S_i` was written nowhere in the
  file while `S_s` gained `thr.S_i_au + thr.S_d_au`. Every OTHER term in the scheme is a
  conserving pair — `S_c_c` between `S_v` and `S_c`, `S_ev` between `S_v` and `S_r`,
  `S_au`/`S_ac`/`S_shed` between `S_c` and `S_r`, `S_rim` between `S_c` and `S_s`, `S_frz` and
  `S_melt` between `S_r` and `S_s` — so those two ice->snow rates were the WHOLE of the
  non-closure: snow created from a reservoir nothing depleted, and `rhs_ice`'s microphysics term
  reading an array the scheme never wrote. **The file's own comment described this ("cloud ice
  here is diagnostic ... so ice cannot be depleted") as if it were a design choice; it was the
  defect.** `S_i = -(thr.S_i_au + thr.S_d_au)`, with TwoCat's ice-availability limiter ported
  ahead of it — **the limiter is part of the repair, not an extra**: written without it, "snow
  from nothing" becomes "negative ice", and the RK4 stages' `std::max(0.0, ...)` on `ice` is
  itself a water SOURCE. The two rates need it for different reasons — `S_i_au = c_i_au*ice` is
  proportional and safe alone, but `S_d_au` is sized by the DEPOSITION rate and knows nothing
  about how much ice is present. **The debit is `ice` and not vapour**, which is the one judgement
  in it: `S_d_au` is sized by `S_i_dep` and so looks like a vapour term, but this scheme
  deliberately does not apply `S_i_dep`, because `SaturationAdjustment` owns vapour->ice and
  writes `ice` DIRECTLY; debiting `c` would take the same water twice.

  **MEASURED WITH `ATM_CWB_DIAG`'s CONSERVATION CHECK**, `CategoryIceScheme` = 1, 600 -> 610 from
  `output_twctl/atm_restart_0Ma_600.bin`, 24 threads, two pinned binaries, mm/a:

  | | vap+cld+ice+grp | rain+snow | sum |
  |---|---|---|---|
  | before, as RK4 applies them | 0.16 | -0.01 | 0.14 |
  | **before, the same rates at `L/u_0`** | **-418.9** | **+986.4** | **+567.5 manufactured** |
  | after, as RK4 applies them | 0.02 | -0.02 | 0.00 |
  | **after, the same rates at `L/u_0`** | **-919.1** | **+919.1** | **0.0 closes exactly** |

  **567.5 mm/a is 58 % of NASA's entire precipitation, AND IT CHANGES NOTHING OBSERVABLE TODAY** —
  Precip 1.064e+04 -> 1.065e+04, `P_snow` 1.051e+04 both, pattern `r` -0.249 both — **because the
  applied microphysics coefficient is 2783x too small** (`ATM_MICRO_NDIM`), so 567.5 mm/a of
  manufactured water reaches the column as 0.14. The conservation repair only becomes visible once
  that coefficient is right; it is made now because a scheme that creates mass is wrong whether or
  not the wrongness is currently scaled away.

- **AND OneCat HAD NO SUB-TERRAIN GUARD AT ALL, SO IT COMPUTED MICROPHYSICS INSIDE MOUNTAINS**
  (2026-09-07, `bc7048b`). `grep -c i_topography`: `TwoCatIceScheme.h` **3**, `OneCatIceScheme.h`
  **0**. TwoCat zeros `P_rain`, `P_snow`, `Precipitation` and every `S_*` for cells with
  `i < i_topography` (`:272`) because those cells are INSIDE the mountain — their `t`, `p`,
  `r_humid`, `cloud` and `ice` are sub-terrain copies, not air — and feeding them to the rate laws
  produces an unphysical `dP_rain` that the top-down flux integration then carries up into the
  real column. **That is what drove the iteration-323 `P_rain` runaway at (i=6, j=30, k=209), the
  Gulf of Alaska inside-mountain cell.** OneCat accumulated its flux from the bottom of the GRID
  rather than from the ground. Ported. **Zeroing `S_i` matters here specifically and is why this
  went second**: until `4fb2dda` `S_i` was never assigned, so a stale sub-terrain value could not
  arise; it now carries the ice->snow debit and needs clearing inside the terrain like every other
  rate. Measured, `CategoryIceScheme` = 1, 600 -> 610: Precip 1.065e+04 -> 1.063e+04, `P_snow`
  1.051e+04 -> 1.050e+04, `r` -0.249 -> -0.248. **Small, and connected** — 12 of 14 written files
  differ, including the stamp-0 slices, because the moist physics runs once at setup. **The effect
  is modest because only land columns with `i_topography` > 0 are touched and OneCat's
  precipitation is dominated by snow — but a scheme integrating a flux through rock is wrong at
  any magnitude.** The DEFAULT branch is untouched, which is the check that matters since TwoCat
  ships: 1 thread, 600 -> 604, 20 of 21 byte-identical.
  **STILL OPEN IN OneCat**: no cloud-water availability limiter of the kind TwoCat carries
  at `:540`.

- **`dt_rain_dim` WAS SET AND NEVER USED IN THE DEFAULT SCHEME, AND WHAT IT POINTS AT IS A
  QUESTION RATHER THAN A FINDING** — the declaration is DELETED (`3bb67d7`) and the question below
  is preserved verbatim as a comment in its place, not acted on. `TwoCatIceScheme.h:317`. Harmless alone — `S_ev` uses
  `pow(R_ev, exp_4_9)` on the AREA-WEIGHTED rate, which is also why `Rain_pow_4_9` at `:289` went
  dead when `ATM_RAIN_AREA` landed. What it points at is that **`dt_snow_dim` = `step[i]/0.96`, a
  SNOW fall-transit time, is the timescale for CLOUD-WATER processes**: `S_c_frz = cloud/dt_snow_dim`
  (`:346`) and both availability limiters, `max_cloud_loss` (`:546`) and `max_ice_loss` (`:559`).
  That may be the COSMO convention rather than an error, and a discarded rain-side timescale
  sitting beside it suggests the pairing was intended and never wired up. **One look at the COSMO
  source settles it. Do not "fix" it before that look.**

- **AND THE `lib/` SWEEP FOUND ONE MORE, NOW FIXED: THE COASTAL SPONGE'S ALASKA PROBE THREW AWAY
  THE ANSWER IT WENT LOOKING FOR** (2026-09-06). `lib/Utils.cpp:1083`. The comment above the scan
  says the probe samples a 5x5 area *"and report the cell with max |v|"* — precisely because "the
  print location varies with sign conventions" — and the loop duly tracked `alaska_jmax`,
  `alaska_kmax`, `alaska_imax`, `alaska_topo` and `alaska_flagged`, **none of which was ever
  read**. The `[coastal_sponge]` line printed the VALUE and never the cell, in every run log in
  this tree. `coastal_velocity_sponge` is live — called on `u`, `v` and `w` at
  `cAtmosphereModel.cpp:1794-1796` — so this is an instrument that half-answered its own question
  rather than dead code.

  Now printed. It pays immediately: `AK_max` **moves between successive calls** — `(j=31, k=207,
  i=6)` then `(j=32, k=211, i=0)` — sits at `topo=0`, and only **13 of the 25** sampled columns
  are flagged coastal, so the sampled maximum is not a fixed cell and is not necessarily inside
  the sponge at all. **This changes the `[coastal_sponge]` line's format in every future log**,
  which is the one cost; the written output is byte-identical over all 13 files at 1 thread.
  *`lib/` had been outside the first sweep, and these four were the only warnings in it.*

- **THE `-Wall -Wextra` SWEEP IS CHEAP AND HAD NEVER BEEN RUN, AND ITS MAIN RESULT IS
  REASSURING.** `g++ -fsyntax-only -Wall -Wextra` over every `atmosphere/*.cpp` and
  `hydrosphere/*.cpp` takes about a minute and returned **46 warnings, ALL unused-variable or
  unused-but-set** — not one uninitialised read, sign-compare, dangling reference or format
  mismatch. Re-run it after any large port; a build's own `-Wall` output scrolls past and nobody
  reads it.

  **THE SECOND SWEEP IS DONE, THE TREE IS NOW AT ZERO WARNINGS, AND ITS BIGGEST FIND IS A NUMBER
  IN EVERY RUN LOG** (2026-09-07, `3bb67d7` + `0a65518`, over `atmosphere/`, `hydrosphere/` AND
  `lib/`).

  **`Evaporation_average` PRINTED THE DALTON VALUE.** The row labelled `Evaporation_average per
  year` passed `Evaporation_Dalton_average` — a copy-paste from the row above it — while the
  correctly computed ACTIVE-model average was discarded, which is exactly what the compiler's
  "set but not used" surfaced. **The shipped `evap_model` is "Meyer"**
  (`cAtmosphereDefaults.cpp.inc:68`), **so every run log in this tree has reported Dalton under
  the active model's name**: the row read 535.7 mm/a and now reads 509.3, with the separately
  labelled Dalton and Meyer rows still showing 535.7 and 509.3. This also explains a 4 %
  discrepancy noticed the same day between the column water budget's `E` (a `GetMean_2D` of the
  ACTIVE `m.Evaporation`) and the run log's figure: two formulas.

  Also deleted: `sfc_coupled`, the last reader of the removed `ATM_SFC_COUPLED`;
  `MoistConvection::run(int iter)`'s parameter, which shadowed the member and was thrown away by
  `iter = m.iter_n` three lines later — **the `int Ma` shape again, harmless for the same
  accidental reason** (both call sites passed the same value); `dt_rain_dim` and `Rain_pow_4_9`;
  `log_val`/`dT`/`e_actual` in `InitValues_Atm`, a disabled dewpoint/stability block where only
  the LEAVES had been commented out, leaving the roots live; **and 34 dead declarations in the two
  turbulence files** — scaffolding left behind when the diffusion moved into the RHS. The unused
  PARAMETERS are marked with the `/*name*/` idiom those files already use, each with a note on why
  (k-epsilon takes its production from `m.prod.x`; the k-omega/SST tke/dis gradients are
  RECOMPUTED inside the function with wall/Neumann handling, so the caller's plain centred versions
  are superseded rather than missing). **`atmosphere/`, `hydrosphere/` and `lib/` now compile with
  ZERO `-Wall -Wextra` warnings, from 46.**

  **AND `int Ma` IS GONE FROM BOTH MODELS** (`2946554`) — declared in `cAtmosphereModel.h` and
  `cHydrosphereModel.h` and ASSIGNED NOWHERE. **It was not what was first reported.** Classifying
  all 41 occurrences against their enclosing signature shows every real use is the SHADOWING
  parameter (`RunTimeSlice(int Ma)` -> `run_3D_loop` -> `save_state`/`load_state`), and the only
  unshadowed hits are the letters "Ma" inside string literals — there is no `m.Ma` / `->Ma` /
  `this->Ma` anywhere. **So it was dead, not UB, and the restart filenames were never affected.**
  What it cost is that the FIRST use outside a shadowing function would have compiled silently and
  read an uninitialised int; now it is a compile error. Verified a no-op in both models after a
  forced full rebuild, because removing a member moves `sizeof` and that is this tree's
  stack-canary hazard.

  **TWO OF MY OWN CLAIMS WERE REVERTED IN THE SAME PASS, AND THEY HAVE ONE SHAPE: GREPPING CALL
  SITES WITHOUT CHECKING THEY WERE LIVE.** (1) *"`UtilsHyd::writeFile` accepts `is_final_result`
  and ignores it while the atmosphere uses it to skip a duplicate write"* — I found
  `writeFile(false)` at `cHydrosphereModel.cpp:374` and `writeFile(true)` at `:394` by grep and
  **missed that `:394` is inside a commented-out block** (`Printout:` and its goto). The ocean
  makes ONE setup call; the ported guard never fired (from-scratch 1-thread pair: 4 stamp-0 radial
  writes in BOTH arms, 16 of 16 byte-identical) and was REVERTED. **It would also have been a
  latent bug** — the live `true` caller is the DUMP-ONLY branch at `:595`, which a stamp-0 guard
  would silently skip. (2) *"the k-omega sigma constants are unused, so the closures' k and omega
  diffusion carries no sigma scaling"* — **wrong**: `sig_k`, `sig_w`, `sig_k1/k2`, `sig_w1` ARE
  read in both RHS files (`diffusion_tke_re = 1/re_turb + nue/sig_k`). The unused copies were
  SEPARATE shadowing declarations inside the turbulence headers. A redundant-declaration issue,
  not a missing term. **Note what caught the first one: byte-identity ALONE would have passed the
  bad guard silently, because a no-op guard produces identical output. When a "fix" is a guard,
  verify that it FIRES, not just that nothing changed.**

## The land mask depended on the thread count: TWO races in `init_topography`

**FOUND 2026-09-13 BY AN INTEGER COUNTER THAT SHOULD NOT HAVE MOVED, AND BOTH ARE FIXED.**
`ATM_MC_CAP_DIAG`'s fluid-cell total is a pure function of `i_topography` — no state, no
floating point — and it took FOUR distinct values over six thread counts (table above). Two
separate defects in `FileIO_Atm.cpp`, each with an EXACT-serial repair, so neither is a choice
about the physics:

1. **`:500`, a WRITE race.** `#pragma omp parallel for collapse(2)` over `(i, k)` while every
   assignment in the body — `i_topography[j][k]`, `i_landscape[j][k]`, `Landscape.y[j][k]` — is
   indexed by `(j, k)` ALONE. A column with more than one land->air transition (an air pocket
   under land, which the peak-smoothing and slope-cap passes above can create) is written by
   several `i` iterations owned by DIFFERENT threads. Serially the last write wins, i.e. the
   HIGHEST transition; in parallel it is whichever thread finished last. **Repair**: own each
   column with one thread and walk `i` innermost — same "highest wins", no shared write.
2. **`:459`, a READ-WRITE race, found in the same sweep and a different defect.** The needle
   smoothing rewrites `h` IN PLACE and its second test reads `h.x[i][j][k-1]` and
   `h.x[i][j][k+1]`, which under `collapse(2)` over `(i, k)` belong to other threads that may be
   zeroing them at that moment — so which needles survive depended on the schedule. **Repair**:
   parallelise over `i` ALONE. The stencil never crosses `i`, so a thread owning a whole `i`-slice
   reproduces serial execution bit-for-bit. Do not restore the collapse for speed; this runs once.

**A SCAN OF BOTH MODELS AND `lib/` FOR THE SAME SHAPE RETURNS NO OTHER SITE** — parallel loop whose
index set includes `i` writing a per-column `[j][k]` array.

**THE CONSEQUENCE, AND IT IS NARROW BUT REAL.** Every byte check in this tree is run at 1 THREAD
and every science run at 24, and **the land mask differed between them**. It is a handful of
columns out of 65 341, and `i_topography` gates the sub-terrain microphysics guards, the radiation
column under `ATM_RAD_TOPO`, `BC_Atm`'s Pass 3 and every budget zonal mean. Nothing is retracted —
the effect is far below the documented fixed-thread-count non-determinism it would have been read
as — but *"the 24-thread arms ran the configuration the 1-thread check verified"* was not strictly
true before this fix, and now is. Third init-path race in the family, after `resetArrays` and the
`init_tropopause_layers`/`init_layer_heights` ordering hazard.

**VERIFIED BOTH WAYS**: constant at 1/3/7/16/23/24 threads and equal to the serial value; and
1 thread, `nm` = 20 from scratch, pre-fix binary against post-fix, **13 of 14 written files
byte-identical** with `RUN_CONFIG.txt` identical once the output path is normalised.

## Handing `cli/atm` a hydrosphere config ran the COMPILED DEFAULTS and said nothing

**FIXED 2026-09-13, AFTER IT COST 70 MINUTES.** `cAtmosphereModel::LoadConfig` looked up
`<atom>`, `<common>` and `<atmosphere>` and **`return`ed silently** if any was missing. A
hydrosphere config parses fine, has `<atom>` and `<common>`, and has no `<atmosphere>` — so an
off-branch byte check built on `config_bz0.xml` (a `HYD_A_H_BIHARM` arm) applied **nothing**:
both arms took `nm` = 400 instead of 20, ignored `output_path` and wrote into
`output_ATOM_Precipitation/`, and printed a full, plausible `[RUN CONFIG]` banner in which every
value happened to be a default. Nothing warned, exit status would have been 0.

**`cHydrosphereModel::LoadConfig` ALREADY THREW** on all three — the silent return was the
atmosphere's alone, so the two models disagreed about whether an unusable config is an error.
The atmosphere now throws too, naming the file and the missing section
(*"no `<atmosphere>` section (is this a hydrosphere config?) -- nothing would be applied"*).
It cannot change a valid run: it is reached only where the old code returned without applying
anything.

*Same family as the `nm` asymmetry recorded above* — in the atmosphere `nm` is the TOTAL count so
a restart at 600 with `nm` = 100 runs zero iterations, exits 0 and prints a full set of
diagnostics from the setup state. **Both failures look like a completed run, and the tell is the
same one in both cases: read the `[RUN CONFIG]` banner, whose `nm` and output path are printed
precisely so this is visible.** Byte-check configs should be derived from a known-good ATMOSPHERE
config (`config_va_old.xml` is the one `run_verify.sh` uses), never from an arbitrary sibling.

## The build hazard, because it produced a crash that looked like a success

`-MMD` tracks headers only for objects ALREADY compiled with it. `cli/atm.o` was four weeks
stale through an entire port, and it holds `cAtmosphereModel model;` as a **stack local**: adding
members to the class made `main` reserve the OLD `sizeof` while `libatom.a` constructed the NEW
one, so the constructor ran off the end of main's frame onto the stack canary. Every run aborted
with `*** stack smashing detected ***` AFTER printing its results, with no compiler warning, and
**AddressSanitizer found nothing** — an ODR size mismatch is not an out-of-bounds access to
anything it tracks. It was found by disassembling `main` (object at `rbp-0x1600`, canary at
`rbp-0x18`, object `0x1678` long).

Hence `$(LIB_OBJ) ... : Makefile` in the Makefile. Do not remove it.

**`make clean` deletes `python/pyatom.cpp`, which is generated but TRACKED** — restore it with
`git checkout` or regenerate with `make python`.

## Relationship to the family

Siblings: `ATHAD` (Hadean, 250 bar, water-vapour-dominated), `ATHAD_COND` (its
post-condensation epoch), `ATHAD_PERID` (its magma-ocean epoch), and the giants `ATJUP`,
`ATSAT`, `ATURAN`, `ATNEPT`, plus `ASTIM`. The giants share none of this tree's atmosphere code
— no `exp_rm`, no `MoistConvection`, no `m_node_weights`.

**Fixes flow both ways, and the forks find defects this tree cannot.** Everything in the
*Correctness fixes* README section was found in ATHAD, where Earth's constants stop being true.
Three defects came back the other way on 2026-08-26 — the OCEAN's copies of the Poisson and
`residuum_old` races, and `MinMax_Hyd`'s thread-order-dependent tied extrema — because ATHAD has
no ocean to have found them in.

**Before re-deriving anything, check the unmerged branches.** The density-weighted
streamfunction was fixed on `atom-metric-fixes` (2026-08-14), never merged, invisible, and
implemented a second time twelve days later. A cross-reference is not a check, and neither is a
branch nobody points at.

---

# Moved from README.md on 2026-11-26

The sections below were the technical part of README.md and were moved here verbatim (user: "CLAUDE.md everywhere"); the README keeps each heading with a one-sentence summary.

## Atmosphere ⇄ ocean SST coupling

Beyond the one-way hand-off (the atmosphere writes a surface wind/temperature transfer
file that the hydrosphere reads as its surface boundary condition), the models can be
coupled **both ways**, so the ocean's own sea-surface temperature (SST) feeds back into
the next atmosphere solve instead of the atmosphere always dictating a frozen SST. Three
pieces make this possible; all default to the classic one-way behaviour and are opt-in.

### 1. Ocean surface thermal boundary condition — `sst_relax_alpha` (hydrosphere)

Controls how strongly the ocean surface temperature is relaxed toward the prescribed
atmospheric SST each iteration:

| `sst_relax_alpha` | Behaviour |
|---|---|
| `1.0` (default) | Hard Dirichlet re-pin — the surface is reset to the atmospheric SST every iteration (the long-standing behaviour, bit-identical) |
| `< 1` | Haney-type flux BC — the surface keeps a fraction of its own tendency, so ocean dynamics can build a real SST anomaly instead of having it erased |
| `0` | Unforced (cold-collapse regime — do not use) |

This is a numerical knob, not a physical restoring timescale (see the note in `param.py`).
A value `< 1` is what lets the ocean carry structure that the coupling below can return.

### 2. Reverse channel — hydrosphere SST → atmosphere `t.x[0]`

The hydrosphere writes its surface SST to an iteration-stamped file
`<slice>_Transfer_Hyd_SST_<iter>.vwtp`. The atmosphere can read it and blend it into its
ocean surface temperature at initialisation:

```
t.x[0] ← (1 − sst_coupling_alpha)·t.x[0] + sst_coupling_alpha·SST_ocean
```

| Parameter (atmosphere) | Default | Effect |
|---|---|---|
| `sst_coupling_alpha` | `0.0` (OFF) | Blend fraction of the ocean SST into the atmospheric surface. `0` = no read (bit-identical to the one-way chain) |
| `hyd_sst_iter` | `-1` | Which hydrosphere SST snapshot to read; `-1` = the latest one present |

The blend is ocean-only, finite-checked, SST-clamped to `[-1.8, 40] °C`, and
**ocean-mean-anchored** (the global ocean-mean is preserved, so the coupling moves SST
*structure* without shifting ocean energy). It is applied before the Held-Suarez
relaxation target is snapshotted, so the returned SST also shapes that target.

### 3. Picard outer loop — `python/run_picard_sst.py`

Wraps the two directions in a fixed-point (Picard) iteration: the initial guess is the
frozen zonal parabola; each round re-runs **both** models and blends the ocean SST back
into the atmosphere until it stops changing.

```
round 0:  ATM (no SST yet) → winds ;  HYD → SST₀
round r:  ATM (blends SSTᵣ₋₁) → winds ;  HYD → SSTᵣ ;  report max|SSTᵣ − SSTᵣ₋₁|
```

```bash
python python/run_picard_sst.py <Ma> --rounds 3 --alpha 0.4 --hyd-relax 0.5 --nm 400
```

| Flag | Default | Meaning |
|---|---|---|
| `--rounds` | `4` | Number of Picard rounds (round 0 = the plain one-way chain) |
| `--alpha` | `0.4` | Atmosphere-side blend fraction (`sst_coupling_alpha`) for rounds ≥ 1 |
| `--hyd-relax` | `0.5` | Hydrosphere `sst_relax_alpha`; **must be `< 1`** or the loop is trivial (the surface is re-pinned and the channel returns the same field) |
| `--anderson` | `0` | Anderson-acceleration history depth `m` (`0` = plain Picard). `m ≈ 2–3` mixes past iterates to reach the fixed point in fewer rounds; engages from round 3 on |
| `--anderson-beta` | `1.0` | Anderson mixing/damping (`1.0` = none; `< 1` adds under-relaxation) |
| `--warm-start` | off | Resume each round's **ocean** from the previous round's restart `.bin` so ocean iterations *accumulate* (`R·nm` effective) instead of re-spinning from the IC every round (async Manabe–Bryan style). Winds/SST target stay fresh; the atmosphere still runs from scratch. Needs `nm` a multiple of `--checkpoint` |
| `--atm-warm-start` | off | **Experimental / A-B only.** Also resume the **atmosphere** from the previous round's `atm_restart` `.bin`, so atm iterations accumulate too (round *r* runs from *r·nm* up to *(r+1)·nm*). Off by default on purpose: unlike the ocean, the surface wind the ocean consumes is best fresh at `nm ≈ 400` and *spins down* with accumulated iterations (trades decay, the westerly-everywhere collapse sets in ~1000→1600), so accumulating past ~1000 total iters can **degrade** the forcing. Use only to measure that effect |
| `--nm` | `400` | Iterations per atmosphere/hydrosphere run |
| `--checkpoint` | `100` | VTK/panorama printout stride, and the convergence-monitor sampling cadence |
| `--tol` | `0.05` | Stop when the fixed-point residual `max|gᵣ − uᵣ|` drops below this (K); equals the round-to-round `max|ΔSST|` in plain-Picard mode |

Each round runs in its own sub-directory. Two different convergences matter: the Picard
**residual** `max|gᵣ − uᵣ|` measures atm↔ocean *self-consistency* (the models agreeing),
while the per-round `convergence.csv` (report-only ocean-mean-T and kinetic-energy drift)
measures *physical steadiness* (each model reaching its own equilibrium). The ocean is
slow, so at moderate `nm` the residual can be small while the ocean is still spinning up —
`--warm-start` is the lever that lets ocean iterations accumulate toward equilibrium.

## Correctness fixes ported from ATHAD (2026-08-26)

ATHAD (the Hadean fork of this model) found five defects that are **live here and were latent
on Earth** — three data races and two memory-safety defects — and verifying them here
turned up a sixth, in the ocean's own min/max reporter. They are fixed in this tree as of 2026-08-26.

**EVERY NUMBER RECORDED IN THIS README OR IN A RUN LOG BEFORE THAT DATE WAS PRODUCED BY A
RACY BINARY**, and a re-run will not reproduce it. The races themselves moved the last digits;
**the cure moves more than that**, because red-black is a different sweep order from
lexicographic Gauss-Seidel and converges to the same solution by a different path. Measured at
4 iterations, 4 threads, before against after: `residuum_atm` 21.48903401 -> 21.48908287
(2.3e-6), but **max u-component 1.310076 -> 1.321737 m/s, 0.89 %**, at the same cell. Nothing
here is retracted -- the old runs were not wrong, they were not repeatable -- but a figure
quoted to better than ~1 % from before this date should be re-measured, not cited.

| # | Site | Defect |
|---|---|---|
| 1 | `atmosphere/PressureSolverAtm.h`, `hydrosphere/PressureSolverHyd.h` | The Poisson relaxation wrote `p_dyn` **in place** under `collapse(2) schedule(dynamic, 4)` over (i,j) — the two indices its own stencil reads across. Cured with a red-black colouring of (i+j+k); `schedule(static)`. The family's third encounter with this defect (ATURAN `ffd0e0e` cured it in the shared `PressureSolver.h` by serialising, which is affordable there and is not here) |
| 2 | `atmosphere/UtilsAtm.h`, `hydrosphere/UtilsHyd.h` | `residuum_old` — a shared model member — was written from inside every thread's loop. The reported "old" residuum was whichever thread wrote last, and it drives the *declining / too high* line a human reads to judge convergence. Now captured at entry and written once after the reduction. The reported error **location** got a deterministic (i,j,k) tie-break at the same time |
| 3 | `lib/Utils.cpp` | `m_node_weights` was built lazily inside `GetMean_2D/3D`, which `printDataAtm()` calls from ~9 concurrent `omp sections`. Latent here **by accident** — an earlier single-threaded `GetMean_2D(temperature_NASA)` in `initTemperatureData` happens to populate the table first. ATHAD has no NASA field, so `printDataAtm` became the first caller and the race went live (heap corruption). Now a function-local static, which C++11 guarantees is initialised exactly once |
| 4 | `atmosphere/MoistConvection.h` | `findCloudBaseLFS` indexed `m.t.x[-1][j][k]` when neither pressure scan fired, leaving the index at its `-1` sentinel. Latent here because `p_surf ~1013 hPa` always trips the 1000 hPa threshold by level 1; live in ATHAD, whose column sits entirely above the absolute-hPa thresholds |
| 5 | `atmosphere/InitValues_Atm.cpp`, `hydrosphere/FileIO_Hyd.cpp` | `get_temperatures_from_curve` dereferenced `m.begin()` and decremented `m.end()` **before** the `m.size() < 2` guard — undefined behaviour on an empty map. The guard written to catch a too-small map could not run until after the code it was guarding. The order is now the other way round |

| 6 | `hydrosphere/MinMax_Hyd.cpp` | `searchMinMax_2D/3D` reduce over threads with `#pragma omp critical` and a plain `>`, so the first thread into the section won an equal extremum and **the reported location of a tied max/min depended on thread arrival order**. Found by the smoke test written to verify #1-#5, not by inspection. Ties are what a cap or a floor produces, so the fields most likely to tie are the ones worth watching: `min water density = 997.000000` (the floor), `min salinity = 0.000000`, `max temperature = 0.000000`. Now broken toward the lexicographically smallest (i,j,k), in the per-thread scan and in the merge. The atmosphere's `searchMinMax_*` is a serial loop and never had this |

And one build fix that is the reason the others were worth doing:

- **`Makefile` now passes `-MMD -MP` and `-include`s the generated `.d` files.** Without them
  `make` saw only `.cpp` timestamps, and nearly all the physics in this tree lives in headers —
  so a header edit produced a link of stale objects that looked like a successful build.

  **AND THAT REPAIR HAD A HOLE, WHICH BIT ON THE SAME DAY** (2026-08-26). Header tracking only
  covers objects that have already been compiled *with* `-MMD`; an object built before it has
  no `.d`, so `make` still sees only its `.cpp` and never rebuilds it. `cli/atm.o` was in
  exactly that state — dated 2026-07-28 through every build of the port — and it is the one
  object that matters most, because it holds `cAtmosphereModel model;` as a **stack local**.
  Adding six diagnostic `Array` members to the class made `main` reserve the OLD `sizeof`
  while `libatom.a` constructed the NEW one: the constructor ran off the end of `main`'s frame
  and tripped the stack canary at exit — `*** stack smashing detected ***`, after a complete
  and apparently successful run, with no compiler warning anywhere. Diagnosed by
  disassembling `main` (object at `rbp-0x1600`, canary at `rbp-0x18`, object 0x1678 long).
  AddressSanitizer found nothing, because an object overrunning its own stack slot by ODR
  mismatch is not an out-of-bounds access to anything ASAN tracks.

  The durable fix is one line: **every object now depends on the `Makefile` itself**, so a
  build-flag change forces the full rebuild that generates the missing `.d` files. Worth
  porting to ATHAD, ATHAD_COND and ATHAD_PERID, which have `-MMD` but not this.

**Verification, measured on this tree rather than argued from ATHAD's.** A worktree of the
pre-fix `HEAD` was built beside the fixed tree and each ran the same 4-iteration case twice at
4 threads:

| | pre-fix, run A | pre-fix, run B | fixed, run A | fixed, run B |
|---|---|---|---|---|
| `residuum_atm` (1st call) | 21.48903401 | **21.48903394** | 21.48908287 | 21.48908287 |
| `residuum_old` (1st call) | 19.33304066 | **19.33304053** | **0.00001000** | 0.00001000 |
| max u-component | 1.310076 m/s | **1.310122 m/s** | 1.321737 m/s | 1.321737 m/s |

Read the `residuum_old` row first: on the FIRST call there is no previous residuum, so the
correct value is the `1.0e-5` initialiser. The racy binary printed 19.3 — a value from inside
the call it was supposed to precede, and a different one each run. The `max u-component` row is
the one that matters for results: **a printed physical quantity differed run to run on the same
binary at the same thread count**, by 4.6e-5 m/s.

After the fix the two runs are **bit-identical** (only wall-clock timings differ), and a 2-thread
run gives the identical residuum series as well. What remains is floating-point reduction order,
inherited and not addressed here: a tropical precipitation probe differs 4e-6 relative between 2
and 4 threads (`P_rain[i_check]` 15.4734034 against 15.4734603). ATHAD documents the same residue
and traces its amplification to the convective triggers.

## Instruments ported from ATHAD (2026-08-26)

Three diagnostics, all **print-only or plot-only** — verified: with them in, the residuum
series and every printed extremum are identical to the binary without them. What they measure
is not.

### `checkRadialMetric()` — is `exp_rm` the Jacobian of the radial stretch?

It is documented as one in `TurbulenceAtm.h` and written as one in `PressureSolverAtm.h`
(`dp/dr_physical = exp_rm * dp/d(rad.z)`), and it is not: `exp_rm = 1/(rm+1)` is the Jacobian
of a **quadratic** stretch while `init_layer_heights` builds an **exponential** one. The test
is unit-free — `[inv_2dr * exp_rm] * (z[i+1] - z[i-1])` must be constant in `i` — so it cannot
be argued away as a units convention. Printed at every startup:

    AGCM: radial metric check - core length unit runs 806 m at the surface to 18717 m at
    the top, spread 23.21x (1.00 = exp_rm is the Jacobian).

**23.21x, and that is the worst in the family** — ATHAD is 11.8x at `zeta = 3.0`, ATHAD_COND
~12x — because this tree's `zeta = 3.715` is the largest stretch anywhere in it. Every radial
derivative in the core is mis-scaled by a factor varying 23x across the column, low at the
surface. It is **not** a function of `im`. `ATM_METRIC_CHECK=1` adds the per-level table; the
whole diagnostic goes quiet by itself once the spread drops below 1.05, so it costs one startup
line and cannot change a result. See ATHAD README item 39 for the measurement and for why
`zeta` rather than `im` is the lever.

### The meridional streamfunction is density-weighted

`MinMax_Atm.cpp` applied one constant density — `r_air`, the SURFACE value — at every level of
a mass-flux integral, i.e. it labelled a volume flux kg/s. The density is inside the integral
and inside the zonal mean now, which also keeps the `<rho'v'>` correlation term a warm rising
branch carries. Measured at 4 iterations:

| | before | after |
|---|---|---|
| `Psi_max` | 851.68 (1e9 kg/s) | **373.84** |
| at | lat 45.00, z = 1729 m | lat 45.00, z = 1729 m |

**2.28x overweight at the cell core**, with the location unmoved — so here it distorted cell
STRENGTH rather than hiding a cell, which is what it did in ATHAD's 250 bar column where rho
spans four orders of magnitude instead of six-fold. This tree is the one that uses this
diagnostic to judge exactly that question (`24ff23a` "revive Hadley/Ferrel cells", `1e59daa`
jet spin-down), so **every Psi number recorded here before 2026-08-26 is the old,
volume-flux-like quantity and is not comparable with what the run log prints now.**

### The zonal VTK slice is drawn on a height axis

`paraview_vtk_zonal` wrote the vertical coordinate as **level index**, which on this
exponentially stretched grid stretches the bottom and squashes the top by ~34x, varying with
altitude — so no ParaView aspect setting could undo it, and contours, glyph angles and
streamline curvature all inherited it. It is true height now, mapped onto the same plot span,
so the vertical exaggeration is one constant.

Two unit defects went with it. The glyph vectors were scaled by `1/u_0` while every scalar
written beside them used `u_0` — a factor of `u_0^2` between a component and its own vector, in
the same file (direction unaffected, magnitude not). And raw m/s glyphs on a strongly
anisotropic flow all lie flat along the latitude axis, so a new `uv_plot` vector carries the
field in plot-units per day, in which a closed cell is drawn closed and glyphs agree with
streamlines by construction. `u-v-Cell` is kept, now correctly dimensional.

**The longitudinal writer is still on index space** in this tree and in ATHAD. ATHAD fixed the
zonal one only, and this port does not go beyond what was measured there.

## The radial momentum budget (`ubud_*`), ported 2026-08-26

`vbud_*` and `wbud_*` decompose the meridional and zonal momentum equations; the RADIAL one
had no instrument in either tree until ATHAD's README item 42, where a spurious radial
acceleration of rms 293 went unseen for exactly that reason. Six arrays, captured on
checkpoint iterations only, summing to `rhs_u`: `ubud_advv + ubud_advh` is `-transport_u`
exactly, so the split can be checked rather than trusted. Print-only.

Measured here at 4 iterations, 8 threads (domain maxima of |term|, nondimensional):

    ubud_pgf   = 0.000e+00
    ubud_cor   = 0.000e+00
    ubud_advv  = 1.144e-03   (0.216 of the largest)
    ubud_advh  = 3.058e-03   (0.577)
    ubud_diff  = 5.304e-03   (1.000)
    ubud_buoy  = 1.464e-07   (2.8e-05)

**`ubud_cor` being identically zero is the check the split exists for**: the non-traditional
Coriolis is genuinely off, not merely documented off. ATHAD gets the same.

**`ubud_buoy` answers the question `ATM_BUOY_TREF` was waiting on.** The buoyancy body force is
**2.8e-5 of the dominant term**, and even scaled to full strength (`buoyancy_ramp` is 0.013 at
iteration 4) it would be ~2e-3 of the diffusion — 0.2 %. A **5 % correction to that term is
worth ~0.01 % of the radial momentum balance**, so the 300-iteration A/B item 11 was waiting
for is not worth its wall clock. That is what the budget was ported to decide, and it decided
it in one 40-second run instead of fifty minutes. ATHAD reached the same conclusion from the
other side: `ubud_buoy` ~1e-6 against a pressure gradient of 1.15.

**One caveat on `ubud_pgf = 0`, so it is not over-read.** The capture happens inside RK4, which
runs before the pressure solver in each iteration, and at iterations 2 and 4 `p_dyn` is still
identically zero at that moment (it reaches 0.117 hPa by the end of iteration 4). This is a
spin-up snapshot, not a claim that the radial pressure gradient is absent — in ATHAD it is the
dominant term. Only the buoyancy/diffusion ratio should be read from the table above.

## Three more instruments, and what they said (2026-08-26)

All print-only or field-only. `brunt_N2`, `tau_above` and `tau_layer` are dumped by all four
ParaView writers (panorama, zonal, longitudinal, radial) and printed by `print_min_max_atm`;
`div(u)` prints at two call sites in the pressure solver.

### `brunt_N2` — the first ABSOLUTE check this tree has ever had

`N^2 = (g/theta) d(theta)/dz`, potential temperature from `T*(p_0/p)^kappa` with
`kappa = R_Air/cp_l`. **The vertical derivative uses `get_layer_height()`, not the core's
`exp_rm`** — deliberately, so the field is physical and can be judged against reality rather
than inheriting the 23.2x metric error `checkRadialMetric` reports.

Every other test in this README compares the model against itself. This one has an external
answer: Earth's troposphere is near 1e-4 s^-2, its stratosphere near 4e-4.

    level   height    median N^2      statically unstable
        0        0    -3.20e-05           54.1 %      superadiabatic surface layer
        6      298     1.544e-04           0.0 %
       12      819     1.542e-04           0.0 %
       24     3316     1.537e-04           7.2 %
       30     6088     1.695e-04           0.0 %
       33     8173     2.867e-04           0.0 %
       36    10927     4.383e-04           0.0 %
       39    14567     5.161e-04           0.0 %

    whole slice: median 1.547e-04,  3.5 % statically unstable

**It passes.** The troposphere sits at 1.54e-4, flat from 300 m to 6 km; the tropopause appears
without being told where it is, N^2 climbing through 2.9e-4 at 8 km to **4.4e-4 at 10.9 km**,
which is the textbook stratospheric value at the textbook height; and the 3.5 % of statically
unstable air is concentrated at the surface, where a superadiabatic layer belongs.

**Read the printed min/max as boundary-layer values**, not as the field: they are ±0.03-0.047
at 0 m every time. The interior is the signal.

### `tau_above`, `tau_layer` — exposure, not new physics

`MultiLayerRadiation` already computed the per-layer optical depth and threw it away after
converting to `epsilon`. It cannot be recovered afterwards, because `epsilon` saturates at
`tau ~ 37`, which is why ATHAD stores both (README items 39, 42).

    max tau_layer = 0.254 at 3316 m       min 0.0099
    max tau_above = 4.40 at the surface   min 0.000 at the lid
    photosphere (tau_above = 1): 181 of 181 columns, median 3692 m, range 2637-4894 m

**No layer here carries `d(tau)` of order 1**, so the emission level is spread over ~4 layers
and the two-stream sweep — first order in `d(tau)` — resolves it. The same instrument in ATHAD
found **one cell carrying `d(tau)` = 55**, and later `tau_above` going 1626 -> 0.497 across a
single layer. That difference is a property of the atmospheres, not of the code: 250 bar of
water vapour puts the opaque-to-transparent transition where no reasonable grid resolves it.
Every column here has its photosphere inside the domain, against ATHAD's arms where **100 % of
columns radiate from the prescribed lid**.

### `div(u)` — and the projection does not achieve its target

**Read the call sites before the numbers.** In the TIME LOOP `PressureSolverAtm::run()` computes
`p_dyn` and **nothing else** — it never touches the velocity. The wind feels the pressure
through the `-dp/dr` term of the NEXT RK4 stage, and `pressure_stride = 4`
(`cAtmosphereModel.cpp:1020`) means even that happens on one iteration in four. The only place
an explicit correction `v <- v - grad(p)` is applied is `project_initial_velocity`, Step 3.

Measured there, in the model's own metric, term for term as the Poisson source builds it:

| `ATM_PROJ_SWEEPS` | div(u) rms | radial term | rms / radial |
|---|---|---|---|
| 1 (default) | 3.114e-03 | 3.633e-03 | **0.857** |
| 10 | 3.521e-03 | 4.090e-03 | **0.861** |
| 100 | 3.843e-03 | 4.393e-03 | **0.875** |

**The projection removes about 14 % of the divergence, and 100x the relaxation does not help.**
This is ATHAD item 72's finding — "converged to a fixed point that is not divergence-free" —
reproduced here with the direct instrument instead of inferred from `Psi`, and it explains why
`ATM_PROJ_SWEEPS` was inert on `Psi(ground)` above: the knob is not failing to reach a good
projection, the projection converges to something that is not divergence-free.

**Consequence for any vertical-velocity question.** The saved velocity field has been through a
full RK4 step plus the polar, orographic and radial filters since it was last projected, so its
divergence measures the filters rather than the solver, and **the vertical wind in the output is
not slaved to the horizontal flow**. A continuity test on saved output — the obvious way to ask
"is this vertical velocity right" — cannot answer the question here. That also accounts for a
3-5x mismatch found between the model's zonal-mean vertical wind and the wind its own
streamfunction implies, without needing the metric to explain it.

## Tier C knobs ported from ATHAD (2026-08-26)

These change physics, so all of them are **default-off / default-1 and bit-identical when
unset**, and each needs its own A/B *here* rather than inheriting ATHAD's default. The first
one already shows why.

### `ATM_PRESS_SWEEPS`, `ATM_PROJ_SWEEPS` — and ATHAD's lever is INERT in this tree

The initial projection calls the solver 200 times; `ATM_PROJ_SWEEPS` sets the relaxation sweeps
*per pass*, and `ATM_PRESS_SWEEPS` does the same for the time loop. They are deliberately
separate: one knob would have made "10 sweeps in the time loop" also mean 2000 relaxations at
startup, so the arms of any comparison would differ in their initial state as well as in the
quantity under test. ATHAD lost an attribution exactly that way.

The meridional streamfunction must vanish at the ground — `u` is zero at the surface and Psi is
zero at the lid, so the column-integrated meridional mass flux is forced to vanish. It does not,
here or in ATHAD. Measured at 4 iterations, 8 threads (RMS over latitude, not max — the max sits
inside one cell and hides changes elsewhere):

| `ATM_PROJ_SWEEPS` | RMS Psi(ground) | vs 1 | projection cost |
|---|---|---|---|
| 1 (default) | 1.5841e11 kg/s | — | 2.6 s |
| 10 | 1.5834e11 | **-0.04 %** | 21.0 s |
| 100 | 1.5830e11 | **-0.07 %** | 223 s |

Each arm wrote to its own output directory; the 100-arm was re-run alone after an earlier
attempt shared one with a concurrent run, and reproduced 1.5830e11 exactly.

**In ATHAD the same knob cuts it 52.5 %.** The knob is connected — the projection cost rises 8x
and 96x — so this is a real null, and the default stays at **1** here. What it means is that
this tree's Psi(ground), **42 % of its own interior maximum**, is not a projection-convergence
problem at all: it is the structural non-closure ATHAD's item 72 attributes to the discrete
divergence and gradient not being adjoint on a collocated stencil, with Rhie-Chow face
reconstruction named as the un-done repair. In ATHAD roughly half the non-closure was
convergence and the rest structural; here it looks like all of it.

### `ATM_GRID_PRESSURE` — ported with two REFITTED constants, and it has nothing to give

Levels placed uniformly in `ln p` on a reference hydrostatic column instead of exponentially in
height. **Default off, unset bit-identical.** Two constants had to be refitted for this tree,
and the first would have been a silent disaster if copied:

| | ATHAD ships | this tree |
|---|---|---|
| `ATM_GRID_PTOP` | 1e-6 | **0.08538** |
| `ATM_GRID_BETA` | 4.33 | **3.988** |

`p_top = 1e-6 p_0` on Earth's column sits at **81.9 km**. Importing ATHAD's default would not
have regridded this model, it would have **extended the shell 5.1x** and made it a different
model while looking like a grid option. 0.08538 is the pressure at this tree's own legacy lid
(16023 m, 86.5 hPa). `beta = 3.988` is then fitted so the bottom layer matches the legacy
38.9 m; at `beta = zeta = 3.715` it comes out 1.23x coarser.

`buildReferenceColumn` also had to be rewritten rather than copied. ATHAD integrates a **dry
adiabat** because its column is one by construction; on Earth that law puts the 16 km lid at
117 K, and the ladder would be built for an atmosphere this model does not have. It integrates
this tree's own initialisation law instead — the 6.5 K/km reference lapse of
`InitValues_Atm.cpp`, isothermal above the mean tropopause.

**THE OUTCOME WAS PREDICTED ANALYTICALLY BEFORE ANY CODE WAS WRITTEN, AND THE PREDICTION HELD.**
For an isothermal column a `ln p` ladder IS a height ladder; the two differ only through the
temperature contrast up the column, and this tree has the mildest in the family. The ladder has
**Lambda = 2.46 e-foldings** to redistribute across the shell against ATHAD's 13.8, because
**shell/H = 2.01** here (ATHAD 5.06, ATHAD_COND 7.74, ATHAD_PERID 15.54 — and PERID is the one
tree where this branch paid).

Measured at 40 iterations, 8 threads, against the legacy grid:

| | legacy | pressure grid | change |
|---|---|---|---|
| closure ratio | 0.4514 | 0.4570 | **+1.2 % WORSE** |
| max abs Psi(ground) | 3.9454e11 | 3.9968e11 | +1.3 % |
| max abs Psi above 2 km | 3.6363e11 | 3.5678e11 | **-1.9 %** (weaker circulation) |
| `residuum_atm` | 22.3615 | 22.4690 | +0.48 % |
| mean T / KE | 254.379 K / 36.160 | 254.338 / 36.707 | -0.04 K / +1.5 % |
| max radial wind | 0.061202 m/s | 0.060951 | -0.4 % |
| `checkRadialMetric` spread | 23.21x | **21.87x** | -5.8 % |
| bottom layer / lid | 38.9 m / 16023 m | matched / 16023 m | by construction |

**About one percent, and the sign is against it**: the streamfunction closes slightly worse and
the interior circulation is slightly weaker. **ATHAD's free side-benefit does not appear either**
— there the ln-p grid cut the metric spread 11.77x -> 2.19x, a 5.4x improvement that item 82
called a third route to item 39's open decision; here 23.21x -> 21.87x, which is nothing.

So the branch is available, correct, and **not recommended for this tree**. That is a result
about geometry rather than about tuning: a shell two scale heights deep has almost no mass
redistribution available to it, and no choice of `beta` changes that — `beta` moves where the
levels sit within the ladder, and the ladder itself is nearly the legacy one.

### `ATM_METRIC_EXACT` — and ATHAD's result does NOT reproduce here

`exp_rm = 1/(rm+1)` is documented as the Jacobian of the radial stretch and is the Jacobian of a
QUADRATIC one, while `init_layer_heights` builds an EXPONENTIAL one — the defect
`checkRadialMetric` reports as a **23.21x** spread above. `ATM_METRIC_EXACT=1` replaces it with
the true `metricShellLength()/J`, `J = zeta*L_atm*exp(zeta*(r-r0))`, at all twelve sites that
computed it. **Default off; unset is bit-identical** (verified: twelve rerouted call sites,
eleven modified diffusion terms and a new Poisson stencil term, and the only difference against
the pre-refactor binary is a timing line).

**A second defect comes with the first, exactly as in ATHAD.** The radial Laplacian on a
stretched grid is `exp_2_rm*(f'' - (J'/J)*f')` and the core computes `f'' * exp_2_rm` and stops,
so the curvature term is missing under BOTH metrics — small under the legacy one
(`J'/J = 1/(rm+1) <= 0.5`), the same order as the retained term under the true one
(`J'/J = zeta = 3.715`). It is added at the eleven diffusion terms and as a first-derivative
off-diagonal in the Poisson operator. `metricCurv()` returns 0 on the legacy branch, so the
missing legacy term is recorded rather than silently fixed.

With the knob on, `checkRadialMetric` reports the core length unit as **16046 m at every level,
spread 1.00x** — the unit-free test passing by construction.

**Measured at 40 iterations, 8 threads, each arm in its own output directory:**

| | legacy | exact | change |
|---|---|---|---|
| RMS Psi(ground) | 1.6414e11 kg/s | 1.6404e11 | **-0.06 %** |
| max abs Psi above 2 km | 3.6363e11 | 3.6360e11 | -0.008 % |
| closure ratio | 0.4514 | 0.4512 | -0.04 % |
| `residuum_atm` | 22.36153 | 22.34504 | -0.07 % |
| mean T / KE | 254.379 K / 36.160 | 254.378 / 36.159 | ~0 |
| **max radial wind** | **0.061202 m/s** | **0.019108 m/s** | **-69 %** |

**ATHAD's item 80 finding does not reproduce in this tree.** There, making the metric exact left
the OLR untouched but drove `div(rho u)/rho` rms from 2.739e-02 to 7.722e-02 and threw `Psi_max`
from 36 km to the ground — 2.8x worse, and the reason its default is off. Here the same repair
is a **null on every integrated quantity**: the residuum and the closure ratio both fall
slightly. Two trees, measured the same way, opposite outcomes — so *"the correct Jacobian makes
the projection worse"* is an ATHAD property and not a family law. This tree has the WORSE metric
(23.2x against 11.8x) and its INTEGRATED diagnostics do not notice the repair at all.

> ### CORRECTION, 2026-08-26, and it changes what the table above means
>
> The commit that landed this section (`5d46fb1`) read the -69 % radial-wind extremum as *"a
> spike being suppressed rather than a change in the circulation"*. **THAT IS WITHDRAWN. It was
> wrong, and the check that caught it was asked for by the reader of the write-up, not by its
> author.**
>
> The two arms were re-run with the full field dumped and the radial wind compared on two
> orthogonal slices (zonal, 41 levels x 181 latitudes; longitudinal, 41 x 361), ratios
> exact/legacy:
>
> | slice | RMS | p50 | p90 | p99 | max |
> |---|---|---|---|---|---|
> | zonal | **0.611** | **0.460** | 0.626 | 0.637 | 0.631 |
> | longitudinal | **0.537** | **0.597** | 0.506 | 0.493 | 0.491 |
>
> **The MEDIAN falls as far as the maximum, on both cuts, and every level between the
> boundaries falls by 0.50-0.69.** That is not a clipped extremum; the vertical-wind field is
> **40-50 % weaker everywhere**.
>
> So `ATM_METRIC_EXACT` is **not a null** — it is a change that the diagnostics used to judge it
> cannot see. `Psi` is built from the MERIDIONAL wind, KE is dominated by the horizontal
> components, and neither looks at the vertical wind, which is precisely the field a RADIAL
> metric governs. Same trap as ATHAD item 81's `Psi_max` false null, and the same lesson as its
> item 74: before believing a field did not move, check that the instrument reads it.
>
> **AND THE ATTRIBUTION QUESTION HAS NO ANSWER, BECAUSE IT PRESUMES A SPLIT THAT DOES NOT
> EXIST.** This block first named two candidates — (a) the exact Jacobian, `exp_rm` being 21.8x
> larger at the surface, and (b) the curvature term `-curv * df/dr` added with it — and called
> for one arm with the curvature forced off to separate them. `ATM_METRIC_NOCURV` was built and
> the arm was run. **Both the framing and the test design were wrong, and the run says so.**
>
> Difference RMS against the legacy arm, as a percentage of the legacy field, iteration 1:
>
> | | zonal | longitudinal |
> |---|---|---|
> | Jacobian only (`nocurv − legacy`) | 92.7 % | 83.1 % |
> | curvature only (`exact − nocurv`) | 72.8 % | 65.3 % |
> | **both together (`exact − legacy`)** | **60.8 %** | **51.8 %** |
>
> **The combined change is SMALLER than either piece alone, on both slices.** The two halves
> partially cancel, so there is no additive split to attribute — that is a statement about the
> arithmetic, not a hedge about the noise.
>
> **A second premise failed too, and it was mine.** The test was justified by "all three arms
> start from an identical state, so step 1 isolates the operator". They do not:
> `project_initial_velocity` uses `exp_rm` in the Poisson operator AND in the gradient
> correction, so **the arms already differ at iteration 0, before any time step** — by 95 % of
> the field, with RMS ratios 0.71 and 0.67. The metric acts through the INITIAL PROJECTION
> first, and the 40-iteration comparison above was never measuring divergence from a shared
> state either.
>
> **What the run does establish, and it is more useful than the attribution would have been:**
> the difference is **50–95 % of the field while the field's own RMS changes only 20–48 %**.
> Fields of comparable size, different SHAPE. `ATM_METRIC_EXACT` does not damp the vertical
> wind; it produces a **different vertical velocity field**, from iteration 0 onward, and the
> RMS halving is a downstream consequence rather than the effect. That is what the strange
> per-level profile was saying — 0.068 at one level and 1.20 at another is a RELOCATED
> structure, not a damped one.
>
> **This is therefore not decidable by more A/B runs.** It is a physics judgement — which field
> is right — and this tree has no instrument that can make it: `Psi` is built from the
> meridional wind, KE from the horizontal components, and the vertical wind is exactly what
> nothing integrates. Porting ATHAD's `div(rho u)/rho` print is the prerequisite for going
> further, not another arm.

**The default stays OFF, and the reason is no longer run length.** It is that the knob produces
a DIFFERENT vertical velocity field from iteration 0 onward, that no integrated diagnostic in
this tree registers it, and that the tree has no instrument able to say which field is right.
Forty iterations being a spin-up is a second reason and now the smaller one — ATHAD's item 54 watched a 4.4 % gap grow to 9.1 % between iterations
20 and 40.

**Note also what is missing to judge it well.** ATHAD reads this question through
`div(rho u)/rho`, printed every iteration; this tree has no such diagnostic, so the closure
above is the Psi(ground) RMS computed from the CSV. Porting that print is the obvious
follow-on if the question is pursued.

### `ATM_BUOY_TREF`, `ATM_BUOY_CONSISTENT` — measured, flipped ON 2026-09-09, REVERTED 2026-09-14

The Boussinesq buoyancy divides its temperature anomaly by `t_0` = 273.15 K, the
**non-dimensionalisation constant**, where the physical reference temperature belongs.
`ATM_BUOY_TREF` divides by `t_ref_level[i]` instead. **This was described here and in CLAUDE.md
as a "~5 % correction", which is its SURFACE value and the wrong shape.** The multiplier is
`t_0/T_ref(i)`, and `t_0` = 273.15 K sits just under this planet's surface temperature, so it
crosses 1 in mid-troposphere: **0.955 at the ground, 1.005 at 3.3 km, 1.097 at 7.4 km, 1.260 at
the lid — a 32 % height-dependent distortion that changes sign at 3.3 km.** Same shape as ATHAD's
5.49x surface / 0.96x top, opposite in sign, because there `t_0` is far below the surface
temperature and here it is just under it.

**MEASURED 2026-09-14, and it is connected and null.** Two pairs off one checkpoint, a restart at
full `buoyancy_ramp` and a from-scratch trajectory: rms `ubud_buoy` **+1.03 %** and **+1.04 %**
(the ratio is ramp-invariant, so the two agree across a 6x difference in ramp), against **+1.25 %**
predicted from the rms-weighted multiplier over the model's own temperature field. Everything else
is identical to the printed digits -- `max|u|` to 6 figures at every checkpoint, all six cell
amplitudes to **1.00000000**, precipitation, pattern r, sigma and both starved bands. The reason is
that the buoyancy is **2.7 % of the pressure gradient by rms**, so a 1 % correction to it moves
`rhs_u` by 0.03 %. **Correct physics, no consequence, default OFF.**

`ATM_BUOY_CONSISTENT` additionally removes the second of item 34's extra `*dt` factors,
`g*dt/u_0 -> g*L_atm/u_0^2`. **That is a factor of 5.0e5 on a body force in this tree**, and it
implies `ATM_BUOY_TREF` by construction (fixing the `dt` without the reference temperature just
rescales an incorrect force), so `_TREF` alone is the middle arm.

**MEASURED, AND THE INSTABILITY THIS FILE PREDICTED DID NOT HAPPEN.** `ubud_buoy` goes
**0.000003 -> 1.208688**, a factor of 400 000, which puts it ninety-fold above `ubud_pgf`. At full
strength for 600 iterations: exit 0, zero NaN. What it buys is BALANCE — the extratropical band
p05 ageostrophic residual **0.996 -> 0.336** — because it is the only one of the three
thermal-wind routes that reaches momentum through the model's own elliptic pressure. It moves
precipitation -0.3 % and every shape metric by less than the parity noise.

**AND IT WAS REVERTED, ON A COMPONENT THE ACCEPTANCE NEVER SCORED.** The flip was judged on
`max w_u`, precipitation, pattern `r` and the residual. `max u-component` — the RADIAL velocity,
the one component a radial body force accelerates — was not among them, and it runs away: rms `u`
on the 87E section goes 0.0073 -> 0.1436 -> 0.5843 m/s over iterations 20/200/600 where the off
branch DECAYS 0.0075 -> 0.0039 -> 0.0015, with point extrema reaching -2.9 m/s. The model's own
meridional streamfunction requires **1.19 mm/s rms and 5.3 mm/s peak**
(`w = -(1/(2*pi*a^2*cos(phi)*rho)) dPsi/dphi`), which the off branch reproduces to ~20 % and the
on branch exceeds by **390x**. It is not a CFL hazard — Courant 0.01 across the 38.9 m bottom
layer — it is simply not a physical vertical velocity. **Default 0 again since 2026-09-14;
`ATM_BUOY_CONSISTENT=1` restores the flipped branch.** Full record in CLAUDE.md.

*The original "why no measurement yet" note is kept here because its reasoning was right and is
reusable*: a 4-iteration A/B of `ATM_BUOY_TREF` showed nothing because `buoyancy_ramp` is **0.013**
at iteration 4 (reaching 1 at `buoyancy_ramp_iters` ~ 300), so the term was suppressed ~100x
during the window measured. The instrument that settled it was the radial momentum budget
`ubud_*`, ported from ATHAD, because it answers the prior question of how large the term is at
all — and the instrument that settled the REVERT was not a budget at all but the model's own
streamfunction, read as a physical requirement on `u`.

## Atmosphere diagnostics and A/B knobs

A few atmosphere-model behaviours can be probed at run time without recompiling. These are
research/debugging aids aimed at the circulation spin-down problem (the trades and the
extratropical jet weakening over a run). All are **off / bit-identical by default** — set the
environment variable before launching the atmosphere to change behaviour.

**The table below is the record of 2026-09 and is no longer complete.** `lib/Knobs.h` is the authority: it
declares every knob with its default and a one-line note, and `docs/knob_inventory.md` lists the 57 that were
retired on 2026-09-30. Rows marked *retired* are no longer switches; the stated behaviour is now permanent.

### Environment A/B knobs

| Env variable | Default | Effect |
|---|---|---|
| `ATM_METRIC_RADIUS` | *retired 2026-09-30: always the Earth radius* | Planetary radius, in km, for the HORIZONTAL metric. Since 2026-07-28 the default is the configured `r_Earth`; `0` restores the old `rad.z ~ 1.5` metric for A/B work. It replaced `ATM_CORIOLIS_SCALE`, which was a multiplier compensating for the same length error: that error factorised as 397.5 (the metric, fixed by this knob) x 40 (`force_nd` dividing by `L_atm` = 400 m instead of the ~16023 m one `rad.z` unit represents, now fixed in RHS_Atm_Turb). With both corrected there is nothing left to sweep |
| `ATM_CONV_ADJ` | `0` (off) | Dry convective adjustment, Manabe-Strickler, ported from ATHAD 2026-08-27. **This tree had none**, so nothing could remove a superadiabatic layer; see the section below. `ATM_CONV_ADJ_LAPSE` scales the critical lapse (`0` = isothermal criterion, `>1` stricter than dry) and `ATM_CONV_ADJ_PASSES` caps the sweeps per column (default 64) |
| `ATM_V_MASSBAL` | *retired 2026-09-30: always on* | Removes the column-mean mass flux from the prescribed initial `v`, so `INT(rho*v*dz) = 0` per column. The prescribed cell is a linear ramp in height and closes in neither volume nor mass; see the streamfunction section. **`0` restores the old unbalanced profile exactly** — every measurement in this file dated before 2026-08-28 was made on that branch |
| `ATM_PROJECT_IN_LOOP` | `0` (off) | `<sweeps>`: a real velocity projection inside the time loop — seed `aux` from `u/v/w`, relax, apply `v <- v - grad(p)`, with `p_dyn` saved/restored. Distinct from the solver's own `run()`, which projects the momentum TENDENCY, not the velocity. Measured a null on `Psi(ground)` at 10 sweeps AND at 200 (-0.013 %) |
| `ATM_ANELASTIC` | *retired 2026-09-30: removed (measured null)* | Solves `div(rho_bar u) = 0` instead of `div(u) = 0`. Null on a full run (-0.006 %) because the time loop never applies the pressure to the velocity; measured **2.0x the volume projection** across the INITIAL projection, where it is applied |
| `ATM_RAD_TOPO` | *default on 2026-09-24, retired 2026-09-30: always on* | Puts the radiation column on `i_topography` instead of level 0. Over topography the sub-surface cells carry a real `p_stat`, so they enter `sum_dp` and dilute every air layer above them. **It was flipped on 2026-08-28 and reverted the same day; the default is OFF and this row said otherwise until 2026-08-31.** The mechanism once claimed for it here — that level 0 collects a large share of the water-vapour optical depth because `BC_Atm` stuffs it with mountain-top humidity — is REFUTED: level 0 holds about 1.3 % of the column vapour path, and on the `=1` branch it is not in the column at all. The real driver is `cwp_cap_col`; see the cloud section below |
| `ATM_RHIE_CHOW` | *retired 2026-09-30: removed (measured null)* | Fourth-difference pressure smoothing in the Poisson source, against the collocated-grid checkerboard. **Measured a null on `Psi(ground)` here (+0.005 %)** — it annihilates smooth fields by construction, so it cannot act on a domain-scale quantity |
| `ATM_CLOUD_TAU_MAX` | *retired 2026-09-30: always 2.0* | Per-layer ceiling on the CLOUD optical depth, scaling `LWP_i` and `IWP_i` together so the LW (`tau_cloud`) and SW (albedo bump) stay balanced. `cwp_cap_col` bounds the COLUMN condensate path and does not bound a LAYER: without this the shipped branch reaches layer emissivity **0.99962** aloft with 1773 cells above 0.9 per latitude slice — the near-blackbody pathology the de-saturation split exists to prevent. Clear-sky OLR is bit-identical across the flip (180.33882 W/m2), cloudy OLR +0.053. `0` disables |
| `ATM_CWP_CAP` | *retired 2026-09-30: the cap is gone* | Column condensate cap in g/m2. It was the single lever on the cloud longwave forcing only while the condensate was 20x too large — it divided the column path by ~79 — and it **inverts the geography**: normalising every column to the same 20 g/m2 divides a column by its own wetness, so the optically thickest cell on the planet came out over the East Antarctic plateau. With the sub-grid cloud scheme on it is no longer needed. `20` restores it |
| `ATM_PSI_PROJ_DUMP` | `0` (off) | Writes the streamfunction either side of `project_initial_velocity`, as iterations `-1` and `-2`. Print/CSV only |
| `ATM_RADIAL_SHAPIRO_STRENGTH` | `1.0` | **Since 2026-09-12 this governs the radial velocity `u` only; the filter on `v` and `w` is off** (it was erasing the meridional cells and the jet, and with it off the atmosphere converges). Originally: scales the strength of the per-iteration radial (vertical) Shapiro filter applied to `u, v, w`. The column-integrated momentum budget identifies these passes as the dominant net sink of extratropical-jet momentum. Values `< 1` ease the filter to test whether that slows the jet spin-down; `0` disables it entirely (**risks** the radial 2Δ checkerboard / near-surface CFL blow-up the filter guards against) |

Example — run the atmosphere with a stronger Coriolis and a gentler radial filter:

```bash
ATM_RADIAL_SHAPIRO_STRENGTH=0.5 ./cli/atm cli/config_atm.xml
```

Each knob is read through the registry in `lib/Knobs.h` (there is no `getenv` call left in the model sources) and applies to the whole run. To add one, add a row there and read it with `knob::on / integer / real / text`; it then appears in the banner by itself.

### Momentum-budget diagnostics

Every `checkpoint` iterations the atmosphere writes zonal-mean momentum budgets that
attribute each per-iteration velocity change to a specific term, so a spin-down can be
pinned to a source (e.g. weakening Coriolis) or a sink (a specific filter / diffusion):

- `v_momentum_budget_<iter>.csv` — **meridional** wind (Hadley/Ferrel branches)
- `w_momentum_budget_<iter>.csv` — **zonal** wind (the trades / Walker component)

Each row is one `(latitude, height)` cell. The columns split the net Δ into the RK4 dynamics
(`dw_dyn`) versus each post-RK4 filter (`dw_polar`, `dw_orog`, `dw_radial`), and further break
the RK4 net into its physical terms (`pgf`, `coriolis`, `adv_vert`, `adv_horiz`, `diffusion`,
`drag_mc`) in m/s per iteration. A one-line tropical trade-layer summary is also echoed to
stdout each time.

### Dry convective adjustment (`ATM_CONV_ADJ`, 2026-08-27)

Until this port the tree had **no dry convective adjustment at all** — no such file, no call
site, only `MoistConvection.h`. Nothing could remove a superadiabatic layer, so one formed and
stayed.

Measured over 100 iterations at 24 threads. At iteration 0 the surface layer is *stable*
(-3.93 K/km, `brunt_N2 < 0` in 0.000 of columns). By iteration 20 the lowest 39 m runs at
**-18.05 K/km, twice the dry adiabat**, with `brunt_N2 < 0` in 59 % of columns at `i = 0` and
`i = 1` and 0 % at `i = 2` — one unstable layer, exactly the surface-to-first-level step. The
time loop makes it: over the run the surface warms +0.76 K while the air above warms +0.15 K,
and nothing mixes them.

With `ATM_CONV_ADJ=1`:

| quantity | off | on |
|---|---|---|
| surface lapse | -19.45 K/km | **-9.76** (dry adiabat -9.8) |
| `brunt_N2` median `i=0` | -2.69e-04 | **-1.0e-07** |
| `brunt_N2` median `i=1` | -4.75e-05 | **+6.09e-05** (frac<0 0.587 -> 0.006) |
| `i=3` and above | | unchanged to four figures |
| enthalpy drift | | **3.07e-16** |
| `Psi(ground)` / `max\|Psi\|` | | -0.02 % / -0.3 % |

**Measured again in isolation** (`ATM_CONV_ADJ=1` alone, `ATM_V_MASSBAL` off, against the
all-defaults reference), because the table above was measured on top of the mass balance and its
effect on `Psi` was therefore confounded with a field that repair had already changed by 71 %:

| quantity | reference | conv-adj alone |
|---|---|---|
| `brunt_N2` median `i=0` | -2.6811e-04 | **-1.0e-07** |
| `brunt_N2` median `i=1` | -4.706e-05 | **+6.091e-05** |
| `brunt_N2` frac<0 `i=1` | 0.58726 | **0.00554** |
| lapse 0-1 | -19.362 K/km | **-9.758** |
| `Psi(ground)` rms | 1.6657e+11 | 1.6634e+11 (**-0.139 %**) |
| `max\|Psi\|` | 4.1568e+11 | 4.1532e+11 (-0.087 %) |

**The thermal result is identical to the on-top-of-massbal arm** — `brunt_N2` at `i=0` lands on
-1e-07 in both, the lapse on -9.758 against -9.76, `frac<0` at `i=1` on 0.0055 in both — and the
scheme statistics differ by two columns and seven layers out of ninety-six thousand. So the
adjustment's effect does not depend on the initial mass balance.

**The two repairs are orthogonal, and the obvious worry does not materialise.** On the
uncorrected profile the bottom layers start ~10 K/km more unstable, so mixing them changes
density more and might have been expected to move `Psi`; it moves it **-0.139 %**, seven times
the -0.02 % measured on the corrected field and still negligible. `Psi_max` stays at 15N, z = 0 m
at all five printouts either way — the convective adjustment does nothing about the ground
non-closure, which is `ATM_V_MASSBAL`'s job.

67.3 % of columns adjust, worst column 2 sweeps of an allowed 64. It runs **before**
`densities()`, which is where `brunt_N2` is formed — otherwise the instrument reports the profile
the adjustment was about to remove.

**Two numbers here must be read by magnitude, not by count.** `frac<0` at `i = 0` stays 0.590
while the value falls to -1e-07: that is the scheme's tolerance on a layer now neutral by
construction, so the fraction counts round-off there. And max/min temperature are *bit-identical*
between the arms while the median surface profile moves 0.3 K — the extremum is a false null.

The port kept ATHAD's per-layer critical drop from `get_layer_height()` and its cumulative-sum
segment adiabat, because the family's shared `planet/ConvectiveAdjustment.h` computes
`dz_m = L_atm*1e3/(im-1)`, a layer thickness only on a **uniform** grid. Two things were adapted:
the column starts at `i_topography` rather than level 0 (ATHAD has no terrain), and `cp` is the
constant `cp_l` rather than a mixture value (this tree has no `MixtureAtm`).

### Meridional streamfunction as a field

`Psi` — the meridional mass streamfunction [kg/s] — is published as a 3D field as well as a
printed extremum. `write_meridional_streamfunction()` already formed `psi[i][j]` and threw it
away except for a CSV and the `Psi_max` line; it now fills `Psi`, which appears in
`print_min_max_atm` and in the radial/zonal/longal ParaView dumps as `PsiMerid`. It is a zonal
mean, so it is replicated across `k`.

**`Psi` does not close at the ground, and most of it is the prescribed initial profile.**
`Psi(lid)` is `0.0000e+00` exactly at every iteration while `Psi(ground)` rms is 1.55e+11 kg/s —
about 40 % of the Hadley cell's own strength — and `u` is pinned to zero at BOTH walls
(`BC_Atm.h:679`, `:697`, verified in the field, `max|u| = 0.000000e+00`). With no flux through
either wall, `div(rho v) = 0` would force `Psi(ground) = 0`. It is not a boundary cell: rms`|Psi|`
decays smoothly through the whole depth. 93.8 % of it is present at iteration 1, and
`project_initial_velocity` changes it by **-0.014 %**, so the projection does not remove it.

The cause is `VelocityInitializer::init_v_or_w`, which builds `v` as a **linear ramp in height**
between two hand-set endpoints. Nothing constrains `INT(rho*v*dz) = 0`, or even `INT(v*dz) = 0`:
at 15N the column runs +3.67 m/s at the ground against -0.54 m/s at 7.4 km, and `INT(v*dz)` is
+9151 m^2/s, so it fails in volume as well as mass. `ATM_V_MASSBAL=1` subtracts the
density-weighted column mean, which zeroes the column mass flux while shifting the profile by a
single constant, leaving the shear — and hence the overturning — untouched. **-94.8 % at
initialisation, -71.2 % at iteration 100**, with `max|Psi|` 4.16e+11 -> 1.61e+11. It is **not a
cure**: the residual rises monotonically and no limit is claimed.

The reason for publishing it is ATHAD's README item 68: there `Psi_max` was reporting the
**spurious surface mass flux** rather than the circulation, which a scalar cannot show and a
field can. **The fill now runs BEFORE `print_min_max_atm`** — the other order left the reported
`Psi` min/max one checkpoint stale and zero on the first, the same defect ATHAD's item 42
records. The CSV and the vtk were always correct; only the printed extrema were behind.

### Pressure-field diagnostics

`reportDivergence()` prints, at both the initial projection and each pressure solve: the
divergence the projection is meant to remove, a **checkerboard index** on `p_dyn`
(rms(`p` - mean of the 6 neighbours)/rms(`p`); 0 smooth, 2 pure Nyquist), the **Nyquist share of
the anomaly along each axis** with absolutes beside every ratio, and the **Poisson operator
weights** `c_r`/`c_the`/`c_phi`.

Read the per-axis absolutes, not the global index. The global index divides by rms(`p_dyn`) and
so cannot be compared between trees, between arms, **or between iterations of the same run** —
in ATHAD the same field read 0.0003 globally and 0.961 on the zonal axis, and here the index
falls 0.63 -> 0.0384 over 100 iterations purely because its denominator grows 24x, while the
absolute grid-scale amplitude *rises* 2.99e-06 -> 4.45e-06. A falling index is not a decaying
mode.

Neither instrument isolates the Nyquist mode from smooth curvature — both are second differences
— so a growing smooth field contaminates both. Of the two, the per-axis *share* is the most
trustworthy.

### ParaView field dumps

The atmosphere's ParaView writers (`atmosphere/Paraview_Atm.cpp`) expose many optional fields
as commented-out `dump_*` lines — force components (`BuoyancyForce`, `CoriolisForce`,
`CentrifugalForce`, `PresGradForce`), `CO2-Concentration`, latent/sensible/radiative heat, and
more. Uncomment the ones you need for a given investigation and rebuild. The pole-singular
`paraview_sphere_vts` output can be skipped in favour of the `panorama` `.vts` (whose
derivatives are well-behaved away from the poles).

## 2026-08-28: the projection arms closed out, and the surface boundary condition

### `ATM_PROJECT_IN_LOOP` at 200 sweeps — still a null, and now the null means something

`f88d319` recorded the knob as implemented-but-untested and discounted its 10-sweep null on the
grounds that the projection was under-resourced: `project_initial_velocity` runs 200 relaxation
passes and the in-loop call had been given 10, with red-black Jacobi converging the largest
scales slowest — error decaying like `(1 - c/N^2)` per sweep, and `Psi(ground)` exactly such a
domain-scale mode. It has now had 200. Iteration 100, 24 threads, `nm = 100`:

| sweeps | `Psi(ground)` rms | vs off | `div(u)` at solve 25 | wall |
|---|---|---|---|---|
| off | 1.66571090e+11 | — | 1.766e-03 | 527 s |
| 10 | 1.66569245e+11 | -0.0011 % | 1.764e-03 | 556 s |
| 10 + anelastic | 1.66561990e+11 | -0.0055 % | — | 552 s |
| **200** | **1.66549029e+11** | **-0.0132 %** | **1.761e-03** | **1017 s** |

**Twenty times the sweeps bought 2.5x the `div(u)` reduction** (-0.28 % against -0.11 %) and left
`Psi(ground)` where it was. The cost estimate in the first write-up was wrong too: "~20x the
solver cost per iteration" is true per solve, but the solve is about a fifth of the runtime —
**1.93x wall clock, 17 minutes**. The arm was deferred as expensive and was not.

**What it does not settle, and the gap is one print.** `div(u)` is only ever reported AT THE
PRESSURE SOLVE, never immediately after `project_velocity_in_loop`. "The projection zeroes
`div(u)` and one time step puts all of it back" and "the projection never reduces `div(u)`" have
the identical signature in that table, and they are different defects.

### `Psi(lid) = 0` is the integration constant, and `im` cannot close `Psi(ground)`

`MinMax_Atm.cpp:232` integrates DOWNWARD from the lid with `psi[im-1] = 0` by construction, so
the `Psi(lid)` column of the streamfunction table above is arithmetic and is identical in every
arm ever run. The earlier framing, "the lid closes exactly and the ground does not", gave it
weight it never had. **All the content is in `Psi(ground)`** — which is therefore identically the
whole-column integral `2*pi*a*cos(phi)*INT(rho*vbar dz)`, not a value AT `i = 0` but a TOTAL
reported at `i = 0`.

That reading rules out two tempting non-cures:

1. **Reshaping the initial `v(z)` to push the offset up the column cannot work.** A definite
   integral is invariant to any vertical redistribution preserving `INT(rho*v dz)`: the profile
   can be reshaped until `Psi` is near-zero through most of the depth and the ground value will
   not move by one digit. Re-integrating upward from the ground is the cosmetic version — it
   relabels which end carries the constant and destroys the instrument.
2. **More vertical levels cannot close it, because the defect is in the INTEGRAND.** Measured by
   re-integrating the written field with a cubic spline on the SAME 41 levels (nodal `rvbar`
   recovered from the `psi` differences; that back-out is marginally stable, so the lid anchor
   was swept over its plausible range and the three anchors agree to three decimals):

   | field | trapezoid (model) | cubic spline | change |
   |---|---|---|---|
   | shipped, iter 20 | 1.622498e+11 | 1.619763e+11 | **-0.169 %** |
   | shipped, iter 100 | 1.665711e+11 | 1.663176e+11 | **-0.152 %** |
   | `ATM_PROJECT_IN_LOOP=200`, iter 100 | 1.665490e+11 | 1.662955e+11 | -0.152 % |
   | `ATM_V_MASSBAL=1`, iter 100 | 4.793468e+10 | 4.777011e+10 | -0.343 % |

   Quadrature is ~0.15 % of a 40 % non-closure, and in absolute terms ~1.6e8-2.5e8 kg/s in every
   arm — so even the residual `ATM_V_MASSBAL` leaves is **200x larger than the discretisation
   error**. The source says the same without running anything: `VelocityInitializer.h:55` sets
   the 15N Hadley column with `init_v_or_w(m.v, 75, -3.0, 4.0)`, tropopause **-3.0** and surface
   **+4.0**, and for the linear ramp the continuous integral is `H*(v_s+v_t)/2 ∝ +1.0`, nonzero
   before any grid exists.

   *Caveat kept rather than argued away*: this tree's stretch is the family's worst (`zeta`
   3.715, spread 23.21x, 38.9 m bottom layer), so a real trapezoid error could have hidden near
   the surface. The spline measurement is what bounds it at 0.15 %; it is a bound, not an
   argument.

### `ATM_V_MASSBAL` is the default since 2026-08-28

No other lever in this tree touches `Psi(ground)`: `ATM_PROJ_SWEEPS` is inert here, `ATM_RHIE_CHOW`
is structurally incapable of it, `ATM_ANELASTIC` cannot reach the velocity in the loop, and
`ATM_PROJECT_IN_LOOP` is a null at 10 and at 200 sweeps. The column mass balance removes 94.8 % at
initialisation and 71.2 % at iteration 100. Verified both directions at iteration 100, `nm = 100`,
24 threads:

| branch | `Psi(ground)` | `max\|Psi\|` | matches |
|---|---|---|---|
| `ATM_V_MASSBAL=0` | 1.6657e+11 | 4.1568e+11 | the recorded old default |
| default (unset) | 4.7935e+10 | 1.6078e+11 | the recorded `=1` arm |

**And the global maximum of `Psi` moves off the ground**, which is ATHAD item 68's signature:

| | max signed `Psi` | min signed `Psi` | global `max\|Psi\|` |
|---|---|---|---|
| massbal OFF | +4.1568e+11 @ 15N, **0 m** | -3.5102e+11 @ 45S, 1729 m | 4.1568e+11 @ 15N, **0 m** |
| massbal ON | +1.4689e+11 @ 15N, 0 m | -1.6078e+11 @ 45S, 3316 m | **1.6078e+11 @ 45S, 3316 m** |

On the old default the largest value in the streamfunction WAS the ground defect; on the new one
the real circulation exceeds it. **Every other knob measurement in this file dated before
2026-08-28 was made against the unbalanced initial state**, so those comparisons now differ in
their initial state as well as in the quantity under test — the trap this project already records
ATHAD losing an attribution to. `ATM_V_MASSBAL=0` restores the old branch exactly.

### `brunt_N2 < 0` at `i = 0` is the OCEAN MASK, and `t` has no radial boundary condition there

Measured on the level-0 radial slice at iteration 100:

| | cells | `P(N2 < 0)` | median `N2` |
|---|---|---|---|
| ocean | 43 602 (66.73 %) | **0.9998** | **-3.70e-04** |
| land | 21 739 (33.27 %) | **0.0049** | **+2.11e-04** |

43 593 of the 43 700 unstable cells are ocean and 107 are land. **The "59 % of columns" recorded
for `ATM_CONV_ADJ` was always the ocean fraction.**

Four facts, and the last is the defect:

1. **Level 0 is not prognostic** — `RungeKutta_Atm_Turb.cpp:111` is `for(int i = 1; i < im-1;)`.
2. **`t` has NO radial BC at `i = 0`.** `bcRadius` carries three pattern lists — `both_cubic`,
   `vn_bot_cubic_top`, `cubic_bot_vn_top` — and `t` is in **none** of them, while `p_stat`,
   `r_humid`, `cloud`, `ice` and `tke` all get one. `t` has explicit special handling at the LID
   (`pin_t_top`) and nothing at the bottom.
3. **The mechanism meant to cover that is a self-assignment over ocean.** `BC_Atm.h:433`,
   documented as "copy surface-level (`i_mount`) values down to the i=0 reference layer … so
   surface fluxes see the correct surface state", is `t.x[0] = t.x[i_topography]`. Over land
   `i_topography > 0` and it does real work — which is exactly why land is stable. Over ocean
   `i_topography == 0` (`FileIO_Atm.cpp:488`) and it reads `t.x[0] = t.x[0]`.
4. **So level 0's only coupling to the air above is a Shapiro smoother**, `damp_wiggles(t,…)` at
   `cAtmosphereModel.cpp:1113`. Level 0 drifts **+0.786 K** over 100 iterations against +0.15 K
   above it.

**The stencil explains why it is ONE layer.** `N2` at `i = 0` is one-sided on `theta[0],
theta[1]`; at `i = 1` centred on `theta[0], theta[2]`; at `i = 2` centred on `theta[1],
theta[3]` — the first stencil that does not see level 0. The 59/59/0 pattern is one bad value
read by two stencils, not two unstable layers.

**The model has not decided whether ocean level 0 is the ocean or the air.** If it is a
prescribed SST skin then `N2 < 0` there is physically correct and the repair is to credit the
bulk flux to level 1; if it is the lowest air level it needs RK4 and a flux BC. It is currently
neither. **This reframes `ATM_CONV_ADJ`**: its -19.45 -> -9.76 K/km is a palliative mixing away a
boundary-condition gap, not a missing convection scheme.

**And `Q_Sensible` is NOT the surface flux** — an earlier note ran two quantities together. The
array at `RHS_Atm_Turb.cpp:513` is `coeff_S*lap(T)`, the CONDUCTIVE flux divergence at every
interior cell; crediting it anywhere would double-count the thermal diffusion `diffusion_t_re`
already applies. The surface bulk flux is the separate `c_H*(T_s - T_air1)` with
`c_H = 15 W/m2/K` at `MultiLayerRadiation.h:425`. Both are real defects; only the second bears on
the instability, and MLR's copy is refreshed only every 20 iterations. **An earlier version of
this section said MLR never runs inside the loop, citing "calls at `cAtmosphereModel.cpp:713-889`,
loop at 985". That was wrong**: 711-892 are LAMBDA DEFINITIONS and the call sites are at 1463-1471,
inside the loop, with the active `radiation_mode` 5 invoking `cloud_radiation_diag()` — and hence
MLR — every `teq_refresh_stride` = 20 iterations.

### `ATM_T0_ATTRIB` — who actually writes ocean level 0 (2026-08-29)

The four facts above are read off the source. Which stage WRITES the layer each iteration is not,
and this file had answered it from the control flow. `ATM_T0_ATTRIB=1` (default off, read-only —
it snapshots levels 0 and 1, differences them after each of the twelve stages that can write `t`,
and never writes a field) answers it by measurement, in the idiom of ATURAN's `TATTRIB`.
Cos-lat-weighted means in kelvin, cumulative, ocean and land separately; `nm = 100`, 24 threads,
the default arm:

| stage | ocean i=0 | ocean i=1 | land i=0 | land i=1 |
|---|---|---|---|---|
| `BC_Atm` | -0.0014 | -0.0940 | -30.8878 | +126.5407 |
| `RungeKutta` | **0.0000** | **-16.7068** | 0.0000 | -206.2882 |
| `teq_relaxation` | **+0.8605** | **+16.9771** | +31.5685 | +78.5385 |
| every other stage | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| **NET** | **+0.8591** | **+0.1763** | +0.6807 | -1.2090 |

`unattributed` is 0.0000, so the hooks account for the whole field.

**`apply_teq_relaxation` is the only writer of ocean level 0.** It runs every iteration in
`radiation_mode` 5, loops from `i = 0`, and relaxes at `omega_teq` = 0.20 per iteration — an
e-folding of ~4.5 iterations. Level 0 is not unconstrained; it is relaxed harder than anything
else in the model. `BC_Atm`'s -0.0014 K per 100 iterations is the self-assignment measured, and
`RungeKutta`'s exact 0.0000 is the `i = 1 .. im-2` loop measured.

**It is not a drift.** Ocean i=0 NET by checkpoint is 0.8153 / 0.8604 / 0.8588 / 0.8590 / 0.8591
at iterations 20 / 40 / 60 / 80 / 100 — arrived by 40, flat to four decimals after. The recorded
"+0.786 K over 100 iterations" is a one-time approach to a target that the CO2 perturbation put
~0.86 K above the initial field (`[co2-perturb DIAG]`: surface `t_eq` shift +1.075 K at build,
1.169-1.179 thereafter). Ocean i=1 is the level that genuinely drifts, at +0.0037 K per 20
iterations.

**The superadiabatic layer is `t_eq` relaxed onto a level the dynamics cannot reach.** Level 0
has no RK4 term, so it sits exactly on its target; level 1 has a -16.71 K cumulative dynamics
term that the +16.98 K relaxation fights, so it settles below its own. The step is the amount by
which the dynamics hold level 1 off a target level 0 is free to reach. A Dirichlet pin at level 0
would therefore not remove it — the relaxation already achieves that pin.

Two corrections fall out. `damp_wiggles(t)` **does not run in these runs at all**: it sits behind
`moist_phys_active` and `moist_phys_start_iter` is 300 against `nm` = 100, so every `brunt_N2` and
`ATM_CONV_ADJ` figure recorded here comes from a dry run in which that smoother never fired. And
the mechanism above was written from where routines are called rather than from what they do —
the third time in this tree. One build and two runs settled it.

### The run is twenty seconds long, and that is what `ATM_SFC_FLUX` measures (2026-08-29)

`ATM_SFC_FLUX=15` at `nm = 100`, 24 threads, against the arm above: ocean i=1 `RungeKutta`
-16.7068 -> -16.6464 (+0.36 %), `teq_relaxation` 16.9771 -> 16.9209, NET 0.1763 -> 0.1808 —
**+0.0045 K on a 0.68 K step**, with the relaxation absorbing 93 % of what the flux adds in the
same iteration. Ocean i=0 is unmoved.

The model now prints its own timescales at every run (`[TIMESCALES]`; ATHAD's item 47 names the
missing physical duration as an open risk and this tree had inherited the gap):

| | value |
|---|---|
| advective unit `metricShellLength()/u_0` | 16024 m / 8 m/s = **2002.9 s** |
| one iteration, `dt_visc` = 1e-4 | **0.2003 s** |
| `nm = 100` | **20.03 s of physical time** |
| `nm = 400` (shipped default) | 80 s |
| `omega_teq` = 0.20 **per iteration** | e-folding **1.001 s** |
| `ATM_SFC_FLUX` c_H = 15 W/m2/K | **3293 s (0.92 h)** |

`omega_teq` carries no `dt` and therefore no timescale: every physical term in `rhs_t` is
multiplied by `dt` and scales with the step, the relaxation is a fixed fraction per iteration and
does not. At 0.20 it is a 1-second process competing with a 3293-second surface flux — 3290x
faster, by construction rather than by tuning. The run reaches `1 - exp(-20.03/3293)` = **0.605 %**
of the skin-air difference and the measured NET change is 0.0045/0.70 = **0.64 %**; agreement to
6 % is what says the knob is correctly implemented and correctly scaled, and simply has no time
to act.

So the level-0 boundary condition and the missing surface flux are one defect, and neither is
reachable by a surface knob at this `nm` — nor at a larger one, since an hour of physical time is
17 973 iterations and a day is 431 000, at ~20 s of wall clock each. The lever is `dt`, or the
relaxation, not the iteration count.

This also explains `radiation_mode` 5's own design: the comment at `cAtmosphereModel.cpp:733`
records that the in-RHS Held-Suarez term at its physical strength (`k_a` = 1/4 day) "enters as
~1e-8/iter, never imposes `t_eq`", which is this same arithmetic, so it was replaced by a
per-iteration numerical fraction to make the CO2 signal persist. The relaxation is a workaround
for the run being twenty seconds long, and it now dominates every surface diagnostic in the tree.
Read `ATM_CONV_ADJ`'s -19.45 -> -9.76 K/km in that light: a convective adjustment mixes to neutral
instantaneously, with no `dt`, which is why it is the only surface treatment that has ever moved
this layer.

`ATM_SFC_FLUX=<c_H>` (default `0` = off, bit-identical; `15` matches MLR) forms that flux in the
loop from the live `t`, as a rate `k_S = c_H/(rho*cp*dz)` non-dimensionalised in advective time
`k_S*L_atm/u_0` exactly like the Held-Suarez relaxation, applied at the first air level
`i_topography+1`. The surface is treated as a fixed reservoir — the prescribed-SST convention,
stated rather than hidden; crediting the surface back requires level 0 to be prognostic, which is
the larger question this defect raises.

## 2026-08-29: the radiation solver, and the shortwave that was hiding behind it

### `ATM_RAD_EQUIL` — the layer balance, solved exactly

`rad_selftest` calls `MultiLayerRadiation` once and reports what comes back, which answers "does
it run", not "what is its equilibrium". `test/rad_iterate` applies it repeatedly to its own output
and compares against references built from the scheme's own numbers. Three results.

**It has no fixed point.** On a US-standard column the shipped path diverges — surface
288.15 -> 280.76 -> 268.31 -> 243.81 -> 193.67 -> NaN in five passes, with the lapse inverting by
pass 3. So the 3.97 K/km everything was tuned against is one step of a divergent map.

**Its output does not satisfy the balance it is written to solve.** For an air layer,
absorbed = emitted is `eps_i*(U_i + D_i) = 2*eps_i*B_i`, i.e. `B_i = (U_i + D_i)/2` with `eps`
cancelling — no optical-depth assumption and nothing external. Sweeping U and D from the scheme's
own epsilon and own output, the residual runs +3.76 W/m2 at the lid, **-79.97 at 1.4 km**, -28.06
at 82 m: too warm against its own balance at every level below 10 km. Which is why iterating
diverges — the balance wants it colder and each pass overshoots.

**Solved to convergence it is wrong by 25-44 K at every level.** A 200 000-sweep Jacobi solve of
the same balance, validated by a TOA closure of +0.000 W/m2 that is enforced nowhere:

| z [m] | 16023 | 9923 | 6088 | 2163 | 819 | 82 | 0 |
|---|---|---|---|---|---|---|---|
| scheme | 219.52 | 241.41 | 260.04 | 280.05 | 284.64 | 277.40 | 280.76 |
| **correct** | **193.91** | **207.03** | **218.47** | **235.72** | **244.22** | **250.48** | **269.85** |

The correct answer aloft is 16.6 K COLDER than US-standard at 9.9 km, not warmer — which is what
radiative equilibrium should be, convection warming the upper troposphere relative to it. And the
correct lower troposphere is **15.8 K/km over the bottom 2 km**, hugely superadiabatic. So this
tree's structural reading — "Earth's radiative equilibrium is strongly unstable near the ground
(~15 K/km), which is what triggers convection; this scheme's is 3.97 K/km, far too stable" — had
the physics right and the attribution wrong. **It is the solver, and `ATM_CONV_ADJ`'s null was
measured on a profile the solver flattened.**

**The replacement is exact and cheaper than what it replaces.** `U[i]` crosses the interface BELOW
layer i and `D[i]` the one ABOVE, so `U[i] - D[i]` is not a net flux at one level; the net at
layer i's upper interface is `U[i+1] - D[i]`, and radiative equilibrium holds THAT constant at F.
Eliminating B and D from the transfer step gives one downward sweep:

```
U[i+1] = U[i] - eps_i*F/(2 - eps_i)
B_i    = U[i] - F/2 - eps_i*F/(2*(2 - eps_i))
```

from `U` above the lid = F = absorbed shortwave, with `B` at the ground = `U[i_mount+1]` because a
blackbody surface does not attenuate its own emission. The `eps/(2 - eps)` rather than `eps/2` is
the layer's opacity to its own emission; assuming `eps/2` costs 2.23 K, which is how it was
caught. **Verified against the Jacobi fixed point at max |dT| = 0.000000 K.** O(im) and
non-iterative against the shipped O(im^2) `CC` construction. On this branch the separate surface
energy balance and the de-kink smoother are skipped: the surface is solved by the same physics as
every other level, so more optical depth gives a warmer ground by construction rather than through
a bolted-on Newton step, and the smoother existed to hide the discontinuity that override created.

### `ATM_SW_INSOL` — the shortwave was the wrong SHAPE

`rad_equator_short` = 163.3 and `rad_pole_short` = 100.0 give a cos-lat global mean of **151.3
W/m2 against Earth's 340.3**. It went unnoticed because the solver's warm bias compensated and
nothing was energy-closed: the shipped scheme emits 255 W/m2 while absorbing 150, a **105 W/m2 TOA
imbalance no diagnostic in the tree reports.**

And `parabola(x) = x^2 - 2x` on `j/j_half` is a quadratic in LATITUDE, while the annual-mean
insolation is exactly a quadratic in SIN(latitude): `S(phi) = (S0/4)*(1 - 0.477*P2(sin phi))`,
the 0.477 being the obliquity's second Legendre coefficient — solar geometry, not a fit.

| | equator | pole | global mean | rms vs true |
|---|---|---|---|---|
| true annual-mean | 421.4 | 178.0 | **340.3** | — |
| shipped 163.3 / 100.0 | 163.3 | 100.0 | **151.3** | 198.3 |
| true endpoints in the parabola | 416 | 173 | 370.0 | 39.7 |
| best-fit parabola | 404.9 | **63.6** | 340.3 | 16.7 |

The two constants cannot both be right in the parabolic form: the true endpoints overshoot the
integral by 8.7 %, and a least-squares parabola gets the integral right only by driving the pole
to 63.6 W/m2 against a true 178. In the correct form there are no free constants at all, only
`S0`. `ATM_SW_INSOL=<S0>` (default 0 = off, bit-identical; 1361 = Earth) uses it;
`rad_equator_short` / `rad_pole_short` are ignored on that branch.

### The two are a PAIR, and a half-repair is the worst of the four arms

| arm | pass 1 | fixed point | lapse 0-9.9 km | TOA closure |
|---|---|---|---|---|
| shipped | 280.76 | **NaN by pass 6** | 3.965 | never closes |
| `ATM_SW_INSOL` only | 297.08 | **140.92, still falling** | 5.490 | — |
| `ATM_RAD_EQUIL` only | 269.85 | 219.12 — snowball | 6.331 | +0.000 |
| **BOTH** | **342.02** | **342.02, stationary from pass 2** | **8.024** | **+0.000** |

Fixing the shortwave alone diverges to 140.92 K with an INVERTED -11.7 K/km lapse — worse than
shipping neither. Together they converge in one pass, are exactly stationary after it, close the
top of atmosphere to +0.000 W/m2 with closure enforced nowhere, and give **19.998 K/km over the
bottom 2 km**: clear-sky Manabe-Strickler radiative equilibrium, which is what a convective
adjustment is supposed to find and mix. A solver biased warm and a shortwave 2.25x too weak have
been cancelling — the family's `mue_ch4` pattern (ATNEPT item 2) a third time.
`MultiLayerRadiation::warnIfHalfRepaired()` prints a loud warning when exactly one is set.

**Both default OFF and both bit-identical off-branch** (`rad_selftest` reproduces 280.76 / 241.41
/ 255.0). **Still open and not chased**: the scheme has no atmospheric shortwave absorption and no
Rayleigh scattering, so with `albedo_equator` = 0.1 it absorbs 387.7 W/m2 at the equator against
Earth's ~316 — the albedo constants are a SURFACE albedo doing a PLANETARY albedo's job. Read
342.02 K as "the scheme's clear-sky RE, correctly solved", not as a claim about Earth.

## 2026-08-31: the cloud and ice chain, and the accepted configuration

The shipped model matched NASA's precipitation (1046 mm/a against 978) from a condensate **20x
too large in 98.9 % of columns**, held up by a `cwp_cap_col` dividing the column path by 79.
Eleven defaults now replace that with a physically sized cloud field. **They move together
because every one is wrong alone** — four separate cancelling-error pairs turned up on the way,
and an incremental flip regresses at each step.

### What changed

| knob | was | now | why |
|---|---|---|---|
| `ATM_RH_PROFILE` | 0 | **1** | The shipped column sits at RH 0.9375 from the surface to the lid. Manabe-Wetherald replaces it |
| `ATM_RH_CRIT` | 0.8 | **0.30** | `H_crit` 0.80-0.98 is only ever exceeded by a saturated column |
| `ATM_CLOUD_FRAC` | 0 | **1** | Uniform-PDF (Smith/Sundqvist) sub-grid closure. Real cloud forms from sub-grid variability; the shipped scheme diagnoses it from the GRID-MEAN supersaturation |
| `ATM_CWP_CAP` | 20.0 | **disabled** | Was compensating for the over-large condensate, and inverts the radiation's geography |
| `ATM_CLOUD_RAD_FRAC` | 0 | **1** | The radiation must weight by `f` rather than treat every column as overcast |
| `ATM_QC_CRIT` | 0.5 | **0.05 g/kg** | The autoconversion threshold was fitted against the 20x condensate and applied to the GRID MEAN |
| `ATM_ICE_COLD` | 0 | **1** | `t_00` = -37 C is where supercooled LIQUID stops existing; the tree used it to delete ICE too, in five places, one of which also deleted the vapour |
| `ATM_T_FLOOR` | 236.15 | **216.65 K** | The initial temperature was clamped at `t_00` — the same constant — so the atmosphere was never cold enough for cirrus and would have deleted it if it were |
| `ATM_RH_MIN` | 0 | **0.65** | Manabe-Wetherald is linear in sigma and drives RH to ZERO at p -> 0: 0.16 at 10.9 km against an observed 0.4-0.7 over ice |
| `ATM_RH_MIN_LAT` | 0 | **1** | A uniform floor makes uniform cirrus. The tropical value is the knob; subtropics and storm track follow at the observed ratios 1 : 0.45 : 0.70 |
| `ATM_RH_MIN_PTOP` | 0 | **475 hPa** | Unconfined, a 0.65 floor binds from 800 hPa up — through the liquid deck it was never meant to touch |

**Setting each variable back to the value in the "was" column restores the old branch.** Both
directions are verified at 24 threads: a clean environment reproduces the arm the configuration
was chosen from (OLR clear 263.404 against 263.396, cloudy 233.228 against 233.227, temperature
extremes bit-identical), and the full revert reproduces the shipped branch (precip 1048.56
against 1048.54, OLR 273.08818164 against 273.08818780, precipitable water 49.64 both, min T
-37.151524 against -37.151522). The residuals are this tree's documented fixed-thread-count
non-determinism.

### What it produces

| | shipped | accepted | Earth |
|---|---|---|---|
| **Precipitation** | 1046 mm/a | **992-997** | **978 (NASA)** |
| column condensate path | 1583 g/m2 | **103 + 20 = 123** | 50-80 liquid, 20-30 ice |
| ice water path | 119 | **20.1** | **20-30** |
| liquid water path | 1122 | **103** | **50-80** |
| cloud LW forcing | 25.4 | 30.2 | ~25 |
| OLR clear-sky | 273.1 | **263.4** | **~265** |
| OLR all-sky | 247.7 | **233.2** | **~240** |
| precipitable water | 49.6 mm | **30.3** | ~25 |
| coldest cell | -37.15 C | **-56.5** | ~-56 (US standard) |
| high cloud, 15-35 deg | — | **18.2 %** | ~15 % |
| high cloud, 35-65 deg | — | **45.7 %** | ~35 % |

### What it does NOT claim

- **It is measured at `nm` = 100, which is 20 SECONDS of physical time** (`[TIMESCALES]` prints
  this at every run). That is the initial field plus a short transient, not a spun-up climate.
- **The tropics are 100 % cirrus-covered against Earth's ~40 %**, and that comes WITH the
  configuration rather than being left to tune: `ATM_RH_MIN_LAT` is a ZONALLY UNIFORM floor and
  cannot make longitudinally patchy cirrus. Its Gaussians also know nothing about where this
  model's ITCZ actually is, so the cover agreement in the subtropics and storm track is
  **assumed, not predicted**.
- Every remaining bias has the same sign and about the same size — LWP +29 %, LW forcing +21 %,
  precipitable water +21 %, all-sky OLR -3 % — which is **one** excess of low liquid cloud and
  vapour, not four independent errors, and it traces to that tropical cover.

The one number that was predicted before it was measured: interpolating the `ATM_RH_MIN_PTOP`
sweep put NASA's 978 mm/a at 475 hPa with LWP ~104 and IWP ~20, and the arm returned 992.2,
103.0 and 20.09.

### Two further knobs from the same work, both default off

| Env variable | Default | Effect |
|---|---|---|
| `ATM_RH_CRIT_ICE` | `0` (disabled) | A SEPARATE critical humidity for the ice branch: `H_crit` is unchanged for `p >= 550` hPa, then ramps to this value at 300 hPa and stays flat above. With one `H_crit` the closure sets the liquid deck and the cirrus from the same number, so ice can only be bought with liquid at a fixed rate. Measured at 0.15 it puts IWP in the observed band at LWP 95 — but drives high-cloud cover to 98 %, because a threshold below every latitude's humidity floor makes cloud everywhere. Not part of the accepted configuration for that reason |
| `ATM_MC_DIAG` | `0` (off) | Print-only. Walks the `P_conv` recurrence exactly as `downdraftRecurrence` walks it and charges each level only the evaporation it could take, so `G - e_d - e_p = P_conv(ground)` is an IDENTITY (it closes against the model's own field to every printed digit). Raw sums of `e_d`/`e_p` are NOT a budget — they are a demand the `max(0, ...)` truncates at every level, and summed raw they read 45 000 % of generation. It also reports the unmet demand, the deep/shallow/midlevel census, cloud-base `M_u` and `sigma_p`, and the sub-cloud humidity |

**What `ATM_MC_DIAG` found**: under the cloud flip the convection generates **12.7x MORE**
precipitation than the shipped model (357.8 against 28.3 mm/a) and the DOWNDRAFT evaporates
**99.92 %** of it. `e_p`, sub-cloud evaporation — the term this tree's notes had named as the
suspect — removes **0.00 %**. The flux leaving cloud base already equals the flux at the ground
in both arms, so all of the loss is in-cloud. Open, and code-level: `e_p` carries the convective
area fraction `sigma_p` (~0.045) and `e_d` carries nothing, so the same water is ~22x more
evaporable by the downdraft term purely from a missing area weight — and `e_d` has no dependence
on `M_d` at all, so a downdraft that does not exist still evaporates. The stratiform `S_ev` in
`TwoCatIceScheme` has the same gap.

### Two latent bugs the chain exposed

- **`MultiLayerRadiation` inverts `sigma T^4` unguarded**, `pow(radiation/sigma, 0.25)`, while
  the identical expression 75 lines earlier carries `max(1.0, ...)`. The Thomas back-substitution
  returns a NEGATIVE emission on a cold, optically thin column, so the model NaNs at
  initialisation inside `apply_co2_perturbation`. Latent on the shipped branch only because the
  temperature was clamped at -37 C. Guarded.
- **`epsilon` had no ground boundary condition.** `tau_above` and `tau_layer` already got the
  `i_topography` fill; `epsilon` did not, and with `ATM_RAD_TOPO` off the solve starts at level 0
  and walks the rock, so ParaView drew a real emissivity inside every mountain (a Tibet column ran
  0.0174, 0.0166, ..., 0.0436, 0.0130 under a ground value of 0.0303). Fixed, and verified
  physics-neutral: of the six written files that change, the only field that differs is `Epsilon`,
  in 1237 cells, all of them below terrain.
