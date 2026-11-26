# ATOM

ATOM (Atmospheric and Ocean Model) is a paleo-climate model implementing a finite-difference Navier-Stokes solver on a spherical shell with RK4 time integration. Vertical coordinate stretching in both models is applied. It includes atmosphere and hydrosphere components with optional turbulence closures (k-ε, k-ω, k-ω SST). Topography and bathymetry are greatfully supported by pygplates. Zero-, One-, Two- and Three-Category-Ice-Schemes (COSMO) by switch are available for precipitation computations. A Saturation-Adjustment-Scheme balances water vapour, cloud water and ice. The ocean model detects in the upper levels where Ekman flow is present upwelling and downwelling regions. The temperature and salinity distributions are controlled as well. In preparation is a deep ocean part as challenge counts here the thermohaline conveyor belt.

## Current state (2026-10-06)

The dated research log (the sections from *Correctness fixes ported from ATHAD* onward, each describing
the model as it was on the date in its heading; several defaults they discuss have changed since) moved to
`CLAUDE.md` on 2026-11-26; the README keeps a one-sentence summary of each. This section is the up-to-date
summary. The full record, with every measurement, is in `CLAUDE.md`.

**What the shipped model is now**

- **Build:** `-O2` by default since 2026-09-27 (3.4-3.9x faster than the earlier `-O0`); byte checks are built at
  `-O0` on both sides (`python/build_o0.sh`).
- **Ice scheme:** only the two-category scheme (rain + snow, `CategoryIceScheme` = 2) remains; 0, 1 and 3 were
  removed from the source on 2026-09-27 and are refused at config load.
- **Runtime switches:** every `ATM_*` / `HYD_*` / `ATOM_*` knob is declared once in `lib/Knobs.h` (143 at present)
  and printed in the `[RUN CONFIG]` banner of every run. 57 decided or refuted knobs were retired on 2026-09-30;
  a retired name in the environment is ignored with a banner warning, in the XML it stops the run
  (`docs/knob_inventory.md`).
- **Ocean:** runs on the correct horizontal metric since 2026-09-30 (`HYD_METRIC_RADIUS` 6370 km, Neumann pressure
  boundary, scaled biharmonic viscosity).
- **Atmosphere defaults flipped since the sections below were written:** hydrostatic split (thermal wind) on,
  radiation column on the terrain, consistent surface drag, mass-conserving convective evaporation, the
  microphysics source coefficient, the saturation-adjustment phase split.

**The working branch**

The best verified configuration is not the compiled-in default. It is a set of 60 environment knobs in
`python/working_branch.env`, each with its evidence in a comment. It makes the water budget conserve, repairs the
convection scheme, gives the surface a real evaporation (ocean and land) and prescribes the initial humidity
(land, ocean, storm track, high-latitude ocean and polar land).

```bash
cd python
. ./working_branch.env
OMP_NUM_THREADS=8 ../cli/atm config_wb7.xml      # 600 iterations from scratch, about 22 minutes
```

Verified at 600 iterations from scratch (`python/run_wb74.sh`), precipitation against the NASA field:

| | model | NASA |
|---|---|---|
| global mean, mm/a | 978.0 (-0.0 %) | 978.3 |
| pattern correlation r | 0.652 | |
| sigma model / NASA | 1.08 | 1.00 |
| \|lat\| 0-15 / 15-35 / 35-65 / 65-90, mm/a | 1676 / 612 / 994 / 318 | 1487 / 761 / 981 / 364 |
| land / ocean, mm/a | 649 / 1108 | 782 / 1056 |
| evaporation, mm/a; P/E | 948; 1.03 | about 1000; 1.00 |

No drift over iterations 100-600 (977.2 -> 978.0 mm/a), no cell above 11 mm/d. For comparison, the shipped
default as last measured at the same length (September 2026, before the most recent default changes) gave r about
0.46 and sigma about 2.3, with a tropical spike of more than twice the observed rain and almost none poleward of it.

**What it does not do (recorded as structural, no knob reaches it)**

- 600 iterations are 120 seconds of physical time. Rain is a local response of each column to its prescribed
  humidity and temperature; nothing is transported far enough to matter, so there is no moisture convergence.
- Tropical-ocean rain follows the sea-surface temperature too closely (r 0.85 against 0.60 observed): the
  eastern-ocean dry zones and the narrow ITCZ lines are missing, and warm water rains uniformly.
- Subtropical land rains too little (land 15-35 deg: 242 against 643 mm/a). East-side land cooler than 24 C cannot
  convect in an annual-mean column, and plateaus carry a warm column of their own.
- The Southern Ocean poleward of 65 deg is too dry (417 against 490 mm/a): its rain is imported by the circumpolar
  storms. Eastern Australia is too wet (3.3 against 1.9 mm/d), and the south-east Pacific sector at 50-66 deg by a quarter to 40 %.

## Repository layout

```
atmosphere/   C++ source — atmosphere model
hydrosphere/  C++ source — hydrosphere model
cli/          Command-line interface source and config files
lib/          Shared utilities (arrays, geometry, …)
python/       Python bindings (Cython)
data/         Input data (bathymetry, temperature, precipitation, salinity)
tinyxml2/     Embedded TinyXML-2 XML parser
param.py      Parameter definitions (generates .inc and .pyi at compile time)
Makefile      Top-level build file
```

## Prerequisites

| Dependency | Notes |
|---|---|
| g++ ≥ 7 or clang++ ≥ 6 | C++17 required |
| OpenMP | Typically ships with the compiler |
| Cython | Only needed for the Python interface (`pip install cython`) |
| Python ≥ 3.6 | Only needed for the Python interface |

On Debian/Ubuntu:

```bash
apt-get install g++ cython3
```

On Fedora/RHEL:

```bash
dnf install gcc-c++ python3-cython
```

## Build

```bash
git clone https://github.com/RogerGrundmann/ATOM_Precipitation.git
cd ATOM_Precipitation
git checkout terrain-bc-and-checkerboard     # the current work is on this branch, not on main
make all
```

This tree was forked from the original ATOM project, <https://github.com/atom-model/ATOM>. The working branch,
the knob registry and the run scripts described in this README exist only here.

This produces two executables: `cli/atm` (atmosphere) and `cli/hyd` (hydrosphere).

To build only one component:

```bash
make atm
make hyd
```

The default optimisation is `-O2`. For debugging, or for a byte-for-byte comparison of two source versions,
build at `-O0`: with `-ffast-math`, `-O2` may reorder floating-point arithmetic, so only `-O0` binaries prove
that a change left the logic identical.

```bash
make OPT=-O0 atm                       # debugging build
python/build_o0.sh <rev|WORKTREE> <name>   # -O0 cli/<name>_atm and cli/<name>_hyd in a throw-away worktree
```

Every object depends on the `Makefile` on purpose; do not remove that dependency (a stale `cli/atm.o` once
corrupted the stack after a class gained members).

## Running the CLI

### Atmosphere

```bash
./cli/atm cli/config_atm.xml
```

### Hydrosphere

```bash
./cli/hyd cli/config_hyd.xml
```

The model is memory-bandwidth bound: it gains nothing beyond about 8 threads (`OMP_NUM_THREADS=8`), and
several runs sharing the machine slow each other. Results agree between thread counts to the last digits only.

Note that `nm` means different things in the two models: in the atmosphere it is the TOTAL iteration count (a
restart at 600 with `nm` = 100 runs nothing), in the hydrosphere it counts NEW iterations. The `[RUN CONFIG]`
banner at the start of every log prints `nm`, the output path and every knob; read it before trusting a run.

### Both coupled

Run the atmosphere first for an initial transfer file, then the hydrosphere, or follow whatever coupling sequence your configuration uses. Each executable reads its own XML config and writes output independently.

Output lands in the directory given by `output_path` in the config.

## Configuration

Both models are configured through XML files. The defaults ship in `cli/config_atm.xml` and `cli/config_hyd.xml`. Copy and edit whichever you need — you only have to include parameters you want to change; everything else falls back to the compiled default.

The top-level structure is:

```xml
<atom>
  <common>
    <time_start>0</time_start>
    <time_end>100</time_end>
    <!-- … -->
  </common>
  <atmosphere>
    <turb_model>k_omega_SST</turb_model>
    <!-- … -->
  </atmosphere>
</atom>
```

Key parameters for the atmosphere:

| Parameter | Example value | Effect |
|---|---|---|
| `time_start` / `time_end` | `0` / `100` | Time slice range (Ma) |
| `n` | `200` | Number of time steps per slice |
| `turb_model` | `k_omega_SST` | Turbulence closure (`k_epsilon`, `k_omega`, `k_omega_SST`) |
| `dr` | `0.003` | Radial grid spacing |

Runtime knobs can be set in the config as well as in the environment:

```xml
<atom>
  <knobs>
    <ATM_RH_STORM>1.15</ATM_RH_STORM>
  </knobs>
</atom>
```

Precedence is environment > XML > compiled default, and the banner marks the source of each value (`*` default,
`+` XML, unmarked = environment). An unknown or retired name inside `<knobs>` stops the run.

The full parameter set and documentation are in `param.py`. The build step auto-generates C++ and Python stubs from this file.

> **Note:** editing `param.py` regenerates `*Params.h.inc`, which changes the C++ class
> layout. Always `make clean` afterwards — an incremental build links object files with
> mixed old/new layouts and corrupts memory.

## Atmosphere ⇄ ocean SST coupling

Beyond the one-way hand-off (the atmosphere writes a surface wind/temperature transfer file that the hydrosphere reads as its surface boundary condition), the models can be coupled both ways, so the ocean's own sea-surface temperature (SST) feeds back into the next atmosphere solve instead of th …

The full text is in [CLAUDE.md](CLAUDE.md).


## Correctness fixes ported from ATHAD (2026-08-26)

ATHAD (the Hadean fork of this model) found five defects that are live here and were latent on Earth — three data races and two memory-safety defects — and verifying them here turned up a sixth, in the ocean's own min/max reporter.

The full text is in [CLAUDE.md](CLAUDE.md).


## Instruments ported from ATHAD (2026-08-26)

Three diagnostics, all print-only or plot-only — verified:

The full text is in [CLAUDE.md](CLAUDE.md).


## The radial momentum budget (`ubud_*`), ported 2026-08-26

`vbud_*` and `wbud_*` decompose the meridional and zonal momentum equations; the RADIAL one had no instrument in either tree until ATHAD's README item 42, where a spurious radial acceleration of rms 293 went unseen for exactly that reason.

The full text is in [CLAUDE.md](CLAUDE.md).


## Three more instruments, and what they said (2026-08-26)

All print-only or field-only. `brunt_N2`, `tau_above` and `tau_layer` are dumped by all four ParaView writers (panorama, zonal, longitudinal, radial) and printed by `print_min_max_atm`; `div(u)` prints at two call sites in the pressure solver.

The full text is in [CLAUDE.md](CLAUDE.md).


## Tier C knobs ported from ATHAD (2026-08-26)

These change physics, so all of them are default-off / default-1 and bit-identical when unset, and each needs its own A/B *here* rather than inheriting ATHAD's default.

The full text is in [CLAUDE.md](CLAUDE.md).


## Atmosphere diagnostics and A/B knobs

A few atmosphere-model behaviours can be probed at run time without recompiling.

The full text is in [CLAUDE.md](CLAUDE.md).


## 2026-08-28: the projection arms closed out, and the surface boundary condition

`f88d319` recorded the knob as implemented-but-untested and discounted its 10-sweep null on the grounds that the projection was under-resourced:

The full text is in [CLAUDE.md](CLAUDE.md).


## 2026-08-29: the radiation solver, and the shortwave that was hiding behind it

`rad_selftest` calls `MultiLayerRadiation` once and reports what comes back, which answers "does it run", not "what is its equilibrium".

The full text is in [CLAUDE.md](CLAUDE.md).


## 2026-08-31: the cloud and ice chain, and the accepted configuration

The shipped model matched NASA's precipitation (1046 mm/a against 978) from a condensate 20x too large in 98.9 % of columns, held up by a `cwp_cap_col` dividing the column path by 79.

The full text is in [CLAUDE.md](CLAUDE.md).


## Output

Each run writes its files to the `output_path` of its config:

- **VTK files** — radial, zonal, and longitudinal slices readable by [ParaView](https://www.paraview.org/)
- **XYZ grid files** — tab-separated gridded data for post-processing
- **Budget and diagnostic CSVs** — momentum budgets, the meridional streamfunction, `convergence.csv`
- **`RUN_CONFIG.txt`** — the banner: configuration and every knob value of the run
- **Restart file** — `atm_restart_<Ma>Ma_<iter>.bin` / `hyd_restart_...`

A VTK slice set is written every 5th checkpoint by default (`ATM_VTK_STRIDE`); the CSVs every checkpoint.
In the zonal slice plot the vector field `uv_plot`, not `u-v-Cell` (the latter is in m/s on axes whose units
differ by a factor of 555 and draws the cells turning the wrong way).

## Python interface

Build the Cython bindings (this also rebuilds `libatom.a`):

```bash
make python
```

This produces `python/pyatom.<platform>.so` in place. Import it from the `python/`
directory (or add that directory to `PYTHONPATH`):

```python
from pyatom import Atmosphere, Hydrosphere

atm = Atmosphere()                       # no-argument constructor
atm.load_config("config_atm.xml")        # optional: load an XML config
atm.run()                                # run every time slice in the config
```

The models can also be configured directly through properties and driven one paleo
time slice at a time — this is what the run scripts do:

```python
atm = Atmosphere()
atm.nm = 400                             # iterations for this slice
atm.checkpoint = 100                     # VTK/MinMax printout stride
atm.output_path = b"output_100Ma/"       # note: paths are bytes in Python 3
atm.run_time_slice(100)                  # run the Ma = 100 slice
```

Every parameter in `param.py` is exposed as a read/write property of the same name.
`run()` iterates all slices defined by the config; `run_time_slice(Ma)` runs a single
slice. `Hydrosphere` has the same interface (plus an `input_path` for the atmosphere
transfer files it reads).

Example drivers in `python/`:

| Script | What it does |
|---|---|
| `run_atm_ma.py` / `run_hyd_ma.py` | Run a single atmosphere / hydrosphere paleo slice |
| `run_chain.sh` / `run_paleo_chain.sh` | Atmosphere → hydrosphere one-way chain |
| `run_picard_sst.py` | Two-way SST Picard loop (see the coupling section above) |

## Input data

The `data/` directory ships with:

- Paleotopography/bathymetry grids 0–140 Ma (Smith et al. 1994; Golonka et al. 1997)
- Present-day surface temperature (NASA)
- Present-day precipitation (NASA)
- Present-day salinity (NASA)

## Authors

Roger Grundmann, Michael Chin
