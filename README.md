# Fluid Engine

3D Lagrangian SPH fluid simulation (Müller et al. 2003), being migrated from
Godot/GDScript to a standalone C++ core that runs locally, headless, and on HPC.

## Layout

```
core/        C++17 SPH engine (double precision, OpenMP, SI units)
  include/sph/   public headers: solver, params, kernels, neighbors, interaction, io
  src/           implementation
  apps/          sph_run: headless CLI runner
  tests/         sph_tests: dependency-free test suite (registered with CTest)
extension/   Godot GDExtension: the core as a `FluidSim` node (godot-cpp)
configs/     run configs ("key = value")
godot/       Godot 4.3 project = renderer / interactive front-end
  bin/           fluid_engine.gdextension (+ the built DLL, gitignored)
  scenes/fluid_sim.tscn   main scene: C++ FluidSim + fly camera + HUD
  scripts/fluid/          viewer + HUD scripts for FluidSim
  (Fluid3D.gd / simulation_3d.tscn: old GDScript sim, kept as reference only)
.vscode/     tasks, debug configs, settings
build/       CMake output (ignored)
runs/        simulation output (ignored)
```

## Setup (Windows)

Nothing large lives in the repo. Install these tools outside it:

| Tool | Where it's expected | Notes |
|---|---|---|
| Godot 4.3 (console exe) | `%LOCALAPPDATA%\Programs\Godot\4.3\` | set `godotTools.editorPath.godot4` in `.vscode/settings.json` if elsewhere |
| g++ / gdb | MSYS2 UCRT64 (`C:\msys64\ucrt64\bin`) | `pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gdb` |
| CMake + Ninja | bundled with Visual Studio | paths in `.vscode/settings.json` |
| godot-cpp (tag `godot-4.3-stable`) | `%LOCALAPPDATA%\Programs\godot-cpp\4.3\` | `GODOT_CPP_DIR` in `.vscode/settings.json`; if unset CMake downloads it into `build/` |

The first build compiles godot-cpp (~4 min). After that, rebuilding only takes seconds.
Close any running Godot window before rebuilding: Windows locks the loaded `fluid_engine.dll`.

VS Code extensions (recommended on open): **godot-tools**, **CMake Tools**, **C/C++**.

## Working from VS Code

`Ctrl+Shift+B` builds the core. `Terminal → Run Task` lists everything:

- `core: build (release|debug)`, `core: test`
- `sim: run default (10 s, log only)`, `sim: run default + export to runs/default`, `sim: run custom config…`
- `godot: run fluid sim (C++)`, `godot: smoke test fluid sim (headless)`, `godot: run main menu`,
  `godot: run old GDScript sim (reference)`, `godot: reimport assets`

`F5` debug configs: `Godot: debug fluid sim (C++)` (GDScript breakpoints),
`C++: debug FluidSim extension in Godot (gdb)` (C++ breakpoints inside the running game; build with the debug preset),
`C++: debug sph_run`, `C++: debug sph_tests`.

In the fluid sim: WASD/Space/Ctrl move, mouse look (hold Tab for the cursor), `1` select / `2` interact tool,
LMB select or attract, RMB repulse, `C` colour by speed/pressure/density, `R` reset, `P` pause, `.` step.
With `godotTools.lsp.headless` on, GDScript autocomplete works without the Godot editor open.

## Command line

```sh
cmake --preset release && cmake --build --preset release && ctest --preset release
build/release/core/sph_run --config configs/default.cfg --frames 600 --every 10 --out runs/default
build/release/core/sph_run --config configs/default.cfg --set target_density=12 --set physics_hz=120
build/release/core/sph_run --dump-params
```

Output folder: `params.cfg` (the exact parameters used), `stats.csv` (one row per frame),
`frame_XXXXXX.csv` (`id,x,y,z,vx,vy,vz,density,pressure,mass`). Everything is in SI units: m, s, kg, Pa.

### Accuracy dial and error budget

`order_of_inacuracy` is **the accuracy dial**. It is continuous: each −1 gives 10× more particles per m³
(27 = 31 cm particles, 25 = 6.7 cm, 22 = 3.1 cm, 31 = 6.7 m for lake-scale runs).

The other accuracy knobs all default to `auto`. The dial picks each one so its error stays
≤ `balance_fraction` (0.25) of the particle-size error, within stability limits. Give a value to set one by hand.

| knob | what it controls | values |
|---|---|---|
| `speed_of_sound` | stiffness | m/s |
| `cfl_safety` | time step | |
| `integrator` | time integration | `SYMPLECTIC_EULER` (1st order), `VERLET` (2nd), `RK4` (4th) |
| `artificial_viscosity` | numerical damping | |
| `density_mode` | how density is computed | `SUMMATION`, or `CONTINUITY` + `delta_sph` diffusion |
| `surface_tension` | CSF surface tension | σ in N/m; auto = on only when the Weber number says it matters |

`wall_pressure` is `ADAMI` (default, measured best) or `MIRROR`.

**Goal modes** (`balance_mode`) decide the dial for you:

| mode | what it does |
|---|---|
| `DIAL` | you set `order_of_inacuracy` |
| `TARGET_ERROR` | cheapest settings reaching `target_error` |
| `TARGET_FPS` | most accurate settings that run in real time at `target_fps` on this machine |
| `TARGET_COMPUTE` | most accurate run of `sim_duration` s within `target_compute_time` s |

At startup the engine benchmarks the machine and measures the time-step error on a small copy of the scene
(`calibrate_time_error`). It then plans greedily: each step takes the knob change with the most error
reduction per unit of compute. `sph_run` prints the plan and the estimated compute time:

```sh
build/release/core/sph_run --config configs/dam_break.cfg --set balance_mode=TARGET_ERROR --set target_error=0.15 --accuracy
build/release/core/sph_run --config configs/dam_break.cfg --set balance_mode=TARGET_COMPUTE --set target_compute_time=600 --set sim_duration=10
```

```sh
build/release/core/sph_run --config configs/default.cfg --accuracy                           # error budget
build/release/core/sph_run --config configs/default.cfg --set order_of_inacuracy=25 --accuracy
```

The budget lists every error source with:
- its knob and whether that knob is auto or manual;
- an estimated error vs reality;
- how that estimate is known: theory / provisional / upper bound / unquantified.

Known sources without a knob yet are listed too. The estimates are **provisional** until the calibration
study runs. That study is planned once the integrator, adaptive resolution, surface cohesion and the
surface/wall fixes are in. Its fitted constants go into `error_spatial_coeff`, `error_time_*`, etc.

For high `speed_of_sound` also raise `max_substeps`; `sph_run` warns when the cap would break the CFL limit.

**Scale vs. real life:** the sim always works in real metres. A big domain (lake) is simulated with a higher
`order_of_inacuracy` (bigger particles), not with a "1 sim metre = N real metres" factor. Under gravity
(Froude) scaling the two are mathematically identical, and a scale factor would additionally get viscosity
and surface tension wrong. To *view* a big domain, scale the `FluidSim` node in Godot (render scale): physics,
probes and HUD stay in real metres.

## Probes and error measurement

Probes are named measurement points (`point`: SPH-interpolated fields) or regions (`box`: averages).
Add them in a config (repeatable), from the CLI with `--set "probe=..."`, or as `FluidProbe` nodes in Godot:

```
probe = deep   point 0 -0.45 0           rate=30 start=2 ref=hydrostatic
probe = tank   box   -1 -0.8 -1 1 0 1    rate=10
probe = gauge  point 0.5 -0.2 0          ref_pressure=4900      # value from theory/experiment
```

Each probe keeps mean / std / min / max / standard error. With a reference, it also reports its
**error against the real world**. `ref=hydrostatic` means ρ0·g·depth below the initial still-water
surface. Every reading also carries **coverage** (1 = full kernel support; <1 near a surface or wall,
so less trustworthy) and **consistency** (0 = symmetric neighbourhood). `sph_run --out` writes
`probes/<name>.csv` (full time series) and `probes_summary.csv`.

Global model-error indicators (in `stats.csv` and the HUD):
- max compression (~ Mach², the compressibility error);
- Mach number (keep < 0.1);
- CFL ratio (> 1 = step too large);
- free-surface height;
- total energy (kinetic + potential + elastic). It should never rise; a rise means the numerics inject energy.

`sph_study` measures **how the error scales**. It reruns a scene per value of one knob and fits the
observed convergence order p (error ~ spacing^p or dt^p). It uses the probe references when they exist,
and Richardson extrapolation when they don't:

```sh
build/release/core/sph_study --config configs/hydrostatic_column.cfg --vary order_of_inacuracy=25.6,25.3,25
build/release/core/sph_study --config configs/hydrostatic_column.cfg --vary cfl_safety=0.4,0.2,0.1
```

Changes smaller than 2 standard errors are reported as "noise": run longer (e.g. on the HPC cluster).

## Solid bodies (obstacles, towed models, floating hulls)

Bodies are boundary particles that move rigidly. The fluid's reaction on them gives the hydrodynamic
force and torque. Add one config line per body:

```
body = block box      -0.6 -0.2 0   0.23 0.23 0.23                       # FIXED (default)
body = ball  sphere   -0.9  0   0   0.25  motion=PRESCRIBED velocity=0.2,0,0 ramp=0.5 ref_cd=1.54
body = raft  box       0    0.25 0   0.34 0.23 0.34  motion=FREE density=500
body = hull  cylinder  0   -0.4 0   0.1 0.6 axis=x motion=FREE density=1000
```

CAD hulls load from STL (binary or ASCII), scaled to metres; the mesh's volume centroid goes to the given
point: `body = hull mesh 0 -0.3 0 file=hull.stl scale=0.001 motion=FREE density=1000`.

- **FIXED**: an obstacle.
- **PRESCRIBED**: towed at a set velocity, reached with a smooth ramp.
- **FREE**: moved by the fluid forces plus gravity (6-DOF rigid body).

`sph_run` prints each body's mean force and torque after `body_stats_start` seconds, and the drag
coefficient for towed bodies. `sph_study` reports `Cd:NAME` (against `ref_cd=`) and `Fy:NAME`. In Godot,
`FluidSim.get_bodies()` returns positions, velocities and forces.

Validation scenes:
- `configs/body_buoyancy.cfg`: Archimedes.
- `configs/body_float.cfg`: a box floating half-submerged.
- `configs/body_tow.cfg`: sphere drag at Re 50.

**Drag and viscous flows:** artificial viscosity acts like a kinematic viscosity α·c·h/10, where c is the
speed of sound. Under gravity, c is set by the water depth, so artificial viscosity can be many times the
real viscosity and the effective Reynolds number collapses. The accuracy budget prints the factor. For
drag runs, use `gravConstant = 0` with `characteristic_speed` ≈ 2–3× the flow speed, or finer particles.

## Calibration study

`study/study.py` runs the benchmark matrix that calibrates the accuracy framework's error models:
- hydrostatic spatial convergence;
- towed-sphere drag vs the standard curve (resolution, artificial viscosity and Reynolds sweeps);
- dam-break surge front;
- time error per integrator;
- adaptive vs uniform resolution;
- buoyancy.

`study/fit.py` turns the results into config lines (`error_spatial_coeff/order`, `error_time_*`).

```sh
python study/study.py --list              # the matrix (local and HPC sizes)
python study/study.py --local             # small version on this machine, one job at a time
python study/study.py --slurm jobs/       # one SLURM script per job + jobs/submit_all.sh (HPC sizes)
python study/fit.py                       # fit / summarize whatever has finished (runs/study/)
```

For the dam break, `fit.py` compares the surge front with the Ritter shallow-water solution, which is
an upper bound. To compare against experiment, digitize Martin & Moyce (1952) for the configured
aspect ratio into `study/data/martin_moyce_1952_n<H/a>.csv` (columns `T,Z`).

## HPC (Linux)

```sh
cmake --preset hpc && cmake --build --preset hpc -j
OMP_NUM_THREADS=32 build/hpc/core/sph_run --config configs/default.cfg --frames 100000 --every 100 --out $SCRATCH/run1 --priority normal
```

Configure on a compute node so `-march=native` matches the hardware. Results are deterministic
for a given seed regardless of thread count.

By default the programs leave 2 hardware threads free and run at below-normal priority, to keep a
desktop responsive. On a cluster, `OMP_NUM_THREADS` (or `--threads`) and `--priority normal` give
full speed. The study's SLURM scripts already do this.
