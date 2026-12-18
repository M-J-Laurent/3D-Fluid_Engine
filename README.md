# Fluid Engine

A 3D Lagrangian SPH (smoothed particle hydrodynamics) water simulation, written as a standalone
**C++17 core** that runs headless on a laptop or an HPC cluster, with a **Godot 4.3** front-end for
interactive, real-time viewing.

It is built to test small underwater vehicles and their control software in realistic water:
buoyancy and trim, hull forces, thrusters and propellers, waves, currents, stratified (thermocline)
water, and noisy sensors. Physics is in real SI units (m, s, kg, Pa), and every run reports an
**error budget**: an estimate of how far each modelling choice is from reality, and how that
estimate is known.

> **Status: research code.** The physics is validated against analytic solutions and simple
> benchmarks (see [Validation](#validation)), but several error models are provisional until a
> calibration study runs on a cluster. Treat absolute numbers with the stated uncertainty.

## Features

- **Weakly compressible SPH** (Tait equation of state), δ-SPH density diffusion, particle shifting,
  Bonet–Lok kernel-gradient correction, symplectic Euler / Verlet / RK4 integrators.
- **Accuracy framework**: one continuous accuracy dial (`order_of_inacuracy`) sets the particle size,
  and every other numerical knob is balanced against it automatically. Goal modes plan the cheapest
  run for a target error, a target frame rate or a compute budget. Each run prints an error budget.
- **Walls and solid bodies** made of boundary particles (Adami pressure, no-slip): fixed obstacles,
  towed models, free-floating 6-DOF rigid bodies, STL hulls, body–wall and body–body contact.
- **Thrusters and propellers** as actuator disks: commanded thrust, or rpm with open-water
  propeller curves K_T(J), K_Q(J).
- **Vehicle model** for control design: a 6-DOF Fossen model and the same vehicle in the full SPH
  sim behind one sensor/actuator interface, with realistic sensor noise and a sliding trim weight.
- **Water**: fresh/seawater presets by temperature and salinity, stratified water (thermoclines,
  haloclines), surface tension and wetting (contact angle), real viscosity.
- **Waves and currents**: piston wave maker, wave gauges, sponge-layer wave absorbers, periodic
  boundaries with a driving body force.
- **Adaptive resolution** (experimental): particles split and merge where more detail is needed.
- **Tools**: probes with references and statistics, convergence studies, exact replay of recorded
  interactive sessions, a benchmark/calibration matrix with SLURM job generation.

## Repository layout

```
core/                C++17 engine (double precision, OpenMP)
  include/sph/         public headers (solver, params, accuracy, bodies, thrusters, vehicle, ...)
  src/                 implementation
  apps/                sph_run, sph_study, sph_replay, sph_vehicle
  tests/               sph_tests: dependency-free test suite (registered with CTest)
extension/           Godot GDExtension: the core as a `FluidSim` node (godot-cpp)
godot/               Godot 4.3 project: renderer and interactive front-end
  scenes/fluid_sim.tscn   main scene: FluidSim + fly camera + HUD
configs/             example scenes ("key = value" files) and vehicle descriptions
study/               benchmark / calibration scripts (Python)
docs/                solver research notes and development notes (measurements, rejected approaches)
.vscode/             build/run tasks, debug configs, settings
build/, runs/        build output and simulation output (git-ignored)
```

## Setup

### Windows (development machine)

Nothing large is stored in the repository. Install these outside it:

| Tool | Expected location | Notes |
|---|---|---|
| Godot 4.3 (standard + console exe) | `%LOCALAPPDATA%\Programs\Godot\4.3\` | elsewhere: edit `.vscode/settings.json`, `tasks.json`, `launch.json` |
| g++ / gdb | MSYS2 UCRT64, `C:\msys64\ucrt64\bin` | `pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gdb` |
| CMake + Ninja | bundled with Visual Studio | paths in `.vscode/settings.json` |
| godot-cpp, tag `godot-4.3-stable` | `%LOCALAPPDATA%\Programs\godot-cpp\4.3\` | via `GODOT_CPP_DIR`; if unset, CMake downloads it into `build/` |
| Python 3 | anywhere on PATH | only for `study/` |

Recommended VS Code extensions: **CMake Tools**, **C/C++**, **godot-tools**.

The first build compiles godot-cpp (a few minutes); later builds take seconds. Close any running Godot
window before rebuilding: Windows locks the loaded `fluid_engine.dll`. Build and run from PowerShell or
the VS Code tasks; Git Bash puts other runtime DLLs first on PATH and breaks the MSYS2 linker and tests.

### Linux / HPC

```sh
cmake --preset hpc && cmake --build --preset hpc -j
OMP_NUM_THREADS=32 build/hpc/core/sph_run --config configs/default.cfg --frames 100000 --every 100 \
    --out $SCRATCH/run1 --priority normal
```

Configure on a compute node so `-march=native` matches the hardware. Results are deterministic for a
given seed, whatever the thread count. By default the programs leave 2 hardware threads free and run at
below-normal priority so a desktop stays responsive; on a cluster use `--threads N` (or
`OMP_NUM_THREADS`) and `--priority normal`.

## Running

### From VS Code

`Ctrl+Shift+B` builds the core. `Terminal → Run Task` lists everything:

- `core: build (release|debug)`, `core: test`, `core: configure`
- `sim: run default (10 s, log only)`, `sim: run default + export to runs/default`,
  `sim: hydrostatic column with probes`, `sim: run custom config…`, `sim: replay last Godot session`
- `study: error vs particle size (hydrostatic)`, `study: error vs time step (hydrostatic)`, `study: custom…`
- `godot: run fluid sim (C++)`, `godot: smoke test fluid sim (headless)`, `godot: run main menu`

`F5` debug configurations cover `sph_run`, `sph_tests`, the Godot scene (GDScript breakpoints) and the
C++ extension inside Godot (gdb; build with the debug preset).

### Command line

```sh
cmake --preset release && cmake --build --preset release && ctest --preset release
build/release/core/sph_run --config configs/default.cfg --frames 600 --every 10 --out runs/default
build/release/core/sph_run --config configs/default.cfg --set order_of_inacuracy=25 --accuracy   # error budget only
build/release/core/sph_run --dump-params                                                          # every key and value
```

| Program | Purpose |
|---|---|
| `sph_run` | run a scene; `--set KEY=VALUE` overrides any config key; `--accuracy` prints the error budget |
| `sph_study` | rerun a scene for several values of one knob and fit the convergence order |
| `sph_replay` | replay a recorded interactive Godot session exactly, with health and volume diagnostics |
| `sph_vehicle` | run a vehicle and a demo controller on the Fossen model or in the SPH sim |
| `sph_tests` | the test suite (`sph_tests NAME` runs one test) |

An output folder holds `params.cfg` (the exact parameters used), `accuracy.txt`, `stats.csv` (one row per
frame), `frame_XXXXXX.csv` (`id,x,y,z,vx,vy,vz,density,pressure,mass`) and `probes/<name>.csv`.

### Interactive viewer (Godot)

Run the task `godot: run fluid sim (C++)`. The editor is not needed. Controls: WASD/Space/Ctrl move,
mouse look (hold Tab for the cursor), `1` select / `2` interact tool, left mouse select or attract,
right mouse repel, `C` cycles the colouring (speed, pressure, density, surface), `R` reset, `P` pause,
`.` single step. The HUD shows the simulation speed relative to real time and the safety-net counters.
The `FluidSim` node's `config_file` property selects the scene. Scaling the node only changes the
display; the physics stays in real metres.

Every interactive session is recorded to `runs/interaction_log.txt` (the previous one is kept as
`interaction_log.prev.txt`). `sph_replay runs/interaction_log.txt` reproduces it exactly, headless.

## Configuration

Configs are `key = value` files; `#` starts a comment and vectors are written `x, y, z`. Repeatable lines
(`probe`, `body`, `thruster`, `sponge`, `refine`) add one item each. Example scenes:

| Config | Scene |
|---|---|
| `default.cfg` | the interactive tank |
| `hydrostatic_column.cfg` | still water column with pressure probes (hydrostatic validation) |
| `dam_break.cfg` | dam-break surge front |
| `body_buoyancy.cfg`, `body_float.cfg`, `body_tow.cfg` | Archimedes, a floating box, sphere drag at Re 50 |
| `open_channel.cfg` | periodic open-channel flow (effective viscosity) |
| `wave_flume.cfg` | piston wave maker, wave gauges and a sponge beach in a 6 m flume |
| `thruster_tank.cfg` | an actuator-disk thruster in the tank (real-time demo) |
| `thermocline_tank.cfg` | seawater with a temperature thermocline |
| `adaptive_tank.cfg`, `adaptive_wall.cfg` | adaptive resolution |
| `vehicle_pool.cfg`, `vehicle_tow_tank.cfg` | SPH scenes for the vehicle model |
| `vehicle_tube.vehicle`, `vehicle_tube_props.vehicle` | example vehicle (thrust- or rpm-driven) |

### Accuracy dial and error budget

`order_of_inacuracy` is **the accuracy dial**. It is continuous, and each −1 gives 10× more particles per
m³ (27 ≈ 31 cm particles, 25 ≈ 6.7 cm, 22 ≈ 3.1 cm). The other numerical knobs default to `auto` and are
chosen so that each one's error stays within a fraction (`balance_fraction`, 0.25) of the particle-size
error, inside stability limits. Give a value to set one by hand.

| Knob | Controls |
|---|---|
| `speed_of_sound` | stiffness (auto keeps the Mach number ≤ 0.1); `characteristic_speed` sets the flow speed scale |
| `cfl_safety` | time step |
| `integrator` | `SYMPLECTIC_EULER`, `VERLET`, `RK4` |
| `artificial_viscosity` | numerical damping (needed for stability; quantified in the budget) |
| `density_mode` | `CONTINUITY` (+ `delta_sph`, `volume_anchor`) or `SUMMATION` |
| `kernel_correction`, `particle_shifting` | gradient consistency, particle regularity |
| `surface_tension`, `contact_angle` | CSF surface tension, wetting |

**Goal modes** (`balance_mode`): `DIAL` (you set the dial), `TARGET_ERROR`, `TARGET_FPS` (most accurate
settings that run in real time on this machine) and `TARGET_COMPUTE` (best accuracy within a compute
budget). At startup the engine benchmarks the machine and can measure the time-step error on a copy of
the scene (`calibrate_time_error`).

The error budget lists every error source with its knob, an estimate and its basis: **theory**,
**provisional** (fitted to few benchmarks), **upper bound** or **unquantified**.

**Scale:** the simulation always works in real metres. A large domain uses bigger particles (a higher
dial), not a scale factor; under gravity (Froude) scaling the two are equivalent, and a scale factor
would also get viscosity and surface tension wrong.

### Probes

```
probe = deep  point 0 -0.45 0          rate=30 start=2 ref=hydrostatic   # SPH-interpolated fields
probe = tank  box   -1 -0.8 -1 1 0 1   rate=10                           # averages over a region
probe = g1    gauge -1.5 0             rate=60                           # wave gauge: surface elevation at (x, z)
```

Probes keep mean / std / min / max / standard error and, with a reference (`ref=hydrostatic` or
`ref_pressure=VALUE` etc.), their error against it. Point probes also report coverage (1 = full kernel
support) and consistency. Probes can be added in configs, through the `FluidSim` API, or as `FluidProbe`
nodes in Godot.

### Bodies

```
body = block box      -0.6 -0.2 0   0.23 0.23 0.23                              # FIXED obstacle (default)
body = ball  sphere   -0.9  0   0   0.25  motion=PRESCRIBED velocity=0.2,0,0 ramp=0.5 ref_cd=1.54
body = raft  box       0    0.25 0  0.34 0.23 0.34  motion=FREE density=500
body = hull  mesh      0   -0.3 0   file=hull.stl scale=0.001 motion=FREE density=1000
body = paddle box     -2.8  0   0   0.12 0.5 0.2  motion=PRESCRIBED oscillation=0.04,0,0 period=1.2 ramp=2.4
```

FIXED bodies are obstacles, PRESCRIBED bodies are towed, spun (`angular_velocity=`) or oscillated (a
piston wave maker), FREE bodies move under fluid forces, gravity and contact. `sph_run` prints mean
forces, torques and drag coefficients. Keep bodies at least ~1.5 kernel radii thick; the budget warns.

### Thrusters and propellers

```
thruster = fan  -1.2 -0.25 0  -1 0 0  radius=0.45 thrust=200 torque=10
thruster = prop -1.2 -0.25 0  -1 0 0  radius=0.45 rpm=60 curve=my_prop.txt      # lines "J KT KQ"
```

The axis is the direction the vehicle is pushed. `body=NAME` attaches a thruster to a body, which then
receives the reaction. Propeller curves must come from your propeller's data (`kt=a,b kq=c,d` gives
linear curves); none are built in.

### Water, waves, currents

```
water = SEA                     # FRESH | SEA | CUSTOM (target_density, dynamic_viscosity)
water_temperature = 15          # C
salinity = 35                   # g/kg
temperature_profile = 0.4 25  0.0 10           # thermocline: y [m] -> T [C]
periodic_x = true               # periodic boundaries (also periodic_z, periodic_y for g = 0)
body_force = 0.03, 0, 0         # drives a current through a periodic domain
sponge = 1.0 -0.6 -0.2  3.0 0.8 0.2  strength=5 direction=+x    # wave absorber
```

The water tables come from a secondary source (Engineering ToolBox) and are good to about 0.1% in density
and 1–3% in viscosity; use ITTC/IAPWS values for calibrated work.

## Vehicle model

`core/include/sph/vehicle.hpp` defines one interface (`VehicleIO`: command thrusters or rpm and the trim
weight, step, read sensors) with two back-ends: a 6-DOF Fossen coefficient model, and the same vehicle as
a free body in the SPH simulation. `NoisySensors` adds realistic IMU, depth and DVL noise, bias drift,
quantization and update rates. `sph_vehicle --vehicle configs/vehicle_tube.vehicle [--sph CONFIG]
[--noisy]` runs a demo depth/pitch/speed controller and writes a CSV log. `study/fit_vehicle.py` fits the
Fossen coefficients from towed and spun SPH runs.

## Validation

All checks below are tests in `sph_tests` (65 tests) unless marked as a config run.

| Check | Result |
|---|---|
| Hydrostatic pressure, 19-particle-deep column | −3.0 / −1.7 / −0.9% at three depths (surface-layer offset ~−100 Pa) |
| Integrator orders (dam break, trajectory Richardson) | Euler 1.01, Verlet 2.00, RK4 ~3.5 |
| Buoyancy, submerged box (analytic and STL) | 940.4 N vs 940.5 N |
| Laplace pressure of a droplet | 106% of theory |
| Open-channel and Taylor–Green flow | profile within 8.5%; effective viscosity 1.35× / 1.33× the real one (artificial viscosity) |
| Periodic boundaries | forces identical to 6e-14 after a wrapped shift |
| Thruster momentum | exact to 1e-16; bollard induced velocity +12% vs momentum theory |
| Propeller in a current | advance speed recovered within 6% |
| Stratified water | no mixing across the interface; deep pressure within 0.1% of the integrated profile |
| Wave maker (config run and test) | period, phase speed and wavelength within 1% of linear theory |
| Contact angle | 60° set → 60° measured (faithful 30–90°) |
| Contact | boxes rest on the floor and stack |

## Known limitations

- **Artificial viscosity** is needed for stability and dominates viscous effects at coarse resolution:
  sphere drag at Re 50 reads Cd 2.03 against 1.54 (also confined by the tank walls), and waves lose about
  35% of their height per wavelength in the example flume. The budget quantifies both.
- **Volume drift**: the integrated (continuity) density drifts under long violent stirring; a
  truncation-aware volume anchor holds it to about 1%.
- **Resolution**: bodies, thruster disks and waves need several particles across them; the budget warns.
  Bodies are sampled on the particle lattice, so their volume is quantized to whole cells (~2%).
- **Calibration**: the spatial error model is provisional until the calibration study runs at cluster
  scale; dam-break experimental data is not included.
- Contact angles above ~120° saturate; no turbulence (sub-particle-scale) model yet.

## Roadmap

Adaptive-resolution speed-ups, a turbulence model for high-Reynolds drag, the calibration study, a
DFSPH pressure solver for large real-time scenes, a GPU (GLSL compute) port, a standalone visualizer with
video capture, Python scripting for HPC, and propeller follow-ups (motor model, wake fraction,
blade-element disks).

## Documentation

- `docs/solver_options.md`: pressure-solver options (WCSPH, DFSPH, PBF, IISPH) and the water physics still to model.
- `docs/development_notes.md`: measurements behind the current design and approaches that were tried and
  rejected.
- The config keys and their defaults: `sph_run --dump-params`, and the comments in
  `core/include/sph/params.hpp`.

## References

Main methods: Müller et al. 2003 (starting point); Monaghan (artificial viscosity, pressure form); Adami
et al. 2012 (wall boundary conditions); Molteni & Colagrossi 2009, Antuono et al. 2012 (δ-SPH); Lind et
al. 2012 (particle shifting); Bonet & Lok 1999 (kernel correction); Morris 2000 and Brackbill et al. 1992
(surface tension, wall adhesion); Green 2010 and Ihmsen et al. 2011 (spatial hashing); Fossen 2011
(vehicle model). Full citations are in the source comments and `docs/`.

## License

MIT. See [LICENSE](LICENSE).
