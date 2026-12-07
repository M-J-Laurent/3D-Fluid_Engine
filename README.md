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

Accuracy runs: raise resolution with `--set order_of_inacuracy=25` (6.7 cm particles), and/or
`--set speed_of_sound=...` (stiffer, closer to real water, smaller time step).

## HPC (Linux)

```sh
cmake --preset hpc && cmake --build --preset hpc -j
OMP_NUM_THREADS=32 build/hpc/core/sph_run --config configs/default.cfg --frames 100000 --every 100 --out $SCRATCH/run1
```

Configure on a compute node so `-march=native` matches the hardware. Results are deterministic
for a given seed regardless of thread count.
