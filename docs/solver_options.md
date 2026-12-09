# Pressure solver options for the final implementation

**Question:** which incompressibility method should the engine use in the long run, given:
- real-time, large, semi-accurate simulations;
- very large, inaccurate ones;
- HPC "render" runs that should be as accurate as possible, for the submersible?

**Current method:** weakly-compressible SPH (WCSPH). It uses a Tait equation of state, δ-SPH, kernel
correction, ADAMI walls, particle shifting and adaptive resolution.

## The candidates

| Method | Incompressibility | Time step | Cost per step | Accuracy character |
|---|---|---|---|---|
| **WCSPH** (current; δ⁺-SPH family) | Stiff EOS; density error ~ Mach² (≤1% at Mach 0.1) | Acoustic CFL: dt ~ h / c, c ≥ 10 U | Cheapest (one neighbour pass per force) | Best documented for force/pressure accuracy (DualSPHysics, δ⁺-SPH). Pressure noisy without δ-SPH. Artificial viscosity tied to c (measured here: ν_art = α c h / 10). |
| **IISPH** (Ihmsen et al. 2014) | Pressure Poisson equation, relaxed Jacobi to a density-error tolerance (e.g. 0.1%) | Flow CFL: dt ~ h / U, 10–100× larger | 2–3 neighbour passes per iteration, 5–50 iterations | Smooth pressure field. Accuracy set by the solver tolerance, not by Mach. |
| **DFSPH** (Bender & Koschier 2015/2017) | Two solves: divergence-free velocity + constant density | Flow CFL, often the largest stable dt | Like IISPH, usually fewer iterations | Very stable at large dt. Standard in graphics (SPlisHSPlasH). Less validated for engineering forces. |
| **PBF** (Macklin & Müller 2013) | Position-based density constraint, a few iterations | Large, fixed (frame-rate) steps | Cheapest per frame | Not a PDE discretisation: no convergence in the physical sense, and pressure isn't physical. Great for games. |

## How they fit the three modes

1. **Real-time interactive (laptop / GPU):** dt is the bottleneck. WCSPH needs dt ~ h/c, so with
   c ~ 50 m/s it takes ~10–20 substeps per frame at moderate resolution (measured here: 9–18).
   - IISPH/DFSPH run at the flow CFL (U ~ 1–5 m/s): 10× larger steps for 5–20 iterations of 2–3 passes.
     That's a modest net gain on a CPU, and a larger one on a GPU (iterations are cheap and parallel).
   - PBF is the fastest, but its pressure and forces aren't physical, so it's fine for visuals and not for control testing.
2. **Very large, inaccurate (ocean scale, coarse particles):** large particles make the acoustic step
   bigger too (dt ~ h/c), so WCSPH is less penalised. DFSPH is the most robust at huge dt.
3. **HPC render / force accuracy (hull loads, drag, the calibration study):** WCSPH with δ⁺-SPH is
   the most validated choice for pressures and forces. Its time step is small but embarrassingly
   parallel. IISPH/DFSPH pressure accuracy depends on solver tolerance and boundary handling; it's
   good, but less benchmarked for engineering loads.

## Recommendation

**Keep WCSPH as the reference and accuracy method. Add DFSPH as a second pressure solver behind
the same interface,** chosen by a typed knob (`pressure_solver = WCSPH | DFSPH`) that the accuracy
framework can balance:
- Everything else (neighbours, kernels, kernel correction, ADAMI-style walls, bodies, probes,
  shifting, adaptive resolution) is shared.
- WCSPH stays the default for HPC and force work. DFSPH is the default for real time and huge domains.
- The planner can choose by cost: its cost model already knows "evaluations per step × steps".
- **Caveat:** artificial viscosity ties to c in WCSPH. In DFSPH there is no c, so the numerical
  dissipation must come from elsewhere (XSPH / a small explicit viscosity). The towed-sphere drag
  benchmark (`configs/body_tow.cfg`) is how to check that both give the same Cd.
- **Before switching anything, measure:** run `study/study.py` benchmarks with both solvers. Compare
  hydrostatic pressure, dam-break front, sphere Cd, and cost per simulated second.

PBF is not recommended for this project: control and hull-load work needs physical pressure.

# Other aspects of water still to model (for the submersible)

Already in place:
- real density and viscosity;
- surface tension (CSF);
- hydrostatics and buoyancy;
- rigid bodies with forces;
- drag at low and moderate Re.

Still missing, in rough order of impact on a small submersible:

1. **High-Reynolds drag (turbulence + boundary layers).** At real water viscosity and vehicle speeds
   (Re ~ 10⁵–10⁶) the boundary layer is far thinner than any particle. SPH resolves form drag, not
   skin friction.
   - Options: an LES sub-particle-scale model (Smagorinsky, as in DualSPHysics "SPS"), and wall
     functions on body particles for skin friction.
   - Until then, the vehicle model's surge damping from towed runs under-predicts friction. Add an
     ITTC-1957 skin-friction estimate on top.
2. **Seawater properties.** ρ ≈ 1020–1030 kg/m³ and μ ≈ 1.0–1.9 mPa·s, depending on temperature and
   salinity (UNESCO / TEOS-10 equations of state). Both are config values already
   (`target_density`, `dynamic_viscosity`); a lake (fresh) vs sea (salt) preset is enough. A density
   stratification (thermocline) changes buoyancy with depth, which matters for depth control.
3. **Inflow/outflow and currents.** Open boundaries (inlet/outlet buffer zones) or periodic
   boundaries, to hold a vehicle in a steady current instead of towing it. They're also needed for
   the Poiseuille viscous benchmark.
4. **Surface waves.** A wave-maker boundary (piston/flap) for surface operation in "low waves" (the
   radio-at-the-surface requirement).
5. **Propulsion.** An actuator-disk or blade-element thruster model as a momentum source in the
   fluid, so thrust and wake interact with the hull. It replaces the point forces currently used.
6. **Pressure at depth.** The structural load (≈ 1.2 MPa at 120 m, ≈ 3 MPa at 300 m) is just
   hydrostatics. The tiers' hull design needs that number, not SPH. SPH matters for the
   *hydrodynamic* part.
7. **Cavitation, air entrainment, and temperature effects on materials:** not needed at the speeds
   of this vehicle class. Note them and skip.
