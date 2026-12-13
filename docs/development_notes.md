# Development notes

Measurements, experiments and rejected approaches behind the current solver. The working summary is in `CLAUDE.md` (not in the repo). This file keeps the evidence, so a decision can be revisited without rerunning everything.

## Density and volume (CONTINUITY)

**Kernel correction is not used in the continuity equation (2026-12-09).**
- Uncorrected, Σ m_j (v_i − v_j)·∇W_ij is exactly d/dt of the summation density (walls included).
- With the Bonet–Lok L it is not the derivative of anything, so its error has no restoring force.
- Under the Godot interact tool the tank compressed to ~2× geometric density while ρ stayed ≈ ρ0. The surface dropped 0.8 m and 74% of the particles sank into the wall layers.

**Continuity follows v + shifting, not XSPH (2026-12-09).**
- With XSPH in the transport velocity, a dropped ball of water blew up on impact: density collapsed within a substep and grew exponentially over ~4 frames.
- Without it, the same drop survives 20 cycles.

**Continuity must follow the shifted motion.**
- The ALE δu·∇ρ term (which assumes mass flux) let geometry and density drift apart.
- A still column sank 0.27 m.

**Long-run volume drift (2026-12-09).**
- 60 s of stirring + 20 s rest: +4.4% at dial 27, +2.5% at 26.5, roughly linear in spacing.
- 120 s: Euler 4.6% compressed, Verlet 9% expanded.
- Rejected fixes:

  | Attempt | Result |
  |---|---|
  | XSPH off | 13% drift |
  | δ-SPH off | 22% |
  | Antuono renormalized δ-SPH | 18% |
  | Interior anchor toward the spacing-based density | Fixes the interior only. Disorder bias expanded a still column 0.6% and sped the dam-break front 5% |
  | Global volume controller | Integral wind-up inflated the tank 4–14×, because splashing removed the interior and the controller kept its last error |

- SUMMATION cannot drift, but leaves ~670 J of jitter in the tank.

**User report (2026-12-10): in Godot the surface rose to the top of the walls.**
- No scripted pattern reproduced it: random stirring, held attract/repel, lift-and-drop, 10 min runs.
- That led to session recording (`interaction_log`) and `sph_replay`.
- Replay is exact: Godot t = 5.664002 with checksum −292.459937; replay t = 5.664002 with checksum −292.459916.

**Cause, found by replay: free-surface offsets mixed into the bulk.**
- D_i = ρ_i − Σ m W_ij is constant per particle; only δ-SPH and XSPH change it.
- In the first session (45 s), by where particles started:

  | Particles | D at start | D at end |
  |---|---|---|
  | Top layer | ≈ 250 kg/m³ | ≈ 200 |
  | Bottom layers | ≈ 5 | 140–210 |
  | Mean of all particles | 65 | 198 |

- At the end, the bottom band's kernel density was 899 while ρ read 1001. Mean height was +0.13 m and nearest-neighbour spacing +5%. The surface layer still carried ~3 kPa at rest.
- At dial 27 the support (2.5 spacings, 0.82 m) is about the 4-layer depth, so every particle is a surface particle.

**SUMMATION replay of the same session.**
- Volume came back (mean height −0.01 m).
- But ~500 J of jitter remained, the wall guard kept firing, and particles clumped to 0.77× spacing.

**Volume anchor tuning.**
- Relaxation 10 H/c diverged at 7.6 s: one particle's density went 967 → −1283 in one frame.
- 20, 40, 80 and 160 H/c all restored the volume.
- Dam-break front at 0.5 s, dial 24.5: off 0.764, 40 H/c 0.731, 160 H/c 0.751.

**Anchor validation.**

| Check | Anchor off | Anchor on |
|---|---|---|
| Hydrostatic column, probes upper / middle / lower | −3.02 / −1.68 / −0.91% | −3.11 / −1.74 / −0.96% |
| Random stirring, 140 s: bulk kernel/ρ (rest value 0.987) | 1.054 | 0.993 |
| Lift-and-drop cycles, 182 s | — | stable, 0 outside, bulk 0.996 |
| User session 2, 178 s: column volume | 1.70× | 1.001× |
| User session 2: empty cells under the surface | 44% | 12% |
| User session 2: height spread (0.347 m at start) | 0.545 m | 0.354 m |

**Literature (2026-12-10).**
- [CNR sloshing paper, CMAME 2023](https://iris.cnr.it/retrieve/6cac362a-826a-4f10-a1e7-d94f3250729b/1-s2.0-S0045782523007648-main2.pdf): δ diffusion adds secular volume error, and shifting worsens it.
- [DualSPHysics+ Volume Conservation Shifting](https://yiouo.github.io/assets/pdf/SPHERIC2024_Yi.pdf).
- [arXiv 2303.13410](https://www.arxiv.org/abs/2303.13410): artificial compression or expansion to restore volume.
- [SPHERIC 2025](https://spheric2025.upc.edu/wp-content/uploads/2025/05/2025_SPHERIC_Extended_Abstract_Luo-1.pdf): shifting exacerbates expansion and contraction.

## Interact tool and real time
- **Wall trapping.**
  - ADAMI walls only resist through the approaching particle's density rise. Fast splashes lodged particles past the wall surface, δ-SPH diffused their excess density, and they stayed inside the wall layers.
  - Without the `wall_repulsion` guard, random interaction blew up at ~36 s with c 50, ~68 s with c 100, and survived with c 150. So the interactive c rule is about accuracy (Mach), not stability.
- **Interactive speed of sound.** The tool (80 m/s²) drove Mach ~0.3, so auto U now includes it: default tank U 5 → 10 m/s, c 50 → 100, 4 → 6 substeps per frame.
- **"8 fps".** Godot's catch-up spiral: up to 8 physics ticks per frame once a tick costs more than 1/60 s. Fixed by capping at one tick per frame.
- **Real-time profile, default tank:**
  - neighbour rebuild 1.09 ms (39%);
  - wall pressures 0.41 ms (they rebuild the wall–fluid lists);
  - ~10 other passes 0.07–0.24 ms each.

## Particle shifting
- **GLOBAL speed (δ⁺-SPH, U = flow scale)** moved still water: still-tank KE went 0.11 → 2.9 J, and the column offset went −100 → −220 Pa. LOCAL (U = |v_i|) did neither.
- **Free-surface rule.** Removing the normal component using coverage alone (top layers only) inflated a still column by 0.5 m: kernel truncation biases ∇C into the fluid down to depth h. Hence the proximity-based rule (within one support of a surface particle).
- **Without the |du| cap**, the dam break at dial 25.0 diverged at 1.3 s with A = 2 (the Spiky gradient stays large as r → 0). With the cap it is stable from dial 25.5 to 24.5.

## Integrators and the backstop
- Forward Euler on continuity density (both updates from the old state) blew up in 0.1 s.
- VERLET without its second-order corrections is order 1.0.
- With `handle_bounds` at the first fluid layer, it fired on 10–24% of particles per step, capped every integrator at order 1, and faked several "physics" findings.
- Time error on the dam break: Euler 1.00, Verlet 2.01, RK4 3.56 (4.04 with artificial viscosity off).

## Walls
- **No-slip (2026-12-10).** The viscous wall term used the wall particle velocity (0). With supports ~2.5 spacings deep, the first fluid layers see wall particles at 0 instead of the shear profile continued into the wall, so the floor gripped too weakly. Open channel (dial 25.0, ν 0.05, f 0.03): bottom layer 0.040 m/s vs analytic 0.0077; profile misfit 22%. With the Adami ghost velocity 2 v_w − ṽ: bottom 0.0094, misfit 8.5%, effective ν 1.35× real (artificial viscosity). Hydrostatic and dam break unchanged. Towed sphere Cd 1.74 → 2.03.
- MIRROR walls: +11–16% still-water bias, energy injection, and ~17% high in channels ≤ 5 particles wide. ADAMI removes the bias and ~90% of the energy injection.

## Adaptive resolution
- **Interface circulation fix**, adaptive_tank (probes fine block / coarse side / coarse low):

  | Setup | Fine block | Coarse side | Coarse low | KE |
  |---|---|---|---|---|
  | SYMMETRIC, no shifting | −6.7% | −3.2% | −2.1% | 1 J at 6 s |
  | CONSISTENT + GLOBAL shifting | −2.7% | −4.3% | −2.7% | 6 J at 6 s |
  | CONSISTENT + LOCAL A = 2 + orphans | −1.1% | −1.9% | −1.6% | 0.06 J at 15 s |
  | Uniform resolution | −1.1% | −1.0% | −1.1% | 0.11 J at 6 s |

- A refined region 0.2 m under the surface diverged in 0.2 s until the consistent blend was faded out near the surface.
- **Orphans.** A fine particle at the free surface went into tension (−18 kPa), its density collapsed 992 → 445 in one frame, and it was ejected at 10 m/s. Now it is absorbed by the nearest coarser neighbour.
- **Wall sets, wrong turns:**
  - averaged h_ib with fine walls gave 25 m/s² at rest;
  - one mixed wall pushed coarse fluid at 0.4 g.
- **adaptive_wall, 10 s** (probes fine floor / fine wall / coarse floor / above):
  - adaptive: −1.7 / −2.2 / −2.7 / −4.8%, KE 0.11 J;
  - uniform: −2.5 / −0.6 / −2.6 / −4.6%.
- **Speed:**
  - Level 1 is 1.2 s per frame vs 1.6 uniform-fine (60k particles).
  - 155 vs 67 neighbours, 4–13× right after a split.
  - LEVELED search was 3–11% slower than BASE_GRID.
- **h blend width** (refined-block error, neighbours, wall time):

  | Width | Refined-block error | Neighbours | Wall time |
  |---|---|---|---|
  | 0 | −6.5% | 56 | 69 s |
  | 0.5 | −3.2% | 93 | 82 s |
  | 1 | −1.1% | 121 | 101 s |
  | 2 | −1.5% | 149 | 115 s |

- **Multirate:**
  - adaptive_tank 10 s: probes −1.31 / −2.17 / −1.69%, no speed gain;
  - 4×4 m tank: 114 → 102 s;
  - dynamic scheduling alone: 126 → 114 s;
  - masking walls on mid substeps and dynamic CSR chunks: no change;
  - the first version, which reused stale accelerations, diverged at 2.5 s.
- **split_h_factor**, adaptive_tank 6 s: 0.5 gives −1.06 / −1.64 / −1.51%; 0.9 gives −1.21 / −1.89 / −1.48%.

## Bodies
- Reference point at the nominal centre (not the lattice-volume centroid) gave a spurious 15 N·m hydrostatic torque.
- Sphere buoyancy 655 N vs 642 analytic: the lattice-sampled volume is +2%.
- Towed sphere Cd: 1.63 before continuity lost L, 1.74 after.
- With gravity's c = 52 m/s the towed sphere gave Cd 11.5, the standard curve at Re_eff 2.6. This confirmed ν_art = α c h / 10.
- Vehicle fit smoke run (r 0.2 m, L 1.2 m, dial 25.0): yaw added inertia 14.7 kg m² vs slender-body 18.1; surge added mass 46 kg (displaced mass 151 kg).

## Calibration study, laptop sizes (2026-12-09)
- **Hydrostatic:** at s/L 0.11 → 0.044, errors 4.4, 2.2, 1.8, 1.8%. The provisional default (C 2.5, p 1) overestimates ~10×.
- **Sphere drag at Re 50:** dial 25.1 / 24.8 gives +7.9 / +5.6% with ~10% blockage.
- **Time-error coefficients:** Euler 0.0229, Verlet 0.00238, RK4 0.0042.
- **Dam-break front at T = 3:** Z = 2.05 / 2.51 / 2.97 for dials 25.5 / 25.0 / 24.5. Ritter bound 5.24.
- **Adaptive vs uniform:** refined block −1.30% vs −1.35%.

## Wetting and vorticity confinement (2026-12-10)
- Contact angle, first sign error: the turned normal used +n_w cos θ, which reversed the response (60° beaded to 167°, 120° spread to 58°). The inward normal of a film (θ → 0) faces the solid, so it is −n_w cos θ.
- Non-wetting drops lifted off the floor even when overdamped (KE 2.9 J at μ = 50) until the normal part of the contact-line force was handed to the solid.
- Sweep, set → settled (cap ~6 particles high, g 0.05, σ 20, μ 50, 6 s): 0→31, 30→36, 60→60, 90→82, 120→100, 150→83, 180→80. With g = 0 a 120° drop bounced off the floor (surface energy into motion).
- Taylor–Green (dial 25, 12³, U 0.1, ν 1e-3, auto α), effective ν/real by ε: 0: 1.33; 0.005: 1.31; 0.01: 1.29; 0.02: 1.26; 0.05: 1.14; 0.1: 0.88; 0.5: −0.62 (energy grows).

## Thrusters (2026-12-10)
- First swirl version used radii from the disk axis: with an asymmetric particle sample the tangential forces summed to a sideways force (fluid momentum 8.5e-5 kg m/s sideways after 0.5 s at T 2 N, Q 0.1 N m). Measuring radii from the weighted centroid of the sampled particles makes it a pure torque (1e-16).
- Bollard (periodic 3.0 x 1.2 x 1.2 m, 14.6k particles, R 0.2 m = 3 spacings, T 10 N, averaged 2-3 s): induced 0.2232 m/s vs 0.1995 theory (+12%; the periodic row of disks blocks 9%).
- Free box (0.4 x 0.2 x 0.2 m, neutral) + stern disk (R 0.12 m, 2 N), g = 0, 1 s: hull moved 0.050 m at 0.092 m/s; momentum hull 1.478, fluid -1.478.
- thruster_tank.cfg (dial 26.5, R 0.45 m = 2.1 spacings, 200 N): peak speed 0.25 m/s at 4 s vs ~0.4 induced / 0.8 wake from theory.
- Propeller (D 0.3 m, 120 rpm, K_T = 0.4 - 0.4 J, K_Q = 0.05 - 0.04 J, periodic 16x10x10, 1.5 s): bollard V_a 0.055 m/s, J 0.093, T 11.76 N vs 12.96 N at J = 0 on the curve; current 0.324 m/s: V_a 0.304 (-6%), J 0.507 (nominal 0.540), T 6.40 N.

## Water presets and stratification (2026-12-10)
- Data search: both ITTC 7.5-02-01-03 PDF links were 404; the deswater.com "paper" is only the abstract page. Values come from Engineering ToolBox tables (seawater S = 35 g/kg: 0-30 C density 1028..1022, mu 1.89e-3..0.87e-3; fresh: density 999.85 (0.1 C) .. 995.65 (30 C), mu 1.7914e-3 (0.01 C) .. 0.7972e-3 (30 C)).
- First stratified buoyancy test: a box 0.2 m tall at 0.1 m spacing (0.8 h) rose toward the surface (1015 kg/m^3 is inside the ~2% lattice volume error), then the fluid force went to exactly 0 as it sank back: fluid passed through the 2-layer body; the body spun up and fell through the floor (no body-wall contact). Same in uniform water: a resolution limit, not stratification.
- With a resolved body (0.32 m at 0.08 m) and 1000/1100 layers, a 1050 body sank through the heavy layer until boundary masses followed the local rest density (uniform m_b = 1000 V next to 1100 water makes the buoyancy 9% low). After: settles near the interface; by 30 s it creeps to -0.23 m with a shell of entrained water averaging 1047 kg/m^3 (mu = 20 Pa s), far-field interface at 0.017.
- thermocline_tank.cfg (SEA, 25 C over 10 C), 4 s: deep probe -0.37%, upper -3.15% (usual surface offset).

## Body guard and contact (2026-12-12)
- Trying to reproduce the 2026-12-10 thin-body leak for a test: the same thin free box (0.8 h, 1015 kg/m^3, mu 5) no longer leaked with the guard off (0 particles more than 0.4 s inside, fluid force never below 136 N over 6 s): the original collapse was chaotic and round-off changes since then avoid it.
- A water column on a one-layer fixed plate, resting or dropped from 0.4 m: no leak with or without the guard (pressure holds it; the falling columns land on the plate's lattice columns).
- A lone particle fired at a gap between plate particles at 5, 10, 20, 40 m/s: repelled 1.5-4.4 spacings before the plate, guard on or off (its continuity density rises on approach). So the guard is a safety net for slow seepage, tested by its contract (exact reaction, idle at rest).
- Dense box (2500 kg/m^3, 0.32 m, 4 particles thick) dropped at dial 25.2: rests at y -0.858 (ideal -0.84), contact force 1754 N = weight 804 + top pressure 950 (no water under it). Two boxes stack: y -0.819 and -0.493.

## Wave maker (2026-12-12)
- Flume (configs/wave_flume.cfg, dial 24.62, 7.2k particles, 9 s in 65-85 s wall): linear theory k 3.08, wavelength 2.04 m, phase speed 1.70 m/s, Biesel H/S 1.42 -> H 0.114 m.
- Gauge v1 (top of the highest particle within s/2 of the line): dropouts to -0.14/-0.17 m when the thin column was empty. v2 (kernel fluid fraction = 1/2 on the vertical line): clean, still water 0.4999.
- Auto c 49 m/s: period 1.203 s, phase speed 1.741 m/s, wavelength 2.094 m, H 0.076 / 0.065 m at 1.3 / 1.8 m (2 sqrt2 std), crest-trough 0.088 / 0.072.
- characteristic_speed 2 (c 20): period 1.194 s, phase speed 1.709, wavelength 2.041, H 0.089 / 0.082, crest-trough 0.095 / 0.088. Decay between gauges 8% vs 10% predicted by exp(-2 nu_art k^2 t) with nu_art = alpha c h / 10 = 0.0124 m^2/s; extrapolated to the paddle ~Biesel.
- Sponge (last 2 m, S 5, 15 s, c 20): wave height in 11-15 s / 4-8 s: no sponge g1 0.81, g2 1.14; sponge 0.98, 0.98 (13 s test: 0.99, 0.96). With the sponge in wave_flume.cfg the flume test still reads phase speed 1.697 m/s, wavelength 2.014 m.
