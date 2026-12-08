#pragma once
// Measuring the model on the actual scene and machine, then planning the
// accuracy knobs for a goal.
//
// 1. TIME ERROR (trajectory Richardson). Probes average away the time-step
//    error, because spatial noise is far larger in a pressure reading, but
//    integration error is still there: it scales as dt^p. So it is measured
//    directly. From one starting state, run a short horizon at dt, dt/2 and
//    dt/4 and compare every particle BY ID:
//        d1 = rms|x(dt) - x(dt/2)|,  d2 = rms|x(dt/2) - x(dt/4)|
//        observed order p = log2(d1/d2),  error of x(dt) ~ d1 / (1 - 2^-p)
//    The error is expressed per flow time (L/U) as a fraction of L, the same
//    "relative error" currency as the rest of the budget, then fitted to
//    e_time = C (U dt / spacing)^p for each integrator.
//
// 2. COST MODEL. seconds_per_particle_eval is measured by timing evaluate()
//    on a small version of the scene (fluid particles + 1/4 weight per wall
//    particle). Cost per simulated second =
//        spe * particles * (evaluations/step) * (steps per simulated second).
//
// 3. PLANNER. Greedy marginal search, as in a knapsack/Lagrangian optimum.
//    Start from the cheapest valid settings and repeatedly apply the single
//    knob change with the largest error reduction per unit of extra compute
//    (particle size, stiffness, time step), for each integrator, until:
//      TARGET_ERROR:   total estimated error <= target   (minimize compute), or
//      TARGET_FPS / TARGET_COMPUTE: the next change would exceed the compute
//                      budget                            (minimize error).
//    Knobs you set by hand stay fixed.

#include <string>
#include <vector>

#include "sph/params.hpp"
#include "sph/solver.hpp"

namespace sph {

struct TimeErrorMeasurement {
    Integrator integrator = Integrator::SYMPLECTIC_EULER;
    real dt = 0, horizon = 0;
    real d1 = 0, d2 = 0;          // rms position differences [m]
    real observed_order = 0;      // log2(d1/d2); not meaningful if !resolved
    bool resolved = false;        // differences above roundoff and shrinking
    real relative_error = 0;      // per flow time, fraction of L, at this dt
    TimeModel model;              // fitted coeff and order used
};

// Runs copies of `start` (never modifies it).
TimeErrorMeasurement measure_time_error(const Solver& start, Integrator it, real dt, real horizon);

struct CostModel {
    real seconds_per_particle_eval = 0;
    real seconds_per_evaluation_fixed = 0;  // per evaluate(), independent of N (threads, table clear)
};

struct ParticleEstimate {
    real fluid = 0, wall = 0;
    real weighted() const { return fluid + 0.25 * wall; }  // walls are cheaper per evaluation
};
ParticleEstimate estimate_particles(const SimParams& p, const FluidSpec& spec);
// Wall-clock seconds per simulated second for RESOLVED params (no auto knobs left).
real estimate_cost_per_sim_second(const SimParams& resolved, const FluidSpec& spec, const CostModel& cost);

struct PlanResult {
    bool ok = false;
    std::string message;
    real predicted_error = 0;
    real predicted_cost_per_sim_second = 0;  // wall s per sim s
};

// Startup preparation for any run (sph_run, Godot, ...):
//  - measures machine speed (if needed) and the time-error model (if
//    p.calibrate_time_error) on a small copy of the scene,
//  - plans the knobs for p.balance_mode (no-op for DIAL),
// writing the results into p. Returns a human-readable report.
std::string prepare_accuracy(SimParams& p);

// The planner alone (used by prepare_accuracy; exposed for tests/tools).
PlanResult plan_accuracy(SimParams& p, const CostModel& cost);

}  // namespace sph
