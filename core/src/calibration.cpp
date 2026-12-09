#include "sph/calibration.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>

#include "sph/accuracy.hpp"

namespace sph {

namespace {

std::string fmt(const char* f, double v) {
    char b[128];
    std::snprintf(b, sizeof b, f, v);
    return b;
}

std::vector<Vec3> positions_by_id(const Solver& s) {
    uint32_t max_id = 0;
    for (uint32_t id : s.particle_ids) max_id = std::max(max_id, id);
    std::vector<Vec3> out(s.num_of_particles() ? max_id + 1 : 0);
    for (int i = 0; i < s.num_of_particles(); ++i) out[s.particle_ids[i]] = s.positions[i];
    return out;
}

real rms_difference(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
    if (a.empty() || a.size() != b.size()) return 0;
    real sum = 0;
    for (size_t i = 0; i < a.size(); ++i) sum += distance_squared(a[i], b[i]);
    return std::sqrt(sum / a.size());
}

real fluid_volume(const SimParams& p) {
    real v = 1;
    for (int a = 0; a < 3; ++a) {
        const real lo = std::max(p.fluid_pos[a] - p.fluid_dim[a] / 2, p.boundary_pos[a] - p.boundary_dim[a] / 2);
        const real hi = std::min(p.fluid_pos[a] + p.fluid_dim[a] / 2, p.boundary_pos[a] + p.boundary_dim[a] / 2);
        v *= std::max(hi - lo, real(0));
    }
    return v;
}

// order_of_inacuracy that gives particle volume V.
real dial_for_volume(real V) { return 27 + std::log10(V / 0.02989); }

}  // namespace

// ---------------------------------------------------------------------------
// Time error

TimeErrorMeasurement measure_time_error(const Solver& start, Integrator it, real dt, real horizon) {
    TimeErrorMeasurement m;
    m.integrator = it;
    m.dt = dt;
    const int n = std::max(2, static_cast<int>(std::lround(horizon / dt)));
    m.horizon = n * dt;
    auto run = [&](real step, int steps) {
        Solver s = start;  // copy: the caller's solver is never touched
        s.set_time_integration(it, start.params().cfl_safety);
        for (int k = 0; k < steps; ++k) s.simulation_step(step);
        return positions_by_id(s);
    };
    const auto a = run(dt, n);
    const auto b = run(dt / 2, 2 * n);
    const auto c = run(dt / 4, 4 * n);
    m.d1 = rms_difference(a, b);
    m.d2 = rms_difference(b, c);

    const AccuracyBudget& bud = start.accuracy_budget();
    const real L = bud.length_scale, U = std::max(bud.speed_scale, real(1e-9));
    const real s = start.spec().particle_spacing;
    const real theory = integrator_order(it);
    // Resolved = differences well above roundoff and actually shrinking with dt.
    m.resolved = std::isfinite(m.d1) && std::isfinite(m.d2) && m.d2 > 1e-12 * L && m.d1 > 1.2 * m.d2;
    m.observed_order = m.resolved ? std::log2(m.d1 / m.d2) : 0;
    const real p = m.resolved ? std::clamp(m.observed_order, real(0.5), real(6)) : theory;
    const real err = m.d1 / (1 - std::pow(2.0, -p));             // Richardson: error of the dt run
    m.relative_error = (err / L) * ((L / U) / m.horizon);          // per flow time, fraction of L
    m.model.order = p;
    m.model.coeff = m.relative_error / std::pow(U * dt / s, p);
    return m;
}

// ---------------------------------------------------------------------------
// Cost model

ParticleEstimate estimate_particles(const SimParams& p, const FluidSpec& spec) {
    ParticleEstimate e;
    const real s = spec.particle_spacing;
    e.fluid = fluid_volume(p) / spec.inacurate_CubicMeter_per_molecule;
    const real layers = std::ceil(spec.smoothing_radius / s);
    const Vec3 d = p.boundary_dim;
    const real area = d.x * d.z + 2 * (d.x + d.z) * d.y;  // floor + 4 sides (no ceiling)
    e.wall = layers * area / (s * s);
    return e;
}

real estimate_cost_per_sim_second(const SimParams& q, const FluidSpec& spec, const CostModel& cost) {
    const real h = spec.smoothing_radius;
    const real dt = q.cfl_safety * h / std::max(q.speed_of_sound + q.velocity_limit, real(1e-9));
    const ParticleEstimate n = estimate_particles(q, spec);
    return (cost.seconds_per_evaluation_fixed + cost.seconds_per_particle_eval * n.weighted()) *
           integrator_evaluations(q.integrator) / dt;
}

// ---------------------------------------------------------------------------
// Planner

PlanResult plan_accuracy(SimParams& p, const CostModel& cost) {
    PlanResult out;
    if (p.balance_mode == BalanceMode::DIAL) {
        out.ok = true;
        return out;
    }
    if (p.balance_mode == BalanceMode::TARGET_FPS) p.physics_hz = std::max(1, static_cast<int>(std::lround(p.target_fps)));
    const real budget = p.balance_mode == BalanceMode::TARGET_FPS
                            ? p.quality_budget_fraction  // physics must keep up with real time, in this share of it
                            : p.balance_mode == BalanceMode::TARGET_COMPUTE
                                  ? p.target_compute_time / std::max(p.sim_duration, real(1e-9))
                                  : std::numeric_limits<real>::infinity();

    // Scales, from a reference budget (they don't depend on the dial).
    SimParams ref = p;
    const AccuracyBudget rb = balance_accuracy(ref, FluidSpec::water(p.order_of_inacuracy, p.smoothing_rad_mult));
    const real L = rb.length_scale, U = rb.speed_scale;
    const real s27 = std::cbrt(0.02989);
    const real dial_coarse = dial_for_volume(std::pow(std::min(L / 4, 100 * s27), 3));  // >= 4 particles across L
    const real dial_fine = 12;
    const bool time_ok = p.error_model.time_calibrated;

    struct Config {
        real dial, cfl, c;
        Integrator it;
        real error = 0, cost = 0;
        SimParams q;
    };
    auto evaluate = [&](Config& k) {
        SimParams q = p;
        q.order_of_inacuracy = k.dial;
        if (p.auto_knobs.integrator) { q.integrator = k.it; q.auto_knobs.integrator = false; }
        if (p.auto_knobs.cfl_safety) { q.cfl_safety = k.cfl; q.auto_knobs.cfl_safety = false; }
        if (p.auto_knobs.speed_of_sound) { q.speed_of_sound = k.c; q.auto_knobs.speed_of_sound = false; }
        const FluidSpec sp = FluidSpec::water(k.dial, q.smoothing_rad_mult);
        const AccuracyBudget b = balance_accuracy(q, sp);  // resolves the remaining auto knobs
        k.error = b.total_estimate;
        k.cost = estimate_cost_per_sim_second(q, sp, cost);
        k.q = q;
    };

    std::vector<Integrator> integrators;
    if (!p.auto_knobs.integrator) integrators = {p.integrator};
    else if (!time_ok) integrators = {Integrator::SYMPLECTIC_EULER};  // uncalibrated: no evidence higher order pays off
    else integrators = {Integrator::SYMPLECTIC_EULER, Integrator::VERLET, Integrator::RK4};

    std::vector<Config> finals;
    for (Integrator it : integrators) {
        Config cur{dial_coarse, 0.4, 10 * U, it, 0, 0, SimParams{}};  // cheapest valid: coarsest, biggest step, softest (Mach 0.1)
        evaluate(cur);
        if (cur.cost > budget) {  // even the cheapest doesn't fit
            finals.push_back(cur);
            continue;
        }
        for (int iter = 0; iter < 4000; ++iter) {
            if (p.balance_mode == BalanceMode::TARGET_ERROR && cur.error <= p.target_error) break;
            std::vector<Config> moves;
            if (cur.dial - 0.05 >= dial_fine) { Config m = cur; m.dial -= 0.05; moves.push_back(m); }
            if (time_ok && p.auto_knobs.cfl_safety && cur.cfl * 0.85 >= 0.05) { Config m = cur; m.cfl *= 0.85; moves.push_back(m); }
            if (p.auto_knobs.speed_of_sound && cur.c * 1.15 <= 1480) { Config m = cur; m.c *= 1.15; moves.push_back(m); }
            const Config* best = nullptr;
            real best_gain = 0;
            for (auto& m : moves) {
                evaluate(m);
                if (m.cost > budget || !(m.error < cur.error)) continue;
                const real dc = m.cost - cur.cost;
                const real gain = dc <= 0 ? std::numeric_limits<real>::infinity() : (cur.error - m.error) / dc;
                if (!best || gain > best_gain) { best = &m; best_gain = gain; }
            }
            if (!best) break;
            cur = *best;
        }
        finals.push_back(cur);
    }

    // Pick the integrator: TARGET_ERROR -> cheapest that meets the target
    // (else the most accurate); budget modes -> most accurate within budget.
    const Config* pick = nullptr;
    for (const auto& f : finals) {
        if (f.cost > budget) continue;
        if (!pick) { pick = &f; continue; }
        if (p.balance_mode == BalanceMode::TARGET_ERROR) {
            const bool fm = f.error <= p.target_error, pm = pick->error <= p.target_error;
            if ((fm && !pm) || (fm && pm && f.cost < pick->cost) || (!fm && !pm && f.error < pick->error)) pick = &f;
        } else if (f.error < pick->error) {
            pick = &f;
        }
    }
    if (!pick) {
        // Nothing fits the budget: fall back to the cheapest and say so.
        pick = &*std::min_element(finals.begin(), finals.end(), [](const Config& a, const Config& b) { return a.cost < b.cost; });
        out.ok = false;
    } else {
        out.ok = p.balance_mode != BalanceMode::TARGET_ERROR || pick->error <= p.target_error;
    }
    p = pick->q;
    out.predicted_error = pick->error;
    out.predicted_cost_per_sim_second = pick->cost;
    out.message = std::string("planned ") + to_string(p.balance_mode) + ": order_of_inacuracy " + fmt("%.3g", pick->dial) +
                  ", " + to_string(p.integrator) + fmt(", cfl %.3g", p.cfl_safety) +
                  fmt(", c %.4g m/s", p.speed_of_sound) + fmt(" -> estimated error %.3g%%", 100 * pick->error) +
                  fmt(", cost %.3g s per simulated s", pick->cost);
    if (p.balance_mode == BalanceMode::TARGET_ERROR && !out.ok)
        out.message += fmt(" (target %.3g%% NOT reached even at the finest dial)", 100 * p.target_error);
    if (p.balance_mode != BalanceMode::TARGET_ERROR && pick->cost > budget)
        out.message += fmt(" (budget %.3g s per simulated s NOT met even at the coarsest settings)", budget);
    return out;
}

// ---------------------------------------------------------------------------
// Startup preparation

std::string prepare_accuracy(SimParams& p) {
    std::string report;
    // Machine speed is always measured if unknown: it is cheap and gives compute-time estimates.
    const bool need_cost = !(p.seconds_per_particle_eval > 0);
    if (need_cost || p.calibrate_time_error) {
        // A small copy of the scene (~1500 fluid particles, never finer than requested).
        SimParams b = p;
        b.probes.clear();
        b.balance_mode = BalanceMode::DIAL;
        b.calibrate_time_error = false;
        const real vol = std::max(fluid_volume(p), real(1e-12));
        b.order_of_inacuracy = std::max(p.order_of_inacuracy, dial_for_volume(vol / 1500));
        Solver bench(b);
        bench.generate_water();
        RealtimeDriver warm(bench);
        for (int f = 0; f < 3; ++f) warm.tick(1.0 / std::max(p.physics_hz, 1));  // leave the initial state

        if (need_cost) {
            // Two sizes, fit  t_eval = fixed + per_particle * N  (fixed = thread start-up,
            // table clearing...). A single small benchmark over-charges every particle.
            auto time_eval = [&](real particles_target, real& weighted) {
                SimParams q = b;
                q.order_of_inacuracy = dial_for_volume(vol / particles_target);
                Solver s(q);
                s.generate_water();
                RealtimeDriver w(s);
                w.tick(1.0 / std::max(p.physics_hz, 1));
                weighted = s.num_of_particles() + 0.25 * s.boundary_positions.size();
                constexpr int kRuns = 5;
                const auto t0 = std::chrono::steady_clock::now();
                for (int k = 0; k < kRuns; ++k) s.evaluate();
                return std::chrono::duration<real>(std::chrono::steady_clock::now() - t0).count() / kRuns;
            };
            real n1 = 0, n2 = 0;
            const real t1 = time_eval(500, n1), t2 = time_eval(4000, n2);
            const real per = n2 > n1 ? std::max((t2 - t1) / (n2 - n1), real(1e-12)) : t2 / std::max(n2, real(1));
            p.seconds_per_particle_eval = per;
            p.seconds_per_evaluation_fixed = std::max(t1 - per * n1, real(0));
            report += fmt("machine: %.3g us per particle evaluation", 1e6 * per) +
                      fmt(" + %.3g ms fixed per evaluation", 1e3 * p.seconds_per_evaluation_fixed) +
                      fmt(" (benchmarks: %.0f", n1) + fmt(" and %.0f weighted particles)\n", n2);
        }
        if (p.calibrate_time_error && bench.num_of_particles() > 0) {
            const real h = bench.smoothing_radius();
            const real dt = 0.4 * h / (bench.params().speed_of_sound + bench.params().velocity_limit);
            report += fmt("time error (trajectory Richardson, horizon %.3g s, ", p.time_calibration_horizon) +
                      fmt("%.0f particles):\n", static_cast<double>(bench.num_of_particles()));
            for (Integrator it : {Integrator::SYMPLECTIC_EULER, Integrator::VERLET, Integrator::RK4}) {
                const TimeErrorMeasurement m = measure_time_error(bench, it, dt, p.time_calibration_horizon);
                p.error_model.time[static_cast<int>(it)] = m.model;
                report += std::string("  ") + to_string(it) + fmt(": rms diffs %.3g", m.d1) + fmt(" / %.3g m", m.d2) +
                          (m.resolved ? fmt(", observed order %.2f", m.observed_order)
                                      : std::string(", unresolved (below roundoff or not shrinking): theory order")) +
                          fmt(", error %.3g of L per flow time at cfl 0.4\n", m.relative_error) +
                          "    config: error_time_coeff_" + to_string(it) + fmt(" = %.6g", m.model.coeff) +
                          "  error_time_order_" + to_string(it) + fmt(" = %.4g\n", m.model.order);
            }
            p.error_model.time_calibrated = true;
        }
    }
    if (p.balance_mode != BalanceMode::DIAL) {
        CostModel cm;
        cm.seconds_per_particle_eval = p.seconds_per_particle_eval;
        cm.seconds_per_evaluation_fixed = p.seconds_per_evaluation_fixed;
        const PlanResult r = plan_accuracy(p, cm);
        report += r.message + "\n";
    }
    return report;
}

}  // namespace sph
