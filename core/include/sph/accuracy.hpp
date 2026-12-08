#pragma once
// Accuracy dial + accuracy-balancing knobs: one framework.
//
// order_of_inacuracy is the single "how inaccurate vs real life" dial. It sets
// the particle size directly. Every other accuracy knob marked `auto` is then
// chosen so that ITS error stays a fixed fraction (balance_fraction) of the
// spatial error: no error source dominates, and none gets compute that wouldn't
// show up in the result.
//
// Each error source is modelled as   relative error ~ C * (measure)^p
// with C, p from calibration (sph_study + probe references). Until the full
// calibration study runs (planned after the integrator, adaptive resolution,
// surface cohesion and surface/wall fixes are in) the estimates are labelled:
//   theory      - follows from the equations (e.g. compressibility ~ Mach^2)
//   provisional - fitted to the few measurements we have
//   bound       - an upper bound (the effect was below measurement noise)
//   unquantified- a known error source we can't estimate yet
// Known error sources with no knob yet are listed too, so the budget never
// hides what is missing.
//
// Adding a feature that changes the error (integrator, delta-SPH, adaptive
// resolution, cohesion...) = add its knob to SimParams/AutoKnobs, a rule in
// balance_accuracy(), and an ErrorSource entry.

#include <string>
#include <vector>

#include "sph/fluid_spec.hpp"
#include "sph/params.hpp"

namespace sph {

enum class ErrorBasis { THEORY, PROVISIONAL, BOUND, UNQUANTIFIED };
const char* to_string(ErrorBasis b);

struct ErrorSource {
    std::string name;       // what goes wrong, e.g. "spatial discretization"
    std::string knob;       // the parameter that controls it ("" = no knob yet)
    std::string setting;    // the value in use, human-readable
    bool automatic = false; // set by the dial (auto) or by the user (manual)
    bool controlled = true; // false: known source with no knob yet
    real estimate = 0;      // relative error vs reality (0.1 = 10%); < 0 = unknown
    ErrorBasis basis = ErrorBasis::THEORY;
    std::string note;       // where the model/number comes from
};

struct AccuracyBudget {
    real dial = 0;              // order_of_inacuracy
    real spacing = 0;           // particle spacing [m]
    real smoothing_radius = 0;  // h [m]
    real length_scale = 0;      // L: characteristic length (fluid depth) [m]
    real speed_scale = 0;       // U: characteristic speed [m/s]
    real balance_fraction = 0;
    std::vector<ErrorSource> sources;
    real total_estimate = 0;    // sum of the quantified estimates (conservative)

    std::string report() const;  // multi-line, human-readable
};

// Resolves every `auto` knob in p from the dial (in place) and returns the
// error budget for the resulting settings. Manual knobs are kept as set but
// still get an error estimate.
AccuracyBudget balance_accuracy(SimParams& p, const FluidSpec& spec);

}  // namespace sph
