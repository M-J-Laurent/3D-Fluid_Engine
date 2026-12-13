#pragma once
// Sensor probes: named measurement points/regions inside the fluid.
//
//   POINT probe: Shepard-normalized SPH interpolation at a position
//       A(x) = sum_j V_j A_j W(x - x_j) / sum_j V_j W(x - x_j),   V_j = m_j / rho_j
//     plus two error indicators that say how trustworthy that estimate is:
//       coverage     = sum_j V_j W           (1 = full kernel support; < 1 near a
//                                             free surface or wall, i.e. truncated)
//       consistency  = |sum_j V_j (x_j - x) W| / h  (0 = first-order consistent;
//                                             > 0 = lopsided particle neighbourhood)
//   BOX probe: plain averages over the fluid particles inside an axis-aligned box.
//   GAUGE probe (wave gauge): free-surface elevation at a horizontal position
//       (x, z): where the kernel-weighted fluid fraction along the vertical line
//       falls through 1/2, minus the initial still-water level. For regular
//       waves the height is H ~ 2 sqrt(2) std(elevation) (or max - min).
//
// Each probe samples at its own rate, keeps running statistics (mean, std,
// min, max, standard error) and an optional REFERENCE: a constant value from
// theory or experiment, or HYDROSTATIC (rho0 * g * depth below the initial
// free surface). Then every reading carries its error against the real world.

#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

#include "sph/vec3.hpp"

namespace sph {

enum class ProbeKind { POINT, BOX, GAUGE };
enum class ProbeField { DENSITY, PRESSURE, SPEED, ELEVATION };
enum class ProbeReference { NONE, CONSTANT, HYDROSTATIC };

struct ProbeSpec {
    std::string name;
    ProbeKind kind = ProbeKind::POINT;
    Vec3 position{};            // POINT
    Vec3 box_min{}, box_max{};  // BOX
    real sample_rate_hz = 30;   // <= 0: every substep
    real stats_start_time = 0;  // samples before this time are recorded but not in the statistics (settling)
    ProbeReference reference = ProbeReference::NONE;
    ProbeField reference_field = ProbeField::PRESSURE;
    real reference_value = 0;   // CONSTANT
};

const char* to_string(ProbeKind k);
const char* to_string(ProbeField f);
// Parses "name kind coords... [rate=Hz] [start=s] [ref=hydrostatic] [ref_<field>=value]".
//   point: name point x y z ...        box: name box x0 y0 z0 x1 y1 z1 ...
//   gauge: name gauge x z ...
bool parse_probe_spec(const std::string& text, ProbeSpec& out, std::string* err);
std::string format_probe_spec(const ProbeSpec& s);

// Welford running statistics.
struct RunningStat {
    long long n = 0;
    real mean = 0;
    real m2 = 0;
    real min = std::numeric_limits<real>::infinity();
    real max = -std::numeric_limits<real>::infinity();

    void add(real x);
    real variance() const { return n > 1 ? m2 / (n - 1) : 0; }
    real stddev() const;
    // Standard error of the mean, assuming independent samples. Consecutive
    // samples are correlated, so treat this as a LOWER bound on the uncertainty.
    real std_error() const;
};

struct ProbeSample {
    real time = 0;
    real density = 0;     // [kg/m^3]
    real pressure = 0;    // [Pa]
    Vec3 velocity{};      // [m/s]
    real coverage = 0;    // POINT: kernel coverage; BOX: fluid volume fraction of the box
    real consistency = 0; // POINT only
    real elevation = 0;   // GAUGE: free surface above the still-water level [m]
    int particles = 0;    // particles contributing
    real reference = 0;   // expected value of the reference field (if any)
    bool has_reference = false;

    real field(ProbeField f) const;
};

struct Probe {
    ProbeSpec spec;
    real next_sample_time = 0;
    ProbeSample last;
    bool has_sample = false;
    std::vector<ProbeSample> history;
    bool keep_history = true;
    RunningStat density, pressure, speed, coverage, elevation;
    RunningStat error;  // sample - reference, for the reference field

    void record(const ProbeSample& s);
    void reset_stats();
};

// Probes, looked up by name.
class ProbeSet {
public:
    bool add(const ProbeSpec& spec);  // false if the name exists or is empty
    bool remove(const std::string& name);
    Probe* find(const std::string& name);
    const Probe* find(const std::string& name) const;
    std::vector<Probe>& all() { return probes_; }
    const std::vector<Probe>& all() const { return probes_; }
    bool empty() const { return probes_.empty(); }

private:
    void reindex();
    std::vector<Probe> probes_;
    std::unordered_map<std::string, size_t> index_;
};

}  // namespace sph
