#include "sph/io.hpp"

#include <cmath>
#include <cstdio>

namespace sph {

bool write_frame_csv(const Solver& solver, const std::string& path, std::string* err) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) {
        if (err) *err = "cannot write '" + path + "'";
        return false;
    }
    std::fputs("id,x,y,z,vx,vy,vz,density,pressure,mass\n", f);
    for (int i = 0; i < solver.num_of_particles(); ++i) {
        const Vec3& p = solver.positions[i];
        const Vec3& v = solver.velocities[i];
        std::fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", i, p.x, p.y, p.z, v.x, v.y,
                     v.z, solver.densities[i], solver.pressures[i], solver.masses[i]);
    }
    const bool ok = std::fclose(f) == 0;
    if (!ok && err) *err = "error closing '" + path + "'";
    return ok;
}

std::string stats_csv_header() {
    return "frame,time,substeps,cfl_ratio,particles,avg_density,min_density,max_density,avg_pressure,max_pressure,"
           "max_speed,min_neighbors,avg_neighbors,max_neighbors,above_domain,non_finite,"
           "kinetic_energy,potential_energy,internal_energy,max_compression,mach_number,top_y,front_x";
}

std::string stats_csv_row(long long frame, double time, int substeps, double cfl_ratio, const SimStats& s) {
    char buf[768];
    std::snprintf(buf, sizeof buf,
                  "%lld,%.9g,%d,%.4g,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%.4g,%d,%d,%d,%.9g,%.9g,%.9g,%.6g,%.6g,%.6g,%.6g", frame,
                  time, substeps, cfl_ratio, s.num_particles, s.avg_density, s.min_density, s.max_density,
                  s.avg_pressure, s.max_pressure, s.max_speed, s.min_neighbors, s.avg_neighbors, s.max_neighbors,
                  s.above_domain, s.non_finite, s.kinetic_energy, s.potential_energy, s.internal_energy,
                  s.max_compression, s.mach_number, s.top_y, s.front_x);
    return buf;
}

bool write_probe_csv(const Probe& probe, const std::string& path, std::string* err) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) {
        if (err) *err = "cannot write '" + path + "'";
        return false;
    }
    const bool ref = probe.spec.reference != ProbeReference::NONE;
    const bool gauge = probe.spec.kind == ProbeKind::GAUGE;
    std::fprintf(f, "time,density,pressure,vx,vy,vz,speed,coverage,consistency,particles%s%s\n",
                 gauge ? ",elevation" : "", ref ? ",reference,error" : "");
    for (const ProbeSample& s : probe.history) {
        std::fprintf(f, "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.6g,%.6g,%d", s.time, s.density, s.pressure,
                     s.velocity.x, s.velocity.y, s.velocity.z, s.velocity.length(), s.coverage, s.consistency,
                     s.particles);
        if (gauge) std::fprintf(f, ",%.9g", s.elevation);
        if (ref) std::fprintf(f, ",%.9g,%.9g", s.reference, s.field(probe.spec.reference_field) - s.reference);
        std::fputc('\n', f);
    }
    const bool ok = std::fclose(f) == 0;
    if (!ok && err) *err = "error closing '" + path + "'";
    return ok;
}

std::string probe_summary_header() {
    return "name,kind,x,y,z,samples,density_mean,density_std,pressure_mean,pressure_std,pressure_stderr,"
           "speed_mean,coverage_mean,reference_field,reference_mean,error_mean,error_std,relative_error";
}

namespace {
// Mean reference = mean(sample) - mean(error), valid because error = sample - reference.
real reference_mean(const Probe& pr) {
    const RunningStat* f = pr.spec.reference_field == ProbeField::DENSITY    ? &pr.density
                           : pr.spec.reference_field == ProbeField::PRESSURE ? &pr.pressure
                                                                              : &pr.speed;
    return f->mean - pr.error.mean;
}
}  // namespace

std::string probe_summary_row(const Probe& pr) {
    char buf[768];
    const bool ref = pr.error.n > 0;
    const real rm = ref ? reference_mean(pr) : 0;
    std::snprintf(buf, sizeof buf, "%s,%s,%.6g,%.6g,%.6g,%lld,%.9g,%.6g,%.9g,%.6g,%.6g,%.6g,%.4g,%s,%.9g,%.6g,%.6g,%.6g",
                  pr.spec.name.c_str(), to_string(pr.spec.kind), pr.spec.position.x, pr.spec.position.y,
                  pr.spec.position.z, pr.pressure.n, pr.density.mean, pr.density.stddev(), pr.pressure.mean,
                  pr.pressure.stddev(), pr.pressure.std_error(), pr.speed.mean, pr.coverage.mean,
                  ref ? to_string(pr.spec.reference_field) : "", rm, ref ? pr.error.mean : 0.0,
                  ref ? pr.error.stddev() : 0.0, ref && rm != 0 ? pr.error.mean / std::fabs(rm) : 0.0);
    return buf;
}

std::string probe_summary_text(const Probe& pr) {
    char buf[512];
    if (pr.spec.kind == ProbeKind::GAUGE) {
        std::snprintf(buf, sizeof buf,
                      "probe %-12s gauge n=%-5lld elevation mean %+.4f m, std %.4f m, range [%+.4f, %+.4f]: "
                      "wave height ~%.4f m (2 sqrt2 std), %.4f m (max - min)",
                      pr.spec.name.c_str(), pr.elevation.n, pr.elevation.mean, pr.elevation.stddev(),
                      pr.elevation.n ? pr.elevation.min : 0.0, pr.elevation.n ? pr.elevation.max : 0.0,
                      2 * std::sqrt(2.0) * pr.elevation.stddev(),
                      pr.elevation.n ? pr.elevation.max - pr.elevation.min : 0.0);
        return buf;
    }
    int n = std::snprintf(buf, sizeof buf, "probe %-12s %-5s n=%-5lld p=%.6g +- %.3g Pa (sem %.2g)  rho=%.6g  coverage=%.3f",
                          pr.spec.name.c_str(), to_string(pr.spec.kind), pr.pressure.n, pr.pressure.mean,
                          pr.pressure.stddev(), pr.pressure.std_error(), pr.density.mean, pr.coverage.mean);
    if (pr.error.n > 0 && n > 0 && n < static_cast<int>(sizeof buf)) {
        const real rm = reference_mean(pr);
        std::snprintf(buf + n, sizeof buf - n, "  | %s ref=%.6g  error=%+.4g (%+.2f%%)", to_string(pr.spec.reference_field),
                      rm, pr.error.mean, rm != 0 ? 100.0 * pr.error.mean / std::fabs(rm) : 0.0);
    }
    return buf;
}

}  // namespace sph
