#include "sph/io.hpp"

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
    return "frame,time,substeps,particles,avg_density,min_density,max_density,avg_pressure,max_pressure,"
           "max_speed,min_neighbors,avg_neighbors,max_neighbors,above_domain,non_finite";
}

std::string stats_csv_row(long long frame, double time, int substeps, const SimStats& s) {
    char buf[512];
    std::snprintf(buf, sizeof buf, "%lld,%.9g,%d,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%.4g,%d,%d,%d", frame, time,
                  substeps, s.num_particles, s.avg_density, s.min_density, s.max_density, s.avg_pressure,
                  s.max_pressure, s.max_speed, s.min_neighbors, s.avg_neighbors, s.max_neighbors, s.above_domain,
                  s.non_finite);
    return buf;
}

}  // namespace sph
