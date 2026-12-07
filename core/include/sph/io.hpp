#pragma once
// Particle data export. CSV is enough at the current particle counts. A
// binary format can be added when runs get large.

#include <string>

#include "sph/solver.hpp"

namespace sph {

// One row per particle: id,x,y,z,vx,vy,vz,density,pressure,mass  (SI units)
bool write_frame_csv(const Solver& solver, const std::string& path, std::string* err);

// Header line for stats rows (no trailing newline).
std::string stats_csv_header();
// One stats row: frame,time,substeps,... (no trailing newline).
std::string stats_csv_row(long long frame, double time, int substeps, const SimStats& s);

}  // namespace sph
