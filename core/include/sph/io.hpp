#pragma once
// Particle / probe data export. CSV is enough at the current particle counts.
// A binary format can be added when runs get large.

#include <string>

#include "sph/probes.hpp"
#include "sph/solver.hpp"

namespace sph {

// One row per particle: id,x,y,z,vx,vy,vz,density,pressure,mass  (SI units)
bool write_frame_csv(const Solver& solver, const std::string& path, std::string* err);

// Header line for stats rows (no trailing newline).
std::string stats_csv_header();
// One stats row: frame,time,substeps,... (no trailing newline).
std::string stats_csv_row(long long frame, double time, int substeps, double cfl_ratio, const SimStats& s);

// Full sample history of one probe: time,density,pressure,vx,vy,vz,speed,coverage,consistency,particles[,reference,error]
bool write_probe_csv(const Probe& probe, const std::string& path, std::string* err);

// One-line summaries: mean +- std (std error), and error vs reference if it has one.
std::string probe_summary_header();
std::string probe_summary_row(const Probe& probe);
std::string probe_summary_text(const Probe& probe);  // human-readable

}  // namespace sph
