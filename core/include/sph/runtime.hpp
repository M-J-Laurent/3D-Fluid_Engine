#pragma once

#include <string>

namespace sph {

// Process defaults that keep a desktop machine usable while the sim runs.
// Measured 2026-12-09: runs using every hardware thread at normal priority
// (sometimes two at once) froze the laptop until a hard power-off. OpenMP
// worker threads also spin-wait between parallel loops, so a saturated
// machine leaves nothing for the desktop.
//
//  threads:  > 0 = exactly that many. 0 = OMP_NUM_THREADS if set (HPC job
//            scripts), else all hardware threads minus 2.
//  low_priority: run below normal priority (Windows BELOW_NORMAL, POSIX nice
//            10). The desktop always wins; throughput on an otherwise idle
//            machine is unchanged.
// Returns a one-line description of what was applied.
std::string apply_runtime_defaults(int threads, bool low_priority);

}  // namespace sph
