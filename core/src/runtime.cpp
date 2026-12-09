#include "sph/runtime.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <sys/resource.h>
#endif

namespace sph {

std::string apply_runtime_defaults(int threads, bool low_priority) {
    std::string what;
#ifdef _OPENMP
    const char* env = std::getenv("OMP_NUM_THREADS");
    if (threads > 0) {
        omp_set_num_threads(threads);
        what = "threads=" + std::to_string(threads) + " (requested)";
    } else if (env && *env) {
        what = "threads=" + std::to_string(omp_get_max_threads()) + " (OMP_NUM_THREADS)";
    } else {
        const int hw = omp_get_num_procs();
        const int t = std::max(1, hw - 2);
        omp_set_num_threads(t);
        what = "threads=" + std::to_string(t) + " of " + std::to_string(hw) + " (2 left free)";
    }
#else
    (void)threads;
    what = "threads=1 (no OpenMP)";
#endif
    if (low_priority) {
#ifdef _WIN32
        const bool ok = SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS) != 0;
#else
        const bool ok = setpriority(PRIO_PROCESS, 0, 10) == 0;
#endif
        what += ok ? ", priority below normal" : ", priority unchanged (not permitted)";
    } else {
        what += ", priority normal";
    }
    return what;
}

}  // namespace sph
