#pragma once
// Spatial hash: the engine's particle-access data structure.
//
// After Green (2010, "Particle Simulation using CUDA") and Ihmsen et al.
// (2011), the method behind Sebastian Lague's fluid videos:
//   1. every particle gets its exact integer cell c = floor(x / cell_size)
//      (int32 per axis: unbounded space in practice, +-2^31 cells);
//   2. the cell is hashed into a table whose size depends on the PARTICLE
//      COUNT (power of two >= 2N), not on the domain: infinite, sparse space
//      with O(N) memory;
//   3. a counting sort by bucket (count -> exclusive prefix sum -> stable
//      scatter) gives the PACKED LIST: particle indices grouped by bucket, with
//      bucket b occupying sorted[ bucket_start[b] .. bucket_start[b+1] ).
// Particles in a bucket are filtered by exact cell, so hash collisions only
// cost a comparison: never a wrong or duplicated neighbour.
//
// Everything is O(N), with no comparison sort and no binary search: each step
// is one standard GPU kernel (hash, atomic count, scan, scatter). On the CPU
// the scatter is stable, so the order is deterministic.
//
// The solver additionally REORDERS particle data into this order each step
// (see Solver::sort_particles) so neighbours are adjacent in memory.

#include <cmath>
#include <cstdint>
#include <vector>

#include "sph/periodic.hpp"
#include "sph/vec3.hpp"

namespace sph {

struct Int3 {
    int32_t x = 0, y = 0, z = 0;
    bool operator==(const Int3& o) const { return x == o.x && y == o.y && z == o.z; }
    bool operator!=(const Int3& o) const { return !(*this == o); }
};

class SpatialHash {
public:
    // Hashes every position into cells of size cell_size. min_table_size lets
    // tests force a tiny table (many collisions); 0 = automatic (>= 2N).
    void build(const std::vector<Vec3>& positions, real cell_size, size_t min_table_size = 0);

    // After the caller reordered its particle data by sorted_indices(): make
    // the structure match the new order (sorted becomes the identity).
    void adopt_sorted_order();

    Int3 cell_of(const Vec3& p) const {
        return {to_cell(p.x), to_cell(p.y), to_cell(p.z)};
    }
    uint32_t bucket_of(const Int3& c) const {
        // Teschner et al. (2003) primes; unsigned arithmetic wraps by design.
        const uint32_t h = static_cast<uint32_t>(c.x) * 73856093u ^ static_cast<uint32_t>(c.y) * 19349663u ^
                           static_cast<uint32_t>(c.z) * 83492791u;
        return h & table_mask_;
    }

    // Particle index -> its cell (as computed at build time).
    const std::vector<Int3>& particle_cells() const { return particle_cell_; }
    // The packed list: particle indices grouped by bucket.
    const std::vector<int32_t>& sorted_indices() const { return sorted_; }
    const std::vector<int32_t>& bucket_start() const { return bucket_start_; }
    size_t table_size() const { return table_mask_ + 1; }
    real cell_size() const { return cell_size_; }
    size_t size() const { return particle_cell_.size(); }

    // Periodic boundaries: queries also search the periodic images of the query
    // point, and distances use the minimum image. Kept across build() calls.
    void set_periodicity(const Periodicity& p) { periodic_ = p; }
    const Periodicity& periodicity() const { return periodic_; }

    // f(j) for every particle exactly in cell c.
    template <typename F>
    void for_each_in_cell(const Int3& c, F&& f) const {
        if (particle_cell_.empty()) return;
        const uint32_t b = bucket_of(c);
        for (int32_t k = bucket_start_[b]; k < bucket_start_[b + 1]; ++k) {
            const int32_t j = sorted_[k];
            if (particle_cell_[j] == c) f(j);
        }
    }

    // f(j) for every particle with |x_j - p| < radius (any radius).
    template <typename F>
    void for_each_near(const Vec3& p, real radius, const std::vector<Vec3>& positions, F&& f) const {
        if (!periodic_.any()) {
            for_each_near_direct(p, radius, positions, f);
            return;
        }
        // Each partner is found at most once: the domain is longer than two
        // search radii (Solver checks), so only one image of p can reach it.
        periodic_.for_each_image(p, radius, [&](const Vec3& q) { for_each_near_direct(q, radius, positions, f); });
    }

    template <typename F>
    void for_each_near_direct(const Vec3& p, real radius, const std::vector<Vec3>& positions, F&& f) const {
        const real r2 = radius * radius;
        const Int3 lo = cell_of(p - Vec3{radius, radius, radius});
        const Int3 hi = cell_of(p + Vec3{radius, radius, radius});
        for (int32_t x = lo.x; x <= hi.x; ++x)
            for (int32_t y = lo.y; y <= hi.y; ++y)
                for (int32_t z = lo.z; z <= hi.z; ++z)
                    for_each_in_cell({x, y, z}, [&](int32_t j) {
                        if (distance_squared(p, positions[j]) < r2) f(j);
                    });
    }

    // f(j) for every particle inside the axis-aligned box [lo, hi]: the query a
    // collision body uses to find the fluid around it.
    template <typename F>
    void for_each_in_aabb(const Vec3& lo, const Vec3& hi, const std::vector<Vec3>& positions, F&& f) const {
        const Int3 a = cell_of(lo), b = cell_of(hi);
        const long long cells = (long long)(b.x - a.x + 1) * (b.y - a.y + 1) * (b.z - a.z + 1);
        auto inside = [&](const Vec3& q) {
            return q.x >= lo.x && q.y >= lo.y && q.z >= lo.z && q.x <= hi.x && q.y <= hi.y && q.z <= hi.z;
        };
        if (cells > static_cast<long long>(positions.size())) {  // huge box: scanning particles is cheaper
            for (size_t j = 0; j < positions.size(); ++j)
                if (inside(positions[j])) f(static_cast<int32_t>(j));
            return;
        }
        for (int32_t x = a.x; x <= b.x; ++x)
            for (int32_t y = a.y; y <= b.y; ++y)
                for (int32_t z = a.z; z <= b.z; ++z)
                    for_each_in_cell({x, y, z}, [&](int32_t j) {
                        if (inside(positions[j])) f(j);
                    });
    }

    // ---- Level-keyed mode (adaptive resolution) ----
    // Each refinement level gets its own cell size (the largest h present at
    // that level) and the hash key becomes (level, cell). A particle then
    // queries each level's grid with that pair's radius, so the candidates
    // scanned stay proportional to real neighbours at every level. (A single
    // grid sized by the base h makes a level-k particle scan ~8^k times too
    // many.)
    static constexpr int kLevels = 4;
    void build_levels(const std::vector<Vec3>& positions, const std::vector<uint8_t>& levels,
                      const std::vector<real>& h);
    bool leveled() const { return leveled_; }
    real level_max_h(int lv) const { return level_max_h_[lv]; }
    bool level_present(int lv) const { return level_max_h_[lv] > 0; }

    // f(j) for every particle j with |x_j - p| < (h_p + h_j) / 2, across all levels.
    template <typename F>
    void for_each_near_variable(const Vec3& p, real h_p, const std::vector<Vec3>& positions,
                                const std::vector<real>& h, F&& f) const {
        for (int lv = 0; lv < kLevels; ++lv) {
            if (!level_present(lv)) continue;
            const real radius = 0.5 * (h_p + level_max_h_[lv]);
            const real inv = 1 / level_cell_[lv];
            auto cell = [&](real v) { return to_cell_with(v, inv); };
            const Int3 lo{cell(p.x - radius), cell(p.y - radius), cell(p.z - radius)};
            const Int3 hi{cell(p.x + radius), cell(p.y + radius), cell(p.z + radius)};
            for (int32_t x = lo.x; x <= hi.x; ++x)
                for (int32_t y = lo.y; y <= hi.y; ++y)
                    for (int32_t z = lo.z; z <= hi.z; ++z) {
                        const Int3 c{x, y, z};
                        const uint32_t b = bucket_of_level(c, lv);
                        for (int32_t k = bucket_start_[b]; k < bucket_start_[b + 1]; ++k) {
                            const int32_t j = sorted_[k];
                            if (particle_level_[j] != lv || particle_cell_[j] != c) continue;
                            const real hij = 0.5 * (h_p + h[j]);
                            if (distance_squared(p, positions[j]) < hij * hij) f(j);
                        }
                    }
        }
    }

private:
    // Cell coordinates are clamped to +-2^30, never INT_MAX: the cell loops run
    // `for (x = lo; x <= hi; ++x)`, and with hi = INT_MAX that ++x overflows,
    // which at -O2 became an endless loop (a diverged run hung in
    // merge_particles, 2026-12-09). 2^30 cells of 1 mm is still 1000 km.
    static constexpr int32_t kMaxCell = 1 << 30;
    uint32_t bucket_of_level(const Int3& c, int lv) const {
        const uint32_t hsh = static_cast<uint32_t>(c.x) * 73856093u ^ static_cast<uint32_t>(c.y) * 19349663u ^
                             static_cast<uint32_t>(c.z) * 83492791u ^ static_cast<uint32_t>(lv) * 2654435761u;
        return hsh & table_mask_;
    }
    static int32_t to_cell_with(real v, real inv) {
        const real c = std::floor(v * inv);
        if (!(c == c)) return 0;
        if (c < -kMaxCell) return -kMaxCell;
        if (c > kMaxCell) return kMaxCell;
        return static_cast<int32_t>(c);
    }
    bool leveled_ = false;
    real level_cell_[kLevels] = {1, 1, 1, 1};
    real level_max_h_[kLevels] = {0, 0, 0, 0};
    std::vector<uint8_t> particle_level_;

    int32_t to_cell(real v) const {
        const real c = std::floor(v * inv_cell_size_);
        if (!(c == c)) return 0;  // NaN: park it; the solver reports non-finite state
        if (c < -kMaxCell) return -kMaxCell;
        if (c > kMaxCell) return kMaxCell;
        return static_cast<int32_t>(c);
    }

    real cell_size_ = 1;
    Periodicity periodic_;
    real inv_cell_size_ = 1;
    uint32_t table_mask_ = 0;
    std::vector<Int3> particle_cell_;    // per particle index
    std::vector<uint32_t> particle_bucket_;
    std::vector<int32_t> bucket_start_;  // size table_size + 1 (exclusive prefix sum)
    std::vector<int32_t> sorted_;        // packed list of particle indices
    std::vector<int32_t> cursor_;        // scatter scratch
};

}  // namespace sph
