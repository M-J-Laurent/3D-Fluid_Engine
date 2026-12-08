#include "sph/spatial_hash.hpp"

#include <algorithm>

namespace sph {

void SpatialHash::build(const std::vector<Vec3>& positions, real cell_size, size_t min_table_size) {
    leveled_ = false;
    cell_size_ = cell_size;
    inv_cell_size_ = 1 / cell_size;
    const int32_t n = static_cast<int32_t>(positions.size());

    // Table size: power of two >= 2N (load factor <= 0.5), independent of the domain.
    size_t t = 1024;
    const size_t want = min_table_size ? min_table_size : 2 * static_cast<size_t>(n);
    if (min_table_size) t = 1;
    while (t < want) t <<= 1;
    table_mask_ = static_cast<uint32_t>(t - 1);

    particle_cell_.resize(n);
    particle_bucket_.resize(n);
    // 1. hash (parallel, independent per particle)
#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        particle_cell_[i] = cell_of(positions[i]);
        particle_bucket_[i] = bucket_of(particle_cell_[i]);
    }
    // 2. count per bucket, 3. exclusive prefix sum -> bucket_start
    bucket_start_.assign(t + 1, 0);
    for (int32_t i = 0; i < n; ++i) ++bucket_start_[particle_bucket_[i] + 1];
    for (size_t b = 0; b < t; ++b) bucket_start_[b + 1] += bucket_start_[b];
    // 4. stable scatter (in index order -> deterministic; on a GPU: atomics + per-bucket sort or radix sort)
    cursor_.assign(bucket_start_.begin(), bucket_start_.end() - 1);
    sorted_.resize(n);
    for (int32_t i = 0; i < n; ++i) sorted_[cursor_[particle_bucket_[i]]++] = i;
}

void SpatialHash::build_levels(const std::vector<Vec3>& positions, const std::vector<uint8_t>& levels,
                               const std::vector<real>& h) {
    leveled_ = true;
    const int32_t n = static_cast<int32_t>(positions.size());
    for (int lv = 0; lv < kLevels; ++lv) level_max_h_[lv] = 0;
    for (int32_t i = 0; i < n; ++i) {
        const int lv = std::min<int>(levels[i], kLevels - 1);
        level_max_h_[lv] = std::max(level_max_h_[lv], h[i]);
    }
    for (int lv = 0; lv < kLevels; ++lv) level_cell_[lv] = level_max_h_[lv] > 0 ? level_max_h_[lv] : 1;
    // Base-level cell size is kept for the plain (single-grid) queries.
    cell_size_ = level_cell_[0];
    inv_cell_size_ = 1 / cell_size_;

    size_t t = 1024;
    while (t < 2 * static_cast<size_t>(n)) t <<= 1;
    table_mask_ = static_cast<uint32_t>(t - 1);

    particle_cell_.resize(n);
    particle_bucket_.resize(n);
    particle_level_.resize(n);
#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        const int lv = std::min<int>(levels[i], kLevels - 1);
        const real inv = 1 / level_cell_[lv];
        const Vec3& p = positions[i];
        particle_level_[i] = static_cast<uint8_t>(lv);
        particle_cell_[i] = {to_cell_with(p.x, inv), to_cell_with(p.y, inv), to_cell_with(p.z, inv)};
        particle_bucket_[i] = bucket_of_level(particle_cell_[i], lv);
    }
    bucket_start_.assign(t + 1, 0);
    for (int32_t i = 0; i < n; ++i) ++bucket_start_[particle_bucket_[i] + 1];
    for (size_t b = 0; b < t; ++b) bucket_start_[b + 1] += bucket_start_[b];
    cursor_.assign(bucket_start_.begin(), bucket_start_.end() - 1);
    sorted_.resize(n);
    for (int32_t i = 0; i < n; ++i) sorted_[cursor_[particle_bucket_[i]]++] = i;
}

void SpatialHash::adopt_sorted_order() {
    const size_t n = sorted_.size();
    std::vector<Int3> cells(n);
    std::vector<uint32_t> buckets(n);
    for (size_t k = 0; k < n; ++k) {
        cells[k] = particle_cell_[sorted_[k]];
        buckets[k] = particle_bucket_[sorted_[k]];
    }
    if (leveled_) {
        std::vector<uint8_t> lv(n);
        for (size_t k = 0; k < n; ++k) lv[k] = particle_level_[sorted_[k]];
        particle_level_.swap(lv);
    }
    particle_cell_.swap(cells);
    particle_bucket_.swap(buckets);
    for (size_t k = 0; k < n; ++k) sorted_[k] = static_cast<int32_t>(k);
}

}  // namespace sph
