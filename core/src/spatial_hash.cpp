#include "sph/spatial_hash.hpp"

#include <algorithm>

namespace sph {

void SpatialHash::build(const std::vector<Vec3>& positions, real cell_size, size_t min_table_size) {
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

void SpatialHash::adopt_sorted_order() {
    const size_t n = sorted_.size();
    std::vector<Int3> cells(n);
    std::vector<uint32_t> buckets(n);
    for (size_t k = 0; k < n; ++k) {
        cells[k] = particle_cell_[sorted_[k]];
        buckets[k] = particle_bucket_[sorted_[k]];
    }
    particle_cell_.swap(cells);
    particle_bucket_.swap(buckets);
    for (size_t k = 0; k < n; ++k) sorted_[k] = static_cast<int32_t>(k);
}

}  // namespace sph
