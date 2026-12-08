#include "sph/neighbors.hpp"

namespace sph {

namespace {
// Pass 1: count. Pass 2: fill. Each i writes only its own slice, so this
// parallelizes with no locks and the output is identical for any thread count.
void build_csr(const SpatialHash& hash, const std::vector<Vec3>& grid_positions, const std::vector<Vec3>& queries,
               bool exclude_self, real radius, NeighborList& out) {
    const int32_t n = static_cast<int32_t>(queries.size());
    out.neighbor_offsets.assign(static_cast<size_t>(n) + 1, 0);

#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        int32_t c = 0;
        hash.for_each_near(queries[i], radius, grid_positions, [&](int32_t j) {
            if (!(exclude_self && j == i)) ++c;
        });
        out.neighbor_offsets[i + 1] = c;
    }
    for (int32_t i = 0; i < n; ++i) out.neighbor_offsets[i + 1] += out.neighbor_offsets[i];
    out.neighbor_indices.resize(out.neighbor_offsets[n]);

#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        int32_t w = out.neighbor_offsets[i];
        hash.for_each_near(queries[i], radius, grid_positions, [&](int32_t j) {
            if (!(exclude_self && j == i)) out.neighbor_indices[w++] = j;
        });
    }
}
}  // namespace

void build_neighbor_lists(const SpatialHash& hash, const std::vector<Vec3>& positions, real radius,
                          NeighborList& out) {
    build_csr(hash, positions, positions, true, radius, out);
}

void build_cross_neighbor_lists(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                const std::vector<Vec3>& queries, real radius, NeighborList& out) {
    build_csr(hash, grid_positions, queries, false, radius, out);
}

}  // namespace sph
