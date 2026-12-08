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

namespace {
// accept(i, j, r2) decides each candidate found within the query radius of i.
template <typename Accept>
void build_csr_variable(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                        const std::vector<Vec3>& queries, const std::vector<real>& query_radius, Accept accept,
                        NeighborList& out) {
    const int32_t n = static_cast<int32_t>(queries.size());
    out.neighbor_offsets.assign(static_cast<size_t>(n) + 1, 0);
#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        int32_t c = 0;
        hash.for_each_near(queries[i], query_radius[i], grid_positions, [&](int32_t j) {
            if (accept(i, j, distance_squared(queries[i], grid_positions[j]))) ++c;
        });
        out.neighbor_offsets[i + 1] = c;
    }
    for (int32_t i = 0; i < n; ++i) out.neighbor_offsets[i + 1] += out.neighbor_offsets[i];
    out.neighbor_indices.resize(out.neighbor_offsets[n]);
#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        int32_t w = out.neighbor_offsets[i];
        hash.for_each_near(queries[i], query_radius[i], grid_positions, [&](int32_t j) {
            if (accept(i, j, distance_squared(queries[i], grid_positions[j]))) out.neighbor_indices[w++] = j;
        });
    }
}
}  // namespace

void build_neighbor_lists_variable(const SpatialHash& hash, const std::vector<Vec3>& positions,
                                   const std::vector<real>& h, real h_max, NeighborList& out) {
    std::vector<real> radius(positions.size());
    for (size_t i = 0; i < positions.size(); ++i) radius[i] = 0.5 * (h[i] + h_max);  // >= every h_ij
    build_csr_variable(
        hash, positions, positions, radius,
        [&](int32_t i, int32_t j, real r2) {
            const real hij = 0.5 * (h[i] + h[j]);
            return j != i && r2 < hij * hij;
        },
        out);
}

void build_cross_neighbor_lists_variable(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                         const std::vector<real>& h_grid, real h_grid_max,
                                         const std::vector<Vec3>& queries, const std::vector<real>& h_queries,
                                         NeighborList& out) {
    std::vector<real> radius(queries.size());
    for (size_t i = 0; i < queries.size(); ++i) radius[i] = 0.5 * (h_queries[i] + h_grid_max);
    build_csr_variable(
        hash, grid_positions, queries, radius,
        [&](int32_t i, int32_t b, real r2) {
            const real hib = 0.5 * (h_queries[i] + h_grid[b]);
            return r2 < hib * hib;
        },
        out);
}

}  // namespace sph
