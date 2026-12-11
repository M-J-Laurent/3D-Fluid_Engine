#include "sph/neighbors.hpp"

#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace sph {

namespace {
// CSR build in ONE query pass, load-balanced: the queries are cut into fixed
// chunks taken dynamically by the threads; each chunk appends to its own
// buffer, then the buffers are copied into place. Output is identical for
// any thread count (chunk boundaries don't depend on it). Dynamic chunks
// matter when the work per query is uneven (multirate masks, refinement).
// query(i, emit) must call emit(j) for each neighbour j of i.
template <typename Query>
void build_csr_query(int32_t n, Query query, NeighborList& out) {
    out.neighbor_offsets.assign(static_cast<size_t>(n) + 1, 0);
    constexpr int32_t kChunk = 256;
    const int32_t chunks = (n + kChunk - 1) / kChunk;
    // Kept between calls (no re-growth). thread_local = one set per CALLING
    // thread; bound by reference here so the workers all share the caller's.
    static thread_local std::vector<std::vector<int32_t>> buffers_of_caller;
    auto& buffers = buffers_of_caller;
    if (static_cast<int32_t>(buffers.size()) < chunks) buffers.resize(chunks);
#pragma omp parallel for schedule(dynamic, 1)
    for (int32_t c = 0; c < chunks; ++c) {
        auto& buf = buffers[c];
        buf.clear();
        const int32_t end = std::min(n, (c + 1) * kChunk);
        for (int32_t i = c * kChunk; i < end; ++i) {
            const size_t start = buf.size();
            query(i, [&](int32_t j) { buf.push_back(j); });
            out.neighbor_offsets[i + 1] = static_cast<int32_t>(buf.size() - start);
        }
    }
    for (int32_t i = 0; i < n; ++i) out.neighbor_offsets[i + 1] += out.neighbor_offsets[i];
    out.neighbor_indices.resize(out.neighbor_offsets[n]);
#pragma omp parallel for schedule(dynamic, 4)
    for (int32_t c = 0; c < chunks; ++c)
        std::copy(buffers[c].begin(), buffers[c].end(), out.neighbor_indices.begin() + out.neighbor_offsets[c * kChunk]);
}

void build_csr(const SpatialHash& hash, const std::vector<Vec3>& grid_positions, const std::vector<Vec3>& queries,
               bool exclude_self, real radius, NeighborList& out) {
    build_csr_query(
        static_cast<int32_t>(queries.size()),
        [&](int32_t i, auto&& emit) {
            hash.for_each_near(queries[i], radius, grid_positions, [&](int32_t j) {
                if (!(exclude_self && j == i)) emit(j);
            });
        },
        out);
}

// accept(i, j, r2) decides each candidate found within the query radius of i.
template <typename Accept>
void build_csr_variable(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                        const std::vector<Vec3>& queries, const std::vector<real>& query_radius, Accept accept,
                        NeighborList& out) {
    build_csr_query(
        static_cast<int32_t>(queries.size()),
        [&](int32_t i, auto&& emit) {
            hash.for_each_near(queries[i], query_radius[i], grid_positions, [&](int32_t j) {
                if (accept(i, j, hash.periodicity().distance_squared(queries[i], grid_positions[j]))) emit(j);
            });
        },
        out);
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

void build_neighbor_lists_variable(const SpatialHash& hash, const std::vector<Vec3>& positions,
                                   const std::vector<real>& h, real h_max, NeighborList& out,
                                   const std::vector<char>* active) {
    std::vector<real> radius(positions.size());
    for (size_t i = 0; i < positions.size(); ++i)
        radius[i] = active && !(*active)[i] ? 0 : 0.5 * (h[i] + h_max);  // >= every h_ij
    build_csr_variable(
        hash, positions, positions, radius,
        [&](int32_t i, int32_t j, real r2) {
            if (active && !(*active)[i]) return false;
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

void build_cross_neighbor_lists_query_radius(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                             const std::vector<Vec3>& queries, const std::vector<real>& radius,
                                             NeighborList& out, const std::vector<uint8_t>* grid_level,
                                             const std::vector<uint8_t>* query_level, const std::vector<char>* active) {
    const bool filter = grid_level && query_level;
    std::vector<real> r_eff;
    const std::vector<real>* rq = &radius;
    if (active) {
        r_eff = radius;
        for (size_t i = 0; i < r_eff.size(); ++i)
            if (!(*active)[i]) r_eff[i] = 0;
        rq = &r_eff;
    }
    build_csr_variable(
        hash, grid_positions, queries, *rq,
        [&](int32_t i, int32_t b, real r2) {
            if (active && !(*active)[i]) return false;
            return r2 < radius[i] * radius[i] && (!filter || (*grid_level)[b] == (*query_level)[i]);
        },
        out);
}

void build_cross_neighbor_lists_grid_radius(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                            const std::vector<real>& radius, real radius_max,
                                            const std::vector<Vec3>& queries, NeighborList& out,
                                            const std::vector<char>* active) {
    std::vector<real> query_radius(queries.size(), radius_max);
    if (active)
        for (size_t i = 0; i < queries.size(); ++i)
            if (!(*active)[i]) query_radius[i] = 0;
    build_csr_variable(
        hash, grid_positions, queries, query_radius,
        [&](int32_t i, int32_t j, real r2) { return (!active || (*active)[i]) && r2 < radius[j] * radius[j]; }, out);
}

void build_neighbor_lists_leveled(const SpatialHash& level_hash, const std::vector<Vec3>& positions,
                                  const std::vector<real>& h, NeighborList& out) {
    build_csr_query(
        static_cast<int32_t>(positions.size()),
        [&](int32_t i, auto&& emit) {
            level_hash.for_each_near_variable(positions[i], h[i], positions, h, [&](int32_t j) {
                if (j != i) emit(j);
            });
        },
        out);
}

void build_cross_neighbor_lists_leveled(const SpatialHash& level_hash, const std::vector<Vec3>& grid_positions,
                                        const std::vector<real>& h_grid, const std::vector<Vec3>& queries,
                                        const std::vector<real>& h_queries, NeighborList& out) {
    build_csr_query(
        static_cast<int32_t>(queries.size()),
        [&](int32_t i, auto&& emit) {
            level_hash.for_each_near_variable(queries[i], h_queries[i], grid_positions, h_grid,
                                              [&](int32_t j) { emit(j); });
        },
        out);
}

}  // namespace sph
