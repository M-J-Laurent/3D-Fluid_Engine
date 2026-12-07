#include "sph/neighbors.hpp"

#include <algorithm>
#include <cmath>

namespace sph {

namespace {
// 21 bits per axis: +-2^20 cells. Cells outside that range (particles that
// escaped far away) are clamped to the edge. That only puts more candidates
// in a bucket. The distance test keeps results exact.
constexpr int64_t kCellBias = int64_t(1) << 20;
constexpr int64_t kCellMax = (int64_t(1) << 21) - 1;

int64_t to_cell(real coord, real inv_size) {
    real c = std::floor(coord * inv_size);
    if (!(c == c)) return 0;  // NaN: park it in cell 0; the solver reports non-finite state
    if (c < -static_cast<real>(kCellBias)) return -kCellBias;
    if (c > static_cast<real>(kCellMax - kCellBias)) return kCellMax - kCellBias;
    return static_cast<int64_t>(c);
}
}  // namespace

uint64_t NeighborGrid::pack(int64_t cx, int64_t cy, int64_t cz) {
    auto u = [](int64_t c) { return static_cast<uint64_t>(std::clamp<int64_t>(c + kCellBias, 0, kCellMax)); };
    return (u(cx) << 42) | (u(cy) << 21) | u(cz);
}

void NeighborGrid::cell_of(const Vec3& p, int64_t& cx, int64_t& cy, int64_t& cz) const {
    real inv = 1.0 / cell_size_;
    cx = to_cell(p.x, inv);
    cy = to_cell(p.y, inv);
    cz = to_cell(p.z, inv);
}

void NeighborGrid::build(const std::vector<Vec3>& positions, real cell_size) {
    cell_size_ = cell_size;
    const int32_t n = static_cast<int32_t>(positions.size());
    scratch_.resize(n);
    for (int32_t i = 0; i < n; ++i) {
        int64_t cx, cy, cz;
        cell_of(positions[i], cx, cy, cz);
        scratch_[i] = {pack(cx, cy, cz), i};
    }
    // (key, id) ordering keeps ids ascending inside a cell, so results are deterministic.
    std::sort(scratch_.begin(), scratch_.end());

    sorted_ids_.resize(n);
    cell_keys_.clear();
    cell_start_.clear();
    for (int32_t k = 0; k < n; ++k) {
        sorted_ids_[k] = scratch_[k].second;
        if (k == 0 || scratch_[k].first != scratch_[k - 1].first) {
            cell_keys_.push_back(scratch_[k].first);
            cell_start_.push_back(k);
        }
    }
    cell_start_.push_back(n);
}

bool NeighborGrid::find_cell(int64_t cx, int64_t cy, int64_t cz, int32_t& begin, int32_t& end) const {
    uint64_t key = pack(cx, cy, cz);
    auto it = std::lower_bound(cell_keys_.begin(), cell_keys_.end(), key);
    if (it == cell_keys_.end() || *it != key) return false;
    size_t c = static_cast<size_t>(it - cell_keys_.begin());
    begin = cell_start_[c];
    end = cell_start_[c + 1];
    return true;
}

namespace {
// Visits every grid particle j != skip within sqrt(radius_sq) of q.
template <typename Visit>
void for_each_candidate(const NeighborGrid& grid, const std::vector<Vec3>& grid_positions, const Vec3& q,
                        int32_t skip, real radius_sq, Visit&& visit) {
    int64_t cx, cy, cz;
    grid.cell_of(q, cx, cy, cz);
    const auto& ids = grid.sorted_ids();
    for (int64_t dx = -1; dx <= 1; ++dx)
        for (int64_t dy = -1; dy <= 1; ++dy)
            for (int64_t dz = -1; dz <= 1; ++dz) {
                int32_t b, e;
                if (!grid.find_cell(cx + dx, cy + dy, cz + dz, b, e)) continue;
                for (int32_t k = b; k < e; ++k) {
                    int32_t j = ids[k];
                    if (j == skip) continue;
                    if (distance_squared(q, grid_positions[j]) < radius_sq) visit(j);
                }
            }
}

// Pass 1: count. Pass 2: fill. Each i writes only its own slice, so this
// parallelizes with no locks and the output is identical for any thread count.
void build_csr(const NeighborGrid& grid, const std::vector<Vec3>& grid_positions, const std::vector<Vec3>& queries,
               bool exclude_self, real radius, NeighborList& out) {
    const int32_t n = static_cast<int32_t>(queries.size());
    const real r2 = radius * radius;
    out.neighbor_offsets.assign(static_cast<size_t>(n) + 1, 0);

#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        int32_t c = 0;
        for_each_candidate(grid, grid_positions, queries[i], exclude_self ? i : -1, r2, [&](int32_t) { ++c; });
        out.neighbor_offsets[i + 1] = c;
    }
    for (int32_t i = 0; i < n; ++i) out.neighbor_offsets[i + 1] += out.neighbor_offsets[i];
    out.neighbor_indices.resize(out.neighbor_offsets[n]);

#pragma omp parallel for schedule(static)
    for (int32_t i = 0; i < n; ++i) {
        int32_t w = out.neighbor_offsets[i];
        for_each_candidate(grid, grid_positions, queries[i], exclude_self ? i : -1, r2,
                           [&](int32_t j) { out.neighbor_indices[w++] = j; });
    }
}
}  // namespace

void build_neighbor_lists(const NeighborGrid& grid, const std::vector<Vec3>& positions, real radius,
                          NeighborList& out) {
    build_csr(grid, positions, positions, true, radius, out);
}

void build_cross_neighbor_lists(const NeighborGrid& grid, const std::vector<Vec3>& grid_positions,
                                const std::vector<Vec3>& queries, real radius, NeighborList& out) {
    build_csr(grid, grid_positions, queries, false, radius, out);
}

}  // namespace sph
