#pragma once
// Spatial grid + CSR neighbor lists, rebuilt once per substep.
//
// Fluid3D.gd hashes integer cells into 8*N buckets; two of the 27 probed
// cells can collide into the same bucket, which makes a particle appear
// twice in a neighbor list. Here every particle gets an exact 64-bit cell
// key, particles are sorted by key, and each of the 27 neighbor cells is
// looked up by key, so there are no collisions or duplicates. Output layout
// is the same CSR pair (neighbor_indices, neighbor_offsets).

#include <cstdint>
#include <vector>

#include "sph/vec3.hpp"

namespace sph {

class NeighborGrid {
public:
    // Bins every position into cubic cells of size cell_size.
    void build(const std::vector<Vec3>& positions, real cell_size);

    // Particle ids in cell (cx,cy,cz): sorted_ids()[begin, end). False if empty.
    bool find_cell(int64_t cx, int64_t cy, int64_t cz, int32_t& begin, int32_t& end) const;

    void cell_of(const Vec3& p, int64_t& cx, int64_t& cy, int64_t& cz) const;

    const std::vector<int32_t>& sorted_ids() const { return sorted_ids_; }
    real cell_size() const { return cell_size_; }
    size_t cell_count() const { return cell_keys_.size(); }

private:
    static uint64_t pack(int64_t cx, int64_t cy, int64_t cz);

    real cell_size_ = 1;
    std::vector<uint64_t> cell_keys_;   // unique, ascending
    std::vector<int32_t> cell_start_;   // size cell_keys_.size()+1, into sorted_ids_
    std::vector<int32_t> sorted_ids_;   // particle ids grouped by cell
    std::vector<std::pair<uint64_t, int32_t>> scratch_;
};

struct NeighborList {
    std::vector<int32_t> neighbor_indices;  // CSR values (excludes self)
    std::vector<int32_t> neighbor_offsets;  // size N+1

    int32_t count(int i) const { return neighbor_offsets[i + 1] - neighbor_offsets[i]; }
};

// For every particle, all j != i with |p_i - p_j| < radius.
// Requires grid.cell_size() >= radius. Deterministic for any thread count.
void build_neighbor_lists(const NeighborGrid& grid, const std::vector<Vec3>& positions, real radius,
                          NeighborList& out);

// Cross search: for every query point q_i, all b with |q_i - grid_positions[b]| < radius,
// where `grid` was built from grid_positions (e.g. fluid vs. boundary particles).
void build_cross_neighbor_lists(const NeighborGrid& grid, const std::vector<Vec3>& grid_positions,
                                const std::vector<Vec3>& queries, real radius, NeighborList& out);

}  // namespace sph
