#pragma once
// CSR neighbour lists, rebuilt once per substep from the spatial hash, so
// force loops never traverse cells themselves. Layout:
// neighbor_indices[ neighbor_offsets[i] .. neighbor_offsets[i+1] ) = neighbours of i.

#include <cstdint>
#include <vector>

#include "sph/spatial_hash.hpp"
#include "sph/vec3.hpp"

namespace sph {

struct NeighborList {
    std::vector<int32_t> neighbor_indices;  // CSR values (excludes self)
    std::vector<int32_t> neighbor_offsets;  // size N+1

    int32_t count(int i) const { return neighbor_offsets[i + 1] - neighbor_offsets[i]; }
};

// For every particle, all j != i with |p_i - p_j| < radius. `hash` must have
// been built from `positions`. Deterministic for any thread count.
void build_neighbor_lists(const SpatialHash& hash, const std::vector<Vec3>& positions, real radius,
                          NeighborList& out);

// Cross search: for every query point q_i, all b with |q_i - grid_positions[b]| < radius,
// where `hash` was built from grid_positions (e.g. fluid vs. boundary particles).
void build_cross_neighbor_lists(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                const std::vector<Vec3>& queries, real radius, NeighborList& out);

// Variable smoothing length (adaptive resolution): j is a neighbour of i iff
// |x_i - x_j| < (h_i + h_j) / 2. Symmetric by construction. h_max bounds every
// h_j (the hash cell size).
// active (optional): queries with active[i] == 0 get an empty list (multirate mid substeps).
void build_neighbor_lists_variable(const SpatialHash& hash, const std::vector<Vec3>& positions,
                                   const std::vector<real>& h, real h_max, NeighborList& out,
                                   const std::vector<char>* active = nullptr);
// Cross version: b is a neighbour of query i iff |q_i - x_b| < (hq_i + hg_b) / 2.
// h_grid_max bounds every hg_b.
void build_cross_neighbor_lists_variable(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                         const std::vector<real>& h_grid, real h_grid_max,
                                         const std::vector<Vec3>& queries, const std::vector<real>& h_queries,
                                         NeighborList& out);

// Fluid-wall lists, where a pair exists when r is inside the FLUID particle's
// own support (walls are sampled surfaces, see Solver::KW).
//  query_radius: b is a neighbour of query i iff |q_i - x_b| < radius[i].
//  Optional level filter: keep b only if grid_level[b] == query_level[i].
void build_cross_neighbor_lists_query_radius(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                             const std::vector<Vec3>& queries, const std::vector<real>& radius,
                                             NeighborList& out, const std::vector<uint8_t>* grid_level = nullptr,
                                             const std::vector<uint8_t>* query_level = nullptr,
                                             const std::vector<char>* active = nullptr);
//  grid_radius: f is a neighbour of query b iff |q_b - x_f| < radius[f]; radius_max bounds radius.
void build_cross_neighbor_lists_grid_radius(const SpatialHash& hash, const std::vector<Vec3>& grid_positions,
                                            const std::vector<real>& radius, real radius_max,
                                            const std::vector<Vec3>& queries, NeighborList& out,
                                            const std::vector<char>* active = nullptr);

// Same results as the *_variable versions, but through a level-keyed hash
// (SpatialHash::build_levels): candidates stay proportional to real
// neighbours at every refinement level.
void build_neighbor_lists_leveled(const SpatialHash& level_hash, const std::vector<Vec3>& positions,
                                  const std::vector<real>& h, NeighborList& out);
void build_cross_neighbor_lists_leveled(const SpatialHash& level_hash, const std::vector<Vec3>& grid_positions,
                                        const std::vector<real>& h_grid, const std::vector<Vec3>& queries,
                                        const std::vector<real>& h_queries, NeighborList& out);

}  // namespace sph
