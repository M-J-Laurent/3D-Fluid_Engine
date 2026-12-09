#pragma once
// Triangle meshes for solid bodies imported from CAD (STL, binary or ASCII).
// A body is sampled on the fluid lattice, so the mesh only needs to answer
// "is this point inside, and how deep?": the generalized winding number
// (Jacobson et al. 2013) is robust to small gaps and self-intersections that
// CAD exports often have; depth is the distance to the nearest triangle.

#include <string>
#include <vector>

#include "sph/vec3.hpp"

namespace sph {

struct TriangleMesh {
    std::vector<Vec3> vertices;          // metres, after scale
    std::vector<int> triangles;          // 3 indices per triangle
    Vec3 lo{}, hi{};                     // bounding box
    real volume = 0;                     // enclosed volume (divergence theorem)
    Vec3 centroid{};                     // volume centroid
    Mat3 unit_inertia;                   // inertia per unit mass about the centroid (uniform density)

    size_t triangle_count() const { return triangles.size() / 3; }
    bool contains(const Vec3& p) const;           // winding number > 0.5
    real distance(const Vec3& p) const;           // unsigned distance to the surface
    real signed_depth(const Vec3& p) const;       // > 0 inside: distance to the surface
    real projected_area(const Vec3& direction) const;  // 1/2 sum |n.d| A (exact for convex bodies)
};

// Loads an STL file, scales it (CAD in mm -> scale=0.001), and computes the
// mass properties. Returns false with *err on failure.
bool load_stl(const std::string& path, real scale, TriangleMesh& out, std::string* err);

}  // namespace sph
