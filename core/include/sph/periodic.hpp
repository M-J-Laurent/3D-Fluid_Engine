#pragma once
// Periodic boundaries along x and/or z (params periodic_x / periodic_z).
// The domain along a periodic axis is [lo, lo + L); a particle leaving one face
// re-enters at the other (wrap), and every pair vector uses the minimum-image
// convention (the nearest copy of the partner). Exact as long as no kernel
// support reaches its own image: L > 2 * (largest search radius), checked by
// the Solver. y is never periodic (gravity, floor, free surface).

#include <cmath>

#include "sph/vec3.hpp"

namespace sph {

struct Periodicity {
    real lo[3] = {0, 0, 0};
    real length[3] = {0, 0, 0};  // 0 = not periodic along that axis

    bool any() const { return length[0] > 0 || length[1] > 0 || length[2] > 0; }

    // a - b, replaced by the nearest periodic image of it.
    Vec3 min_image(Vec3 d) const {
        for (int a = 0; a < 3; ++a)
            if (length[a] > 0) d[a] -= length[a] * std::nearbyint(d[a] / length[a]);
        return d;
    }
    real distance_squared(const Vec3& a, const Vec3& b) const { return min_image(a - b).length_squared(); }

    // Position moved into [lo, lo + L) along every periodic axis.
    Vec3 wrap(Vec3 p) const {
        for (int a = 0; a < 3; ++a)
            if (length[a] > 0) {
                p[a] -= length[a] * std::floor((p[a] - lo[a]) / length[a]);
                if (p[a] >= lo[a] + length[a]) p[a] -= length[a];  // rounding at the upper face
            }
        return p;
    }

    // f(q) for p and for each periodic image of p whose radius-ball reaches into
    // the domain across a face (corners included): querying a hash at all of
    // them finds every particle within `radius` of p in the minimum-image sense.
    template <typename F>
    void for_each_image(const Vec3& p, real radius, F&& f) const {
        int shifts[3][3];
        int count[3];
        for (int a = 0; a < 3; ++a) {
            count[a] = 1;
            shifts[a][0] = 0;
            if (length[a] > 0) {
                if (p[a] - lo[a] < radius) shifts[a][count[a]++] = 1;                // near the low face
                if (lo[a] + length[a] - p[a] < radius) shifts[a][count[a]++] = -1;  // near the high face
            }
        }
        for (int i = 0; i < count[0]; ++i)
            for (int j = 0; j < count[1]; ++j)
                for (int k = 0; k < count[2]; ++k)
                    f(Vec3{p.x + shifts[0][i] * length[0], p.y + shifts[1][j] * length[1],
                           p.z + shifts[2][k] * length[2]});
    }
};

}  // namespace sph
