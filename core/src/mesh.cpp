#include "sph/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <tuple>

namespace sph {

namespace {

constexpr real kPi = 3.14159265358979323846;

// Closest point on triangle (a, b, c) to p (Ericson, Real-Time Collision Detection 5.1.5).
Vec3 closest_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const real d1 = ab.dot(ap), d2 = ac.dot(ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const real d3 = ab.dot(bp), d4 = ac.dot(bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const real vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 / (d1 - d3));
    const Vec3 cp = p - c;
    const real d5 = ab.dot(cp), d6 = ac.dot(cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const real vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 / (d2 - d6));
    const real va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    const real denom = 1 / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

bool read_binary(const std::string& data, std::vector<Vec3>& tri_vertices) {
    if (data.size() < 84) return false;
    uint32_t n = 0;
    std::memcpy(&n, data.data() + 80, 4);
    if (data.size() < 84 + static_cast<size_t>(n) * 50) return false;
    tri_vertices.reserve(static_cast<size_t>(n) * 3);
    for (uint32_t t = 0; t < n; ++t) {
        const char* rec = data.data() + 84 + static_cast<size_t>(t) * 50 + 12;  // skip the normal
        for (int k = 0; k < 3; ++k) {
            float v[3];
            std::memcpy(v, rec + 12 * k, 12);
            tri_vertices.push_back({v[0], v[1], v[2]});
        }
    }
    return true;
}

bool read_ascii(const std::string& data, std::vector<Vec3>& tri_vertices) {
    std::istringstream in(data);
    std::string w;
    while (in >> w) {
        if (w == "vertex") {
            Vec3 v;
            if (!(in >> v.x >> v.y >> v.z)) return false;
            tri_vertices.push_back(v);
        }
    }
    return !tri_vertices.empty() && tri_vertices.size() % 3 == 0;
}

}  // namespace

bool TriangleMesh::contains(const Vec3& p) const {
    if (p.x < lo.x || p.y < lo.y || p.z < lo.z || p.x > hi.x || p.y > hi.y || p.z > hi.z) return false;
    // Generalized winding number: sum of signed solid angles / 4 pi
    // (van Oosterom & Strackee 1983 for each triangle's solid angle).
    real w = 0;
    for (size_t t = 0; t < triangles.size(); t += 3) {
        const Vec3 a = vertices[triangles[t]] - p, b = vertices[triangles[t + 1]] - p, c = vertices[triangles[t + 2]] - p;
        const real la = a.length(), lb = b.length(), lc = c.length();
        const real num = a.dot(cross(b, c));
        const real den = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
        w += 2 * std::atan2(num, den);
    }
    return w / (4 * kPi) > 0.5;
}

real TriangleMesh::distance(const Vec3& p) const {
    real best = 1e300;
    for (size_t t = 0; t < triangles.size(); t += 3) {
        const Vec3 q = closest_on_triangle(p, vertices[triangles[t]], vertices[triangles[t + 1]], vertices[triangles[t + 2]]);
        best = std::min(best, distance_squared(p, q));
    }
    return std::sqrt(best);
}

real TriangleMesh::signed_depth(const Vec3& p) const {
    // Cheap rejection: well outside the bounding box -> negative distance to the box.
    const real dx = std::max({lo.x - p.x, real(0), p.x - hi.x});
    const real dy = std::max({lo.y - p.y, real(0), p.y - hi.y});
    const real dz = std::max({lo.z - p.z, real(0), p.z - hi.z});
    if (dx > 0 || dy > 0 || dz > 0) return -std::sqrt(dx * dx + dy * dy + dz * dz);
    const real d = distance(p);
    return contains(p) ? d : -d;
}

real TriangleMesh::projected_area(const Vec3& direction) const {
    const Vec3 d = direction.normalized();
    real a = 0;
    for (size_t t = 0; t < triangles.size(); t += 3) {
        const Vec3 n = cross(vertices[triangles[t + 1]] - vertices[triangles[t]], vertices[triangles[t + 2]] - vertices[triangles[t]]);
        a += 0.5 * std::fabs(n.dot(d));  // |n| = 2 * triangle area
    }
    return 0.5 * a;
}

bool load_stl(const std::string& path, real scale, TriangleMesh& out, std::string* err) {
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        if (err) *err = "cannot open mesh '" + path + "'";
        return false;
    }
    std::string data((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::vector<Vec3> tv;
    // ASCII files start with "solid"; some binary files do too, so check the size rule first.
    bool ok = false;
    if (data.size() >= 84) {
        uint32_t n = 0;
        std::memcpy(&n, data.data() + 80, 4);
        if (data.size() == 84 + static_cast<size_t>(n) * 50) ok = read_binary(data, tv);
    }
    if (!ok) ok = read_ascii(data, tv);
    if (!ok || tv.empty()) {
        if (err) *err = "mesh '" + path + "': not a readable STL";
        return false;
    }
    // Weld identical vertices (STL stores every triangle's corners separately).
    TriangleMesh m;
    std::map<std::tuple<float, float, float>, int> index;
    for (const Vec3& v0 : tv) {
        const Vec3 v = v0 * scale;
        const auto key = std::make_tuple(static_cast<float>(v.x), static_cast<float>(v.y), static_cast<float>(v.z));
        auto it = index.find(key);
        if (it == index.end()) {
            it = index.emplace(key, static_cast<int>(m.vertices.size())).first;
            m.vertices.push_back(v);
        }
        m.triangles.push_back(it->second);
    }
    m.lo = m.hi = m.vertices[0];
    for (const Vec3& v : m.vertices)
        for (int a = 0; a < 3; ++a) {
            m.lo[a] = std::min(m.lo[a], v[a]);
            m.hi[a] = std::max(m.hi[a], v[a]);
        }
    // Volume, centroid and second moments by the divergence theorem over
    // signed tetrahedra (origin, a, b, c).
    real V = 0;
    Vec3 C{};
    real P[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};  // integral of x_i x_j dV
    for (size_t t = 0; t < m.triangles.size(); t += 3) {
        const Vec3 a = m.vertices[m.triangles[t]], b = m.vertices[m.triangles[t + 1]], c = m.vertices[m.triangles[t + 2]];
        const real v6 = a.dot(cross(b, c));  // 6 x signed tetra volume
        V += v6 / 6;
        C += (a + b + c) * (v6 / 24);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                P[i][j] += v6 / 120 *
                           (2 * (a[i] * a[j] + b[i] * b[j] + c[i] * c[j]) + a[i] * b[j] + a[j] * b[i] + a[i] * c[j] +
                            a[j] * c[i] + b[i] * c[j] + b[j] * c[i]);
    }
    if (V < 0) {  // inward-facing normals: flip
        V = -V;
        C = C * -1;
        for (auto& row : P)
            for (real& x : row) x = -x;
    }
    if (!(V > 0)) {
        if (err) *err = "mesh '" + path + "': zero volume (not closed?)";
        return false;
    }
    m.volume = V;
    m.centroid = C / V;
    // Inertia per unit mass about the centroid: I = tr(S) 1 - S, S = P/V - c c^T.
    real S[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) S[i][j] = P[i][j] / V - m.centroid[i] * m.centroid[j];
    const real tr = S[0][0] + S[1][1] + S[2][2];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) m.unit_inertia.m[i][j] = (i == j ? tr : 0) - S[i][j];
    out = std::move(m);
    return true;
}

}  // namespace sph
