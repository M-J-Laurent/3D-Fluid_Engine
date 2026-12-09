#pragma once
// Minimal double-precision 3-vector. Layout is three contiguous doubles so a
// std::vector<Vec3> can be uploaded as-is to a GPU buffer (double3 / dvec3)
// or exposed to Godot / NumPy without repacking.

#include <cmath>

namespace sph {

using real = double;

struct Vec3 {
    real x = 0, y = 0, z = 0;

    constexpr Vec3() = default;
    constexpr Vec3(real x_, real y_, real z_) : x(x_), y(y_), z(z_) {}

    constexpr real& operator[](int a) { return a == 0 ? x : (a == 1 ? y : z); }
    constexpr real operator[](int a) const { return a == 0 ? x : (a == 1 ? y : z); }

    constexpr Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    constexpr Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    constexpr Vec3 operator-() const { return {-x, -y, -z}; }
    constexpr Vec3 operator*(real s) const { return {x * s, y * s, z * s}; }
    constexpr Vec3 operator/(real s) const { return {x / s, y / s, z / s}; }
    constexpr Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    constexpr Vec3& operator*=(real s) { x *= s; y *= s; z *= s; return *this; }
    constexpr bool operator==(const Vec3& o) const { return x == o.x && y == o.y && z == o.z; }

    constexpr real dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    constexpr real length_squared() const { return dot(*this); }
    real length() const { return std::sqrt(length_squared()); }
    Vec3 normalized() const {
        real l = length();
        return l > 0 ? *this / l : Vec3{};
    }
};

constexpr Vec3 operator*(real s, const Vec3& v) { return v * s; }
constexpr Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// 3x3 matrix, row-major. Used for the kernel-gradient correction.
struct Mat3 {
    real m[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

    static Mat3 identity() {
        Mat3 r;
        r.m[0][0] = r.m[1][1] = r.m[2][2] = 1;
        return r;
    }
    // a (x) b  (outer product: a b^T)
    static Mat3 outer(const Vec3& a, const Vec3& b) {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = a[i] * b[j];
        return r;
    }
    Mat3& operator+=(const Mat3& o) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) m[i][j] += o.m[i][j];
        return *this;
    }
    Mat3 operator+(const Mat3& o) const { Mat3 r = *this; r += o; return r; }
    Mat3 operator*(real s) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] * s;
        return r;
    }
    Vec3 operator*(const Vec3& v) const {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z, m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }
    Mat3 operator*(const Mat3& o) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k) r.m[i][j] += m[i][k] * o.m[k][j];
        return r;
    }
    Mat3 transposed() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[j][i];
        return r;
    }
    real determinant() const {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
               m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }
    // Inverse; returns false (and leaves *out untouched) if |det| <= eps.
    bool inverse(Mat3* out, real eps = 1e-12) const {
        const real d = determinant();
        if (!(std::fabs(d) > eps)) return false;
        const real k = 1 / d;
        Mat3 r;
        r.m[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * k;
        r.m[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * k;
        r.m[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * k;
        r.m[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * k;
        r.m[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * k;
        r.m[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * k;
        r.m[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * k;
        r.m[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * k;
        r.m[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * k;
        *out = r;
        return true;
    }
};

inline real distance(const Vec3& a, const Vec3& b) { return (a - b).length(); }
inline real distance_squared(const Vec3& a, const Vec3& b) { return (a - b).length_squared(); }

}  // namespace sph
