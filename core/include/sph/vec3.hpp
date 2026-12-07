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

inline real distance(const Vec3& a, const Vec3& b) { return (a - b).length(); }
inline real distance_squared(const Vec3& a, const Vec3& b) { return (a - b).length_squared(); }

}  // namespace sph
