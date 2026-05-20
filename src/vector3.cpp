#include "vector3.hpp"
#include <cmath>

Vector3 Vector3::operator+(const Vector3& v) const {
    return Vector3(x_ + v.x_, y_ + v.y_, z_ + v.z_);
}

Vector3 Vector3::operator-(const Vector3& v) const {
    return Vector3(x_ - v.x_, y_ - v.y_, z_ - v.z_);
}

Vector3 Vector3::operator*(float s) const {
    return Vector3(x_ * s, y_ * s, z_ * s);
}

Vector3 Vector3::operator/(float s) const {
    return Vector3(x_ / s, y_ / s, z_ / s);
}

Vector3 Vector3::operator-() const {
    return Vector3(-x_, -y_, -z_);
}

float Vector3::dot(const Vector3& v) const {
    return x_ * v.x_ + y_ * v.y_ + z_ * v.z_;
}

Vector3 Vector3::cross(const Vector3& v) const {
    return Vector3(
        y_ * v.z_ - z_ * v.y_,
        z_ * v.x_ - x_ * v.z_,
        x_ * v.y_ - y_ * v.x_
    );
}

float Vector3::norm() const {
    return std::sqrt(x_ * x_ + y_ * y_ + z_ * z_);
}

float Vector3::normSquared() const {
    return x_ * x_ + y_ * y_ + z_ * z_;
}

Vector3 Vector3::normalized() const {
    float n = norm();
    if (n < 1e-6f) return Vector3(1, 0, 0);  // 默认方向
    return *this / n;
}

bool Vector3::operator==(const Vector3& v) const {
    return std::abs(x_ - v.x_) < 1e-5f &&
        std::abs(y_ - v.y_) < 1e-5f &&
        std::abs(z_ - v.z_) < 1e-5f;
}

bool Vector3::operator!=(const Vector3& v) const {
    return !(*this == v);
}

std::ostream& operator<<(std::ostream& os, const Vector3& v) {
    os << "(" << v.x() << ", " << v.y() << ", " << v.z() << ")";  
    return os;
}

// 罗德里格斯旋转公式
Vector3 rotateAroundAxis(const Vector3& v, const Vector3& axis, float angle) {
    Vector3 k = axis.normalized();
    float cos_angle = std::cos(angle);
    float sin_angle = std::sin(angle);

    return v * cos_angle +
        k.cross(v) * sin_angle +
        k * (k.dot(v)) * (1.0f - cos_angle);
}