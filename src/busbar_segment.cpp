#include "busbar_segment.hpp"
#include <cmath>
#include <algorithm>

// ============================================================================
// Point 实现
// ============================================================================
Point Point::operator+(const Point& p) const {
    return Point(x_ + p.x_, y_ + p.y_, z_ + p.z_);
}

Point Point::operator-(const Point& p) const {
    return Point(x_ - p.x_, y_ - p.y_, z_ - p.z_);
}

bool Point::operator==(const Point& p) const {
    return x_ == p.x_ && y_ == p.y_ && z_ == p.z_;
}

bool Point::operator!=(const Point& p) const {
    return !(*this == p);
}

Vector3 Point::toVector3() const {
    return Vector3(static_cast<float>(x_),
        static_cast<float>(y_),
        static_cast<float>(z_));
}

Point Point::fromVector3(const Vector3& v) {
    return Point(static_cast<int64_t>(std::floor(v.x())),
        static_cast<int64_t>(std::floor(v.y())),
        static_cast<int64_t>(std::floor(v.z())));
}

std::ostream& operator<<(std::ostream& os, const Point& p) {
    os << "(" << p.x_ << ", " << p.y_ << ", " << p.z_ << ")";
    return os;
}

// ============================================================================
// StraightSegment 实现
// ============================================================================

// 辅助函数：计算宽度和厚度的边
inline void computeBounds(float width, float thickness,
    int& left_w, int& right_w, int& lower_t, int& upper_t) {
    int width_int = static_cast<int>(width);
    int thickness_int = static_cast<int>(thickness);
    left_w = -width_int / 2;
    right_w = width_int / 2;
    lower_t = -thickness_int / 2;
    upper_t = thickness_int / 2;

    if (width_int % 2 == 0 && width_int > 0) left_w += 1;
    if (thickness_int % 2 == 0 && thickness_int > 0) lower_t += 1;
}

// 辅助函数：判断是否是外壳体素
// 外壳 = 截面边界 + 首尾截面
inline bool isShellVoxel(int i, int j,
    int left_w, int right_w, int lower_t, int upper_t) {
    return (i == left_w || i == right_w || j == lower_t || j == upper_t);
}

std::vector<OccupiedVoxelInfo> StraightSegment::getOccupiedVoxels() const {
    Vector3 direction = (end_pos_.toVector3() - start_pos_.toVector3()).normalized();
    float length = getLength();

    // 使用存储的tangent_计算截面方向（与搜索阶段一致）
    // 对于搜索段：tangent_是浮点搜索方向（可能是对角线
    // 对于合并段：tangent_是位置导出方向（等于direction
    // 对于直连段：tangent_也是位置导出方向（等于direction
    Vector3 cross_dir = tangent_;
    if (cross_dir.normSquared() < 0.01f) cross_dir = direction;
    Vector3 binormal = cross_dir.cross(start_normal_).normalized();

    int left_w, right_w, lower_t, upper_t;
    computeBounds(width_, thickness_, left_w, right_w, lower_t, upper_t);

    int num_samples = static_cast<int>(length) + 1;
    if (num_samples < 2) num_samples = 2;

    // 外壳体素数量估算
    int section_size = (right_w - left_w + 1) * (upper_t - lower_t + 1);
    int shell_per_section = 2 * (right_w - left_w + 1) + 2 * std::max(0, upper_t - lower_t - 1);
    int estimated_shell_size = 2 * section_size + std::max(0, num_samples - 2) * shell_per_section;

    std::vector<OccupiedVoxelInfo> voxels;
    voxels.reserve(estimated_shell_size);

    Vector3 start_vec = start_pos_.toVector3();

    // 辅助lambda：添加一个体
    auto addVoxel = [&](const Vector3& center, int i, int j) {
        Vector3 offset = binormal * static_cast<float>(i) + start_normal_ * static_cast<float>(j);
        OccupiedVoxelInfo info;
        info.point = Point::fromVector3(center + offset);
        info.tangent = direction;
        info.normal = start_normal_;
        info.j_layer = j;
        voxels.push_back(info);
    };

    for (int s = 0; s < num_samples; ++s) {
        float t = static_cast<float>(s) / (num_samples - 1);
        Vector3 center = start_vec + direction * (length * t);

                // shell-only section voxels
        for (int i = left_w; i <= right_w; ++i) {
            if (isShellVoxel(i, upper_t, left_w, right_w, lower_t, upper_t)) addVoxel(center, i, upper_t);
            if (upper_t != lower_t && isShellVoxel(i, lower_t, left_w, right_w, lower_t, upper_t)) addVoxel(center, i, lower_t);
        }
        for (int j = lower_t + 1; j < upper_t; ++j) {
            if (isShellVoxel(left_w, j, left_w, right_w, lower_t, upper_t)) addVoxel(center, left_w, j);
            if (right_w != left_w && isShellVoxel(right_w, j, left_w, right_w, lower_t, upper_t)) addVoxel(center, right_w, j);
        }
    }

    return voxels;
}

float StraightSegment::getLength() const {
    return (end_pos_.toVector3() - start_pos_.toVector3()).norm();
}

// getStartTangent getEndTangent 已移至头文件内联实现

// ============================================================================
// FlatBendSegment 实现（平弯：水平方向到垂直方0度固定弯
// ============================================================================

std::vector<OccupiedVoxelInfo> FlatBendSegment::getOccupiedVoxels() const {
    // 基于外弧（最长弧线段）采样，确保完全覆盖，避免产生缝
    float outer_radius = radius_ + thickness_ / 2.0f;
    float outer_arc_length = outer_radius * M_PI / 2.0f;  // 90度弧
    int num_samples = static_cast<int>(std::ceil(outer_arc_length)) + 1;
    if (num_samples < 2) num_samples = 2;

    // 平弯：绕副法binormal)旋转，法向会改变
    Vector3 rotation_axis;
    if (upward_) {
        rotation_axis = start_normal_.cross(end_normal_).normalized();
    } else {
        rotation_axis = end_normal_.cross(start_normal_).normalized();
    }

    float total_angle = upward_ ? (M_PI / 2.0f) : (-M_PI / 2.0f);
    Vector3 start_tangent = start_normal_.cross(rotation_axis).normalized();
    Vector3 start_radial = start_pos_.toVector3() - center_.toVector3();
    Vector3 center_vec = center_.toVector3();

    int left_w, right_w, lower_t, upper_t;
    computeBounds(width_, thickness_, left_w, right_w, lower_t, upper_t);

    // 外壳体素数量估算
    int section_size = (right_w - left_w + 1) * (upper_t - lower_t + 1);
    int shell_per_section = 2 * (right_w - left_w + 1) + 2 * (upper_t - lower_t - 1);
    int estimated_shell_size = 2 * section_size + (num_samples - 2) * shell_per_section;

    std::vector<OccupiedVoxelInfo> voxels;
    voxels.reserve(estimated_shell_size);

    for (int s = 0; s < num_samples; ++s) {
        float t = static_cast<float>(s) / (num_samples - 1);
        float current_angle = total_angle * t;

        Vector3 radial = rotateAroundAxis(start_radial, rotation_axis, current_angle);
        Vector3 center = center_vec + radial;
        Vector3 current_tangent = rotateAroundAxis(start_tangent, rotation_axis, current_angle);
        Vector3 current_normal = rotateAroundAxis(start_normal_, rotation_axis, current_angle);
        Vector3 binormal = current_tangent.cross(current_normal).normalized();

        // 辅助lambda：添加一个体
        auto addVoxel = [&](int i, int j) {
            Vector3 offset = binormal * static_cast<float>(i) + current_normal * static_cast<float>(j);
            OccupiedVoxelInfo info;
            info.point = Point::fromVector3(center + offset);
            info.tangent = current_tangent;
            info.normal = current_normal;
            info.j_layer = j;
            voxels.push_back(info);
        };

                for (int i = left_w; i <= right_w; ++i) addVoxel(i, upper_t);
        if (upper_t != lower_t) {
            for (int i = left_w; i <= right_w; ++i) addVoxel(i, lower_t);
        }
        for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(left_w, j);
        if (right_w != left_w) {
            for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(right_w, j);
        }
    }

    return voxels;
}

Vector3 FlatBendSegment::getStartTangent() const {
    // 旋转= binormal = tangent × normal
    Vector3 rotation_axis;
    if (upward_) {
        rotation_axis = start_normal_.cross(end_normal_).normalized();
    } else {
        rotation_axis = end_normal_.cross(start_normal_).normalized();
    }
    // 起始切向 = start_normal × rotation_axis
    return start_normal_.cross(rotation_axis).normalized();
}

Vector3 FlatBendSegment::getEndTangent() const {
    // 旋转= binormal = tangent × normal
    Vector3 rotation_axis;
    if (upward_) {
        rotation_axis = start_normal_.cross(end_normal_).normalized();
    } else {
        rotation_axis = end_normal_.cross(start_normal_).normalized();
    }
    // 旋转角度：向90度，向下-90
    float total_angle = upward_ ? (M_PI / 2.0f) : (-M_PI / 2.0f);
    // 起始切向
    Vector3 start_tangent = start_normal_.cross(rotation_axis).normalized();
    // 终点切向 = 旋转后的起始切向
    return rotateAroundAxis(start_tangent, rotation_axis, total_angle);
}

// ============================================================================
// VerticalBendSegment 实现（立弯：水平面内转弯
// ============================================================================

std::vector<OccupiedVoxelInfo> VerticalBendSegment::getOccupiedVoxels() const {
    // 基于外弧（最长弧线段）采样，确保完全覆盖，避免产生缝
    float outer_radius = radius_ + width_ / 2.0f;
    float outer_arc_length = outer_radius * std::abs(angle_);
    int num_samples = static_cast<int>(std::ceil(outer_arc_length)) + 1;
    if (num_samples < 2) num_samples = 2;

    Vector3 rotation_axis = start_normal_.normalized();
    Vector3 start_radial = start_pos_.toVector3() - center_.toVector3();
    Vector3 center_vec = center_.toVector3();
    Vector3 current_normal = start_normal_.normalized();
    float angle_sign = (angle_ < 0) ? -1.0f : 1.0f;

    int left_w, right_w, lower_t, upper_t;
    computeBounds(width_, thickness_, left_w, right_w, lower_t, upper_t);

    // 外壳体素数量估算
    int section_size = (right_w - left_w + 1) * (upper_t - lower_t + 1);
    int shell_per_section = 2 * (right_w - left_w + 1) + 2 * (upper_t - lower_t - 1);
    int estimated_shell_size = 2 * section_size + (num_samples - 2) * shell_per_section;

    std::vector<OccupiedVoxelInfo> voxels;
    voxels.reserve(estimated_shell_size);

    for (int s = 0; s < num_samples; ++s) {
        float t = static_cast<float>(s) / (num_samples - 1);
        float current_angle = angle_ * t;

        Vector3 radial = rotateAroundAxis(start_radial, rotation_axis, current_angle);
        Vector3 center = center_vec + radial;
        Vector3 current_tangent = rotation_axis.cross(radial).normalized() * angle_sign;
        Vector3 binormal = current_tangent.cross(current_normal).normalized();

        // 辅助lambda：添加一个体
        auto addVoxel = [&](int i, int j) {
            Vector3 offset = binormal * static_cast<float>(i) + current_normal * static_cast<float>(j);
            OccupiedVoxelInfo info;
            info.point = Point::fromVector3(center + offset);
            info.tangent = current_tangent;
            info.normal = current_normal;
            info.j_layer = j;
            voxels.push_back(info);
        };

                for (int i = left_w; i <= right_w; ++i) addVoxel(i, upper_t);
        if (upper_t != lower_t) {
            for (int i = left_w; i <= right_w; ++i) addVoxel(i, lower_t);
        }
        for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(left_w, j);
        if (right_w != left_w) {
            for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(right_w, j);
        }
    }
    return voxels;
}

Vector3 VerticalBendSegment::getStartTangent() const {
    Vector3 rotation_axis = start_normal_;
    Vector3 radial = start_pos_.toVector3() - center_.toVector3();
    Vector3 tangent = rotation_axis.cross(radial).normalized();
    if (angle_ < 0) tangent = tangent * -1.0f;
    return tangent;
}

Vector3 VerticalBendSegment::getEndTangent() const {
    // 使用旋转公式而非整数坐标，保证精
    Vector3 start_tangent = getStartTangent();
    return rotateAroundAxis(start_tangent, start_normal_, angle_);
}

// ============================================================================
// TwistSegment 实现
// ============================================================================

std::vector<OccupiedVoxelInfo> TwistSegment::getOccupiedVoxels() const {
    Vector3 direction = (end_pos_.toVector3() - start_pos_.toVector3()).normalized();
    float length = getLength();
    Vector3 start_vec = start_pos_.toVector3();

    // 考虑扭转时对角点的旋转路径，确保完全覆盖
    float diagonal = std::sqrt(width_ * width_ + thickness_ * thickness_) / 2.0f;
    float twist_path = diagonal * std::abs(twist_angle_);
    float total_path = length + twist_path;
    int num_samples = static_cast<int>(std::ceil(total_path)) + 1;
    if (num_samples < 2) num_samples = 2;

    int left_w, right_w, lower_t, upper_t;
    computeBounds(width_, thickness_, left_w, right_w, lower_t, upper_t);

    // 外壳体素数量估算
    int section_size = (right_w - left_w + 1) * (upper_t - lower_t + 1);
    int shell_per_section = 2 * (right_w - left_w + 1) + 2 * (upper_t - lower_t - 1);
    int estimated_shell_size = 2 * section_size + (num_samples - 2) * shell_per_section;

    std::vector<OccupiedVoxelInfo> voxels;
    voxels.reserve(estimated_shell_size);

    for (int s = 0; s < num_samples; ++s) {
        float t = static_cast<float>(s) / (num_samples - 1);
        Vector3 center = start_vec + direction * (length * t);

        float current_twist = twist_angle_ * t;
        Vector3 current_normal = rotateAroundAxis(start_normal_, direction, current_twist);
        Vector3 binormal = direction.cross(current_normal).normalized();

        // 辅助lambda：添加一个体
        auto addVoxel = [&](int i, int j) {
            Vector3 offset = binormal * static_cast<float>(i) + current_normal * static_cast<float>(j);
            OccupiedVoxelInfo info;
            info.point = Point::fromVector3(center + offset);
            info.tangent = direction;
            info.normal = current_normal;
            info.j_layer = j;
            voxels.push_back(info);
        };

                for (int i = left_w; i <= right_w; ++i) addVoxel(i, upper_t);
        if (upper_t != lower_t) {
            for (int i = left_w; i <= right_w; ++i) addVoxel(i, lower_t);
        }
        for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(left_w, j);
        if (right_w != left_w) {
            for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(right_w, j);
        }
    }

    return voxels;
}

float TwistSegment::getLength() const {
    return (end_pos_.toVector3() - start_pos_.toVector3()).norm();
}

Vector3 TwistSegment::getStartTangent() const {
    return (end_pos_.toVector3() - start_pos_.toVector3()).normalized();
}

Vector3 TwistSegment::getEndTangent() const {
    return (end_pos_.toVector3() - start_pos_.toVector3()).normalized();
}

// ============================================================================
// Bend45Segment 实现
// ============================================================================

std::vector<OccupiedVoxelInfo> Bend45Segment::getOccupiedVoxels() const {
    // 基于外弧（最长弧线段）采样，确保完全覆盖，避免产生缝
    float outer_radius = radius_ + width_ / 2.0f;
    float outer_arc_length = outer_radius * std::abs(bend_angle_);
    int num_samples = static_cast<int>(std::ceil(outer_arc_length)) + 1;
    if (num_samples < 5) num_samples = 5;

    Vector3 rotation_axis = start_normal_;
    Vector3 start_radial = start_pos_.toVector3() - center_.toVector3();
    Vector3 center_vec = center_.toVector3();
    float angle_sign = (bend_angle_ < 0) ? -1.0f : 1.0f;
    Vector3 start_tangent = rotation_axis.cross(start_radial).normalized() * angle_sign;

    // 计算起始 binormal（法向翻转的旋转轴）
    Vector3 start_binormal = start_tangent.cross(start_normal_).normalized();

    int left_w, right_w, lower_t, upper_t;
    computeBounds(width_, thickness_, left_w, right_w, lower_t, upper_t);

    // 外壳体素数量估算
    int section_size = (right_w - left_w + 1) * (upper_t - lower_t + 1);
    int shell_per_section = 2 * (right_w - left_w + 1) + 2 * (upper_t - lower_t - 1);
    int estimated_shell_size = 2 * section_size + (num_samples - 2) * shell_per_section;

    std::vector<OccupiedVoxelInfo> voxels;
    voxels.reserve(estimated_shell_size);

    // 法向翻转的总角度（180度）
    float normal_flip_angle = M_PI;

    for (int s = 0; s < num_samples; ++s) {
        float t = static_cast<float>(s) / (num_samples - 1);

        // 水平转弯角度
        float current_angle = bend_angle_ * t;
        Vector3 radial = rotateAroundAxis(start_radial, rotation_axis, current_angle);
        Vector3 arc_center = center_vec + radial;
        Vector3 normal_offset = rotation_axis * (z_offset_ * t);
        Vector3 center = arc_center + normal_offset;

        // 切向：绕起始法向旋转
        Vector3 current_tangent = rotateAroundAxis(start_tangent, rotation_axis, current_angle);

        // binormal 也随切向旋转
        Vector3 current_binormal = rotateAroundAxis(start_binormal, rotation_axis, current_angle);

        // 法向：绕当前 binormal 旋转（从 0 180 度）
        float current_normal_angle = normal_flip_angle * t;
        Vector3 current_normal = rotateAroundAxis(start_normal_, current_binormal, current_normal_angle);

        // 辅助lambda：添加一个体
        auto addVoxel = [&](int i, int j) {
            Vector3 offset = current_binormal * static_cast<float>(i) + current_normal * static_cast<float>(j);
            OccupiedVoxelInfo info;
            info.point = Point::fromVector3(center + offset);
            info.tangent = current_tangent;
            info.normal = current_normal;
            info.j_layer = j;
            voxels.push_back(info);
        };

                for (int i = left_w; i <= right_w; ++i) addVoxel(i, upper_t);
        if (upper_t != lower_t) {
            for (int i = left_w; i <= right_w; ++i) addVoxel(i, lower_t);
        }
        for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(left_w, j);
        if (right_w != left_w) {
            for (int j = lower_t + 1; j < upper_t; ++j) addVoxel(right_w, j);
        }
    }

    return voxels;
}

Vector3 Bend45Segment::getStartTangent() const {
    Vector3 radial = start_pos_.toVector3() - center_.toVector3();
    Vector3 tangent = start_normal_.cross(radial).normalized();
    if (bend_angle_ < 0) tangent = tangent * -1.0f;
    return tangent;
}

Vector3 Bend45Segment::getEndTangent() const {
    Vector3 start_tangent = getStartTangent();
    return rotateAroundAxis(start_tangent, start_normal_, bend_angle_);
}
