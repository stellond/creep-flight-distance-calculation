#include "space_analyzer.hpp"

// isObstacle, isInBounds, isVoxelFree 已移至头文件内联

bool SpaceAnalyzer::isEndpointValid(const Point& p) const {
    if (!isInBounds(p)) return false;

    // 1. 体素空闲 → 直接通过
    if (isVoxelFree(p)) {
        return true;
    }

    // 2. 体素被占用，检查周围6个方向是否有空闲
    // 如果周围有空闲体素，说明该点在障碍物表面，仍然有效
    const int64_t dx[] = { 1, -1,  0,  0,  0,  0 };
    const int64_t dy[] = { 0,  0,  1, -1,  0,  0 };
    const int64_t dz[] = { 0,  0,  0,  0,  1, -1 };

    for (int i = 0; i < 6; ++i) {
        int64_t nx = p.x() + dx[i];
        int64_t ny = p.y() + dy[i];
        int64_t nz = p.z() + dz[i];

        // 如果邻居在边界内且空闲，说明该点可接近
        if (isInBounds(nx, ny, nz) && !isObstacle(nx, ny, nz)) {
            return true;
        }
    }

    // 体素被占用，且周围6个方向都被占用 → 拒绝
    return false;
}

bool SpaceAnalyzer::hasSpace(const Point& p, const Vector3& tangent,
    const Vector3& normal) const {
    // 预计算模式：直接检查该体素是否可通行
    // collision_voxels_ 已经标记了哪些空闲体素的防护间隙内有障碍
    return isVoxelFree(p);
}

bool SpaceAnalyzer::checkClearanceShell(const Point& p, const Vector3& tangent,
    const Vector3& normal, std::unordered_set<int64_t>& checked) const {

    // 预计算模式：collision_voxels_ 已经标记了哪些空闲体素的防护间隙内有障碍
    int64_t idx = p.x() + p.y() * xsize_ + p.z() * xsize_ * ysize_;

    // 如果已经检查过，跳过
    if (checked.count(idx) > 0) {
        return true;
    }
    checked.insert(idx);

    // 检查是否越界
    if (!isInBounds(p)) {
        return false;
    }

    // 检查是否是原有障碍物
    if (obstacles_[idx]) {
        return false;
    }

    // 检查是否是间隙内有障碍的体素（预计算表）
    // 方向感知：如果collision_voxel下方（-normal方向）有地面（obstacle），
    // 说明该voxel在地面上方的间隙区域内，这是巴片正常行走的区域，允许通过。
    // 如果下方没有地面，说明靠近墙壁/天花板，仍然拒绝。
    if (collision_voxels_[idx]) {
        // 沿-normal方向探测地面（obstacle）
        int probe_depth = static_cast<int>(config_.thickness());
        // 法向通常是轴对齐的，用整数偏移快速探测
        int64_t dnx = static_cast<int64_t>(std::round(-normal.x()));
        int64_t dny = static_cast<int64_t>(std::round(-normal.y()));
        int64_t dnz = static_cast<int64_t>(std::round(-normal.z()));

        for (int d = 1; d <= probe_depth; d++) {
            int64_t nx = p.x() + dnx * d;
            int64_t ny = p.y() + dny * d;
            int64_t nz = p.z() + dnz * d;
            if (!isInBounds(nx, ny, nz)) break;
            if (obstacles_[getIndex(nx, ny, nz)]) {
                // 地面在下方 → 允许此collision_voxel
                goto passed;
            }
        }
        // 下方没有地面 → 靠近墙壁/天花板 → 拒绝
        return false;
    }

passed:
    return true;
}