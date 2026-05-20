#include "coarse_planner.hpp"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <queue>
#include <chrono>
#include <limits>
#include <iomanip>

CoarsePlanner::CoarsePlanner(const BusbarConfig& config, const SpaceAnalyzer& analyzer)
    : config_(config), analyzer_(analyzer),
      xsize_(analyzer.xsize()), ysize_(analyzer.ysize()), zsize_(analyzer.zsize()) {
}

float CoarsePlanner::heuristic(const Point& a, const Point& b) {
    float dx = static_cast<float>(a.x() - b.x());
    float dy = static_cast<float>(a.y() - b.y());
    float dz = static_cast<float>(a.z() - b.z());
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// Douglas-Peucker路径简化
std::vector<Point> CoarsePlanner::simplifyPath(const std::vector<Point>& path, float epsilon) {
    if (path.size() <= 2) return path;

    // 找到距首尾连线最远的点
    Vector3 line_start = path.front().toVector3();
    Vector3 line_end = path.back().toVector3();
    Vector3 line_dir = line_end - line_start;
    float line_len = line_dir.norm();

    float max_dist = 0;
    size_t max_idx = 0;

    if (line_len > 1e-6f) {
        Vector3 line_unit = line_dir * (1.0f / line_len);
        for (size_t i = 1; i + 1 < path.size(); ++i) {
            Vector3 v = path[i].toVector3() - line_start;
            float proj = v.dot(line_unit);
            Vector3 closest = line_start + line_unit * proj;
            float dist = (path[i].toVector3() - closest).norm();
            if (dist > max_dist) {
                max_dist = dist;
                max_idx = i;
            }
        }
    } else {
        // 起终点重合，取中点
        for (size_t i = 1; i + 1 < path.size(); ++i) {
            float dist = heuristic(path[i], path.front());
            if (dist > max_dist) {
                max_dist = dist;
                max_idx = i;
            }
        }
    }

    if (max_dist > epsilon) {
        // 递归简化两半
        std::vector<Point> left(path.begin(), path.begin() + max_idx + 1);
        std::vector<Point> right(path.begin() + max_idx, path.end());
        auto simplified_left = simplifyPath(left, epsilon);
        auto simplified_right = simplifyPath(right, epsilon);
        // 合并（去掉右半的首个重复点）
        std::vector<Point> result = simplified_left;
        result.insert(result.end(), simplified_right.begin() + 1, simplified_right.end());
        return result;
    } else {
        return {path.front(), path.back()};
    }
}

CoarsePlanResult CoarsePlanner::plan(const Point& start, const Point& goal) {
    CoarsePlanResult result;

    auto t_start = std::chrono::high_resolution_clock::now();
    std::cout << "Coarse planning (voxel-level A*)..." << std::endl;
    std::cout << "  Start: " << start << "  Goal: " << goal << std::endl;
    std::cout << "  Map: " << xsize_ << "x" << ysize_ << "x" << zsize_ << std::endl;

    // 检查起终点
    if (!isPassable(start.x(), start.y(), start.z())) {
        // 起点在碰撞区，允许通过（起点在平台上）
        std::cout << "  WARNING: Start is in collision zone, allowing." << std::endl;
    }
    if (!isPassable(goal.x(), goal.y(), goal.z())) {
        std::cout << "  WARNING: Goal is in collision zone, allowing." << std::endl;
    }

    uint64_t total_voxels = xsize_ * ysize_ * zsize_;

    // closed set: 1 bit per voxel
    std::vector<bool> closed(total_voxels, false);
    // parent: 存储父节点索引，SIZE_MAX表示无父节点
    std::vector<size_t> parent(total_voxels, SIZE_MAX);
    // g_cost: 使用flat数组，初始化为极大值
    std::vector<float> g_cost(total_voxels, std::numeric_limits<float>::max());

    struct VoxelNode {
        int64_t x, y, z;
        float f;
        bool operator>(const VoxelNode& o) const { return f > o.f; }
    };

    std::priority_queue<VoxelNode, std::vector<VoxelNode>, std::greater<VoxelNode>> open;

    size_t start_idx = toIndex(start.x(), start.y(), start.z());
    size_t goal_idx = toIndex(goal.x(), goal.y(), goal.z());
    g_cost[start_idx] = 0;
    open.push({start.x(), start.y(), start.z(), heuristic(start, goal)});

    // 26-连通邻域
    static const int dirs[26][3] = {
        {1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1},
        {1,1,0},{1,-1,0},{-1,1,0},{-1,-1,0},
        {1,0,1},{1,0,-1},{-1,0,1},{-1,0,-1},
        {0,1,1},{0,1,-1},{0,-1,1},{0,-1,-1},
        {1,1,1},{1,1,-1},{1,-1,1},{1,-1,-1},
        {-1,1,1},{-1,1,-1},{-1,-1,1},{-1,-1,-1}
    };
    // 对应的边权（1.0, sqrt(2), sqrt(3)）
    static const float edge_costs[26] = {
        1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f,
        1.414213f, 1.414213f, 1.414213f, 1.414213f,
        1.414213f, 1.414213f, 1.414213f, 1.414213f,
        1.414213f, 1.414213f, 1.414213f, 1.414213f,
        1.732050f, 1.732050f, 1.732050f, 1.732050f,
        1.732050f, 1.732050f, 1.732050f, 1.732050f
    };

    int iterations = 0;
    const int MAX_ITERATIONS = 5000000;
    bool found = false;

    while (!open.empty() && iterations < MAX_ITERATIONS) {
        VoxelNode cur = open.top();
        open.pop();
        iterations++;

        size_t cur_idx = toIndex(cur.x, cur.y, cur.z);
        if (closed[cur_idx]) continue;
        closed[cur_idx] = true;
        result.voxels_explored++;

        if (cur_idx == goal_idx) {
            found = true;
            break;
        }

        // 进度输出
        if (iterations % 100000 == 0) {
            float dist = heuristic(Point(cur.x, cur.y, cur.z), goal);
            auto t_now = std::chrono::high_resolution_clock::now();
            double elapsed = std::chrono::duration<double>(t_now - t_start).count();
            std::cout << "\r  [Coarse] iter=" << iterations
                      << " explored=" << result.voxels_explored
                      << " dist=" << static_cast<int>(dist)
                      << " elapsed=" << std::fixed << std::setprecision(1) << elapsed << "s    " << std::flush;
        }

        float cur_g = g_cost[cur_idx];

        for (int d = 0; d < 26; ++d) {
            int64_t nx = cur.x + dirs[d][0];
            int64_t ny = cur.y + dirs[d][1];
            int64_t nz = cur.z + dirs[d][2];

            if (nx < 0 || ny < 0 || nz < 0 ||
                static_cast<uint64_t>(nx) >= xsize_ ||
                static_cast<uint64_t>(ny) >= ysize_ ||
                static_cast<uint64_t>(nz) >= zsize_) continue;

            size_t n_idx = toIndex(nx, ny, nz);
            if (closed[n_idx]) continue;

            // 目标点特殊处理：即使在碰撞区也允许
            if (n_idx != goal_idx && !isPassable(nx, ny, nz)) continue;

            float new_g = cur_g + edge_costs[d];
            if (new_g < g_cost[n_idx]) {
                g_cost[n_idx] = new_g;
                parent[n_idx] = cur_idx;
                float h = heuristic(Point(nx, ny, nz), goal);
                open.push({nx, ny, nz, new_g + h});
            }
        }
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double elapsed_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();

    if (!found) {
        std::cout << "\r  Coarse planning FAILED: " << iterations << " iterations, "
                  << elapsed_ms << " ms" << std::endl;
        result.success = false;
        result.message = "No voxel-level path found";
        return result;
    }

    // 回溯路径
    std::vector<Point> full_path;
    for (size_t idx = goal_idx; idx != SIZE_MAX; idx = parent[idx]) {
        int64_t z = static_cast<int64_t>(idx / (xsize_ * ysize_));
        int64_t rem = static_cast<int64_t>(idx % (xsize_ * ysize_));
        int64_t y = rem / static_cast<int64_t>(xsize_);
        int64_t x = rem % static_cast<int64_t>(xsize_);
        full_path.emplace_back(x, y, z);
    }
    std::reverse(full_path.begin(), full_path.end());

    // Douglas-Peucker简化
    result.path = full_path;
    result.waypoints = simplifyPath(full_path, 3.0f);
    result.success = true;
    result.voxels_explored = static_cast<int>(std::count(closed.begin(), closed.end(), true));

    std::cout << "\r  Coarse path found: " << full_path.size() << " voxels -> "
              << result.waypoints.size() << " waypoints, "
              << iterations << " iterations, "
              << elapsed_ms << " ms" << std::endl;

    result.message = "Voxel-level path found";
    return result;
}
