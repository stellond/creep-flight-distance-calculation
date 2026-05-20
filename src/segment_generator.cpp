#include "segment_generator.hpp"
#include "debug_logger.hpp"
#include <cmath>
#include <iostream>
#include <chrono>
#include <atomic>
#include <map>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

// 各类候选段生成的累计时间（毫秒
static std::atomic<double> g_straight_time_ms{0};
static std::atomic<double> g_vertical_time_ms{0};
static std::atomic<double> g_flat_time_ms{0};
static std::atomic<double> g_twist_time_ms{0};
static std::atomic<double> g_bend45_time_ms{0};
static std::atomic<int> g_gen_count{0};

void printGeneratorStats() {
    std::cout << "\n=== Generator Statistics ===" << std::endl;
    std::cout << "Straight: " << g_straight_time_ms << " ms" << std::endl;
    std::cout << "VerticalBend: " << g_vertical_time_ms << " ms" << std::endl;
    std::cout << "FlatBend: " << g_flat_time_ms << " ms" << std::endl;
    std::cout << "Twist: " << g_twist_time_ms << " ms" << std::endl;
    std::cout << "Bend45: " << g_bend45_time_ms << " ms" << std::endl;
    std::cout << "Total calls: " << g_gen_count << std::endl;
    std::cout << "============================\n" << std::endl;
}

void resetGeneratorStats() {
    g_straight_time_ms = 0;
    g_vertical_time_ms = 0;
    g_flat_time_ms = 0;
    g_twist_time_ms = 0;
    g_bend45_time_ms = 0;
    g_gen_count = 0;
}

// ===== 平台检测与BFS =====
// smart_platform=true:  投票探测平台表面高度，修正坐标，统一实体平台BFS
// smart_platform=false: 从输入坐标推算，探测占用/空闲类型，双类型BFS
void SegmentGenerator::computePlatformVoxels(
    Point& platform_point,
    const Vector3& normal,
    std::unordered_set<int64_t>& platform_set,
    int64_t& detected_level)
{
    platform_set.clear();

    // 确定法向的主
    int normal_axis = -1;  // 0=X, 1=Y, 2=Z
    int normal_sign = 0;   // +1 or -1

    if (std::abs(normal.x()) > 0.9f) {
        normal_axis = 0;
        normal_sign = (normal.x() > 0) ? 1 : -1;
    } else if (std::abs(normal.y()) > 0.9f) {
        normal_axis = 1;
        normal_sign = (normal.y() > 0) ? 1 : -1;
    } else if (std::abs(normal.z()) > 0.9f) {
        normal_axis = 2;
        normal_sign = (normal.z() > 0) ? 1 : -1;
    } else {
        platform_set.insert(voxelToIndex(platform_point));
        detected_level = (normal_axis == 0) ? platform_point.x() :
                         (normal_axis == 1) ? platform_point.y() : platform_point.z();
        std::cout << "Warning: Non-axis-aligned normal, using single point platform" << std::endl;
        return;
    }

    // 获取输入点沿法向轴的坐标
    int64_t input_level = (normal_axis == 0) ? platform_point.x() :
                          (normal_axis == 1) ? platform_point.y() : platform_point.z();

    // BFS扩展方向（垂直于法向个方向）
    std::vector<std::pair<int, int>> directions;  // {axis, sign}
    std::vector<int> expand_axes;
    for (int axis = 0; axis < 3; ++axis) {
        if (axis != normal_axis) {
            directions.push_back({axis, 1});
            directions.push_back({axis, -1});
            expand_axes.push_back(axis);
        }
    }

    const int initial_radius = 5;

    if (config_.smartPlatform()) {
        // ===== Smart模式：投票探测平台表面高=====
        int probe_offset = initial_radius + 1;
        int max_probe_depth = static_cast<int>(config_.thickness()) + 3;

        std::map<int64_t, int> level_votes;

        std::vector<std::pair<int, int>> probe_dirs;
        for (int i = 0; i < 2; ++i) {
            probe_dirs.push_back({expand_axes[i], 1});
            probe_dirs.push_back({expand_axes[i], -1});
        }

        for (const auto& pd : probe_dirs) {
            Point probe = platform_point;
            if (pd.first == 0) probe = Point(probe.x() + pd.second * probe_offset, probe.y(), probe.z());
            else if (pd.first == 1) probe = Point(probe.x(), probe.y() + pd.second * probe_offset, probe.z());
            else probe = Point(probe.x(), probe.y(), probe.z() + pd.second * probe_offset);

            if (!analyzer_.isInBounds(probe)) continue;

            // 双向搜索：先向反法向搜索（原逻辑），再向法向方向搜索（修复初始猜测偏低的情况
            for (int search_dir : {-1, 1}) {
                // search_dir=-1: 反法向方向（向下，原逻辑
                // search_dir=+1: 法向方向（向上，用于发现更高处的平台
                int start_depth = (search_dir == 1) ? 1 : 0;  // 向上搜索跳过depth=0，避免重
                for (int depth = start_depth; depth <= max_probe_depth; depth++) {
                    Point test = probe;
                    int offset = search_dir * (-normal_sign) * depth;
                    if (normal_axis == 0) test = Point(probe.x() + offset, probe.y(), probe.z());
                    else if (normal_axis == 1) test = Point(probe.x(), probe.y() + offset, probe.z());
                    else test = Point(probe.x(), probe.y(), probe.z() + offset);

                    if (!analyzer_.isInBounds(test)) break;

                    if (analyzer_.isObstacle(test)) {
                        Point above = test;
                        if (normal_axis == 0) above = Point(test.x() + normal_sign, test.y(), test.z());
                        else if (normal_axis == 1) above = Point(test.x(), test.y() + normal_sign, test.z());
                        else above = Point(test.x(), test.y(), test.z() + normal_sign);

                        if (analyzer_.isInBounds(above) && !analyzer_.isObstacle(above)) {
                            int64_t level = (normal_axis == 0) ? test.x() :
                                            (normal_axis == 1) ? test.y() : test.z();
                            level_votes[level]++;
                        }
                        break;
                    }
                }
            }
        }

        detected_level = input_level;
        int max_votes = 0;
        for (const auto& [level, count] : level_votes) {
            if (count > max_votes) {
                max_votes = count;
                detected_level = level;
            }
        }

        // 修正 platform_point 到检测到的平台表面高
        if (normal_axis == 0) platform_point = Point(detected_level, platform_point.y(), platform_point.z());
        else if (normal_axis == 1) platform_point = Point(platform_point.x(), detected_level, platform_point.z());
        else platform_point = Point(platform_point.x(), platform_point.y(), detected_level);

        std::cout << "  [Smart] Platform surface detected at level " << detected_level
                  << " (votes: " << max_votes << "/" << probe_dirs.size() << ")" << std::endl;
    } else {
        // ===== Legacy模式：从输入坐标直接使用，不修正 =====
        detected_level = input_level;
        std::cout << "  [Legacy] Platform level from input: " << detected_level << std::endl;
    }

    // ===== 初始区域（处理孔洞） =====
    std::queue<Point> bfs_queue;

    for (int d1 = -initial_radius; d1 <= initial_radius; ++d1) {
        for (int d2 = -initial_radius; d2 <= initial_radius; ++d2) {
            Point p = platform_point;
            if (expand_axes[0] == 0) p = Point(p.x() + d1, p.y(), p.z());
            else if (expand_axes[0] == 1) p = Point(p.x(), p.y() + d1, p.z());
            else p = Point(p.x(), p.y(), p.z() + d1);

            if (expand_axes[1] == 0) p = Point(p.x() + d2, p.y(), p.z());
            else if (expand_axes[1] == 1) p = Point(p.x(), p.y() + d2, p.z());
            else p = Point(p.x(), p.y(), p.z() + d2);

            if (!analyzer_.isInBounds(p)) continue;

            int64_t idx = voxelToIndex(p);
            if (platform_set.count(idx) == 0) {
                platform_set.insert(idx);
                if (std::abs(d1) == initial_radius || std::abs(d2) == initial_radius) {
                    bfs_queue.push(p);
                }
            }
        }
    }

    // ===== BFS扩展 =====
    // 统一逻辑：障碍物 + 头顶normal方向）空= 平台表面
    const int max_radius = 50;

    while (!bfs_queue.empty()) {
        Point current = bfs_queue.front();
        bfs_queue.pop();

        int64_t dx = current.x() - platform_point.x();
        int64_t dy = current.y() - platform_point.y();
        int64_t dz = current.z() - platform_point.z();
        if (dx*dx + dy*dy + dz*dz > max_radius * max_radius) {
            continue;
        }

        for (const auto& dir : directions) {
            int axis = dir.first;
            int sign = dir.second;

            Point neighbor = current;
            if (axis == 0) neighbor = Point(current.x() + sign, current.y(), current.z());
            else if (axis == 1) neighbor = Point(current.x(), current.y() + sign, current.z());
            else neighbor = Point(current.x(), current.y(), current.z() + sign);

            int64_t idx = voxelToIndex(neighbor);
            if (platform_set.count(idx)) continue;
            if (!analyzer_.isInBounds(neighbor)) continue;

            Point neighbor_head = neighbor;
            if (normal_axis == 0) neighbor_head = Point(neighbor.x() + normal_sign, neighbor.y(), neighbor.z());
            else if (normal_axis == 1) neighbor_head = Point(neighbor.x(), neighbor.y() + normal_sign, neighbor.z());
            else neighbor_head = Point(neighbor.x(), neighbor.y(), neighbor.z() + normal_sign);

            bool is_obstacle = analyzer_.isObstacle(neighbor);
            bool head_is_free = analyzer_.isInBounds(neighbor_head) && !analyzer_.isObstacle(neighbor_head);

            if (is_obstacle && head_is_free) {
                platform_set.insert(idx);
                bfs_queue.push(neighbor);
            }
        }
    }
}

// ===== 初始化平=====
void SegmentGenerator::initializePlatforms() {
    computePlatformVoxels(start_platform_point_, start_platform_normal_,
                          start_platform_voxels_, start_platform_level_);
    computePlatformVoxels(goal_platform_point_, goal_platform_normal_,
                          goal_platform_voxels_, goal_platform_level_);

    // 计算外扩 clearance 范围的平台集
    float clearance = config_.clearance();
    if (clearance < 1.0f) clearance = 1.0f;
    int expand_range = static_cast<int>(std::ceil(clearance));

    // 外扩起点平台
    std::cout << "Expanding start platform: " << start_platform_voxels_.size() << " voxels..." << std::flush;
    start_platform_expanded_.clear();
    size_t expand_count = 0;
    size_t total_start = start_platform_voxels_.size();
    for (int64_t idx : start_platform_voxels_) {
        expand_count++;
        if (expand_count % 500 == 0) {
            std::cout << "\rExpanding start platform: " << expand_count << "/" << total_start << std::flush;
        }
        // 从索引还原坐
        int64_t z = idx / 10000000000LL;
        int64_t remainder = idx % 10000000000LL;
        int64_t y = remainder / 100000LL;
        int64_t x = remainder % 100000LL;

        for (int dz = -expand_range; dz <= expand_range; ++dz) {
            for (int dy = -expand_range; dy <= expand_range; ++dy) {
                for (int dx = -expand_range; dx <= expand_range; ++dx) {
                    if (dx*dx + dy*dy + dz*dz <= expand_range * expand_range) {
                        int64_t expanded_idx = (x + dx) + (y + dy) * 100000LL + (z + dz) * 10000000000LL;
                        start_platform_expanded_.insert(expanded_idx);
                    }
                }
            }
        }
    }

    std::cout << "\rExpanding start platform: " << total_start << "/" << total_start
              << " -> " << start_platform_expanded_.size() << " expanded" << std::endl;

    // 外扩终点平台
    std::cout << "Expanding goal platform: " << goal_platform_voxels_.size() << " voxels..." << std::flush;
    goal_platform_expanded_.clear();
    expand_count = 0;
    size_t total_goal = goal_platform_voxels_.size();
    for (int64_t idx : goal_platform_voxels_) {
        expand_count++;
        if (expand_count % 500 == 0) {
            std::cout << "\rExpanding goal platform: " << expand_count << "/" << total_goal << std::flush;
        }
        int64_t z = idx / 10000000000LL;
        int64_t remainder = idx % 10000000000LL;
        int64_t y = remainder / 100000LL;
        int64_t x = remainder % 100000LL;

        for (int dz = -expand_range; dz <= expand_range; ++dz) {
            for (int dy = -expand_range; dy <= expand_range; ++dy) {
                for (int dx = -expand_range; dx <= expand_range; ++dx) {
                    if (dx*dx + dy*dy + dz*dz <= expand_range * expand_range) {
                        int64_t expanded_idx = (x + dx) + (y + dy) * 100000LL + (z + dz) * 10000000000LL;
                        goal_platform_expanded_.insert(expanded_idx);
                    }
                }
            }
        }
    }

    std::cout << "\rExpanding goal platform: " << total_goal << "/" << total_goal
              << " -> " << goal_platform_expanded_.size() << " expanded" << std::endl;

    platforms_initialized_ = true;
}

// ===== isNearPlatform：判断体素是否靠近平=====
// 直接查预计算的外扩集合，O(1)复杂
bool SegmentGenerator::isNearPlatform(
    const Point& voxel,
    const Point& platform_point,
    const Vector3& platform_normal,
    bool is_start_platform) const
{
    if (!platforms_initialized_) {
        std::cerr << "Warning: Platforms not initialized!" << std::endl;
        return false;
    }

    int64_t voxel_idx = voxelToIndex(voxel);
    const auto& expanded_set = is_start_platform ? start_platform_expanded_ : goal_platform_expanded_;
    return expanded_set.count(voxel_idx) > 0;
}

SegmentGenerator::PrimitiveTemplateKey SegmentGenerator::buildPrimitiveTemplateKey(
    const BusbarSegment& segment) const {
    auto q100 = [](float v) -> int {
        return static_cast<int>(std::round(v * 100.0f));
    };
    auto q1000 = [](float v) -> int {
        return static_cast<int>(std::round(v * 1000.0f));
    };

    PrimitiveTemplateKey key;
    key.type = static_cast<int>(segment.type());
    key.w10 = static_cast<int>(std::round(segment.width() * 10.0f));
    key.h10 = static_cast<int>(std::round(segment.thickness() * 10.0f));

    Point start = segment.startPos();
    Point end = segment.endPos();
    key.dx = static_cast<int>(end.x() - start.x());
    key.dy = static_cast<int>(end.y() - start.y());
    key.dz = static_cast<int>(end.z() - start.z());

    Vector3 n0 = segment.startNormal().normalized();
    Vector3 n1 = segment.endNormal().normalized();
    Vector3 t0 = segment.getStartTangent().normalized();
    key.nx = q100(n0.x()); key.ny = q100(n0.y()); key.nz = q100(n0.z());
    key.enx = q100(n1.x()); key.eny = q100(n1.y()); key.enz = q100(n1.z());
    key.tx = q100(t0.x()); key.ty = q100(t0.y()); key.tz = q100(t0.z());

    if (const auto* flat = dynamic_cast<const FlatBendSegment*>(&segment)) {
        Point c = flat->center();
        key.cdx = static_cast<int>(c.x() - start.x());
        key.cdy = static_cast<int>(c.y() - start.y());
        key.cdz = static_cast<int>(c.z() - start.z());
        key.aux0 = q1000(flat->getBendAngle());
        key.aux1 = flat->isUpward() ? 1 : 0;
    } else if (const auto* vb = dynamic_cast<const VerticalBendSegment*>(&segment)) {
        Point c = vb->center();
        key.cdx = static_cast<int>(c.x() - start.x());
        key.cdy = static_cast<int>(c.y() - start.y());
        key.cdz = static_cast<int>(c.z() - start.z());
        key.aux0 = q1000(vb->angle());
    } else if (const auto* tw = dynamic_cast<const TwistSegment*>(&segment)) {
        key.aux0 = q1000(tw->twistAngle());
    } else if (const auto* b45 = dynamic_cast<const Bend45Segment*>(&segment)) {
        Point c = b45->center();
        key.cdx = static_cast<int>(c.x() - start.x());
        key.cdy = static_cast<int>(c.y() - start.y());
        key.cdz = static_cast<int>(c.z() - start.z());
        key.aux0 = q1000(b45->getBendAngle());
        key.aux1 = b45->isUpward() ? 1 : 0;
    }

    return key;
}

std::shared_ptr<const SegmentGenerator::PrimitiveTemplateData> SegmentGenerator::getPrimitiveTemplateData(
    const BusbarSegment& segment) const {
    PrimitiveTemplateKey key = buildPrimitiveTemplateKey(segment);

    {
        std::lock_guard<std::mutex> lock(primitive_template_cache_mutex_);
        auto it = primitive_template_cache_.find(key);
        if (it != primitive_template_cache_.end()) {
            return it->second;
        }
    }

    std::vector<OccupiedVoxelInfo> occupied = segment.getOccupiedVoxels();
    auto data = std::make_shared<PrimitiveTemplateData>();
    data->offsets.reserve(occupied.size());

    std::unordered_set<Point> unique_offsets;
    unique_offsets.reserve(occupied.size() * 2 + 1);
    Point start = segment.startPos();

    bool first = true;
    int64_t min_x = 0, min_y = 0, min_z = 0;
    int64_t max_x = 0, max_y = 0, max_z = 0;
    for (const OccupiedVoxelInfo& voxel_info : occupied) {
        Point rel = voxel_info.point - start;
        if (unique_offsets.insert(rel).second) {
            data->offsets.push_back(rel);
            if (first) {
                min_x = max_x = rel.x();
                min_y = max_y = rel.y();
                min_z = max_z = rel.z();
                first = false;
            } else {
                min_x = std::min(min_x, rel.x()); max_x = std::max(max_x, rel.x());
                min_y = std::min(min_y, rel.y()); max_y = std::max(max_y, rel.y());
                min_z = std::min(min_z, rel.z()); max_z = std::max(max_z, rel.z());
            }
        }
    }
    if (first) {
        return nullptr;
    }
    data->min_offset = Point(min_x, min_y, min_z);
    data->max_offset = Point(max_x, max_y, max_z);

    // Build sparse template for cheap early reject (~<=64 samples).
    const size_t N = data->offsets.size();
    size_t stride = std::max<size_t>(1, N / 64);
    data->sparse_offsets.reserve((N + stride - 1) / stride + 2);
    for (size_t i = 0; i < N; i += stride) {
        data->sparse_offsets.push_back(data->offsets[i]);
    }
    if (!data->offsets.empty()) {
        data->sparse_offsets.push_back(data->offsets.back());
    }

    {
        std::lock_guard<std::mutex> lock(primitive_template_cache_mutex_);
        auto [it, inserted] = primitive_template_cache_.emplace(key, data);
        return inserted ? data : it->second;
    }
}

void SegmentGenerator::ensureCollisionHierarchyBuilt() const {
    if (collision_hierarchy_ready_) return;

    std::lock_guard<std::mutex> guard(collision_hierarchy_mutex_);
    if (collision_hierarchy_ready_) return;

    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    const uint64_t zs = analyzer_.zsize();
    const size_t total = static_cast<size_t>(xs * ys * zs);

    blocked_type_grid_.assign(total, 0);

    const int64_t block_size = kCollisionBlockSize;
    const int64_t bx = (static_cast<int64_t>(xs) + block_size - 1) / block_size;
    const int64_t by = (static_cast<int64_t>(ys) + block_size - 1) / block_size;
    const int64_t bz = (static_cast<int64_t>(zs) + block_size - 1) / block_size;
    std::vector<uint8_t> blocked_block_occ(static_cast<size_t>(bx * by * bz), 0);

    const int coarse_cap_int = std::max(6, static_cast<int>(
        std::ceil(std::max(config_.width(), config_.thickness()) * 0.5f + 3.0f)));
    const uint16_t coarse_cap = static_cast<uint16_t>(std::min(65534, coarse_cap_int));
    const uint16_t inf_dist = std::numeric_limits<uint16_t>::max();
    clearance_lb_grid_.assign(total, inf_dist);

    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };
    auto blockIndex3d = [bx, by](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * bx + z * bx * by);
    };

    std::queue<Point> q;
    for (int64_t z = 0; z < static_cast<int64_t>(zs); ++z) {
        for (int64_t y = 0; y < static_cast<int64_t>(ys); ++y) {
            for (int64_t x = 0; x < static_cast<int64_t>(xs); ++x) {
                Point p(x, y, z);
                uint8_t type = 0;
                if (analyzer_.isObstacle(p)) {
                    type = 1;
                } else if (analyzer_.isCollisionVoxel(p)) {
                    bool near_start = platforms_initialized_ &&
                        isNearPlatform(p, start_platform_point_, start_platform_normal_, true);
                    bool near_goal = platforms_initialized_ &&
                        isNearPlatform(p, goal_platform_point_, goal_platform_normal_, false);
                    if (!near_start && !near_goal) {
                        type = 2;
                    }
                }

                if (type != 0) {
                    size_t idx = index3d(x, y, z);
                    blocked_type_grid_[idx] = type;
                    clearance_lb_grid_[idx] = 0;
                    size_t bidx = blockIndex3d(x / block_size, y / block_size, z / block_size);
                    blocked_block_occ[bidx] = 1;
                    q.push(p);
                }
            }
        }
    }

    if (!q.empty()) {
        static const int dirs[26][3] = {
            {-1,-1,-1},{-1,-1,0},{-1,-1,1},{-1,0,-1},{-1,0,0},{-1,0,1},{-1,1,-1},{-1,1,0},{-1,1,1},
            { 0,-1,-1},{ 0,-1,0},{ 0,-1,1},{ 0,0,-1},            { 0,0,1},{ 0,1,-1},{ 0,1,0},{ 0,1,1},
            { 1,-1,-1},{ 1,-1,0},{ 1,-1,1},{ 1,0,-1},{ 1,0,0},{ 1,0,1},{ 1,1,-1},{ 1,1,0},{ 1,1,1}
        };

        while (!q.empty()) {
            Point cur = q.front();
            q.pop();
            size_t cur_idx = index3d(cur.x(), cur.y(), cur.z());
            uint16_t d = clearance_lb_grid_[cur_idx];
            if (d >= coarse_cap) continue;

            uint16_t nd = static_cast<uint16_t>(d + 1);
            for (const auto& v : dirs) {
                int64_t nx = cur.x() + v[0];
                int64_t ny = cur.y() + v[1];
                int64_t nz = cur.z() + v[2];
                if (nx < 0 || ny < 0 || nz < 0 ||
                    nx >= static_cast<int64_t>(xs) ||
                    ny >= static_cast<int64_t>(ys) ||
                    nz >= static_cast<int64_t>(zs)) {
                    continue;
                }

                size_t nidx = index3d(nx, ny, nz);
                if (nd < clearance_lb_grid_[nidx]) {
                    clearance_lb_grid_[nidx] = nd;
                    q.push(Point(nx, ny, nz));
                }
            }
        }
    }

    const uint16_t far_dist = static_cast<uint16_t>(coarse_cap + 1);
    for (auto& d : clearance_lb_grid_) {
        if (d == inf_dist || d > far_dist) d = far_dist;
    }

    blocked_block_x_ = bx;
    blocked_block_y_ = by;
    blocked_block_z_ = bz;
    const int64_t px = bx + 1;
    const int64_t py = by + 1;
    const int64_t pz = bz + 1;
    blocked_block_prefix_.assign(static_cast<size_t>(px * py * pz), 0);

    auto prefixIndex3d = [px, py](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * px + z * px * py);
    };

    for (int64_t z = 1; z <= bz; ++z) {
        for (int64_t y = 1; y <= by; ++y) {
            for (int64_t x = 1; x <= bx; ++x) {
                uint32_t occ = blocked_block_occ[blockIndex3d(x - 1, y - 1, z - 1)] ? 1u : 0u;
                blocked_block_prefix_[prefixIndex3d(x, y, z)] =
                    occ
                    + blocked_block_prefix_[prefixIndex3d(x - 1, y, z)]
                    + blocked_block_prefix_[prefixIndex3d(x, y - 1, z)]
                    + blocked_block_prefix_[prefixIndex3d(x, y, z - 1)]
                    - blocked_block_prefix_[prefixIndex3d(x - 1, y - 1, z)]
                    - blocked_block_prefix_[prefixIndex3d(x - 1, y, z - 1)]
                    - blocked_block_prefix_[prefixIndex3d(x, y - 1, z - 1)]
                    + blocked_block_prefix_[prefixIndex3d(x - 1, y - 1, z - 1)];
            }
        }
    }

    collision_hierarchy_ready_ = true;
}

bool SegmentGenerator::isSegmentValid(const BusbarSegment& segment) const {
    ensureCollisionHierarchyBuilt();

    auto template_data = getPrimitiveTemplateData(segment);
    if (!template_data || template_data->offsets.empty()) return false;
    Point start = segment.startPos();
    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };

    // Layer 1: AABB quick reject (out-of-bounds)
    int64_t aabb_min_x = start.x() + template_data->min_offset.x();
    int64_t aabb_min_y = start.y() + template_data->min_offset.y();
    int64_t aabb_min_z = start.z() + template_data->min_offset.z();
    int64_t aabb_max_x = start.x() + template_data->max_offset.x();
    int64_t aabb_max_y = start.y() + template_data->max_offset.y();
    int64_t aabb_max_z = start.z() + template_data->max_offset.z();
    if (aabb_min_x < 0 || aabb_min_y < 0 || aabb_min_z < 0 ||
        static_cast<uint64_t>(aabb_max_x) >= analyzer_.xsize() ||
        static_cast<uint64_t>(aabb_max_y) >= analyzer_.ysize() ||
        static_cast<uint64_t>(aabb_max_z) >= analyzer_.zsize()) {
        return false;
    }

    // Layer 1.5: coarse block-AABB empty check (conservative fast accept)
    if (!blocked_block_prefix_.empty() &&
        blocked_block_x_ > 0 && blocked_block_y_ > 0 && blocked_block_z_ > 0) {
        const int64_t bs = kCollisionBlockSize;
        int64_t cbx0 = aabb_min_x / bs;
        int64_t cby0 = aabb_min_y / bs;
        int64_t cbz0 = aabb_min_z / bs;
        int64_t cbx1 = aabb_max_x / bs;
        int64_t cby1 = aabb_max_y / bs;
        int64_t cbz1 = aabb_max_z / bs;

        auto clamp = [](int64_t v, int64_t lo, int64_t hi) -> int64_t {
            return std::max(lo, std::min(v, hi));
        };
        cbx0 = clamp(cbx0, 0, blocked_block_x_ - 1);
        cby0 = clamp(cby0, 0, blocked_block_y_ - 1);
        cbz0 = clamp(cbz0, 0, blocked_block_z_ - 1);
        cbx1 = clamp(cbx1, 0, blocked_block_x_ - 1);
        cby1 = clamp(cby1, 0, blocked_block_y_ - 1);
        cbz1 = clamp(cbz1, 0, blocked_block_z_ - 1);

        const int64_t px = blocked_block_x_ + 1;
        const int64_t py = blocked_block_y_ + 1;
        auto prefixIndex3d = [px, py](int64_t x, int64_t y, int64_t z) -> size_t {
            return static_cast<size_t>(x + y * px + z * px * py);
        };

        auto pref = [&](int64_t x, int64_t y, int64_t z) -> uint32_t {
            return blocked_block_prefix_[prefixIndex3d(x, y, z)];
        };

        int64_t x0 = cbx0, y0 = cby0, z0 = cbz0;
        int64_t x1 = cbx1 + 1, y1 = cby1 + 1, z1 = cbz1 + 1;
        uint32_t block_sum =
            pref(x1, y1, z1)
            - pref(x0, y1, z1)
            - pref(x1, y0, z1)
            - pref(x1, y1, z0)
            + pref(x0, y0, z1)
            + pref(x0, y1, z0)
            + pref(x1, y0, z0)
            - pref(x0, y0, z0);

        if (block_sum == 0) {
            return true;
        }
    }

    // Layer 2: sparse coarse precheck
    for (const Point& rel : template_data->sparse_offsets) {
        Point voxel(start.x() + rel.x(), start.y() + rel.y(), start.z() + rel.z());
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        if (blocked_type_grid_[idx] != 0) return false;
    }

    // Layer 3: precise full template check
    for (const Point& rel : template_data->offsets) {
        Point voxel(start.x() + rel.x(), start.y() + rel.y(), start.z() + rel.z());
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        uint8_t t = blocked_type_grid_[idx];
        if (t == 1) {
            if (g_debug_logger.isEnabled()) {
                bool near_start = isNearPlatform(voxel, start_platform_point_, start_platform_normal_, true);
                bool near_goal = isNearPlatform(voxel, goal_platform_point_, goal_platform_normal_, false);
                CollisionRecord record;
                record.voxel = voxel;
                record.segment_start = segment.startPos();
                record.segment_end = segment.endPos();
                record.segment_type = segment.type();
                record.failure_reason = "OBSTACLE";
                record.was_relaxed = false;
                record.near_start_platform = near_start;
                record.near_goal_platform = near_goal;
                g_debug_logger.logCollision(record);
            }
            return false;
        } else if (t == 2) {
            bool near_start = isNearPlatform(voxel, start_platform_point_, start_platform_normal_, true);
            bool near_goal = isNearPlatform(voxel, goal_platform_point_, goal_platform_normal_, false);
            if (g_debug_logger.isEnabled()) {
                CollisionRecord record;
                record.voxel = voxel;
                record.segment_start = segment.startPos();
                record.segment_end = segment.endPos();
                record.segment_type = segment.type();
                record.failure_reason = "CLEARANCE_NOT_NEAR_PLATFORM";
                record.was_relaxed = false;
                record.near_start_platform = near_start;
                record.near_goal_platform = near_goal;
                g_debug_logger.logCollision(record);
            }
            return false;
        }
    }

    return true;
}
std::vector<SegmentCandidate> SegmentGenerator::generateStraightCandidates(
    const SegmentEndState& current) const {

    std::vector<SegmentCandidate> candidates;

    if (!config_.isSegmentAllowed(SegmentType::STRAIGHT))
        return candidates;

    static const std::vector<int> kLengthsFromBend = {
        1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512
    };
    static const std::vector<int> kLengthsFromStraight = {
        2, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512
    };
    const std::vector<int>& lengths =
        (current.last_type == SegmentType::STRAIGHT) ? kLengthsFromStraight : kLengthsFromBend;
    int max_length = lengths.back();

    ensureCollisionHierarchyBuilt();
    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };

    // Limit straight scan length based on distance to goal
    Vector3 goal_vec_scan = goal_platform_point_.toVector3();
    float dist_to_goal = (goal_vec_scan - current.position.toVector3()).norm();
    int max_scan_length = static_cast<int>(dist_to_goal * 1.5f + 30.0f);
    if (max_scan_length < 1) max_scan_length = 1;
    if (max_scan_length < max_length) max_length = max_scan_length;


    Vector3 tangent = current.tangent;
    Vector3 start_vec = current.position.toVector3();
    std::unordered_set<Point> seen_endpoints;
    seen_endpoints.reserve(lengths.size() * 2);

    // 碰撞检测lambda
    auto checkVoxel = [&](const Point& voxel) -> bool {
        if (!analyzer_.isInBounds(voxel)) return true;
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        return blocked_type_grid_[idx] != 0;
    };

    const bool extending_straight = (current.last_type == SegmentType::STRAIGHT);
    Vector3 locked_dir = current.tangent.normalized();

    // 直接按离散长度生成候选并做精确碰撞检测，避免逐截面扫描开销
    for (int length : lengths) {
        if (length > max_length) break;

        Vector3 end_vec = start_vec + tangent * static_cast<float>(length);
        Point end_pos = Point::fromVector3(end_vec);
        if (!seen_endpoints.insert(end_pos).second) {
            continue;
        }
        if (checkVoxel(end_pos)) continue;

        Vector3 actual_disp = end_pos.toVector3() - current.position.toVector3();
        float actual_len = actual_disp.norm();
        if (actual_len < 0.5f) continue;
        Vector3 actual_dir = actual_disp * (1.0f / actual_len);
        float dir_consistency = actual_dir.dot(tangent);
        const float min_consistency = extending_straight ? 0.995f : 0.98f;
        if (dir_consistency < min_consistency) continue;

        // 硬规则：直段后继直段必须保持同方向，只允许“延伸”不允许“转向”。
        Vector3 seg_dir = extending_straight ? locked_dir : actual_dir;
        if (extending_straight && seg_dir.dot(actual_dir) < 0.995f) {
            continue;
        }

        auto segment = std::make_shared<StraightSegment>(
            current.position, current.normal,
            end_pos, current.normal,
            config_.width(), config_.thickness(),
            seg_dir
        );

        if (!isSegmentValid(*segment)) continue;

        SegmentEndState end_state(end_pos, current.normal, seg_dir,
            SegmentType::STRAIGHT);

        candidates.emplace_back(end_state, segment, segment->getCost());
    }

    return candidates;
}

// 平弯（改变法向的弯段
std::vector<SegmentCandidate> SegmentGenerator::generateFlatBendCandidates(
    const SegmentEndState& current) const {

    std::vector<SegmentCandidate> candidates;

    if (!config_.isSegmentAllowed(SegmentType::FLAT_BEND))
        return candidates;

    // 转弯半径基于厚度
    float radius = config_.flat_bend_factor * config_.thickness();
    static const std::vector<bool> directions = { true, false };  // true=向上, false=向下

    ensureCollisionHierarchyBuilt();
    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };

    auto endpointBlocked = [&](const Point& voxel) -> bool {
        if (!analyzer_.isInBounds(voxel)) return true;
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        return blocked_type_grid_[idx] != 0;
    };


    for (bool upward : directions) {
        // 计算副法向（旋转轴）
        Vector3 binormal = current.tangent.cross(current.normal).normalized();
        Vector3 axis = binormal;

        // 圆心在法向正方向（向上）或反方向（向下）
        Vector3 radial_to_center = upward ? current.normal : -current.normal;

        // 保持浮点数精
        Vector3 center_float = current.position.toVector3() + radial_to_center * radius;

        // 旋转角度：向上是+90度，向下90
        float angle = upward ? (M_PI / 2.0f) : (-M_PI / 2.0f);

        // 计算终点位置（使用浮点数
        Vector3 start_radial = current.position.toVector3() - center_float;
        Vector3 end_radial = rotateAroundAxis(start_radial, axis, angle);
        Vector3 end_pos_float = center_float + end_radial;

        // 最后才转换成整数坐
        Point center = Point::fromVector3(center_float);
        Point end_pos = Point::fromVector3(end_pos_float);
        if (endpointBlocked(end_pos)) continue;

        // 计算终点法向（围绕binormal旋转
        Vector3 end_normal = rotateAroundAxis(current.normal, axis, angle);
        Vector3 end_tangent = rotateAroundAxis(current.tangent, axis, angle);

        auto segment = std::make_shared<FlatBendSegment>(
            current.position, current.normal,
            end_pos, end_normal,
            config_.width(), config_.thickness(),
            center, radius, upward
        );

        if (!isSegmentValid(*segment))
            continue;

        SegmentEndState end_state(end_pos, end_normal, end_tangent,
            SegmentType::FLAT_BEND);

        candidates.emplace_back(end_state, segment, segment->getCost());
    }

    return candidates;
}

// 立弯（在水平面内转弯，法向不变）
std::vector<SegmentCandidate> SegmentGenerator::generateVerticalBendCandidates(
    const SegmentEndState& current) const {

    std::vector<SegmentCandidate> candidates;

    if (!config_.isSegmentAllowed(SegmentType::VERTICAL_BEND))
        return candidates;

    float radius = config_.vertical_bend_factor * config_.width();

    ensureCollisionHierarchyBuilt();
    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };

    auto endpointBlocked = [&](const Point& voxel) -> bool {
        if (!analyzer_.isInBounds(voxel)) return true;
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        return blocked_type_grid_[idx] != 0;
    };

    static const std::vector<float> angles = {
        M_PI / 12.0f,   // +15
        -M_PI / 12.0f,  // -15
        M_PI / 8.0f,    // +22.5
        -M_PI / 8.0f,   // -22.5
        M_PI / 6.0f,    // +30
        -M_PI / 6.0f,   // -30
        5 * M_PI / 24.0f,   // +37.5
        -5 * M_PI / 24.0f,  // -37.5
        M_PI / 4.0f,    // +45
        -M_PI / 4.0f,   // -45
        7 * M_PI / 24.0f,   // +52.5
        -7 * M_PI / 24.0f,  // -52.5
        M_PI / 3.0f,    // +60
        -M_PI / 3.0f,   // -60
        3 * M_PI / 8.0f,    // +67.5
        -3 * M_PI / 8.0f,   // -67.5
        5 * M_PI / 12.0f,   // +75
        -5 * M_PI / 12.0f,  // -75
        11 * M_PI / 24.0f,  // +82.5
        -11 * M_PI / 24.0f, // -82.5
        M_PI / 2.0f,    // +90
        -M_PI / 2.0f    // -90
    };

    for (float angle : angles) {
        // 旋转轴是法向
        Vector3 axis = current.normal;

        // 计算垂直于切向的径向（指向圆心）
        // 如果是逆时针旋转（angle > 0），圆心在切向的左侧
        // 如果是顺时针旋转（angle < 0），圆心在切向的右侧
        Vector3 radial_to_center;
        if (angle > 0) {
            // 逆时针：圆心在左
            radial_to_center = axis.cross(current.tangent).normalized();
        }
        else {
            // 顺时针：圆心在右
            radial_to_center = current.tangent.cross(axis).normalized();
        }

        // 保持浮点数精度，避免整数转换误差累积
        Vector3 center_float = current.position.toVector3() + radial_to_center * radius;

        // 计算终点位置（使用浮点数
        Vector3 start_radial = current.position.toVector3() - center_float;
        Vector3 end_radial = rotateAroundAxis(start_radial, axis, angle);
        Vector3 end_pos_float = center_float + end_radial;

        // 最后才转换成整数坐
        Point center = Point::fromVector3(center_float);
        Point end_pos = Point::fromVector3(end_pos_float);

        // 计算终点切向
        Vector3 end_tangent = rotateAroundAxis(current.tangent, axis, angle);

        // 法向保持不变
        Vector3 end_normal = current.normal;

        // 快速边界检
        if (endpointBlocked(end_pos)) continue;

        auto segment = std::make_shared<VerticalBendSegment>(
            current.position, current.normal,
            end_pos, end_normal,
            config_.width(), config_.thickness(),
            center, radius, angle
        );

        if (!isSegmentValid(*segment))
            continue;

        SegmentEndState end_state(end_pos, end_normal, end_tangent,
            SegmentType::VERTICAL_BEND);

        candidates.emplace_back(end_state, segment, segment->getCost());
    }

    return candidates;
}

std::vector<SegmentCandidate> SegmentGenerator::generateTwistCandidates(
    const SegmentEndState& current) const {

    std::vector<SegmentCandidate> candidates;

    if (!config_.isSegmentAllowed(SegmentType::TWIST))
        return candidates;

    float twist_length = config_.twist_factor * config_.width();
    static const std::vector<float> twist_angles = { M_PI / 2.0f, -M_PI / 2.0f };  // 正负90

    ensureCollisionHierarchyBuilt();
    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };

    auto endpointBlocked = [&](const Point& voxel) -> bool {
        if (!analyzer_.isInBounds(voxel)) return true;
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        return blocked_type_grid_[idx] != 0;
    };

    for (float angle : twist_angles) {
        Vector3 end_vec = current.position.toVector3() +
            current.tangent * twist_length;
        Point end_pos = Point::fromVector3(end_vec);
        if (endpointBlocked(end_pos)) continue;

        Vector3 end_normal = rotateAroundAxis(current.normal, current.tangent, angle);

        auto segment = std::make_shared<TwistSegment>(
            current.position, current.normal,
            end_pos, end_normal,
            config_.width(), config_.thickness(),
            angle
        );

        if (!isSegmentValid(*segment))
            continue;

        SegmentEndState end_state(end_pos, end_normal, current.tangent,
            SegmentType::TWIST);

        candidates.emplace_back(end_state, segment, segment->getCost());
    }

    return candidates;
}


std::vector<SegmentCandidate> SegmentGenerator::generateBend45Candidates(
    const SegmentEndState& current) const {

    std::vector<SegmentCandidate> candidates;

    if (!config_.isSegmentAllowed(SegmentType::BEND_45))
        return candidates;

    // Bend45转弯半径基于宽度（类似立弯）
    float radius = config_.bend_45_factor * config_.width();

    // BEND支持的水平转角（类似立弯
    static const std::vector<float> bend_angles = {
        M_PI / 4.0f,   // +45
        -M_PI / 4.0f,  // -45
        M_PI / 2.0f,   // +90
        -M_PI / 2.0f   // -90
    };

    // Bend45两种法向翻转方向（独立于转弯角度
    static const std::vector<bool> normal_directions = { true, false };  // true=正向 false=负向

    ensureCollisionHierarchyBuilt();
    const uint64_t xs = analyzer_.xsize();
    const uint64_t ys = analyzer_.ysize();
    auto index3d = [xs, ys](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * static_cast<int64_t>(xs) +
                                   z * static_cast<int64_t>(xs) * static_cast<int64_t>(ys));
    };

    auto endpointBlocked = [&](const Point& voxel) -> bool {
        if (!analyzer_.isInBounds(voxel)) return true;
        size_t idx = index3d(voxel.x(), voxel.y(), voxel.z());
        return blocked_type_grid_[idx] != 0;
    };

    for (float angle : bend_angles) {
        for (bool is_upward : normal_directions) {
            // 旋转= 当前法向
            Vector3 rotation_axis = current.normal;

            // 确定圆心方向（垂直于切向和法向）
            Vector3 radial_direction;
            if (angle > 0) {
                // 逆时针转弯：圆心在左
                radial_direction = rotation_axis.cross(current.tangent).normalized();
            }
            else {
                // 顺时针转弯：圆心在右
                radial_direction = current.tangent.cross(rotation_axis).normalized();
            }

            // 保持浮点数精
            Vector3 center_float = current.position.toVector3() + radial_direction * radius;

            // 计算圆弧终点（在垂直于法向的平面内，使用浮点数）
            Vector3 start_radial = current.position.toVector3() - center_float;
            Vector3 end_radial = rotateAroundAxis(start_radial, rotation_axis, angle);
            Vector3 arc_end = center_float + end_radial;

            // 计算 z_offset = 2bH + H
            float z_offset = 2.0f * config_.bend_45_factor * config_.thickness()
                + config_.thickness();

            // 终点位置 = 圆弧终点 + 法向偏移
            Vector3 normal_offset = rotation_axis * z_offset;
            if (!is_upward) {
                normal_offset = normal_offset * -1.0f;
            }

            Vector3 end_pos_float = arc_end + normal_offset;

            // 最后才转换成整数坐
            Point center = Point::fromVector3(center_float);
            Point end_pos = Point::fromVector3(end_pos_float);

            // 检查终点是否在有效范围
            if (endpointBlocked(end_pos)) {
                continue;
            }

            // 计算终点切向（方向旋转）
            Vector3 end_tangent = rotateAroundAxis(current.tangent, rotation_axis, angle);

            // 计算终点法向（翻转）
            Vector3 end_normal = -current.normal;

            // 创建 Bend45Segment
            auto segment = std::make_shared<Bend45Segment>(
                current.position, current.normal,
                end_pos, end_normal,
                config_.width(), config_.thickness(),
                center, radius, angle, is_upward
            );

            // 碰撞检
            if (!isSegmentValid(*segment)) {
                continue;
            }

            // 创建候选状
            SegmentEndState end_state(
                end_pos,
                end_normal,
                end_tangent,
                SegmentType::BEND_45
            );

            candidates.emplace_back(end_state, segment, segment->getCost());
        }
    }

    return candidates;
}

std::vector<SegmentCandidate> SegmentGenerator::generateSuccessors(
    const SegmentEndState& current) const {

    std::vector<SegmentCandidate> all_candidates;

    // 检查上一段类
    SegmentType last_type = current.last_type;
    bool can_generate_bends = (last_type == SegmentType::STRAIGHT ||
        last_type == SegmentType::BEGIN);

    // 用于存储各类候选段的临时容
    std::vector<SegmentCandidate> straights, vertical_bends, flat_bends, twists, bend45s;

    g_gen_count++;

#ifdef _OPENMP
    // OpenMP并行生成各类候选段
    #pragma omp parallel sections
    {
        #pragma omp section
        {
            auto t1 = std::chrono::high_resolution_clock::now();
            straights = generateStraightCandidates(current);
            auto t2 = std::chrono::high_resolution_clock::now();
            g_straight_time_ms = g_straight_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
        }
        #pragma omp section
        {
            if (can_generate_bends) {
                auto t1 = std::chrono::high_resolution_clock::now();
                vertical_bends = generateVerticalBendCandidates(current);
                auto t2 = std::chrono::high_resolution_clock::now();
                g_vertical_time_ms = g_vertical_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
            }
        }
        #pragma omp section
        {
            if (can_generate_bends) {
                auto t1 = std::chrono::high_resolution_clock::now();
                flat_bends = generateFlatBendCandidates(current);
                auto t2 = std::chrono::high_resolution_clock::now();
                g_flat_time_ms = g_flat_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
            }
        }
        #pragma omp section
        {
            if (can_generate_bends) {
                auto t1 = std::chrono::high_resolution_clock::now();
                twists = generateTwistCandidates(current);
                auto t2 = std::chrono::high_resolution_clock::now();
                g_twist_time_ms = g_twist_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
            }
        }
        #pragma omp section
        {
            if (can_generate_bends) {
                auto t1 = std::chrono::high_resolution_clock::now();
                bend45s = generateBend45Candidates(current);
                auto t2 = std::chrono::high_resolution_clock::now();
                g_bend45_time_ms = g_bend45_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
            }
        }
    }
#else
    // 无OpenMP时串行执
    {
        auto t1 = std::chrono::high_resolution_clock::now();
        straights = generateStraightCandidates(current);
        auto t2 = std::chrono::high_resolution_clock::now();
        g_straight_time_ms = g_straight_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
    }
    if (can_generate_bends) {
        {
            auto t1 = std::chrono::high_resolution_clock::now();
            vertical_bends = generateVerticalBendCandidates(current);
            auto t2 = std::chrono::high_resolution_clock::now();
            g_vertical_time_ms = g_vertical_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
        }
        {
            auto t1 = std::chrono::high_resolution_clock::now();
            flat_bends = generateFlatBendCandidates(current);
            auto t2 = std::chrono::high_resolution_clock::now();
            g_flat_time_ms = g_flat_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
        }
        {
            auto t1 = std::chrono::high_resolution_clock::now();
            twists = generateTwistCandidates(current);
            auto t2 = std::chrono::high_resolution_clock::now();
            g_twist_time_ms = g_twist_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
        }
        {
            auto t1 = std::chrono::high_resolution_clock::now();
            bend45s = generateBend45Candidates(current);
            auto t2 = std::chrono::high_resolution_clock::now();
            g_bend45_time_ms = g_bend45_time_ms + std::chrono::duration<double, std::milli>(t2 - t1).count();
        }
    }
#endif

    // 合并所有候选段
    all_candidates.insert(all_candidates.end(), straights.begin(), straights.end());
    all_candidates.insert(all_candidates.end(), vertical_bends.begin(), vertical_bends.end());
    all_candidates.insert(all_candidates.end(), flat_bends.begin(), flat_bends.end());
    all_candidates.insert(all_candidates.end(), twists.begin(), twists.end());
    all_candidates.insert(all_candidates.end(), bend45s.begin(), bend45s.end());

    float fixed_cost = config_.segmentFixedCost();
    for (auto& cand : all_candidates) {
        if (cand.end_state.last_type != SegmentType::STRAIGHT) {
            cand.cost += fixed_cost;
        }

    }

    // 剪枝：过滤掉弯段终点距离目标太近的候
    // 如果弯段终点距离目标 < min_begin_length_，则无法再接足够长的直段到达终点
    // 最后一段必须是直段，所以弯段不能直接到达终
    float min_end_dist = config_.min_begin_length_;
    std::vector<SegmentCandidate> filtered_candidates;
    filtered_candidates.reserve(all_candidates.size());

    Vector3 goal_vec = goal_platform_point_.toVector3();
    Vector3 start_vec = start_platform_point_.toVector3();
    Vector3 current_vec = current.position.toVector3();
    float current_dist_to_goal = (goal_vec - current_vec).norm();
    float away_limit_straight = std::max(18.0f, 1.2f * config_.width());
    float away_limit_bend = std::max(30.0f, 2.0f * config_.width());

    // 折叠检测阈
    float fold_proj_threshold = config_.width();
    float fold_proj_threshold_sq = fold_proj_threshold * fold_proj_threshold;
    float fold_height_threshold = config_.thickness();

    for (auto& cand : all_candidates) {
        Vector3 end_vec = cand.end_state.position.toVector3();
        Vector3 to_goal = goal_vec - end_vec;
        float dist_to_goal = to_goal.norm();

        // 剪掉明显“远离目标过多”的动作，避免大规模折返
        float away_limit = (cand.end_state.last_type == SegmentType::STRAIGHT)
            ? away_limit_straight
            : away_limit_bend;
        if (dist_to_goal > current_dist_to_goal + away_limit) {
            continue;
        }

        // 直段额外限制：切向明显背离目标时直接剪掉
        if (cand.end_state.last_type == SegmentType::STRAIGHT && dist_to_goal > 1.0f) {
            Vector3 to_goal_dir = to_goal * (1.0f / dist_to_goal);
            if (cand.end_state.tangent.dot(to_goal_dir) < -0.15f) {
                continue;
            }
        }

        // 硬规则兜底：直段后继直段必须同方向。
        if (current.last_type == SegmentType::STRAIGHT &&
            cand.end_state.last_type == SegmentType::STRAIGHT) {
            float dir_dot = current.tangent.normalized().dot(cand.end_state.tangent.normalized());
            if (dir_dot < 0.999f) continue;
        }

        // 直段不需要距离过
        if (cand.end_state.last_type != SegmentType::STRAIGHT) {
            // 弯段：检查终点到目标的距
            // 只有距离 >= min_begin_length_ 才保留，否则剪掉
            if (dist_to_goal < min_end_dist) {
                continue;
            }
        }

        // 折叠检
        // 检查终点平台折
        Vector3 to_goal_end = end_vec - goal_vec;
        float height_goal = to_goal_end.dot(goal_platform_normal_);
        Vector3 proj_on_goal = to_goal_end - goal_platform_normal_ * height_goal;
        float proj_dist_goal_sq = proj_on_goal.dot(proj_on_goal);
        if (proj_dist_goal_sq < fold_proj_threshold_sq && height_goal > fold_height_threshold) {
            continue;
        }

        // 检查起点平台折
        Vector3 to_start = end_vec - start_vec;
        float height_start = to_start.dot(start_platform_normal_);
        Vector3 proj_on_start = to_start - start_platform_normal_ * height_start;
        float proj_dist_start_sq = proj_on_start.dot(proj_on_start);
        if (proj_dist_start_sq < fold_proj_threshold_sq && height_start > fold_height_threshold) {
            continue;
        }

        // 方向引导：根据终点方向与目标方向的对齐程度调整代
        // 计算终点到目标的方向
        Vector3 end_to_goal = goal_vec - cand.end_state.position.toVector3();
        float end_dist = end_to_goal.norm();
        if (end_dist > 0.1f) {
            Vector3 end_dir_to_goal = end_to_goal.normalized();
            float end_tangent_alignment = cand.end_state.tangent.dot(end_dir_to_goal);

            // 只对直段应用方向引导，弯段不应用任何方向奖励
            if (cand.end_state.last_type == SegmentType::STRAIGHT) {
                // 直段：0.9x ~ 1.1x（适度奖励朝向目标）
                float direction_factor = 1.0f - 0.1f * end_tangent_alignment;
                cand.cost *= direction_factor;
            }
            // 弯段不应用方向引导，保持原始代价
        }

        filtered_candidates.push_back(cand);
    }
    // 去重：相同终点状态只保留最低代价候选，避免等价分支爆炸。
    std::vector<SegmentCandidate> deduped_candidates;
    deduped_candidates.reserve(filtered_candidates.size());
    std::unordered_map<SegmentEndState, size_t> best_idx;
    best_idx.reserve(filtered_candidates.size() * 2 + 1);

    for (auto& cand : filtered_candidates) {
        auto it = best_idx.find(cand.end_state);
        if (it == best_idx.end()) {
            best_idx.emplace(cand.end_state, deduped_candidates.size());
            deduped_candidates.push_back(cand);
        } else {
            size_t idx = it->second;
            if (cand.cost + 1e-6f < deduped_candidates[idx].cost) {
                deduped_candidates[idx] = cand;
            }
        }
    }

    return deduped_candidates;
}

