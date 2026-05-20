#include "busbar_planner.hpp"
#include "coarse_planner.hpp"
#include <queue>
#include <algorithm>
#include <string>
#include <cmath>
#include <set>
#include <sstream>
#include <iomanip>
#include <chrono>
#include <limits>
#include "debug_logger.hpp"

// 性能统计（全局累计）
struct PerfStats {
    double platform_init_ms = 0;
    double initial_candidates_ms = 0;
    double direct_connection_ms = 0;
    double flatbend_connection_ms = 0;
    double generate_successors_ms = 0;
    double astar_overhead_ms = 0;
    int direct_connection_calls = 0;
    int flatbend_connection_calls = 0;
    int generate_successors_calls = 0;

    void print() const {
        std::cout << "\n=== Performance Statistics ===" << std::endl;
        std::cout << "Platform init: " << platform_init_ms << " ms" << std::endl;
        std::cout << "Initial candidates: " << initial_candidates_ms << " ms" << std::endl;
        std::cout << "Direct connection: " << direct_connection_ms << " ms (" << direct_connection_calls << " calls)" << std::endl;
        std::cout << "FlatBend connection: " << flatbend_connection_ms << " ms (" << flatbend_connection_calls << " calls)" << std::endl;
        std::cout << "Generate successors: " << generate_successors_ms << " ms (" << generate_successors_calls << " calls)" << std::endl;
        std::cout << "A* overhead: " << astar_overhead_ms << " ms" << std::endl;
        std::cout << "==============================\n" << std::endl;
    }
};
static PerfStats g_perf_stats;

// A*节点
struct AStarNode {
    SegmentEndState state;
    float g_cost;
    float h_cost;
    float weight;
    bool passed_mandatory;  // 是否已经过必经区域

    AStarNode(const SegmentEndState& s, float g, float h, float w, bool passed = false)
        : state(s), g_cost(g), h_cost(h), weight(w), passed_mandatory(passed) {}

    float f_cost() const { return g_cost + weight * h_cost; }

    bool operator>(const AStarNode& other) const {
        return f_cost() > other.f_cost();
    }
};

// ============================================================================
// 粗路径启发式：计算沿粗路径的剩余距离 + 偏离距离
// ============================================================================
float BusbarPlanner::coarsePathHeuristic(const Point& pos) const {
    if (!coarse_path_available_ || coarse_waypoints_.size() < 2)
        return -1.0f;

    Vector3 p = pos.toVector3();
    float best_h = std::numeric_limits<float>::max();

    for (size_t i = 0; i + 1 < coarse_waypoints_.size(); ++i) {
        Vector3 a = coarse_waypoints_[i].toVector3();
        Vector3 b = coarse_waypoints_[i + 1].toVector3();
        Vector3 ab = b - a;
        float ab_len_sq = ab.dot(ab);

        if (ab_len_sq < 1e-6f) continue;

        float t = (p - a).dot(ab) / ab_len_sq;
        t = std::max(0.0f, std::min(1.0f, t));

        Vector3 proj = a + ab * t;
        float deviation = (p - proj).norm();

        float ab_len = std::sqrt(ab_len_sq);
        float remaining_on_segment = (1.0f - t) * ab_len;
        float remaining = remaining_on_segment +
            (coarse_cumulative_dist_.back() - coarse_cumulative_dist_[i + 1]);

        float h = remaining + deviation;
        if (h < best_h) {
            best_h = h;
        }
    }

    return best_h;
}

// ============================================================================
// 从体素路径构建通道
// ============================================================================
CorridorData BusbarPlanner::buildCorridor(const std::vector<Point>& voxel_path, int corridor_radius) const {
    CorridorData corridor;
    corridor.xsize = analyzer_.xsize();
    corridor.ysize = analyzer_.ysize();
    corridor.zsize = analyzer_.zsize();
    uint64_t total = corridor.xsize * corridor.ysize * corridor.zsize;
    corridor.grid.assign(total, false);
    corridor.enabled = true;

    if (voxel_path.empty()) {
        corridor.enabled = false;
        return corridor;
    }

    auto t_start = std::chrono::high_resolution_clock::now();

    int r = corridor_radius;
    int r2 = r * r;
    int64_t xs = static_cast<int64_t>(corridor.xsize);
    int64_t ys = static_cast<int64_t>(corridor.ysize);
    int64_t zs = static_cast<int64_t>(corridor.zsize);
    int marked = 0;

    // 对路径上的每个点，标记球形区域
    // 为了效率，先对路径做等间距采样（每隔 corridor_radius/2 步取一个点）
    int sample_step = std::max(1, corridor_radius / 2);
    std::vector<const Point*> sampled;
    for (size_t i = 0; i < voxel_path.size(); i += sample_step) {
        sampled.push_back(&voxel_path[i]);
    }
    if (sampled.empty() || sampled.back() != &voxel_path.back()) {
        sampled.push_back(&voxel_path.back());
    }

    for (const Point* pp : sampled) {
        int64_t cx = pp->x();
        int64_t cy = pp->y();
        int64_t cz = pp->z();

        int64_t z_lo = std::max((int64_t)0, cz - r);
        int64_t z_hi = std::min(zs - 1, cz + r);
        for (int64_t z = z_lo; z <= z_hi; ++z) {
            int dz = static_cast<int>(z - cz);
            int remaining_r2 = r2 - dz * dz;
            if (remaining_r2 < 0) continue;
            int ry = static_cast<int>(std::sqrt(static_cast<float>(remaining_r2)));

            int64_t y_lo = std::max((int64_t)0, cy - ry);
            int64_t y_hi = std::min(ys - 1, cy + ry);
            for (int64_t y = y_lo; y <= y_hi; ++y) {
                int dy = static_cast<int>(y - cy);
                int remaining_rx2 = remaining_r2 - dy * dy;
                if (remaining_rx2 < 0) continue;
                int rx = static_cast<int>(std::sqrt(static_cast<float>(remaining_rx2)));

                int64_t x_lo = std::max((int64_t)0, cx - rx);
                int64_t x_hi = std::min(xs - 1, cx + rx);

                size_t base_idx = static_cast<size_t>(y * xs + z * xs * ys);
                for (int64_t x = x_lo; x <= x_hi; ++x) {
                    size_t idx = base_idx + x;
                    if (!corridor.grid[idx]) {
                        corridor.grid[idx] = true;
                        marked++;
                    }
                }
            }
        }
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    std::cout << "  Corridor built: radius=" << corridor_radius
              << " sampled=" << sampled.size() << "/" << voxel_path.size()
              << " marked=" << marked << " voxels"
              << " (" << ms << " ms)" << std::endl;

    return corridor;
}

// ============================================================================
// 启发式函数：优先使用粗路径引导，回退到欧氏距离
// ============================================================================
float BusbarPlanner::heuristic(const SegmentEndState& state,
    const SegmentEndState& goal) const {

    Vector3 to_goal = goal.position.toVector3() - state.position.toVector3();
    float dist = to_goal.norm();

    if (dist < 0.1f) {
        return dist;
    }

    // 基础距离：取粗路径启发和欧氏距离的较大者
    float h = dist;
    float coarse_h = coarsePathHeuristic(state.position);
    if (coarse_h >= 0.0f) {
        h = std::max(dist, coarse_h);
    }

    auto clamp01 = [](float v) -> float {
        return std::max(-1.0f, std::min(1.0f, v));
    };

    // 法向切换下界：至少要付出一次 FLAT_BEND/TWIST 中较小的代价（若未对齐）。
    float normal_alignment = std::abs(state.normal.dot(goal.normal));
    if (normal_alignment < 0.999f) {
        float flat_radius = config_.flat_bend_factor * config_.thickness();
        float flat_lb = flat_radius * (static_cast<float>(M_PI) * 0.5f) * kBendLengthCostFactor;
        float twist_lb = config_.twist_factor * config_.width() * kBendLengthCostFactor;
        h += std::min(flat_lb, twist_lb);
    }

    // 立弯转向下界：只在接近目标时逐步生效，避免远距离被切向过早牵引。
    if (dist > config_.min_begin_length_) {
        Vector3 n = state.normal.normalized();
        Vector3 to_goal_plane = to_goal - n * to_goal.dot(n);
        float to_goal_plane_norm = to_goal_plane.norm();
        if (to_goal_plane_norm > 1e-3f) {
            Vector3 desired_dir = to_goal_plane * (1.0f / to_goal_plane_norm);

            Vector3 t = state.tangent.normalized();
            Vector3 t_plane = t - n * t.dot(n);
            float t_plane_norm = t_plane.norm();
            if (t_plane_norm > 1e-3f) {
                t_plane = t_plane * (1.0f / t_plane_norm);
                float turn_angle = std::acos(clamp01(t_plane.dot(desired_dir)));
                float turn_radius = config_.vertical_bend_factor * config_.width();
                // 只在近目标区域加强切向对齐，远距离时该项趋近于0。
                const float align_active_dist = std::max(60.0f, 6.0f * config_.width());
                float near_goal_weight = 1.0f - std::min(1.0f, dist / align_active_dist);
                if (near_goal_weight > 1e-4f) {
                    h += near_goal_weight * 0.5f * turn_radius * turn_angle * kBendLengthCostFactor;
                }
            }
        }
    }

    return h;
}

// ============================================================================
// 检查两段是否可以合并
// ============================================================================
bool BusbarPlanner::canMergeSegments(const BusbarSegment& seg1,
    const BusbarSegment& seg2) const {
    // 只合并相同类型的STRAIGHT段
    if (seg1.type() != SegmentType::STRAIGHT ||
        seg2.type() != SegmentType::STRAIGHT)
        return false;

    // 检查连续性
    if (seg1.endPos() != seg2.startPos()) {
        return false;
    }

    // 检查法向一致性
    if ((seg1.endNormal() - seg2.startNormal()).normSquared() > 0.01f) {
        return false;
    }

    // 检查方向一致性：使用实际位移方向（而非搜索tangent）
    // 阶梯段虽然tangent相同，但实际位移方向不同，合并后会穿墙
    Vector3 vec1 = seg1.endPos().toVector3() - seg1.startPos().toVector3();
    Vector3 vec2 = seg2.endPos().toVector3() - seg2.startPos().toVector3();
    float len1 = vec1.norm();
    float len2 = vec2.norm();
    if (len1 < 1e-6f || len2 < 1e-6f) return false;

    Vector3 dir1 = vec1 * (1.0f / len1);
    Vector3 dir2 = vec2 * (1.0f / len2);

    float dot_product = dir1.dot(dir2);
    if (dot_product < 0.99f) {
        return false;
    }

    return true;
}

// ============================================================================
// 合并连续直段
// ============================================================================
std::vector<std::shared_ptr<BusbarSegment>> BusbarPlanner::mergeStraightSegments(
    const SegmentGenerator& generator,
    const std::vector<std::shared_ptr<BusbarSegment>>& segments) const {

    if (segments.empty())
        return segments;

    std::vector<std::shared_ptr<BusbarSegment>> merged;

    size_t i = 0;
    while (i < segments.size()) {
        auto current = segments[i];

        // 如果不是STRAIGHT段，直接添加
        if (current->type() != SegmentType::STRAIGHT) {
            merged.push_back(current);
            ++i;
            continue;
        }

        // 尝试合并连续的STRAIGHT段
        Point merge_start = current->startPos();
        Vector3 merge_normal = current->startNormal();
        Point merge_end = current->endPos();

        size_t j = i + 1;
        while (j < segments.size() && canMergeSegments(*current, *segments[j])) {
            merge_end = segments[j]->endPos();
            current = segments[j];
            ++j;
        }

        if (j == i + 1) {
            // 只有一个段，直接添加
            merged.push_back(segments[i]);
            i = j;
            continue;
        }

        Vector3 merge_vec = merge_end.toVector3() - merge_start.toVector3();
        float merge_len = merge_vec.norm();
        if (merge_len < 1e-6f) {
            for (size_t k = i; k < j; ++k) merged.push_back(segments[k]);
            i = j;
            continue;
        }

        // 使用实际位移方向作为tangent（确保与合并段的几何一致）
        Vector3 merge_dir = merge_vec * (1.0f / merge_len);
        auto merged_segment = std::make_shared<StraightSegment>(
            merge_start, merge_normal,
            merge_end, merge_normal,
            segments[i]->width(), segments[i]->thickness(),
            merge_dir
        );
        // Safety: only apply merge if merged geometry is still collision-free.
        if (generator.isSegmentValid(*merged_segment)) {
            merged.push_back(merged_segment);
        } else {
            for (size_t k = i; k < j; ++k) {
                merged.push_back(segments[k]);
            }
        }
        i = j;
    }

    // 二次合并：对连续直段运行段尝试整体拉直（允许小角度抖动）
    if (merged.size() >= 2) {
        std::vector<std::shared_ptr<BusbarSegment>> refined;
        refined.reserve(merged.size());

        size_t idx = 0;
        while (idx < merged.size()) {
            if (merged[idx]->type() != SegmentType::STRAIGHT) {
                refined.push_back(merged[idx]);
                ++idx;
                continue;
            }

            size_t run_end = idx;
            while (run_end + 1 < merged.size() &&
                   merged[run_end + 1]->type() == SegmentType::STRAIGHT) {
                ++run_end;
            }

            if (run_end == idx) {
                refined.push_back(merged[idx]);
                ++idx;
                continue;
            }

            const auto& first = merged[idx];
            const auto& last = merged[run_end];
            Vector3 merged_vec = last->endPos().toVector3() - first->startPos().toVector3();
            float merged_len = merged_vec.norm();
            if (merged_len < 1e-6f) {
                for (size_t k = idx; k <= run_end; ++k) refined.push_back(merged[k]);
                idx = run_end + 1;
                continue;
            }

            Vector3 merged_dir = merged_vec * (1.0f / merged_len);
            Vector3 first_dir = first->getStartTangent().normalized();
            Vector3 last_dir = last->getEndTangent().normalized();
            if (merged_dir.dot(first_dir) < 0.97f || merged_dir.dot(last_dir) < 0.97f) {
                for (size_t k = idx; k <= run_end; ++k) refined.push_back(merged[k]);
                idx = run_end + 1;
                continue;
            }

            auto candidate = std::make_shared<StraightSegment>(
                first->startPos(), first->startNormal(),
                last->endPos(), last->endNormal(),
                first->width(), first->thickness(),
                merged_dir
            );

            if (generator.isSegmentValid(*candidate)) {
                refined.push_back(candidate);
            } else {
                for (size_t k = idx; k <= run_end; ++k) refined.push_back(merged[k]);
            }
            idx = run_end + 1;
        }

        return refined;
    }

    return merged;
}

// ============================================================================
// 后处理拉直：将连续的同平面段序列替换为[可选立弯]+长直段+[可选立弯]
// 每次替换是局部的，某段替换失败只跳过该段，不影响其他优化
// ============================================================================
std::vector<std::shared_ptr<BusbarSegment>> BusbarPlanner::straightenPath(
    const SegmentGenerator& generator,
    const std::vector<std::shared_ptr<BusbarSegment>>& segments) const {

    if (segments.size() < 3) return segments;

    const float TANGENT_THRESHOLD = 0.985f;  // cos(10°)
    float R = config_.vertical_bend_factor * config_.width();
    bool vbend_allowed = config_.isSegmentAllowed(SegmentType::VERTICAL_BEND);

    std::vector<std::shared_ptr<BusbarSegment>> result = segments;
    bool changed = true;
    int pass = 0;

    while (changed && pass < 50) {
        changed = false;
        pass++;

        for (size_t i = 0; i < result.size(); ++i) {
            for (size_t j = result.size() - 1; j >= i + 2; --j) {

                Point original_start = result[i]->startPos();
                Point original_end = result[j]->endPos();
                Vector3 N = result[i]->startNormal();
                Vector3 end_normal = result[j]->endNormal();

                // 范围内只允许STRAIGHT和VERTICAL_BEND，遇到FLAT_BEND等不处理
                bool types_ok = true;
                for (size_t k = i; k <= j; ++k) {
                    SegmentType st = result[k]->type();
                    if (st != SegmentType::STRAIGHT && st != SegmentType::VERTICAL_BEND) {
                        types_ok = false; break;
                    }
                }
                if (!types_ok) continue;

                // 邻居段如果是FLAT_BEND/TWIST/BEND_45也不处理
                if (i > 0) {
                    SegmentType pt = result[i - 1]->type();
                    if (pt == SegmentType::FLAT_BEND || pt == SegmentType::TWIST || pt == SegmentType::BEND_45)
                        continue;
                }
                if (j + 1 < result.size()) {
                    SegmentType nt = result[j + 1]->type();
                    if (nt == SegmentType::FLAT_BEND || nt == SegmentType::TWIST || nt == SegmentType::BEND_45)
                        continue;
                }

                // 法向必须一致
                if (std::abs(N.dot(end_normal)) < 0.99f) continue;
                bool normals_ok = true;
                for (size_t k = i; k <= j; ++k) {
                    if (std::abs(result[k]->startNormal().dot(N)) < 0.99f ||
                        std::abs(result[k]->endNormal().dot(N)) < 0.99f) {
                        normals_ok = false; break;
                    }
                }
                if (!normals_ok) continue;

                // 同一法向平面检查
                float ref_height = original_start.toVector3().dot(N);
                bool same_plane = true;
                for (size_t k = i; k <= j; ++k) {
                    float sh = result[k]->startPos().toVector3().dot(N);
                    float eh = result[k]->endPos().toVector3().dot(N);
                    if (std::abs(sh - ref_height) > 1.0f ||
                        std::abs(eh - ref_height) > 1.0f) {
                        same_plane = false;
                        break;
                    }
                }
                if (!same_plane) continue;

                // 替换方向
                Vector3 D_vec = original_end.toVector3() - original_start.toVector3();
                float total_dist = D_vec.norm();
                if (total_dist < 1.0f) continue;
                Vector3 D = D_vec.normalized();

                // 必须严格在法向平面内
                if (std::abs(D.dot(N)) > 0.05f) continue;

                // ========== 边界切向约束 ==========
                // 首段：简化方向D必须与首段起始切向对齐（否则违反起点方向约束）
                if (i == 0) {
                    if (D.dot(result[0]->getStartTangent()) < TANGENT_THRESHOLD) continue;
                }
                // 末段：简化方向D必须与末段终止切向对齐（否则违反终点方向约束）
                if (j + 1 >= result.size()) {
                    if (D.dot(result[j]->getEndTangent()) < TANGENT_THRESHOLD) continue;
                }

                // ========== 判断前后是否需要立弯衔接 ==========
                bool need_start_bend = false;
                float theta_start = 0.0f;
                Vector3 T_in;

                if (i > 0) {
                    T_in = result[i - 1]->getEndTangent();
                    if (std::abs(result[i - 1]->endNormal().dot(N)) < 0.99f) continue;
                    if (T_in.dot(D) < TANGENT_THRESHOLD) {
                        if (!vbend_allowed) continue;
                        float sin_t = (T_in.cross(D)).dot(N);
                        float cos_t = T_in.dot(D);
                        theta_start = std::atan2(sin_t, cos_t);
                        if (std::abs(theta_start) > static_cast<float>(M_PI) / 2.0f) continue;
                        if (std::abs(theta_start) < 0.02f) need_start_bend = false;
                        else need_start_bend = true;
                    }
                }

                bool need_end_bend = false;
                float theta_end = 0.0f;
                Vector3 T_out;

                if (j + 1 < result.size()) {
                    T_out = result[j + 1]->getStartTangent();
                    if (std::abs(result[j + 1]->startNormal().dot(N)) < 0.99f) continue;
                    if (D.dot(T_out) < TANGENT_THRESHOLD) {
                        if (!vbend_allowed) continue;
                        float sin_t = (D.cross(T_out)).dot(N);
                        float cos_t = D.dot(T_out);
                        theta_end = std::atan2(sin_t, cos_t);
                        if (std::abs(theta_end) > static_cast<float>(M_PI) / 2.0f) continue;
                        if (std::abs(theta_end) < 0.02f) need_end_bend = false;
                        else need_end_bend = true;
                    }
                }

                // ========== 构造替换段，逐段验证 ==========
                Point straight_start = original_start;
                Point straight_end = original_end;
                std::shared_ptr<BusbarSegment> start_bend_seg;
                std::shared_ptr<BusbarSegment> end_bend_seg;
                bool build_ok = true;

                // 前端立弯
                if (need_start_bend) {
                    Vector3 left_in = N.cross(T_in).normalized();
                    int dir = (theta_start > 0) ? 1 : -1;
                    Vector3 C_vec = original_start.toVector3() + left_in * (static_cast<float>(dir) * R);
                    Point C_pos = Point::fromVector3(C_vec);
                    Vector3 left_D = N.cross(D).normalized();
                    Vector3 bend_end_vec = C_vec - left_D * (static_cast<float>(dir) * R);
                    Point bend_end_pos = Point::fromVector3(bend_end_vec);

                    start_bend_seg = std::make_shared<VerticalBendSegment>(
                        original_start, N, bend_end_pos, N,
                        config_.width(), config_.thickness(),
                        C_pos, R, theta_start);
                    if (!generator.isSegmentValid(*start_bend_seg)) { build_ok = false; }
                    else { straight_start = bend_end_pos; }
                }

                // 后端立弯
                if (build_ok && need_end_bend) {
                    Vector3 left_out = N.cross(T_out).normalized();
                    int dir = (theta_end > 0) ? 1 : -1;
                    Vector3 C_vec = original_end.toVector3() + left_out * (static_cast<float>(dir) * R);
                    Point C_pos = Point::fromVector3(C_vec);
                    Vector3 left_D = N.cross(D).normalized();
                    Vector3 bend_start_vec = C_vec - left_D * (static_cast<float>(dir) * R);
                    Point bend_start_pos = Point::fromVector3(bend_start_vec);

                    end_bend_seg = std::make_shared<VerticalBendSegment>(
                        bend_start_pos, N, original_end, N,
                        config_.width(), config_.thickness(),
                        C_pos, R, theta_end);
                    if (!generator.isSegmentValid(*end_bend_seg)) { build_ok = false; }
                    else { straight_end = bend_start_pos; }
                }

                if (!build_ok) continue;

                // 中间直段
                Vector3 straight_dir_vec = straight_end.toVector3() - straight_start.toVector3();
                float straight_dist = straight_dir_vec.norm();
                if (straight_dist < config_.min_begin_length_) continue;
                Vector3 straight_dir = straight_dir_vec.normalized();

                auto straight_seg = std::make_shared<StraightSegment>(
                    straight_start, N, straight_end, N,
                    config_.width(), config_.thickness(), straight_dir);
                if (!generator.isSegmentValid(*straight_seg)) continue;

                // ========== 连续性验证 ==========
                // 前端衔接：前驱end -> start_bend start（或straight start）
                if (i > 0) {
                    Point prev_end = result[i - 1]->endPos();
                    Point new_first = start_bend_seg ? start_bend_seg->startPos() : straight_seg->startPos();
                    if (prev_end != new_first) continue;
                }
                // 内部衔接：start_bend end -> straight start
                if (start_bend_seg && start_bend_seg->endPos() != straight_seg->startPos()) continue;
                // 内部衔接：straight end -> end_bend start
                if (end_bend_seg && straight_seg->endPos() != end_bend_seg->startPos()) continue;
                // 后端衔接：end_bend end（或straight end）-> 后继start
                if (j + 1 < result.size()) {
                    Point next_start = result[j + 1]->startPos();
                    Point new_last = end_bend_seg ? end_bend_seg->endPos() : straight_seg->endPos();
                    if (new_last != next_start) continue;
                }

                // 段数不能增加；同段数时要求路径显著缩短
                int old_count = static_cast<int>(j - i + 1);
                int new_count = (start_bend_seg ? 1 : 0) + 1 + (end_bend_seg ? 1 : 0);
                if (new_count > old_count) continue;
                if (new_count == old_count) {
                    float old_length = 0;
                    for (size_t k = i; k <= j; ++k) old_length += result[k]->getLength();
                    float new_length = straight_dist;
                    if (start_bend_seg) new_length += start_bend_seg->getLength();
                    if (end_bend_seg) new_length += end_bend_seg->getLength();
                    if (new_length >= old_length * 0.9f) continue;  // 至少缩短10%
                }

                // ========== 应用这次局部替换 ==========
                std::vector<std::shared_ptr<BusbarSegment>> new_result;
                for (size_t k = 0; k < i; ++k)
                    new_result.push_back(result[k]);
                if (start_bend_seg) new_result.push_back(start_bend_seg);
                new_result.push_back(straight_seg);
                if (end_bend_seg) new_result.push_back(end_bend_seg);
                for (size_t k = j + 1; k < result.size(); ++k)
                    new_result.push_back(result[k]);

                std::cout << "  [Straighten] pass=" << pass
                          << " replaced segments " << i << "-" << j
                          << " (" << old_count << " -> " << new_count << ")"
                          << " straight=" << straight_dist << std::endl;

                result = new_result;
                changed = true;
                break;
            }
            if (changed) break;
        }
    }

    if (result.size() < segments.size()) {
        std::cout << "  [Straighten] total: " << segments.size()
                  << " -> " << result.size() << " segments" << std::endl;
    }

    return result;
}

// ============================================================================
// 从原始路径做两节点拉直：同法向、同高度时，尝试用 直段+立弯+直段替换更长子路径
// ============================================================================
std::vector<std::shared_ptr<BusbarSegment>> BusbarPlanner::straightenRawPath(
    const SegmentGenerator& generator,
    const std::vector<std::shared_ptr<BusbarSegment>>& segments) const {

    if (segments.size() < 3 || !config_.isSegmentAllowed(SegmentType::VERTICAL_BEND)) {
        return segments;
    }

    const float tangent_threshold = 0.97f;  // cos(~14deg)
    const float normal_threshold = 0.99f;
    const float plane_height_tol = 1.0f;
    const float center_tol = 2.5f;
    const float min_gain = 0.5f;
    const float min_turn = 0.05f;  // ~2.9deg
    const float max_turn = static_cast<float>(M_PI) / 2.0f;
    const float R = config_.vertical_bend_factor * config_.width();
    if (R < 1e-4f) return segments;

    std::vector<std::shared_ptr<BusbarSegment>> result = segments;
    bool changed = true;
    int pass = 0;

    while (changed && pass < 20) {
        changed = false;
        pass++;

        for (size_t i = 0; i + 2 < result.size(); ++i) {
            for (size_t j = result.size(); j-- > i + 2;) {
                Point p0 = result[i]->startPos();
                Point p1 = result[j]->endPos();
                Vector3 N = result[i]->startNormal().normalized();
                Vector3 N1 = result[j]->endNormal().normalized();
                if (std::abs(N.dot(N1)) < normal_threshold) continue;

                float ref_h = p0.toVector3().dot(N);
                if (std::abs(p1.toVector3().dot(N) - ref_h) > plane_height_tol) continue;

                bool same_plane = true;
                for (size_t k = i; k <= j; ++k) {
                    float h_start = result[k]->startPos().toVector3().dot(N);
                    float h_end = result[k]->endPos().toVector3().dot(N);
                    if (std::abs(h_start - ref_h) > plane_height_tol ||
                        std::abs(h_end - ref_h) > plane_height_tol ||
                        std::abs(result[k]->startNormal().normalized().dot(N)) < normal_threshold ||
                        std::abs(result[k]->endNormal().normalized().dot(N)) < normal_threshold) {
                        same_plane = false;
                        break;
                    }
                }
                if (!same_plane) continue;

                Vector3 t0 = result[i]->getStartTangent().normalized();
                Vector3 t1 = result[j]->getEndTangent().normalized();
                if (std::abs(t0.dot(N)) > 0.05f || std::abs(t1.dot(N)) > 0.05f) continue;

                float cross_nt = (t0.cross(t1)).dot(N);
                float dot_t = t0.dot(t1);
                if (std::abs(cross_nt) < 1e-4f) continue;

                float theta = std::atan2(cross_nt, dot_t);
                if (std::abs(theta) < min_turn || std::abs(theta) > max_turn) continue;

                int turn_sign = (theta > 0.0f) ? 1 : -1;
                Vector3 left0 = N.cross(t0).normalized();
                Vector3 left1 = N.cross(t1).normalized();
                Vector3 rhs = (p1.toVector3() - p0.toVector3()) +
                    (left1 - left0) * (static_cast<float>(turn_sign) * R);

                float denom = cross_nt;
                float len0 = (rhs.cross(t1)).dot(N) / denom;
                float len1 = (t0.cross(rhs)).dot(N) / denom;
                if (len0 < config_.min_begin_length_ || len1 < config_.min_begin_length_) continue;

                Point q0 = Point::fromVector3(p0.toVector3() + t0 * len0);
                Point q1 = Point::fromVector3(p1.toVector3() - t1 * len1);
                if (q0 == p0 || q1 == p1 || q0 == q1) continue;

                Vector3 c0 = q0.toVector3() + left0 * (static_cast<float>(turn_sign) * R);
                Vector3 c1 = q1.toVector3() + left1 * (static_cast<float>(turn_sign) * R);
                if ((c0 - c1).norm() > center_tol) continue;
                Point center = Point::fromVector3((c0 + c1) * 0.5f);

                auto seg0 = std::make_shared<StraightSegment>(
                    p0, N, q0, N, config_.width(), config_.thickness());
                auto bend = std::make_shared<VerticalBendSegment>(
                    q0, N, q1, N, config_.width(), config_.thickness(),
                    center, R, theta);
                auto seg1 = std::make_shared<StraightSegment>(
                    q1, N, p1, N, config_.width(), config_.thickness());

                if (seg0->getLength() < config_.min_begin_length_ ||
                    seg1->getLength() < config_.min_begin_length_) {
                    continue;
                }

                if (seg0->getEndTangent().dot(t0) < tangent_threshold ||
                    seg1->getStartTangent().dot(t1) < tangent_threshold) {
                    continue;
                }

                if (!generator.isSegmentValid(*seg0) ||
                    !generator.isSegmentValid(*bend) ||
                    !generator.isSegmentValid(*seg1)) {
                    continue;
                }

                if (seg0->endPos() != bend->startPos() || bend->endPos() != seg1->startPos()) continue;
                if (seg0->getEndTangent().dot(bend->getStartTangent()) < tangent_threshold) continue;
                if (bend->getEndTangent().dot(seg1->getStartTangent()) < tangent_threshold) continue;

                float old_length = 0.0f;
                for (size_t k = i; k <= j; ++k) old_length += result[k]->getLength();
                float new_length = seg0->getLength() + bend->getLength() + seg1->getLength();
                if (new_length >= old_length - min_gain) continue;

                const int old_count = static_cast<int>(j - i + 1);
                if (3 > old_count) continue;

                std::vector<std::shared_ptr<BusbarSegment>> new_result;
                new_result.reserve(result.size() - (j - i + 1) + 3);
                for (size_t k = 0; k < i; ++k) new_result.push_back(result[k]);
                new_result.push_back(seg0);
                new_result.push_back(bend);
                new_result.push_back(seg1);
                for (size_t k = j + 1; k < result.size(); ++k) new_result.push_back(result[k]);

                std::cout << "  [RawStraighten] pass=" << pass
                          << " replaced segments " << i << "-" << j
                          << " (" << old_count << " -> 3)"
                          << " old_len=" << old_length
                          << " new_len=" << new_length << std::endl;

                result.swap(new_result);
                changed = true;
                break;
            }
            if (changed) break;
        }
    }

    if (result.size() < segments.size()) {
        std::cout << "  [RawStraighten] total: " << segments.size()
                  << " -> " << result.size() << " segments" << std::endl;
    }

    return result;
}

// ============================================================================
// 路径重建
// ============================================================================
std::vector<std::shared_ptr<BusbarSegment>> BusbarPlanner::reconstructPath(
    const std::unordered_map<SegmentEndState, SegmentEndState>& parents,
    const std::unordered_map<SegmentEndState, std::shared_ptr<BusbarSegment>>& edges,
    const SegmentEndState& goal) const {

    std::vector<std::shared_ptr<BusbarSegment>> path;
    SegmentEndState current = goal;

    while (parents.find(current) != parents.end()) {
        auto it = edges.find(current);
        if (it != edges.end()) {
            path.push_back(it->second);
        }
        current = parents.at(current);
    }

    std::reverse(path.begin(), path.end());
    return path;
}

// ============================================================================
// 生成初始直段候选（从起点开始）
// ============================================================================
std::vector<SegmentCandidate> BusbarPlanner::generateInitialStraightCandidates(
    const SegmentGenerator& generator,
    const Point& start_pos, const Vector3& start_normal,
    const Vector3& start_dir) const {

    std::vector<SegmentCandidate> candidates;

    // 沿着初始方向生成不同长度的直段
    std::vector<int> lengths = { 1, 2, 4,  8, 16 , 32 , 64 ,128 ,256};

    Vector3 direction = start_dir.normalized();

    for (int length : lengths) {
        Vector3 end_vec = start_pos.toVector3() + direction * static_cast<float>(length);
        Point end_pos = Point::fromVector3(end_vec);

        auto segment = std::make_shared<StraightSegment>(
            start_pos, start_normal,
            end_pos, start_normal,
            config_.width(), config_.thickness(),
            direction  // 传入浮点方向
        );

        // 检查碰撞
        if (!generator.isSegmentValid(*segment))
            break;  // 如果短的都碰撞，长的也会碰撞

        SegmentEndState end_state(end_pos, start_normal, direction,
            SegmentType::STRAIGHT);

        candidates.emplace_back(end_state, segment, segment->getCost());
    }

    return candidates;
}

// 生成所有可能的初始方向
std::vector<SegmentCandidate> BusbarPlanner::generateInitialCandidates(
    const SegmentGenerator& generator,
    const Point& start_pos, const Vector3& start_normal,
    const Point& goal_pos,
    const Vector3& start_tangent) const {

    std::vector<SegmentCandidate> candidates;

    // 检查是否指定了起点切向（非零向量）
    bool has_start_tangent = (std::abs(start_tangent.x()) > 1e-6f ||
                              std::abs(start_tangent.y()) > 1e-6f ||
                              std::abs(start_tangent.z()) > 1e-6f);

    std::vector<std::pair<Vector3, float>> sorted_directions;

    if (has_start_tangent) {
        // 指定了起点切向，只使用这个方向
        Vector3 dir = start_tangent.normalized();
        sorted_directions.push_back({ dir, 1.0f });
    } else {
        // 未指定切向，在垂直于法向的平面内生成24个方向
        // 求垂直于 start_normal 的两个基向量 U, V
        Vector3 normal_n = start_normal.normalized();
        Vector3 arbitrary = (std::abs(normal_n.z()) < 0.9f) ? Vector3(0, 0, 1) : Vector3(1, 0, 0);
        Vector3 U = normal_n.cross(arbitrary).normalized();
        Vector3 V = normal_n.cross(U).normalized();

        std::vector<Vector3> directions;
        for (int i = 0; i < 24; ++i) {
            float angle = i * (M_PI / 12.0f);  // 15度 = PI/12
            directions.push_back(U * std::cos(angle) + V * std::sin(angle));
        }

        // 优先考虑朝向目标的方向
        Vector3 to_goal = (goal_pos.toVector3() - start_pos.toVector3()).normalized();

        // 按照与目标方向的接近程度排序
        for (const auto& dir : directions) {
            float score = dir.dot(to_goal);
            sorted_directions.push_back({ dir, score });
        }

        std::sort(sorted_directions.begin(), sorted_directions.end(),
            [](const auto& a, const auto& b) { return a.second > b.second; });

        // 过滤明显背离目标的初始方向，降低起始分支爆炸
        const float min_initial_score = -0.15f;
        sorted_directions.erase(
            std::remove_if(sorted_directions.begin(), sorted_directions.end(),
                [min_initial_score](const auto& item) { return item.second < min_initial_score; }),
            sorted_directions.end());
        if (sorted_directions.empty() && !directions.empty()) {
            sorted_directions.push_back({ directions.front(), directions.front().dot(to_goal) });
        }
    }

    std::vector<int> lengths = { 1, 2, 4, 8, 16, 32, 64, 128 };
    lengths.push_back(config_.min_begin_length_);
    sort(lengths.begin(), lengths.end());

    // 为每个方向生成候选
    for (const auto& [direction, score] : sorted_directions) {
        for (int length : lengths) {
            if (length < config_.min_begin_length_) {
                continue;
            }
            Vector3 end_vec = start_pos.toVector3() + direction * static_cast<float>(length);
            Point end_pos = Point::fromVector3(end_vec);

            auto segment = std::make_shared<StraightSegment>(
                start_pos, start_normal,
                end_pos, start_normal,
                config_.width(), config_.thickness(),
                direction  // 传入浮点方向，避免整数坐标导致的切向偏差
            );

            if (!generator.isSegmentValid(*segment))
                break;

            SegmentEndState end_state(end_pos, start_normal, direction,
                SegmentType::STRAIGHT);

            // 使用调整值调整代价，优先朝向目标的方向
            float adjusted_cost = segment->getCost() * (1.5f - 0.5f * score);
            candidates.emplace_back(end_state, segment, adjusted_cost);
        }
    }

    return candidates;
}


// ============================================================================
// 尝试直连目标
// ============================================================================
std::shared_ptr<BusbarSegment> BusbarPlanner::tryDirectConnection(
    const SegmentGenerator& generator,
    const SegmentEndState& current,
    const Point& goal_pos, const Vector3& goal_normal,
    const Vector3& goal_tangent) const {

    // 只有当前不是直段时，才能连接到终点
    if (current.last_type == SegmentType::STRAIGHT) {
        return nullptr;  // 不能用直段连接到终点，除非前一次不是直段
    }

    // 计算距离
    Vector3 to_goal = goal_pos.toVector3() - current.position.toVector3();
    float dist = to_goal.norm();

    // 应用最小终点段长度约束
    if (dist < config_.min_begin_length_) {
        return nullptr;
    }

    Vector3 direction = to_goal.normalized();

    // 检查是否指定了终点切向
    bool has_goal_tangent = (std::abs(goal_tangent.x()) > 1e-6f ||
                             std::abs(goal_tangent.y()) > 1e-6f ||
                             std::abs(goal_tangent.z()) > 1e-6f);

    if (has_goal_tangent) {
        // 指定了终点切向，最后一段方向必须与goal_tangent对齐
        Vector3 required_dir = goal_tangent.normalized();
        float goal_tangent_alignment = direction.dot(required_dir);
        if (goal_tangent_alignment < 0.985f)  // cos(10°)
            return nullptr;
    }

    // 检查方向是否对齐（根据距离动态调整阈值）
    float tangent_alignment = direction.dot(current.tangent);

    // 远距离：cos(8°) ≈ 0.990
    // 近距离（2倍min_begin_length_内）：cos(10°) ≈ 0.985
    float alignment_threshold = 0.990f;  // cos(8°)
    if (dist < config_.min_begin_length_ * 2.0f) {
        alignment_threshold = 0.985f;  // cos(10°)
    }

    if (tangent_alignment < alignment_threshold)
        return nullptr;

    // 检查法向是否对齐
    if ((current.normal - goal_normal).normSquared() > 0.01f)
        return nullptr;

    // 尝试创建直段
    auto segment = std::make_shared<StraightSegment>(
        current.position, current.normal,
        goal_pos, goal_normal,
        config_.width(), config_.thickness()
    );

    if (!generator.isSegmentValid(*segment))
        return nullptr;

    return segment;
}

// ============================================================================
// 尝试通过FLAT_BEND+直段到达终点（逆向推导）
// 当当前法向不是(0,0,1)但需要以(0,0,1)结束时，逆向计算FLAT_BEND位置
// ============================================================================
std::pair<std::shared_ptr<BusbarSegment>, std::shared_ptr<BusbarSegment>>
BusbarPlanner::tryFlatBendPlusDirectConnection(
    const SegmentGenerator& generator,
    const SegmentEndState& current,
    const Point& goal_pos, const Vector3& goal_normal,
    const Vector3& goal_tangent) const {

    // 如果当前已经是直段，不能再接直段
    if (current.last_type == SegmentType::STRAIGHT) {
        return {nullptr, nullptr};
    }

    // 如果当前法向已经和目标对齐，不需要FLAT_BEND
    float normal_alignment = std::abs(current.normal.dot(goal_normal));
    if (normal_alignment > 0.99f) {
        return {nullptr, nullptr};
    }

    // 目标法向应该是轴对齐的（X/Y/Z任意一个轴）
    if (std::abs(goal_normal.x()) < 0.99f &&
        std::abs(goal_normal.y()) < 0.99f &&
        std::abs(goal_normal.z()) < 0.99f) {
        return {nullptr, nullptr};  // 非轴对齐的法向不处理
    }

    // 计算FLAT_BEND的几何参数
    float radius = config_.flat_bend_factor * config_.thickness();

    // 计算当前的binormal（旋转轴）
    Vector3 binormal = current.tangent.cross(current.normal).normalized();

    // 我们需要找到：FLAT_BEND使法向从当前变成goal_normal
    // FLAT_BEND的旋转轴是binormal，旋转90度
    // 向上弯：法向沿binormal正方向旋转90度
    // 向下弯：法向沿binormal负方向旋转90度

    // 尝试两个方向
    for (bool upward : {true, false}) {
        float angle = upward ? (M_PI / 2.0f) : (-M_PI / 2.0f);
        Vector3 axis = binormal;

        // 计算旋转后的法向
        // 使用Rodrigues公式进行旋转
        float cos_a = std::cos(angle);
        float sin_a = std::sin(angle);
        Vector3 rotated_normal = current.normal * cos_a +
            axis.cross(current.normal) * sin_a +
            axis * (axis.dot(current.normal)) * (1 - cos_a);

        // 检查旋转后的法向是否接近目标法向
        float rotated_alignment = std::abs(rotated_normal.dot(goal_normal));
        if (rotated_alignment < 0.95f) {
            continue;  // 这个方向不对
        }

        // 找到了正确的方向，现在逆向计算FLAT_BEND的位置
        // 终点直段的方向应该是：从FLAT_BEND终点指向goal_pos
        // FLAT_BEND终点的tangent = rotateAroundAxis(current.tangent, axis, angle)
        Vector3 end_tangent = current.tangent * cos_a +
            axis.cross(current.tangent) * sin_a +
            axis * (axis.dot(current.tangent)) * (1 - cos_a);
        end_tangent = end_tangent.normalized();

        // 计算从goal_pos逆向到FLAT_BEND终点的方向
        // 我们需要FLAT_BEND终点使得：end_tangent指向goal_pos
        // 即：goal_pos - flat_bend_end_pos = k * end_tangent，k > 0

        // 这意味着flat_bend_end_pos在goal_pos沿着-end_tangent方向的射线上
        // 距离需要满足min_begin_length约束

        // 尝试不同的直段长度
        for (float straight_length : {5.0f, 8.0f, 13.0f, 21.0f, 34.0f}) {
            if (straight_length < config_.min_begin_length_) continue;

            // FLAT_BEND终点位置
            Vector3 flat_bend_end_vec = goal_pos.toVector3() - end_tangent * straight_length;
            Point flat_bend_end_pos = Point::fromVector3(flat_bend_end_vec);

            // 计算FLAT_BEND起点位置（圆心和几何）
            Vector3 radial_to_center = upward ? current.normal : -current.normal;

            // FLAT_BEND起点到圆心的向量
            Vector3 start_to_center = radial_to_center * radius;

            // 圆心位置（使用FLAT_BEND终点逆推）
            // FLAT_BEND终点到圆心的向量是：旋转后的radial_to_center
            Vector3 end_radial_to_center = rotated_normal * (upward ? 1.0f : -1.0f);
            Vector3 center_vec = flat_bend_end_vec + end_radial_to_center * radius;
            Point center = Point::fromVector3(center_vec);

            // FLAT_BEND起点位置
            Vector3 flat_bend_start_vec = center_vec - radial_to_center * radius;
            Point flat_bend_start_pos = Point::fromVector3(flat_bend_start_vec);

            // 检查当前位置是否可以通过直段到达FLAT_BEND起点
            Vector3 to_bend_start = flat_bend_start_vec - current.position.toVector3();
            float dist_to_bend = to_bend_start.norm();

            if (dist_to_bend < 1.0f) {
                continue;  // 太近了
            }

            // 检查方向对齐
            Vector3 dir_to_bend = to_bend_start.normalized();
            float tangent_alignment = dir_to_bend.dot(current.tangent);

            if (tangent_alignment < 0.985f) {  // cos(10°)
                continue;
            }

            // 创建直段（从当前位置到FLAT_BEND起点）
            auto straight_segment = std::make_shared<StraightSegment>(
                current.position, current.normal,
                flat_bend_start_pos, current.normal,
                config_.width(), config_.thickness()
            );

            if (!generator.isSegmentValid(*straight_segment)) {
                continue;
            }

            // 创建FLAT_BEND
            auto flat_bend_segment = std::make_shared<FlatBendSegment>(
                flat_bend_start_pos, current.normal,
                flat_bend_end_pos, rotated_normal,
                config_.width(), config_.thickness(),
                center, radius, upward
            );

            if (!generator.isSegmentValid(*flat_bend_segment)) {
                continue;
            }

            // 创建终点直段
            auto final_straight = std::make_shared<StraightSegment>(
                flat_bend_end_pos, rotated_normal,
                goal_pos, goal_normal,
                config_.width(), config_.thickness()
            );

            if (!generator.isSegmentValid(*final_straight)) {
                continue;
            }

            // 成功！返回FLAT_BEND和终点直段
            // 注意：调用者需要自己处理前面的直段
            return {flat_bend_segment, final_straight};
        }
    }

    return {nullptr, nullptr};
}

// ============================================================================
// 尝试通过VERTICAL_BEND+直段到达终点（解析逆推）
// 法向对齐但切向不对齐时，根据当前位置、终点、弯曲半径解析计算转弯角度
// ============================================================================
std::pair<std::shared_ptr<BusbarSegment>, std::shared_ptr<BusbarSegment>>
BusbarPlanner::tryVerticalBendPlusDirectConnection(
    const SegmentGenerator& generator,
    const SegmentEndState& current,
    const Point& goal_pos, const Vector3& goal_normal,
    const Vector3& goal_tangent) const {

    // 前提：当前必须是直段终点（从直段末尾开始接立弯）
    if (current.last_type != SegmentType::STRAIGHT) {
        return {nullptr, nullptr};
    }

    // 必须允许VERTICAL_BEND段
    if (!config_.isSegmentAllowed(SegmentType::VERTICAL_BEND)) {
        return {nullptr, nullptr};
    }

    // 法向必须对齐（否则应该用FLAT_BEND）
    if (std::abs(current.normal.dot(goal_normal)) < 0.99f) {
        return {nullptr, nullptr};
    }

    Vector3 to_goal = goal_pos.toVector3() - current.position.toVector3();
    float dist = to_goal.norm();
    if (dist < config_.min_begin_length_) {
        return {nullptr, nullptr};
    }

    // 切向已经对齐的话不需要立弯
    if (current.tangent.dot(to_goal.normalized()) > 0.99f) {
        return {nullptr, nullptr};
    }

    float R = config_.vertical_bend_factor * config_.width();
    Vector3 N = current.normal.normalized();
    Vector3 T = current.tangent.normalized();
    Vector3 left_perp = N.cross(T).normalized();

    bool has_goal_tangent = (std::abs(goal_tangent.x()) > 1e-6f ||
                             std::abs(goal_tangent.y()) > 1e-6f ||
                             std::abs(goal_tangent.z()) > 1e-6f);

    // 尝试两个转弯方向：左转(+1)和右转(-1)
    for (int dir : {1, -1}) {
            // 弯曲从当前位置（直段终点）直接开始
            Vector3 S_vec = current.position.toVector3();

            // 圆心 C = S + R * perp_to_center
            // 左转: 圆心在左侧; 右转: 圆心在右侧
            Vector3 C_vec = S_vec + left_perp * (static_cast<float>(dir) * R);

            // ====== 解析计算切线角度 ======
            // 在局部2D坐标系 (T, left_perp) 中:
            //   S 在 (0, 0)（相对于S自身）
            //   C 在 (0, dir*R)
            //   G 在 (gx, gy)
            Vector3 SG = goal_pos.toVector3() - S_vec;
            float gx = SG.dot(T);
            float gy = SG.dot(left_perp);
            float gz = SG.dot(N);

            // 法向方向偏差太大，立弯无法补偿
            if (std::abs(gz) > config_.thickness() * 2.0f) continue;

            // w = G - C（在2D中）
            float wx = gx;
            float wy = gy - static_cast<float>(dir) * R;
            float D_2d = std::sqrt(wx * wx + wy * wy);

            // 目标在圆内或刚好在圆上，无法切线
            if (D_2d < R + 0.5f) continue;

            float base_angle = std::atan2(wy, wx);
            float cos_delta = R / D_2d;
            if (cos_delta > 1.0f) cos_delta = 1.0f;
            float delta = std::acos(cos_delta);

            // 两个切线解
            for (int sign : {1, -1}) {
                float alpha_end = base_angle + sign * delta;

                // 计算转弯角度 theta 和后续直段长度 d2
                float theta, d2;
                if (dir == 1) {
                    // 左转(CCW): alpha_start = -pi/2
                    theta = alpha_end + static_cast<float>(M_PI) / 2.0f;
                    d2 = -wx * std::sin(alpha_end) + wy * std::cos(alpha_end);
                } else {
                    // 右转(CW): alpha_start = pi/2
                    theta = alpha_end - static_cast<float>(M_PI) / 2.0f;
                    d2 = wx * std::sin(alpha_end) - wy * std::cos(alpha_end);
                }

                // 规范化 theta 到 [-pi, pi]
                while (theta > static_cast<float>(M_PI))  theta -= 2.0f * static_cast<float>(M_PI);
                while (theta < -static_cast<float>(M_PI)) theta += 2.0f * static_cast<float>(M_PI);

                // 角度约束：±90度以内，且不能太小
                if (std::abs(theta) > static_cast<float>(M_PI) / 2.0f + 0.01f) continue;
                if (std::abs(theta) < 0.02f) continue;

                // 方向一致性：左转角度应>0，右转角度应<0
                if (dir == 1 && theta < 0.01f) continue;
                if (dir == -1 && theta > -0.01f) continue;

                // 后续直段长度约束
                if (d2 < config_.min_begin_length_) continue;

                // ====== 从2D结果还原3D坐标 ======
                // E = C + R * (cos(alpha_end) * T + sin(alpha_end) * left_perp)
                Vector3 E_vec = C_vec
                    + T * (R * std::cos(alpha_end))
                    + left_perp * (R * std::sin(alpha_end));
                Point E_pos = Point::fromVector3(E_vec);

                // 终点切向（精确旋转）
                Vector3 end_tangent = rotateAroundAxis(T, N, theta).normalized();

                // 验证 E→G 方向与 end_tangent 对齐
                Vector3 EG = goal_pos.toVector3() - E_vec;
                float d2_3d = EG.norm();
                if (d2_3d < config_.min_begin_length_) continue;

                float alignment = EG.normalized().dot(end_tangent);
                if (alignment < 0.985f) continue;  // cos(10°)

                // 如果指定了终点切向，检查对齐
                if (has_goal_tangent) {
                    if (end_tangent.dot(goal_tangent.normalized()) < 0.985f) continue;  // cos(10°)
                }

                // ====== 创建段并碰撞检测 ======
                Point S_pos = Point::fromVector3(S_vec);
                Point C_pos = Point::fromVector3(C_vec);

                // 立弯段
                auto vbend = std::make_shared<VerticalBendSegment>(
                    S_pos, current.normal,
                    E_pos, current.normal,
                    config_.width(), config_.thickness(),
                    C_pos, R, theta
                );
                if (!generator.isSegmentValid(*vbend)) continue;

                // 终点直段
                auto final_straight = std::make_shared<StraightSegment>(
                    E_pos, current.normal,
                    goal_pos, goal_normal,
                    config_.width(), config_.thickness()
                );
                if (!generator.isSegmentValid(*final_straight)) continue;

                return {vbend, final_straight};
            }
    }

    return {nullptr, nullptr};
}


// ============================================================================
// 主规划函数
// ============================================================================
BusbarPlanResult BusbarPlanner::plan(const Point& start_pos,
    const Vector3& start_normal,
    const Point& goal_pos,
    const Vector3& goal_normal,
    const Vector3& start_tangent,
    const Vector3& goal_tangent,
    const MandatoryRegion& mandatory_region,
    float max_time_s,
    bool disable_coarse) const {

    // 重置性能统计
    g_perf_stats = PerfStats();
    resetGeneratorStats();

    int thickness_int = static_cast<int>(config_.thickness());
    float vertical_offset = 0.0f;

    if (thickness_int % 2 == 1) {
        vertical_offset = (thickness_int - 1) / 2.0f;  // 奇数厚度偏移 = (厚度-1)/2 向下取整
    }
    else {
        vertical_offset = (thickness_int / 2.0f) - 1.0f;  // 偶数厚度偏移 = (厚度/2) - 1
    }

    // 平台表面 = 中心 - 法向 * (vertical_offset + 1)
    // 中心到底部是 vertical_offset 步，底部再往下一步就是平台表面（障碍物层）
    Point start_platform_surface = Point::fromVector3(
        start_pos.toVector3() - start_normal.normalized() * (vertical_offset + 1.0f)
    );
    Point goal_platform_surface = Point::fromVector3(
        goal_pos.toVector3() - goal_normal.normalized() * (vertical_offset + 1.0f)
    );
    SegmentGenerator generator(config_, analyzer_,
        start_platform_surface, start_normal,
        goal_platform_surface, goal_normal);

    // 初始化平台（BFS计算平台范围）
    auto t_platform_start = std::chrono::high_resolution_clock::now();
    generator.initializePlatforms();
    auto t_platform_end = std::chrono::high_resolution_clock::now();
    double platform_init_ms = std::chrono::duration<double, std::milli>(t_platform_end - t_platform_start).count();
    g_perf_stats.platform_init_ms = platform_init_ms;

    // 记录平台信息
    {
        std::ostringstream oss;
        oss << "Platform init: " << platform_init_ms << " ms | "
            << "Start: " << generator.getStartPlatformSize() << " voxels | "
            << "Goal: " << generator.getGoalPlatformSize() << " voxels";
        log(oss.str());
    }

    // 根据智能平台检测结果修正起终点位置
    Point actual_start = start_pos;
    Point actual_goal = goal_pos;

    if (config_.smartPlatform()) {
        // 修正：从检测到的平台表面 + 法向 * (1 + vertical_offset) = 巴片中心
        actual_start = Point::fromVector3(
            generator.getStartPlatformPoint().toVector3() +
            start_normal.normalized() * (1.0f + vertical_offset));
        actual_goal = Point::fromVector3(
            generator.getGoalPlatformPoint().toVector3() +
            goal_normal.normalized() * (1.0f + vertical_offset));

        if (actual_start != start_pos || actual_goal != goal_pos) {
            std::cout << "Position correction (smart platform):"
                      << " start " << start_pos << " -> " << actual_start
                      << ", goal " << goal_pos << " -> " << actual_goal << std::endl;
        }
    }

    BusbarPlanResult result;

    // 验证起点终点
    if (!analyzer_.isEndpointValid(actual_start)) {
        result.message = "Start position is blocked";
        log("ERROR: " + result.message);
        return result;
    }

    if (!analyzer_.isEndpointValid(actual_goal)) {
        result.message = "Goal position is blocked";
        log("ERROR: " + result.message);
        return result;
    }

    // ============================================================================
    // 第1步：体素级粗规划（仅长路径启用）
    // ============================================================================
    float start_goal_dist = (actual_goal.toVector3() - actual_start.toVector3()).norm();
    float coarse_threshold = 50.0f;  // 起终点距离超过此值才启用粗规划
    const float direct_try_dist = std::max(120.0f, 10.0f * config_.width());
    const float bend_try_dist = std::max(100.0f, 8.0f * config_.width());

    CorridorData corridor;
    coarse_path_available_ = false;

    if (!disable_coarse && start_goal_dist > coarse_threshold) {
        std::cout << "\n=== Phase 1: Voxel-level coarse planning (dist="
                  << start_goal_dist << ") ===" << std::endl;
        CoarsePlanner coarse_planner(config_, analyzer_);
        auto coarse_result = coarse_planner.plan(actual_start, actual_goal);

        if (coarse_result.success) {
        // 第2步：构建通道（半径 = 巴片宽度 + 10）
        int corridor_radius = static_cast<int>(config_.width()) + 10;
        std::cout << "=== Phase 2: Building corridor (radius=" << corridor_radius << ") ===" << std::endl;
        corridor = buildCorridor(coarse_result.path, corridor_radius);

        // 初始化粗路径引导数据（用简化航点）
        coarse_waypoints_ = coarse_result.waypoints;
        if (coarse_waypoints_.size() >= 2) {
            coarse_cumulative_dist_.resize(coarse_waypoints_.size());
            coarse_cumulative_dist_[0] = 0.0f;
            for (size_t i = 1; i < coarse_waypoints_.size(); ++i) {
                float seg_len = (coarse_waypoints_[i].toVector3() -
                    coarse_waypoints_[i - 1].toVector3()).norm();
                coarse_cumulative_dist_[i] = coarse_cumulative_dist_[i - 1] + seg_len;
            }
            coarse_path_available_ = true;
            std::cout << "  Coarse path guidance: " << coarse_waypoints_.size()
                      << " waypoints, total length=" << coarse_cumulative_dist_.back() << std::endl;
        }

        // 保存粗路径到结果中（用于可视化）
        result.coarse_path = coarse_result.path;
        result.coarse_waypoints = coarse_result.waypoints;
    } else {
        std::cout << "WARNING: Coarse planning failed (" << coarse_result.message
                  << "). Proceeding without corridor pruning." << std::endl;
    }
    } else {
        std::cout << "\n=== Short path (dist=" << start_goal_dist
                  << "), skipping coarse planning ===" << std::endl;
    }

    std::cout << "\n=== Phase 3: Fine A* planning ===" << std::endl;

    // 生成所有方向的初始候选（初始化直段）
    std::cout << "Generating initial candidates..." << std::flush;
    auto t_init_cand_start = std::chrono::high_resolution_clock::now();
    auto initial_candidates = generateInitialCandidates(generator,
        actual_start, start_normal, actual_goal, start_tangent);
    auto t_init_cand_end = std::chrono::high_resolution_clock::now();
    std::cout << " done (" << initial_candidates.size() << " candidates, "
              << std::chrono::duration<double, std::milli>(t_init_cand_end - t_init_cand_start).count()
              << " ms)" << std::endl;
    g_perf_stats.initial_candidates_ms = std::chrono::duration<double, std::milli>(t_init_cand_end - t_init_cand_start).count();

    // 通道剪枝：过滤初始候选
    if (corridor.enabled) {
        size_t before = initial_candidates.size();
        initial_candidates.erase(
            std::remove_if(initial_candidates.begin(), initial_candidates.end(),
                [&corridor](const SegmentCandidate& c) {
                    return !corridor.isInCorridor(c.end_state.position);
                }),
            initial_candidates.end());
        if (initial_candidates.size() < before) {
            std::cout << "  Corridor filtered initial: " << before
                      << " -> " << initial_candidates.size() << std::endl;
        }
    }

    if (initial_candidates.empty()) {
        result.message = "Cannot generate valid initial segments in any direction";
        log("ERROR: " + result.message);
        return result;
    }

    // 初始化A*数据
    const int MAX_ITERATIONS = 2000000;
    const bool enable_search_straight_chain_merge = true;
    std::vector<AStarNode> open_storage;
    open_storage.reserve(static_cast<size_t>(MAX_ITERATIONS));
    std::priority_queue<AStarNode, std::vector<AStarNode>, std::greater<AStarNode>> open_set(
        std::greater<AStarNode>(), std::move(open_storage));
    std::unordered_map<SegmentEndState, SegmentEndState> parents;
    std::unordered_map<SegmentEndState, std::shared_ptr<BusbarSegment>> edges;
    std::unordered_map<SegmentEndState, float> g_costs;
    std::unordered_set<SegmentEndState> closed_set;
    std::unordered_map<Point, int> visit_count;
    const int MAX_VISITS = 3;
    std::unordered_map<SegmentEndState, SegmentEndState> straight_anchor_state;
    std::unordered_map<size_t, bool> merged_straight_valid_cache;

    // 必经区域状态跟踪：记录到达每个状态时是否已经过必经区域
    std::unordered_map<SegmentEndState, bool> passed_mandatory_map;

    // 位置记录数据结构（用于剪枝）
    std::unordered_map<Point, float> best_cost_at_pos;  // 每个位置的最优代价
    std::unordered_map<size_t, float> best_cost_at_pose_bucket;  // 位置+姿态桶最优代价

    // Pruning parameters
    const float COST_RATIO_THRESHOLD = 1.10f;   // 位置代价比例阈值
    const float SUCCESSOR_POS_RATIO_THRESHOLD = 1.05f;  // 后继位置快速剪枝阈值
    const float POSE_BUCKET_RATIO_THRESHOLD = 1.03f;  // 姿态桶主导剪枝阈值
    size_t reserve_hint = 200000;
    size_t candidate_hint = initial_candidates.size() * 32;
    if (candidate_hint > reserve_hint) {
        reserve_hint = candidate_hint;
    }
    parents.reserve(reserve_hint);
    edges.reserve(reserve_hint);
    g_costs.reserve(reserve_hint);
    closed_set.reserve(reserve_hint);
    passed_mandatory_map.reserve(reserve_hint);
    if (enable_search_straight_chain_merge) {
        straight_anchor_state.reserve(reserve_hint);
        merged_straight_valid_cache.reserve(reserve_hint / 2);
    }
    visit_count.reserve(reserve_hint / 4);
    best_cost_at_pos.reserve(reserve_hint / 4);
    best_cost_at_pose_bucket.reserve(reserve_hint / 2);

    auto make_straight_merge_key = [](const Point& s, const Point& e,
                                      const Vector3& sn, const Vector3& en) -> size_t {
        size_t seed = std::hash<Point>()(s);
        auto combine = [&seed](size_t v) {
            seed ^= v + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
        };
        combine(std::hash<Point>()(e));
        int snx = static_cast<int>(std::round(sn.x() * 10.0f));
        int sny = static_cast<int>(std::round(sn.y() * 10.0f));
        int snz = static_cast<int>(std::round(sn.z() * 10.0f));
        int enx = static_cast<int>(std::round(en.x() * 10.0f));
        int eny = static_cast<int>(std::round(en.y() * 10.0f));
        int enz = static_cast<int>(std::round(en.z() * 10.0f));
        combine(std::hash<int>()(snx));
        combine(std::hash<int>()(sny));
        combine(std::hash<int>()(snz));
        combine(std::hash<int>()(enx));
        combine(std::hash<int>()(eny));
        combine(std::hash<int>()(enz));
        return seed;
    };

    auto make_pose_bucket_key = [](const SegmentEndState& state, bool passed_mandatory) -> size_t {
        size_t seed = std::hash<Point>()(state.position);
        auto combine = [&seed](size_t v) {
            seed ^= v + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
        };
        auto quant = [](float v) -> int {
            return static_cast<int>(std::round(v * 10.0f));  // 0.1量化，减少近似重复状态
        };

        Vector3 t = state.tangent.normalized();
        Vector3 n = state.normal.normalized();
        combine(std::hash<int>()(quant(t.x())));
        combine(std::hash<int>()(quant(t.y())));
        combine(std::hash<int>()(quant(t.z())));
        combine(std::hash<int>()(quant(n.x())));
        combine(std::hash<int>()(quant(n.y())));
        combine(std::hash<int>()(quant(n.z())));
        combine(std::hash<int>()(static_cast<int>(state.last_type)));
        combine(std::hash<int>()(passed_mandatory ? 1 : 0));
        return seed;
    };

    // 创建虚拟起点
    SegmentEndState virtual_start(actual_start, start_normal, Vector3(1, 0, 0),
        SegmentType::BEGIN);
    // 检查起点是否在必经区域内
    bool start_in_mandatory = mandatory_region.contains(actual_start);
    g_costs[virtual_start] = 0.0f;
    best_cost_at_pos[actual_start] = 0.0f;
    best_cost_at_pose_bucket[make_pose_bucket_key(virtual_start, start_in_mandatory)] = 0.0f;
    passed_mandatory_map[virtual_start] = start_in_mandatory;

    // 将所有初始候选加入open_set
    SegmentEndState goal_state(actual_goal, goal_normal, Vector3(1, 0, 0));

    // 计算必经区域中心（用于启发式计算）
    Point mandatory_center = mandatory_region.center();

    auto postprocess_path = [&](const std::vector<std::shared_ptr<BusbarSegment>>& raw_path)
        -> std::vector<std::shared_ptr<BusbarSegment>> {
        auto p1 = straightenPath(generator, raw_path);
        auto p2 = straightenRawPath(generator, p1);
        auto p3 = mergeStraightSegments(generator, p2);
        auto p4 = straightenRawPath(generator, p3);
        return mergeStraightSegments(generator, p4);
    };

    for (const auto& cand : initial_candidates) {
        parents[cand.end_state] = virtual_start;
        edges[cand.end_state] = cand.segment;
        g_costs[cand.end_state] = cand.cost;
        if (enable_search_straight_chain_merge) {
            if (cand.segment && cand.segment->type() == SegmentType::STRAIGHT) {
                straight_anchor_state[cand.end_state] = virtual_start;
            } else {
                straight_anchor_state.erase(cand.end_state);
            }
        }

        // 检查候选终点是否在必经区域内
        bool cand_passed = start_in_mandatory || mandatory_region.contains(cand.end_state.position);
        passed_mandatory_map[cand.end_state] = cand_passed;
        size_t cand_pose_key = make_pose_bucket_key(cand.end_state, cand_passed);
        auto cand_pose_it = best_cost_at_pose_bucket.find(cand_pose_key);
        if (cand_pose_it == best_cost_at_pose_bucket.end() || cand.cost < cand_pose_it->second) {
            best_cost_at_pose_bucket[cand_pose_key] = cand.cost;
        }

        // 计算启发式代价（考虑必经区域）
        float h_cost = heuristic(cand.end_state, goal_state);
        if (mandatory_region.enabled && !cand_passed) {
            // 未经过必经区域，需要先到达必经区域，再到终点
            float dist_to_mandatory = (cand.end_state.position.toVector3() - mandatory_center.toVector3()).norm();
            float dist_mandatory_to_goal = (mandatory_center.toVector3() - actual_goal.toVector3()).norm();
            h_cost = dist_to_mandatory + dist_mandatory_to_goal;
        }

        open_set.push(AStarNode(
            cand.end_state,
            cand.cost,
            h_cost,
            heuristic_weight_,
            cand_passed
        ));
    }

    int iterations = 0;
    int progress_interval = 5000;
    if (max_time_s > 0) {
        std::cout << "Starting A* search (max iterations: " << MAX_ITERATIONS
                  << ", timeout: " << max_time_s << "s)..." << std::endl;
    } else {
        std::cout << "Starting A* search (max iterations: " << MAX_ITERATIONS << ")..." << std::endl;
    }

    auto search_start_time = std::chrono::high_resolution_clock::now();
    while (!open_set.empty() && iterations < MAX_ITERATIONS) {
        // 超时检测（每1000次迭代检查一次）
        if (max_time_s > 0 && iterations % 1000 == 0) {
            auto current_time = std::chrono::high_resolution_clock::now();
            double elapsed_s = std::chrono::duration<double>(current_time - search_start_time).count();
            if (elapsed_s >= max_time_s) {
                std::ostringstream oss;
                oss << "PLANNER_TIMEOUT: Execution time (" << std::fixed << std::setprecision(2)
                    << elapsed_s << "s) exceeded limit (" << max_time_s << "s). "
                    << "Explored " << result.states_explored << " states.";
                result.message = oss.str();
                log("ERROR: " + result.message);
                if (g_debug_logger.isEnabled()) {
                    g_debug_logger.exportAll();
                }
                return result;
            }
        }

        AStarNode current = open_set.top();
        open_set.pop();
        iterations++;

        auto g_current_it = g_costs.find(current.state);
        if (g_current_it == g_costs.end() ||
            current.g_cost > g_current_it->second + 1e-6f) {
            continue;
        }

        float dist_to_goal = (current.state.position.toVector3() - actual_goal.toVector3()).norm();

        // 进度输出
        if (iterations % progress_interval == 0) {
            auto now_t = std::chrono::high_resolution_clock::now();
            double elapsed_s = std::chrono::duration<double>(now_t - search_start_time).count();
            double succ_avg_ms = (g_perf_stats.generate_successors_calls > 0)
                ? (g_perf_stats.generate_successors_ms / static_cast<double>(g_perf_stats.generate_successors_calls))
                : 0.0;
            std::cout << "  [A*] iter=" << iterations
                      << " t=" << std::fixed << std::setprecision(2) << elapsed_s << "s"
                      << " explored=" << result.states_explored
                      << " open=" << open_set.size()
                      << " closed=" << closed_set.size()
                      << " g=" << current.g_cost
                      << " f=" << current.f_cost()
                      << " dist=" << dist_to_goal
                      << " succ_avg=" << succ_avg_ms << "ms"
                      << " pos=" << current.state.position
                      << std::endl;
        }

        Point pos = current.state.position;
        bool current_passed = current.passed_mandatory;

        // 通道剪枝
        if (corridor.enabled && !corridor.isInCorridor(pos)) {
            result.states_pruned++;
            continue;
        }

        // 第一检查：精确状态剪枝（检查是否已使用完全一样的）
        if (closed_set.find(current.state) != closed_set.end())
            continue;

        // 第二检查：位置记录剪枝
        auto best_cost_it = best_cost_at_pos.find(pos);
        if (best_cost_it != best_cost_at_pos.end()) {
            const float best_cost = best_cost_it->second;

            // Prune when this state is significantly worse than best known at position.
            const bool prune_by_ratio = (current.g_cost > best_cost * COST_RATIO_THRESHOLD);

            if (prune_by_ratio) {
                // 剪枝
                closed_set.insert(current.state);
                result.states_pruned++;
                continue;
            }
        }

        // 第三检查：姿态桶主导剪枝（同位置+近似姿态只保留更优代价）
        const size_t current_pose_key = make_pose_bucket_key(current.state, current_passed);
        auto best_pose_it = best_cost_at_pose_bucket.find(current_pose_key);
        if (best_pose_it != best_cost_at_pose_bucket.end() &&
            current.g_cost > best_pose_it->second * POSE_BUCKET_RATIO_THRESHOLD) {
            closed_set.insert(current.state);
            result.states_pruned++;
            continue;
        }

        // 第四检查：访问次数剪枝
        if (visit_count[pos] >= MAX_VISITS) {
            continue;  // 该位置访问次数已达上限
        }

        closed_set.insert(current.state);
        result.states_explored++;
        visit_count[pos]++;

        // 更新位置最优代价
        if (best_cost_it == best_cost_at_pos.end() ||
            current.g_cost < best_cost_it->second) {
            best_cost_at_pos[pos] = current.g_cost;
        }
        if (best_pose_it == best_cost_at_pose_bucket.end() ||
            current.g_cost < best_pose_it->second) {
            best_cost_at_pose_bucket[current_pose_key] = current.g_cost;
        }

        // 尝试直连目标（只有当已经过必经区域或未启用必经区域时才允许）
        if (current_passed && dist_to_goal <= direct_try_dist) {
            auto t_direct_start = std::chrono::high_resolution_clock::now();
            auto direct_segment = tryDirectConnection(generator, current.state, actual_goal, goal_normal, goal_tangent);
            auto t_direct_end = std::chrono::high_resolution_clock::now();
            g_perf_stats.direct_connection_ms += std::chrono::duration<double, std::milli>(t_direct_end - t_direct_start).count();
            g_perf_stats.direct_connection_calls++;

            if (direct_segment) {
                SegmentEndState final_goal(actual_goal, goal_normal,
                    direct_segment->getEndTangent(),
                    SegmentType::STRAIGHT);

                parents[final_goal] = current.state;
                edges[final_goal] = direct_segment;

                auto path = reconstructPath(parents, edges, final_goal);
                result.raw_segments = path;
                auto final_path = postprocess_path(path);
                result.merged_segments = final_path;
                result.segments = final_path;
                result.success = true;
                result.total_cost = current.g_cost + direct_segment->getCost();

                std::ostringstream oss;
                oss << "Path found! Iterations: " << iterations
                    << " | Explored: " << result.states_explored
                    << " | Generated: " << result.states_generated
                    << " | Pruned: " << result.states_pruned
                    << " | Segments: " << final_path.size()
                    << " | Cost: " << result.total_cost;

                result.message = oss.str();
                log("SUCCESS: " + result.message);
                return result;
            }
        }

        // 尝试通过FLAT_BEND+直段到达终点（当法向不对齐时，且已经过必经区域）
        if (current_passed && dist_to_goal <= bend_try_dist) {
            auto t_flatbend_start = std::chrono::high_resolution_clock::now();
            auto [flat_bend, final_straight] = tryFlatBendPlusDirectConnection(
                generator, current.state, actual_goal, goal_normal, goal_tangent);
            auto t_flatbend_end = std::chrono::high_resolution_clock::now();
            g_perf_stats.flatbend_connection_ms += std::chrono::duration<double, std::milli>(t_flatbend_end - t_flatbend_start).count();
            g_perf_stats.flatbend_connection_calls++;

            if (flat_bend && final_straight) {
                // 需要先创建一个直段从当前位置到FLAT_BEND起点
                Vector3 to_bend_start = flat_bend->startPos().toVector3() - current.state.position.toVector3();
                float dist_to_bend = to_bend_start.norm();

                if (dist_to_bend >= 1.0f) {
                    // 创建前置直段
                    auto pre_straight = std::make_shared<StraightSegment>(
                        current.state.position, current.state.normal,
                        flat_bend->startPos(), current.state.normal,
                        config_.width(), config_.thickness()
                    );

                    // 创建中间状态
                    SegmentEndState pre_state(flat_bend->startPos(), current.state.normal,
                        current.state.tangent, SegmentType::STRAIGHT);
                    SegmentEndState bend_state(flat_bend->endPos(), flat_bend->endNormal(),
                        flat_bend->getEndTangent(), SegmentType::FLAT_BEND);
                    SegmentEndState final_goal(actual_goal, goal_normal,
                        final_straight->getEndTangent(), SegmentType::STRAIGHT);

                    // 记录路径
                    parents[pre_state] = current.state;
                    edges[pre_state] = pre_straight;
                    parents[bend_state] = pre_state;
                    edges[bend_state] = flat_bend;
                    parents[final_goal] = bend_state;
                    edges[final_goal] = final_straight;

                    auto path = reconstructPath(parents, edges, final_goal);
                    result.raw_segments = path;
                    auto final_path = postprocess_path(path);
                    result.merged_segments = final_path;
                    result.segments = final_path;
                    result.success = true;
                    result.total_cost = current.g_cost + pre_straight->getCost() +
                        flat_bend->getCost() + final_straight->getCost();

                    std::ostringstream oss;
                    oss << "Path found (via FLAT_BEND connection)! Iterations: " << iterations
                        << " | Explored: " << result.states_explored
                        << " | Generated: " << result.states_generated
                        << " | Pruned: " << result.states_pruned
                        << " | Segments: " << final_path.size()
                        << " | Cost: " << result.total_cost;

                    result.message = oss.str();
                    log("SUCCESS: " + result.message);
                    return result;
                }
            }
        }

        // 尝试通过VERTICAL_BEND+直段到达终点（法向对齐但切向不对齐时）
        if (current_passed && dist_to_goal <= bend_try_dist) {
            auto [vbend, vbend_final_straight] = tryVerticalBendPlusDirectConnection(
                generator, current.state, actual_goal, goal_normal, goal_tangent);

            if (vbend && vbend_final_straight) {
                // 当前已在直段终点，直接从此处开始立弯
                SegmentEndState vbend_state(vbend->endPos(), vbend->endNormal(),
                    vbend->getEndTangent(), SegmentType::VERTICAL_BEND);
                SegmentEndState vbend_final_goal(actual_goal, goal_normal,
                    vbend_final_straight->getEndTangent(), SegmentType::STRAIGHT);

                parents[vbend_state] = current.state;
                edges[vbend_state] = vbend;
                parents[vbend_final_goal] = vbend_state;
                edges[vbend_final_goal] = vbend_final_straight;

                auto path = reconstructPath(parents, edges, vbend_final_goal);
                result.raw_segments = path;
                auto final_path = postprocess_path(path);
                result.merged_segments = final_path;
                result.segments = final_path;
                result.success = true;
                result.total_cost = current.g_cost +
                    vbend->getCost() + vbend_final_straight->getCost();

                std::ostringstream oss;
                oss << "Path found (via VERTICAL_BEND connection)! Iterations: " << iterations
                    << " | Explored: " << result.states_explored
                    << " | Generated: " << result.states_generated
                    << " | Pruned: " << result.states_pruned
                    << " | Cost: " << result.total_cost;
                result.message = oss.str();
                log("SUCCESS: " + result.message);
                return result;
            }
        }

        // 生成后继状态
        auto t_succ_start = std::chrono::high_resolution_clock::now();
        std::vector<SegmentCandidate> successors =
            generator.generateSuccessors(current.state);
        auto t_succ_end = std::chrono::high_resolution_clock::now();
        g_perf_stats.generate_successors_ms += std::chrono::duration<double, std::milli>(t_succ_end - t_succ_start).count();
        g_perf_stats.generate_successors_calls++;

        // 记录搜索状态
        if (g_debug_logger.isEnabled()) {
            SearchStateRecord record;
            record.iteration = iterations;
            record.position = current.state.position;
            record.g_cost = current.g_cost;
            record.h_cost = current.h_cost;
            record.f_cost = current.f_cost();
            record.successors_generated = successors.size();
            record.successors_valid = 0;  // 稍后更新
            record.last_segment_type = current.state.last_type;

            // 统计有效后继
            for (const auto& succ : successors) {
                if (closed_set.find(succ.end_state) == closed_set.end()) {
                    record.successors_valid++;
                }
            }

            g_debug_logger.logSearchState(record);
        }

        const auto anchor_it_cur = straight_anchor_state.find(current.state);
        bool can_extend_current_straight =
            enable_search_straight_chain_merge &&
            current.state.last_type == SegmentType::STRAIGHT &&
            anchor_it_cur != straight_anchor_state.end();

        SegmentEndState current_anchor;
        float current_anchor_g = 0.0f;
        if (can_extend_current_straight) {
            current_anchor = anchor_it_cur->second;
            auto g_anchor_it = g_costs.find(current_anchor);
            if (g_anchor_it == g_costs.end()) {
                can_extend_current_straight = false;
            } else {
                current_anchor_g = g_anchor_it->second;
            }
        }

        for (const auto& succ : successors) {
            result.states_generated++;

            SegmentEndState succ_state = succ.end_state;
            SegmentEndState succ_parent = current.state;
            std::shared_ptr<BusbarSegment> succ_segment = succ.segment;
            float tentative_g = current.g_cost + succ.cost;
            bool must_merge_same_direction_straight = false;
            bool merged_same_direction_straight = false;

            if (can_extend_current_straight &&
                succ_segment && succ_segment->type() == SegmentType::STRAIGHT) {
                Vector3 succ_dir = succ_segment->getStartTangent().normalized();
                Vector3 cur_dir = current.state.tangent.normalized();
                float dir_dot = cur_dir.dot(succ_dir);
                float normal_dot = std::abs(current_anchor.normal.normalized().dot(current.state.normal.normalized()));

                if (dir_dot > 0.99f && normal_dot > 0.99f) {
                    must_merge_same_direction_straight = true;
                    Point c_pos = succ.end_state.position;
                    if (c_pos != current_anchor.position) {
                        Vector3 merged_vec = c_pos.toVector3() - current_anchor.position.toVector3();
                        float merged_len = merged_vec.norm();
                        if (merged_len > 1e-6f) {
                            Vector3 merged_dir = merged_vec * (1.0f / merged_len);
                            bool anchor_tangent_ok = true;
                            auto parent_of_anchor_it = parents.find(current_anchor);
                            if (parent_of_anchor_it != parents.end()) {
                                auto edge_to_anchor_it = edges.find(current_anchor);
                                if (edge_to_anchor_it != edges.end() && edge_to_anchor_it->second) {
                                    Vector3 prev_end_tangent = edge_to_anchor_it->second->getEndTangent().normalized();
                                    if (prev_end_tangent.dot(merged_dir) < 0.985f) {
                                        anchor_tangent_ok = false;
                                    }
                                }
                            }
                            if (!anchor_tangent_ok) {
                                continue;
                            }
                            auto merged_segment = std::make_shared<StraightSegment>(
                                current_anchor.position, current_anchor.normal,
                                c_pos, current.state.normal,
                                config_.width(), config_.thickness(),
                                merged_dir
                            );
                            size_t key = make_straight_merge_key(
                                current_anchor.position, c_pos,
                                current_anchor.normal, current.state.normal);
                            bool merged_ok = false;
                            auto cache_it = merged_straight_valid_cache.find(key);
                            if (cache_it != merged_straight_valid_cache.end()) {
                                merged_ok = cache_it->second;
                            } else {
                                merged_ok = generator.isSegmentValid(*merged_segment);
                                merged_straight_valid_cache.emplace(key, merged_ok);
                            }

                            if (merged_ok) {
                                succ_state = SegmentEndState(
                                    c_pos, current.state.normal, merged_dir, SegmentType::STRAIGHT);
                                succ_parent = current_anchor;
                                succ_segment = merged_segment;
                                tentative_g = current_anchor_g + merged_segment->getCost();
                                merged_same_direction_straight = true;
                            }
                        }
                    }
                }
            }
            if (must_merge_same_direction_straight && !merged_same_direction_straight) {
                continue;
            }

            // 通道剪枝
            if (corridor.enabled && !corridor.isInCorridor(succ_state.position)) {
                result.states_pruned++;
                continue;
            }

            // 跳过已访问的状态
            if (closed_set.find(succ_state) != closed_set.end())
                continue;

            // 计算后继状态是否已经过必经区域
            bool succ_passed = current_passed || mandatory_region.contains(succ_state.position);

            // 后继快速剪枝：同位置代价明显更差的状态直接丢弃
            auto succ_best_pos_it = best_cost_at_pos.find(succ_state.position);
            if (succ_best_pos_it != best_cost_at_pos.end() &&
                tentative_g > succ_best_pos_it->second * SUCCESSOR_POS_RATIO_THRESHOLD) {
                result.states_pruned++;
                continue;
            }

            // 后继姿态桶剪枝：同位置+近似姿态且明显更差
            size_t succ_pose_key = make_pose_bucket_key(succ_state, succ_passed);
            auto succ_best_pose_it = best_cost_at_pose_bucket.find(succ_pose_key);
            if (succ_best_pose_it != best_cost_at_pose_bucket.end() &&
                tentative_g > succ_best_pose_it->second * POSE_BUCKET_RATIO_THRESHOLD) {
                result.states_pruned++;
                continue;
            }

            // 如果找到更好的路径，更新该状态
            auto g_it = g_costs.find(succ_state);
            if (g_it == g_costs.end() || tentative_g < g_it->second) {
                if (g_it == g_costs.end()) {
                    g_costs.emplace(succ_state, tentative_g);
                } else {
                    g_it->second = tentative_g;
                }
                parents[succ_state] = succ_parent;
                edges[succ_state] = succ_segment;
                passed_mandatory_map[succ_state] = succ_passed;
                if (succ_best_pose_it == best_cost_at_pose_bucket.end() ||
                    tentative_g < succ_best_pose_it->second) {
                    best_cost_at_pose_bucket[succ_pose_key] = tentative_g;
                }

                if (enable_search_straight_chain_merge) {
                    if (succ_segment && succ_segment->type() == SegmentType::STRAIGHT) {
                        SegmentEndState anchor_for_succ = succ_parent;
                        auto anchor_from_parent_it = straight_anchor_state.find(succ_parent);
                        Vector3 parent_dir = succ_parent.tangent.normalized();
                        Vector3 succ_dir = succ_segment->getStartTangent().normalized();
                        float dir_dot = parent_dir.dot(succ_dir);
                        float norm_dot = std::abs(succ_parent.normal.normalized().dot(succ_state.normal.normalized()));
                        if (succ_parent.last_type == SegmentType::STRAIGHT &&
                            anchor_from_parent_it != straight_anchor_state.end() &&
                            dir_dot > 0.99f && norm_dot > 0.99f) {
                            anchor_for_succ = anchor_from_parent_it->second;
                        }
                        straight_anchor_state[succ_state] = anchor_for_succ;
                    } else {
                        straight_anchor_state.erase(succ_state);
                    }
                }

                // 计算启发式代价（考虑必经区域）
                float h_cost = heuristic(succ_state, goal_state);
                if (mandatory_region.enabled && !succ_passed) {
                    // 未经过必经区域，需要先到达必经区域，再到终点
                    float dist_to_mandatory = (succ_state.position.toVector3() - mandatory_center.toVector3()).norm();
                    float dist_mandatory_to_goal = (mandatory_center.toVector3() - actual_goal.toVector3()).norm();
                    h_cost = dist_to_mandatory + dist_mandatory_to_goal;
                }

                open_set.push(AStarNode(
                    succ_state,
                    tentative_g,
                    h_cost,
                    heuristic_weight_,
                    succ_passed
                ));
            }
        }
    }

    std::ostringstream oss;
    oss << "No path found! Iterations: " << iterations
        << " | Explored: " << result.states_explored
        << " | Generated: " << result.states_generated
        << " | Pruned: " << result.states_pruned;

    result.message = oss.str();
    log("FAILED: " + result.message);
    if (g_debug_logger.isEnabled()) {
        g_debug_logger.exportAll();
    }
    return result;
}

