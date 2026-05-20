#include "debug_logger.hpp"
#include "debug_export.hpp"
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <map>

// 全局实例
DebugLogger g_debug_logger(false);

static std::string segmentTypeToString(SegmentType type) {
    switch (type) {
        case SegmentType::BEGIN: return "BEGIN";
        case SegmentType::STRAIGHT: return "STRAIGHT";
        case SegmentType::FLAT_BEND: return "FLAT_BEND";
        case SegmentType::VERTICAL_BEND: return "VERTICAL_BEND";
        case SegmentType::TWIST: return "TWIST";
        case SegmentType::BEND_45: return "BEND_45";
        case SegmentType::END: return "END";
        default: return "UNKNOWN";
    }
}

void DebugLogger::exportCollisionLog() {
    std::ofstream file(output_dir_ + "/collision_log.csv");

    file << "Index,VoxelX,VoxelY,VoxelZ,SegStartX,SegStartY,SegStartZ,"
         << "SegEndX,SegEndY,SegEndZ,SegmentType,FailureReason,"
         << "WasRelaxed,NearStartPlatform,NearGoalPlatform\n";

    for (size_t i = 0; i < collision_records_.size(); ++i) {
        const auto& r = collision_records_[i];
        file << i << ","
             << r.voxel.x() << "," << r.voxel.y() << "," << r.voxel.z() << ","
             << r.segment_start.x() << "," << r.segment_start.y() << "," << r.segment_start.z() << ","
             << r.segment_end.x() << "," << r.segment_end.y() << "," << r.segment_end.z() << ","
             << segmentTypeToString(r.segment_type) << ","
             << "\"" << r.failure_reason << "\","
             << (r.was_relaxed ? "true" : "false") << ","
             << (r.near_start_platform ? "true" : "false") << ","
             << (r.near_goal_platform ? "true" : "false") << "\n";
    }

    file.close();
    std::cout << "Collision log exported: " << collision_records_.size() << " records\n";
}

void DebugLogger::exportSearchLog() {
    std::ofstream file(output_dir_ + "/search_log.csv");

    file << "Iteration,PosX,PosY,PosZ,G_Cost,H_Cost,F_Cost,"
         << "SuccessorsGenerated,SuccessorsValid,LastSegmentType\n";

    for (const auto& r : search_records_) {
        file << r.iteration << ","
             << r.position.x() << "," << r.position.y() << "," << r.position.z() << ","
             << std::fixed << std::setprecision(2)
             << r.g_cost << "," << r.h_cost << "," << r.f_cost << ","
             << r.successors_generated << "," << r.successors_valid << ","
             << segmentTypeToString(r.last_segment_type) << "\n";
    }

    file.close();
    std::cout << "Search log exported: " << search_records_.size() << " records\n";
}

void DebugLogger::exportVisualization() {
    // 导出探索过的位置
    if (!explored_positions_.empty()) {
        DebugExporter::exportVoxelsToOBJ(explored_positions_,
            output_dir_ + "/explored_positions.obj", 0.3f);
    }

    // 导出碰撞位置
    if (!collision_positions_.empty()) {
        DebugExporter::exportVoxelsToOBJ(collision_positions_,
            output_dir_ + "/collision_positions.obj", 0.5f);
    }

    // 导出起点终点标记（大一点的立方体）
    std::vector<Point> markers = {start_pos_, goal_pos_};
    DebugExporter::exportVoxelsToOBJ(markers,
        output_dir_ + "/start_goal_markers.obj", 3.0f);

    // 导出综合可视化文件
    std::vector<std::pair<std::string, std::vector<Point>>> groups;
    groups.push_back({"start_goal", markers});
    groups.push_back({"explored", explored_positions_});
    groups.push_back({"collisions", collision_positions_});

    DebugExporter::exportMultipleVoxelGroupsToOBJ(groups,
        output_dir_ + "/debug_combined.obj");
}

void DebugLogger::exportSummary() {
    std::ofstream file(output_dir_ + "/debug_summary.txt");

    file << "========== Debug Summary ==========\n\n";

    file << "Start Position: (" << start_pos_.x() << ", "
         << start_pos_.y() << ", " << start_pos_.z() << ")\n";
    file << "Goal Position: (" << goal_pos_.x() << ", "
         << goal_pos_.y() << ", " << goal_pos_.z() << ")\n\n";

    file << "Total Search States: " << search_records_.size() << "\n";
    file << "Total Collisions: " << collision_records_.size() << "\n\n";

    // 碰撞原因统计
    std::map<std::string, int> reason_counts;
    for (const auto& r : collision_records_) {
        reason_counts[r.failure_reason]++;
    }

    file << "--- Collision Reasons ---\n";
    for (const auto& [reason, count] : reason_counts) {
        file << "  " << reason << ": " << count << "\n";
    }
    file << "\n";

    // 段类型统计
    std::map<SegmentType, int> type_collision_counts;
    for (const auto& r : collision_records_) {
        type_collision_counts[r.segment_type]++;
    }

    file << "--- Collisions by Segment Type ---\n";
    for (const auto& [type, count] : type_collision_counts) {
        file << "  " << segmentTypeToString(type) << ": " << count << "\n";
    }
    file << "\n";

    // 宽松检测统计
    int relaxed_collisions = 0;
    int strict_collisions = 0;
    for (const auto& r : collision_records_) {
        if (r.was_relaxed) relaxed_collisions++;
        else strict_collisions++;
    }

    file << "--- Detection Mode ---\n";
    file << "  Relaxed mode collisions: " << relaxed_collisions << "\n";
    file << "  Strict mode collisions: " << strict_collisions << "\n\n";

    // 搜索进度分析
    if (!search_records_.empty()) {
        float min_dist = std::numeric_limits<float>::max();
        int min_dist_iter = 0;

        for (const auto& r : search_records_) {
            if (r.h_cost < min_dist) {
                min_dist = r.h_cost;
                min_dist_iter = r.iteration;
            }
        }

        file << "--- Search Progress ---\n";
        file << "  Closest approach to goal: " << min_dist << " (iteration " << min_dist_iter << ")\n";

        // 最后10次迭代的有效后继统计
        file << "\n  Last 10 iterations successor stats:\n";
        size_t start_idx = search_records_.size() > 10 ? search_records_.size() - 10 : 0;
        for (size_t i = start_idx; i < search_records_.size(); ++i) {
            const auto& r = search_records_[i];
            file << "    Iter " << r.iteration << ": "
                 << r.successors_valid << "/" << r.successors_generated
                 << " valid successors, h=" << r.h_cost << "\n";
        }
    }

    file.close();
    std::cout << "Debug summary exported\n";
}