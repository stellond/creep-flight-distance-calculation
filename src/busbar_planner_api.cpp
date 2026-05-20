#include "busbar_planner_api.hpp"
#include "busbar_planner.hpp"
#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <ctime>
#include <mutex>
#include <cstdint>
#include <chrono>

namespace {
    std::ofstream g_log_file;
    std::mutex g_log_mutex;
    bool g_log_enabled = false;

    void writeLog(const std::string& message);

    void initLog(const char* path) {
        std::lock_guard<std::mutex> lock(g_log_mutex);

        if (g_log_file.is_open()) {
            g_log_file.close();
        }

        std::string log_path;
        if (path == nullptr || std::string(path).empty()) {
#ifdef _WIN32
            log_path = "C:/Temp/busbar_router.log";
#else
            log_path = "/tmp/busbar_router.log";
#endif
        }
        else {
            log_path = path;
        }

        g_log_file.open(log_path, std::ios::out | std::ios::app);
        g_log_enabled = g_log_file.is_open();

        if (g_log_enabled) {
            time_t now = time(0);
            char timestamp[100];
            strftime(timestamp, sizeof(timestamp), "%Y-%m-%d %H:%M:%S", localtime(&now));
            g_log_file << "[" << timestamp << "] ========== Logger initialized ==========" << std::endl;
            g_log_file.flush();
        }
}

    void writeLog(const std::string& message) {
        if (!g_log_enabled) return;

        std::lock_guard<std::mutex> lock(g_log_mutex);

        if (!g_log_file.is_open()) return;

        // 添加时间戳
        time_t now = time(0);
        char timestamp[100];
        strftime(timestamp, sizeof(timestamp), "%Y-%m-%d %H:%M:%S", localtime(&now));

        g_log_file << "[" << timestamp << "] " << message << std::endl;
        // 移除 flush() - 改为只在 closeLog() 时刷新，避免同步 I/O 性能问题
    }

    void closeLog() {
        std::lock_guard<std::mutex> lock(g_log_mutex);
        if (g_log_file.is_open()) {
            g_log_file.flush();  // 关闭前统一刷新一次
            g_log_file.close();
        }
        g_log_enabled = false;
    }
}


extern "C" {
    bool planBusbarPath(
        // 输入参数 - 起点位置、法向和切向
        int start_x, int start_y, int start_z,
        float start_nx, float start_ny, float start_nz,
        float start_tx, float start_ty, float start_tz,
        // 终点位置、法向和切向
        int end_x, int end_y, int end_z,
        float end_nx, float end_ny, float end_nz,
        float end_tx, float end_ty, float end_tz,
        // 必经区域（AABB包围盒）
        int mandatory_min_x, int mandatory_min_y, int mandatory_min_z,
        int mandatory_max_x, int mandatory_max_y, int mandatory_max_z,
        bool mandatory_enabled,
        // 地图尺寸和体素数据
        int xsize, int ysize, int zsize,
        const uint16_t* voxel_types,
        const bool* available_types,
        float busbar_width,
        float busbar_thickness,
        float min_begin_length,
        float clearance,
        float flat_bend_f,
        float vertical_bend_v,
        float twist_t,
        float bend_b,
        float heuristic_weight,
        const char* log_file_path,
        float max_time_s,
        // 输出参数
        float* total_cost,
        int* segment_count,
        int* segment_types,
        int* start_pos_x,
        int* start_pos_y,
        int* start_pos_z,
        float* start_normal_x,
        float* start_normal_y,
        float* start_normal_z,
        int* end_pos_x,
        int* end_pos_y,
        int* end_pos_z,
        float* end_normal_x,
        float* end_normal_y,
        float* end_normal_z,
        float* bend_angles
    ) {
        auto total_start = std::chrono::high_resolution_clock::now();
        initLog(log_file_path);


        // 解析 voxel_types 数组（预处理表），创建 obstacles 和 collision_voxels
        // uint16_t 位域：
        // - Bit 11-15: 障碍计数(包含绝缘件)  [最高优先级] >0 => obstacles_vec=true
        // - Bit 6-10 : 非障碍计数(带电/金属)  不参与最短路阻挡
        // - Bit 0-5  : 间隙计数              仅在障碍计数==0时用于 collision_voxels_vec
        constexpr uint16_t MASK_OBSTACLE_COUNT     = 0xF800; // 1111 1000 0000 0000
        constexpr uint16_t SHIFT_OBSTACLE_COUNT    = 11;

        constexpr uint16_t MASK_NONOBSTACLE_COUNT  = 0x07C0; // 0000 0111 1100 0000
        constexpr uint16_t SHIFT_NONOBSTACLE_COUNT = 6;

        constexpr uint16_t MASK_GAP_COUNT          = 0x003F; // 0000 0000 0011 1111
        constexpr uint16_t SHIFT_GAP_COUNT         = 0;

        size_t total_size = static_cast<size_t>(xsize) * ysize * zsize;
        std::vector<bool> obstacles_vec(total_size, false);
        std::vector<bool> collision_voxels_vec(total_size, false);

        if (voxel_types == nullptr) {
            writeLog("ERROR: voxel_types is nullptr");
            closeLog();
            return false;
        }

        // 可选：统计，便于确认编码正确
        size_t cnt_obst = 0, cnt_gap = 0, cnt_nonobst_only = 0, cnt_overlap = 0;

        for (size_t i = 0; i < total_size; ++i) {
            uint16_t val = voxel_types[i];

            uint16_t obstacle_count    = (val & MASK_OBSTACLE_COUNT) >> SHIFT_OBSTACLE_COUNT;      // 0..31
            uint16_t nonobstacle_count = (val & MASK_NONOBSTACLE_COUNT) >> SHIFT_NONOBSTACLE_COUNT; // 0..31
            uint16_t gap_count         = (val & MASK_GAP_COUNT) >> SHIFT_GAP_COUNT;                 // 0..63

            // 优先级：只要“包含绝缘件的障碍计数”>0，则该体素视为障碍
            if (obstacle_count > 0) {
                obstacles_vec[i] = true;
                ++cnt_obst;
                if (nonobstacle_count > 0) ++cnt_overlap; // 同格同时被标为“非障碍计数”的情况（你提到的）
                continue;
            }

            // 不属于障碍时，间隙>0 才标为间隙碰撞
            if (gap_count > 0) {
                collision_voxels_vec[i] = true;
                ++cnt_gap;
                continue;
            }

            // 仅用于观测：非障碍计数>0 但不是障碍也不是间隙
            if (nonobstacle_count > 0) {
                ++cnt_nonobst_only;
            }
        }

        {
            std::ostringstream oss;
            oss << "voxel_types(uint16) stats:\n"
                << "  obstacles(voxel) = " << cnt_obst << "\n"
                << "  gap_collision(voxel) = " << cnt_gap << "\n"
                << "  nonobstacle_only(voxel) = " << cnt_nonobst_only << "\n"
                << "  overlap(obstacle & nonobstacle in same voxel) = " << cnt_overlap << "\n";
            writeLog(oss.str());
        }

        {
            std::ostringstream oss;
            oss << "voxel_types(uint16) stats:\n"
                << "  obstacles(voxel) = " << cnt_obst << "\n"
                << "  gap_collision(voxel) = " << cnt_gap << "\n"
                << "  nonobstacle_only(voxel) = " << cnt_nonobst_only << "\n"
                << "  overlap(obstacle & nonobstacle in same voxel) = " << cnt_overlap << "\n";
            writeLog(oss.str());
        }
        for (size_t i = 0; i < total_size; ++i) {
            uint8_t val = voxel_types[i];
            uint8_t high = (val >> 4) & 0x0F;
            uint8_t low = val & 0x0F;
            if (high > 0) {
                obstacles_vec[i] = true;
            } else if (low > 0) {
                collision_voxels_vec[i] = true;
            }

        }
        
        auto preprocess_start = std::chrono::high_resolution_clock::now();

        Point start_pos(static_cast<float>(start_x), static_cast<float>(start_y), static_cast<float>(start_z));
        Point goal_pos(static_cast<float>(end_x), static_cast<float>(end_y), static_cast<float>(end_z));
        Vector3 start_normal(start_nx, start_ny, start_nz);
        Vector3 goal_normal(end_nx, end_ny, end_nz);
        Vector3 start_tangent(start_tx, start_ty, start_tz);
        Vector3 goal_tangent(end_tx, end_ty, end_tz);

        BusbarConfig config(busbar_width, busbar_thickness, min_begin_length, clearance,
            flat_bend_f, vertical_bend_v, twist_t, bend_b);

        if (available_types != nullptr) {
            for (int i = 0; i < 7; ++i) {
                SegmentType type = static_cast<SegmentType>(i);
                if (available_types[i]) {
                    config.enableSegment(type);
                } else {
                    config.disableSegment(type);
                }
            }
        }

        SpaceAnalyzer analyzer(config, obstacles_vec, collision_voxels_vec, xsize, ysize, zsize);
        BusbarPlanner planner(config, analyzer, heuristic_weight);

        BusbarPlanner::MandatoryRegion mandatory_region;
        if (mandatory_enabled) {
            mandatory_region = BusbarPlanner::MandatoryRegion(
                Point(static_cast<float>(mandatory_min_x), static_cast<float>(mandatory_min_y), static_cast<float>(mandatory_min_z)),
                Point(static_cast<float>(mandatory_max_x), static_cast<float>(mandatory_max_y), static_cast<float>(mandatory_max_z))
            );
        }

        auto preprocess_end = std::chrono::high_resolution_clock::now();
        double preprocess_ms = std::chrono::duration<double, std::milli>(preprocess_end - preprocess_start).count();

        {
            std::ostringstream oss;
            oss << "Preprocess: " << preprocess_ms << " ms";
            writeLog(oss.str());
        }

        // ========== 规划阶段 ==========
        auto plan_start = std::chrono::high_resolution_clock::now();

        auto result = planner.plan(start_pos, start_normal, goal_pos, goal_normal,
                                   start_tangent, goal_tangent, mandatory_region, max_time_s);

        auto plan_end = std::chrono::high_resolution_clock::now();
        double plan_ms = std::chrono::duration<double, std::milli>(plan_end - plan_start).count();
        double total_ms = std::chrono::duration<double, std::milli>(plan_end - total_start).count();

        if (!result.success) {
            *total_cost = 0.0f;
            *segment_count = 0;
            std::ostringstream oss;
            oss << "FAILED at " << total_ms << " ms: " << result.message;
            writeLog(oss.str());
            closeLog();
            return false;
        }

        // 成功：记录时间
        {
            std::ostringstream oss;
            oss << "Planning: " << plan_ms << " ms | Total: " << total_ms << " ms | Segments: " << result.segments.size();
            writeLog(oss.str());
        }

        // 提取结果
        *total_cost = result.total_cost;
        *segment_count = static_cast<int>(result.segments.size());

        for (size_t i = 0; i < result.segments.size(); ++i) {
            const auto& seg = result.segments[i];
            segment_types[i] = static_cast<int>(seg->type());

            Point seg_start_pos = seg->startPos();
            start_pos_x[i] = static_cast<int>(seg_start_pos.x());
            start_pos_y[i] = static_cast<int>(seg_start_pos.y());
            start_pos_z[i] = static_cast<int>(seg_start_pos.z());

            Vector3 seg_start_normal = seg->startNormal();
            start_normal_x[i] = seg_start_normal.x();
            start_normal_y[i] = seg_start_normal.y();
            start_normal_z[i] = seg_start_normal.z();

            Point seg_end_pos = seg->endPos();
            end_pos_x[i] = static_cast<int>(seg_end_pos.x());
            end_pos_y[i] = static_cast<int>(seg_end_pos.y());
            end_pos_z[i] = static_cast<int>(seg_end_pos.z());

            Vector3 seg_end_normal = seg->endNormal();
            end_normal_x[i] = seg_end_normal.x();
            end_normal_y[i] = seg_end_normal.y();
            end_normal_z[i] = seg_end_normal.z();

            bend_angles[i] = seg->getBendAngle();
        }

        closeLog();
        return true;
    }
}