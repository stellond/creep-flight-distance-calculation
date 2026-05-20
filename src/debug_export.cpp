#include "debug_export.hpp"
#include <sstream>
#include <iomanip>

// 写入一个立方体的顶点和面
static void writeCube(std::ofstream& file, int64_t x, int64_t y, int64_t z,
                      int& vertex_offset, float size = 1.0f) {
    float x0 = static_cast<float>(x);
    float y0 = static_cast<float>(y);
    float z0 = static_cast<float>(z);
    float x1 = x0 + size;
    float y1 = y0 + size;
    float z1 = z0 + size;

    // 8个顶点
    file << "v " << x0 << " " << y0 << " " << z0 << "\n";
    file << "v " << x1 << " " << y0 << " " << z0 << "\n";
    file << "v " << x1 << " " << y1 << " " << z0 << "\n";
    file << "v " << x0 << " " << y1 << " " << z0 << "\n";
    file << "v " << x0 << " " << y0 << " " << z1 << "\n";
    file << "v " << x1 << " " << y0 << " " << z1 << "\n";
    file << "v " << x1 << " " << y1 << " " << z1 << "\n";
    file << "v " << x0 << " " << y1 << " " << z1 << "\n";

    int v = vertex_offset;
    // 6个面（每面2个三角形）
    // 底面
    file << "f " << v+1 << " " << v+2 << " " << v+3 << "\n";
    file << "f " << v+1 << " " << v+3 << " " << v+4 << "\n";
    // 顶面
    file << "f " << v+5 << " " << v+7 << " " << v+6 << "\n";
    file << "f " << v+5 << " " << v+8 << " " << v+7 << "\n";
    // 前面
    file << "f " << v+1 << " " << v+5 << " " << v+6 << "\n";
    file << "f " << v+1 << " " << v+6 << " " << v+2 << "\n";
    // 后面
    file << "f " << v+4 << " " << v+3 << " " << v+7 << "\n";
    file << "f " << v+4 << " " << v+7 << " " << v+8 << "\n";
    // 左面
    file << "f " << v+1 << " " << v+4 << " " << v+8 << "\n";
    file << "f " << v+1 << " " << v+8 << " " << v+5 << "\n";
    // 右面
    file << "f " << v+2 << " " << v+6 << " " << v+7 << "\n";
    file << "f " << v+2 << " " << v+7 << " " << v+3 << "\n";

    vertex_offset += 8;
}

void DebugExporter::exportPathToOBJ(
    const std::vector<std::shared_ptr<BusbarSegment>>& segments,
    const std::string& filename) {

    // 收集所有体素并去重
    std::set<std::tuple<int64_t, int64_t, int64_t>> unique_voxels;

    for (const auto& seg : segments) {
        auto voxels = seg->getOccupiedVoxels();
        for (const auto& voxel_info : voxels) {
            unique_voxels.insert({
                voxel_info.point.x(),
                voxel_info.point.y(),
                voxel_info.point.z()
            });
        }
    }

    std::ofstream file(filename);
    file << "# Busbar Path Visualization\n";
    file << "# Total voxels: " << unique_voxels.size() << "\n";
    file << "# Segments: " << segments.size() << "\n\n";

    int vertex_offset = 1;
    for (const auto& [x, y, z] : unique_voxels) {
        writeCube(file, x, y, z, vertex_offset);
    }

    file.close();
    std::cout << "Path exported to " << filename << " ("
              << unique_voxels.size() << " voxels)" << std::endl;
}

void DebugExporter::exportPathToOBJ_alternating(
    const std::vector<std::shared_ptr<BusbarSegment>>& segments,
    const std::string& filename) {

    if (segments.empty()) return;

    // 生成MTL材质文件（多种颜色交替）
    std::string mtl_filename = filename.substr(0, filename.find_last_of('.')) + ".mtl";
    std::ofstream mtl_file(mtl_filename);
    mtl_file << "# Material file for alternating segment colors\n\n";
    mtl_file << "newmtl seg_color_0\n";
    mtl_file << "Kd 0.9 0.2 0.2\n\n";  // 红色
    mtl_file << "newmtl seg_color_1\n";
    mtl_file << "Kd 0.2 0.2 0.9\n\n";  // 蓝色
    mtl_file << "newmtl seg_color_2\n";
    mtl_file << "Kd 0.2 0.9 0.2\n\n";  // 绿色
    mtl_file << "newmtl seg_color_3\n";
    mtl_file << "Kd 0.9 0.9 0.2\n\n";  // 黄色
    mtl_file.close();

    // 生成OBJ文件
    std::ofstream file(filename);
    file << "# Busbar Path Visualization (alternating colors per segment)\n";
    file << "# Total segments: " << segments.size() << "\n";
    file << "mtllib " << mtl_filename.substr(mtl_filename.find_last_of("/\\") + 1) << "\n\n";

    int vertex_offset = 1;
    int total_voxels = 0;

    for (size_t seg_idx = 0; seg_idx < segments.size(); ++seg_idx) {
        int color_idx = static_cast<int>(seg_idx % 4);
        file << "usemtl seg_color_" << color_idx << "\n";
        file << "g segment_" << seg_idx << "\n";

        auto voxels = segments[seg_idx]->getOccupiedVoxels();
        for (const auto& voxel_info : voxels) {
            writeCube(file, voxel_info.point.x(), voxel_info.point.y(),
                      voxel_info.point.z(), vertex_offset);
            total_voxels++;
        }
        file << "\n";
    }

    file.close();
    std::cout << "Path exported (alternating colors) to " << filename << " ("
              << segments.size() << " segments, " << total_voxels << " voxels)" << std::endl;
}

void DebugExporter::exportVoxelsToOBJ(
    const std::vector<Point>& voxels,
    const std::string& filename,
    float voxel_size) {

    std::ofstream file(filename);
    file << "# Voxel Visualization\n";
    file << "# Total voxels: " << voxels.size() << "\n\n";

    int vertex_offset = 1;
    for (const auto& voxel : voxels) {
        writeCube(file, voxel.x(), voxel.y(), voxel.z(), vertex_offset, voxel_size);
    }

    file.close();
}

void DebugExporter::exportMultipleVoxelGroupsToOBJ(
    const std::vector<std::pair<std::string, std::vector<Point>>>& groups,
    const std::string& filename) {

    std::ofstream file(filename);
    file << "# Multi-group Voxel Visualization\n\n";

    int vertex_offset = 1;

    for (const auto& [group_name, voxels] : groups) {
        file << "# Group: " << group_name << " (" << voxels.size() << " voxels)\n";
        file << "g " << group_name << "\n";

        for (const auto& voxel : voxels) {
            writeCube(file, voxel.x(), voxel.y(), voxel.z(), vertex_offset);
        }
        file << "\n";
    }

    file.close();
}

void DebugExporter::exportObstaclesToOBJ(
    const std::vector<bool>& obstacles,
    uint64_t xsize, uint64_t ysize, uint64_t zsize,
    const std::string& filename,
    int64_t x_min, int64_t x_max,
    int64_t y_min, int64_t y_max,
    int64_t z_min, int64_t z_max) {

    // 默认值处理
    if (x_min < 0) x_min = 0;
    if (y_min < 0) y_min = 0;
    if (z_min < 0) z_min = 0;
    if (x_max < 0 || x_max > static_cast<int64_t>(xsize)) x_max = xsize;
    if (y_max < 0 || y_max > static_cast<int64_t>(ysize)) y_max = ysize;
    if (z_max < 0 || z_max > static_cast<int64_t>(zsize)) z_max = zsize;

    std::ofstream file(filename);
    file << "# Obstacle Map Visualization\n";
    file << "# Range: [" << x_min << "-" << x_max << "] x ["
         << y_min << "-" << y_max << "] x [" << z_min << "-" << z_max << "]\n\n";

    int vertex_offset = 1;
    int count = 0;

    for (int64_t z = z_min; z < z_max; ++z) {
        for (int64_t y = y_min; y < y_max; ++y) {
            for (int64_t x = x_min; x < x_max; ++x) {
                size_t idx = x + y * xsize + z * xsize * ysize;
                if (obstacles[idx]) {
                    writeCube(file, x, y, z, vertex_offset);
                    count++;
                }
            }
        }
    }

    file.close();
    std::cout << "Obstacles exported to " << filename << " ("
              << count << " voxels)" << std::endl;
}

void DebugExporter::exportObstaclesWithCollisionToOBJ(
    const std::vector<bool>& obstacles,
    const std::vector<bool>& collision_voxels,
    uint64_t xsize, uint64_t ysize, uint64_t zsize,
    const std::string& filename,
    int64_t x_min, int64_t x_max,
    int64_t y_min, int64_t y_max,
    int64_t z_min, int64_t z_max) {

    // 默认值处理
    if (x_min < 0) x_min = 0;
    if (y_min < 0) y_min = 0;
    if (z_min < 0) z_min = 0;
    if (x_max < 0 || x_max > static_cast<int64_t>(xsize)) x_max = xsize;
    if (y_max < 0 || y_max > static_cast<int64_t>(ysize)) y_max = ysize;
    if (z_max < 0 || z_max > static_cast<int64_t>(zsize)) z_max = zsize;

    // 生成MTL材质文件
    std::string mtl_filename = filename.substr(0, filename.find_last_of('.')) + ".mtl";
    std::ofstream mtl_file(mtl_filename);
    mtl_file << "# Material file for obstacles visualization\n\n";
    mtl_file << "newmtl obstacle_red\n";
    mtl_file << "Kd 0.8 0.2 0.2\n\n";  // 红色 - 实体障碍物
    mtl_file << "newmtl collision_blue\n";
    mtl_file << "Kd 0.2 0.2 0.8\n\n";  // 蓝色 - 间隙碰撞体素
    mtl_file.close();

    // 生成OBJ文件
    std::ofstream file(filename);
    file << "# Obstacle Map Visualization (with collision voxels)\n";
    file << "# Red = obstacles (flag=0), Blue = collision voxels (flag=1)\n";
    file << "# Range: [" << x_min << "-" << x_max << "] x ["
         << y_min << "-" << y_max << "] x [" << z_min << "-" << z_max << "]\n";
    file << "mtllib " << mtl_filename.substr(mtl_filename.find_last_of("/\\") + 1) << "\n\n";

    int vertex_offset = 1;
    int obstacle_count = 0;
    int collision_count = 0;

    // 先输出实体障碍物（红色）
    file << "usemtl obstacle_red\n";
    file << "g obstacles\n";
    for (int64_t z = z_min; z < z_max; ++z) {
        for (int64_t y = y_min; y < y_max; ++y) {
            for (int64_t x = x_min; x < x_max; ++x) {
                size_t idx = x + y * xsize + z * xsize * ysize;
                if (obstacles[idx]) {
                    writeCube(file, x, y, z, vertex_offset);
                    obstacle_count++;
                }
            }
        }
    }

    // 再输出间隙碰撞体素（蓝色）
    file << "\nusemtl collision_blue\n";
    file << "g collision_voxels\n";
    for (int64_t z = z_min; z < z_max; ++z) {
        for (int64_t y = y_min; y < y_max; ++y) {
            for (int64_t x = x_min; x < x_max; ++x) {
                size_t idx = x + y * xsize + z * xsize * ysize;
                if (collision_voxels[idx]) {
                    writeCube(file, x, y, z, vertex_offset);
                    collision_count++;
                }
            }
        }
    }

    file.close();
    std::cout << "Obstacles exported to " << filename << " (obstacles: "
              << obstacle_count << ", collision: " << collision_count << ")" << std::endl;
}