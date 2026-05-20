/**
 * Obstacle Visualizer
 * 根据起点和终点的包围盒导出障碍物和防护间隙为OBJ文件
 * 第三种颜色显示平台外扩的间隙区域（被允许通行的collision_voxel）
 *
 * Usage:
 *   visualize_obstacles <map_file> <start_x> <start_y> <start_z> <goal_x> <goal_y> <goal_z> [options]
 *
 * Example:
 *   visualize_obstacles data/voxel_pos_ijk0201.txt 271 994 46 208 871 47 --range 20 --clearance 6 --thickness 5
 */

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <unordered_set>
#include <queue>
#include <map>
#include <cmath>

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
    file << "f " << v+1 << " " << v+2 << " " << v+3 << "\n";
    file << "f " << v+1 << " " << v+3 << " " << v+4 << "\n";
    file << "f " << v+5 << " " << v+7 << " " << v+6 << "\n";
    file << "f " << v+5 << " " << v+8 << " " << v+7 << "\n";
    file << "f " << v+1 << " " << v+5 << " " << v+6 << "\n";
    file << "f " << v+1 << " " << v+6 << " " << v+2 << "\n";
    file << "f " << v+4 << " " << v+3 << " " << v+7 << "\n";
    file << "f " << v+4 << " " << v+7 << " " << v+8 << "\n";
    file << "f " << v+1 << " " << v+4 << " " << v+8 << "\n";
    file << "f " << v+1 << " " << v+8 << " " << v+5 << "\n";
    file << "f " << v+2 << " " << v+6 << " " << v+7 << "\n";
    file << "f " << v+2 << " " << v+7 << " " << v+3 << "\n";

    vertex_offset += 8;
}

void printUsage(const char* prog) {
    std::cout << "Usage: " << prog << " <map_file> <start_x> <start_y> <start_z> <goal_x> <goal_y> <goal_z> [options]\n";
    std::cout << "\nOptions:\n";
    std::cout << "  --range <margin>      Bounding box margin (default: 5)\n";
    std::cout << "  --output <file>       Output OBJ file (default: same as input with .obj)\n";
    std::cout << "  --no-collision        Don't export collision voxels\n";
    std::cout << "  --clearance <value>   Clearance distance (default: 6)\n";
    std::cout << "  --thickness <value>   Busbar thickness (default: 5)\n";
    std::cout << "  --expand <value>      Platform expand radius (default: same as clearance)\n";
    std::cout << "\nExample:\n";
    std::cout << "  " << prog << " data/voxel_pos_ijk0201.txt 271 994 46 208 871 47 --range 20 --expand 15\n";
}

// 计算平台外扩集合
// 返回外扩后的体素索引集合（用 x + y*100000 + z*10000000000 编码）
static std::unordered_set<int64_t> computePlatformExpanded(
    const std::vector<bool>& obstacles,
    int64_t xsize, int64_t ysize, int64_t zsize,
    int pos_x, int pos_y, int pos_z,
    int normal_axis, int normal_sign,
    int thickness, int clearance)
{
    std::unordered_set<int64_t> expanded;

    // 辅助函数
    auto inBounds = [&](int64_t x, int64_t y, int64_t z) {
        return x >= 0 && x < xsize && y >= 0 && y < ysize && z >= 0 && z < zsize;
    };
    auto getIdx = [&](int64_t x, int64_t y, int64_t z) -> size_t {
        return static_cast<size_t>(x + y * xsize + z * xsize * ysize);
    };
    auto isObs = [&](int64_t x, int64_t y, int64_t z) -> bool {
        if (!inBounds(x, y, z)) return false;
        return obstacles[getIdx(x, y, z)];
    };

    // 计算 vertical_offset 和 platform_point
    float vertical_offset = (thickness % 2 == 1) ? (thickness - 1) / 2.0f : (thickness / 2.0f) - 1.0f;
    int64_t pp[3] = { pos_x, pos_y, pos_z };
    pp[normal_axis] -= static_cast<int64_t>(normal_sign * vertical_offset);

    // 确定展开轴（垂直于normal的两个轴）
    int expand_axes[2];
    int ea_idx = 0;
    for (int a = 0; a < 3; a++) {
        if (a != normal_axis) expand_axes[ea_idx++] = a;
    }

    // Step 1: 探测平台表面高度
    const int initial_radius = 5;
    int probe_offset = initial_radius + 1;
    int max_probe_depth = thickness + 3;

    std::map<int64_t, int> level_votes;
    // 4个方向探测
    int probe_dirs[][2] = {
        {expand_axes[0], 1}, {expand_axes[0], -1},
        {expand_axes[1], 1}, {expand_axes[1], -1}
    };

    for (auto& pd : probe_dirs) {
        int64_t probe[3] = { pp[0], pp[1], pp[2] };
        probe[pd[0]] += pd[1] * probe_offset;

        if (!inBounds(probe[0], probe[1], probe[2])) continue;

        for (int depth = 0; depth <= max_probe_depth; depth++) {
            int64_t test[3] = { probe[0], probe[1], probe[2] };
            test[normal_axis] -= normal_sign * depth;
            if (!inBounds(test[0], test[1], test[2])) break;

            if (isObs(test[0], test[1], test[2])) {
                int64_t above[3] = { test[0], test[1], test[2] };
                above[normal_axis] += normal_sign;
                if (inBounds(above[0], above[1], above[2]) && !isObs(above[0], above[1], above[2])) {
                    level_votes[test[normal_axis]]++;
                }
                break;
            }
        }
    }

    int64_t detected_level = pp[normal_axis];
    int max_votes = 0;
    for (const auto& [level, count] : level_votes) {
        if (count > max_votes) {
            max_votes = count;
            detected_level = level;
        }
    }

    pp[normal_axis] = detected_level;
    std::cout << "  Platform level=" << detected_level << " (votes=" << max_votes << "/4)\n";

    // Step 2: BFS 找平台体素
    std::unordered_set<int64_t> platform_voxels;
    auto encodeVoxel = [](int64_t x, int64_t y, int64_t z) -> int64_t {
        return x + y * 100000LL + z * 10000000000LL;
    };

    // 初始种子：initial_radius 范围内
    std::queue<int64_t> bfs_queue;
    for (int d0 = -initial_radius; d0 <= initial_radius; d0++) {
        for (int d1 = -initial_radius; d1 <= initial_radius; d1++) {
            int64_t v[3] = { pp[0], pp[1], pp[2] };
            v[expand_axes[0]] += d0;
            v[expand_axes[1]] += d1;
            if (!inBounds(v[0], v[1], v[2])) continue;
            int64_t enc = encodeVoxel(v[0], v[1], v[2]);
            if (platform_voxels.count(enc)) continue;
            platform_voxels.insert(enc);
            bfs_queue.push(enc);
        }
    }

    // BFS 扩展（只沿 expand_axes 方向，只接受障碍+上方空闲的体素）
    while (!bfs_queue.empty()) {
        int64_t cur = bfs_queue.front();
        bfs_queue.pop();
        int64_t cz = cur / 10000000000LL;
        int64_t rem = cur % 10000000000LL;
        int64_t cy = rem / 100000LL;
        int64_t cx = rem % 100000LL;

        int dx[] = {1, -1, 0, 0, 0, 0};
        int dy[] = {0, 0, 1, -1, 0, 0};
        int dz[] = {0, 0, 0, 0, 1, -1};

        for (int d = 0; d < 6; d++) {
            int64_t nx = cx + dx[d];
            int64_t ny = cy + dy[d];
            int64_t nz = cz + dz[d];
            if (!inBounds(nx, ny, nz)) continue;

            int64_t nenc = encodeVoxel(nx, ny, nz);
            if (platform_voxels.count(nenc)) continue;

            // 检查该体素是否是平台表面：障碍 + 上方空闲
            if (!isObs(nx, ny, nz)) continue;
            int64_t above[3] = { nx, ny, nz };
            above[normal_axis] += normal_sign;
            if (!inBounds(above[0], above[1], above[2]) || isObs(above[0], above[1], above[2])) continue;

            platform_voxels.insert(nenc);
            bfs_queue.push(nenc);
        }
    }

    std::cout << "  Platform voxels: " << platform_voxels.size() << "\n";

    // Step 3: 外扩 clearance 范围
    int expand_range = clearance;
    for (int64_t enc : platform_voxels) {
        int64_t pz = enc / 10000000000LL;
        int64_t rem2 = enc % 10000000000LL;
        int64_t py = rem2 / 100000LL;
        int64_t px = rem2 % 100000LL;

        for (int ddz = -expand_range; ddz <= expand_range; ddz++) {
            for (int ddy = -expand_range; ddy <= expand_range; ddy++) {
                for (int ddx = -expand_range; ddx <= expand_range; ddx++) {
                    if (ddx*ddx + ddy*ddy + ddz*ddz <= expand_range * expand_range) {
                        expanded.insert(encodeVoxel(px + ddx, py + ddy, pz + ddz));
                    }
                }
            }
        }
    }

    std::cout << "  Expanded set: " << expanded.size() << " voxels\n";
    return expanded;
}

// int main(int argc, char* argv[]) {
//     if (argc < 8) {
//         printUsage(argv[0]);
//         return 1;
//     }

//     // 解析参数
//     std::string map_file = argv[1];
//     int start_x = std::atoi(argv[2]);
//     int start_y = std::atoi(argv[3]);
//     int start_z = std::atoi(argv[4]);
//     int goal_x = std::atoi(argv[5]);
//     int goal_y = std::atoi(argv[6]);
//     int goal_z = std::atoi(argv[7]);

//     int range = 5;
//     std::string output_file = "";
//     bool export_collision = true;
//     int clearance = 6;
//     int thickness = 5;
//     int expand = -1;  // -1 表示跟随 clearance

//     for (int i = 8; i < argc; ++i) {
//         if (strcmp(argv[i], "--range") == 0 && i + 1 < argc) {
//             range = std::atoi(argv[++i]);
//         } else if (strcmp(argv[i], "--output") == 0 && i + 1 < argc) {
//             output_file = argv[++i];
//         } else if (strcmp(argv[i], "--no-collision") == 0) {
//             export_collision = false;
//         } else if (strcmp(argv[i], "--clearance") == 0 && i + 1 < argc) {
//             clearance = std::atoi(argv[++i]);
//         } else if (strcmp(argv[i], "--thickness") == 0 && i + 1 < argc) {
//             thickness = std::atoi(argv[++i]);
//         } else if (strcmp(argv[i], "--expand") == 0 && i + 1 < argc) {
//             expand = std::atoi(argv[++i]);
//         }
//     }

//     if (expand < 0) expand = clearance;

//     // 默认输出到输入文件同目录
//     if (output_file.empty()) {
//         size_t last_dot = map_file.find_last_of('.');
//         if (last_dot != std::string::npos) {
//             output_file = map_file.substr(0, last_dot) + ".obj";
//         } else {
//             output_file = map_file + ".obj";
//         }
//     }

//     // 计算包围盒
//     int64_t x_min = std::min(start_x, goal_x) - range;
//     int64_t x_max = std::max(start_x, goal_x) + range;
//     int64_t y_min = std::min(start_y, goal_y) - range;
//     int64_t y_max = std::max(start_y, goal_y) + range;
//     int64_t z_min = std::min(start_z, goal_z) - range;
//     int64_t z_max = std::max(start_z, goal_z) + range;

//     std::cout << "=== Obstacle Visualizer ===\n";
//     std::cout << "Map file: " << map_file << "\n";
//     std::cout << "Start: (" << start_x << ", " << start_y << ", " << start_z << ")\n";
//     std::cout << "Goal: (" << goal_x << ", " << goal_y << ", " << goal_z << ")\n";
//     std::cout << "Range: " << range << ", Clearance: " << clearance << ", Thickness: " << thickness << ", Expand: " << expand << "\n";
//     std::cout << "Bounding box: [" << x_min << "-" << x_max << "] x ["
//               << y_min << "-" << y_max << "] x [" << z_min << "-" << z_max << "]\n";

//     // 读取地图文件
//     std::ifstream infile(map_file);
//     if (!infile.is_open()) {
//         std::cerr << "Error: Cannot open map file: " << map_file << "\n";
//         return 1;
//     }

//     std::string line;
//     std::getline(infile, line);
//     std::istringstream header_iss(line);
//     std::string header_type;
//     int64_t xsize, ysize, zsize;
//     header_iss >> header_type >> xsize >> ysize >> zsize;

//     if (header_type != "map") {
//         std::cerr << "Error: Invalid map file format (expected 'map' header)\n";
//         return 1;
//     }

//     std::cout << "Map size: " << xsize << " x " << ysize << " x " << zsize << "\n";

//     // 加载完整地图（用于平台计算）
//     std::vector<bool> obstacles_full(xsize * ysize * zsize, false);
//     std::vector<bool> collisions_full(xsize * ysize * zsize, false);

//     std::cout << "Loading full map..." << std::flush;
//     int total_lines = 0;
//     while (std::getline(infile, line)) {
//         total_lines++;
//         if (total_lines % 1000000 == 0) {
//             std::cout << "\rLoading full map... " << total_lines / 1000 << "k" << std::flush;
//         }
//         std::istringstream iss(line);
//         int x, y, z, type;
//         if (!(iss >> x >> y >> z >> type)) continue;
//         size_t idx = x + y * xsize + z * xsize * ysize;
//         if (idx >= obstacles_full.size()) continue;
//         if (type == 0) obstacles_full[idx] = true;
//         else if (type == 1) collisions_full[idx] = true;
//     }
//     infile.close();
//     std::cout << "\rLoading full map... done (" << total_lines << " lines)\n";

//     // 调整边界
//     x_min = std::max(x_min, (int64_t)0);
//     y_min = std::max(y_min, (int64_t)0);
//     z_min = std::max(z_min, (int64_t)0);
//     x_max = std::min(x_max, xsize);
//     y_max = std::min(y_max, ysize);
//     z_max = std::min(z_max, zsize);

//     // 计算平台外扩集合（法向默认 (0,0,1)）
//     int normal_axis = 2, normal_sign = 1;
//     std::cout << "\nComputing start platform...\n";
//     auto start_expanded = computePlatformExpanded(
//         obstacles_full, xsize, ysize, zsize,
//         start_x, start_y, start_z, normal_axis, normal_sign, thickness, expand);

//     std::cout << "Computing goal platform...\n";
//     auto goal_expanded = computePlatformExpanded(
//         obstacles_full, xsize, ysize, zsize,
//         goal_x, goal_y, goal_z, normal_axis, normal_sign, thickness, expand);

//     // 合并两个平台外扩集合
//     std::unordered_set<int64_t> all_platform_expanded = start_expanded;
//     all_platform_expanded.insert(goal_expanded.begin(), goal_expanded.end());
//     std::cout << "Combined platform expanded: " << all_platform_expanded.size() << " voxels\n\n";

//     auto encodeVoxel = [](int64_t x, int64_t y, int64_t z) -> int64_t {
//         return x + y * 100000LL + z * 10000000000LL;
//     };

//     // 收集包围盒内的体素，分类
//     std::vector<std::tuple<int, int, int>> obs_list;
//     std::vector<std::tuple<int, int, int>> col_platform_list;   // 平台间隙区域内的 collision_voxel
//     std::vector<std::tuple<int, int, int>> col_outside_list;    // 平台间隙区域外的 collision_voxel

//     for (int64_t z = z_min; z < z_max; z++) {
//         for (int64_t y = y_min; y < y_max; y++) {
//             for (int64_t x = x_min; x < x_max; x++) {
//                 size_t idx = x + y * xsize + z * xsize * ysize;
//                 if (obstacles_full[idx]) {
//                     obs_list.emplace_back(x, y, z);
//                 } else if (export_collision && collisions_full[idx]) {
//                     int64_t enc = encodeVoxel(x, y, z);
//                     if (all_platform_expanded.count(enc)) {
//                         col_platform_list.emplace_back(x, y, z);
//                     } else {
//                         col_outside_list.emplace_back(x, y, z);
//                     }
//                 }
//             }
//         }
//     }

//     std::cout << "In bounding box: obstacles=" << obs_list.size()
//               << ", collision(platform)=" << col_platform_list.size()
//               << ", collision(outside)=" << col_outside_list.size() << "\n";

//     // 生成MTL材质文件
//     std::string mtl_filename = output_file.substr(0, output_file.find_last_of('.')) + ".mtl";
//     std::ofstream mtl_file(mtl_filename);
//     mtl_file << "# Material file for obstacles visualization\n\n";
//     mtl_file << "newmtl obstacle_red\n";
//     mtl_file << "Kd 0.8 0.2 0.2\n\n";
//     mtl_file << "newmtl collision_blue\n";
//     mtl_file << "Kd 0.2 0.4 0.8\n";
//     mtl_file << "d 0.5\n\n";
//     mtl_file << "newmtl platform_clearance_cyan\n";
//     mtl_file << "Kd 0.2 0.8 0.8\n";
//     mtl_file << "d 0.3\n\n";
//     mtl_file << "newmtl start_green\n";
//     mtl_file << "Kd 0.2 0.8 0.2\n\n";
//     mtl_file << "newmtl goal_yellow\n";
//     mtl_file << "Kd 0.8 0.8 0.2\n\n";
//     mtl_file.close();

//     // 生成OBJ文件
//     std::ofstream file(output_file);
//     file << "# Obstacle Map Visualization\n";
//     file << "# Red = obstacles, Blue = collision(outside platform), Cyan = collision(in platform clearance)\n";
//     file << "# Green = start, Yellow = goal\n";
//     file << "# Range: [" << x_min << "-" << x_max << "] x ["
//          << y_min << "-" << y_max << "] x [" << z_min << "-" << z_max << "]\n";
//     file << "mtllib " << mtl_filename.substr(mtl_filename.find_last_of("/\\") + 1) << "\n\n";

//     int vertex_offset = 1;

//     // 起点标记（绿色）
//     file << "usemtl start_green\n";
//     file << "g start_marker\n";
//     writeCube(file, start_x - 1, start_y - 1, start_z - 1, vertex_offset, 3.0f);

//     // 终点标记（黄色）
//     file << "\nusemtl goal_yellow\n";
//     file << "g goal_marker\n";
//     writeCube(file, goal_x - 1, goal_y - 1, goal_z - 1, vertex_offset, 3.0f);

//     // 实体障碍物（红色）
//     std::cout << "Writing obstacles..." << std::flush;
//     file << "\nusemtl obstacle_red\n";
//     file << "g obstacles\n";
//     for (const auto& [x, y, z] : obs_list) {
//         writeCube(file, x, y, z, vertex_offset);
//     }

//     // 平台间隙区域内的 collision_voxel（青色）
//     if (!col_platform_list.empty()) {
//         std::cout << "\rWriting platform clearance voxels..." << std::flush;
//         file << "\nusemtl platform_clearance_cyan\n";
//         file << "g collision_platform\n";
//         for (const auto& [x, y, z] : col_platform_list) {
//             writeCube(file, x, y, z, vertex_offset);
//         }
//     }

//     // 平台间隙区域外的 collision_voxel（蓝色）
//     if (!col_outside_list.empty()) {
//         std::cout << "\rWriting outside collision voxels..." << std::flush;
//         file << "\nusemtl collision_blue\n";
//         file << "g collision_outside\n";
//         for (const auto& [x, y, z] : col_outside_list) {
//             writeCube(file, x, y, z, vertex_offset);
//         }
//     }

//     file.close();

//     std::cout << "\rExported to " << output_file << "\n";
//     std::cout << "  Obstacles: " << obs_list.size() << " (red)\n";
//     std::cout << "  Collision(platform): " << col_platform_list.size() << " (cyan)\n";
//     std::cout << "  Collision(outside): " << col_outside_list.size() << " (blue)\n";
//     std::cout << "Material file: " << mtl_filename << "\n";

//     return 0;
// }
