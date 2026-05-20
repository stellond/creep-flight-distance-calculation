// // test_busbar_api.cpp
// #include "busbar_planner_api.hpp"
// #include <iostream>
// #include <fstream>
// #include <string>
// #include <cstdlib>

// int main(int argc, char const* argv[]) {
//     // ========== 1. 参数检查 ==========
//     if (argc < 8) {
//         std::cout << "Usage: test_busbar_api mapfile x0 y0 z0 x1 y1 z1" << std::endl;
//         std::cout << "Example: test_busbar_api ../data/voxel_pos1126.txt 967 201 72 967 120 98" << std::endl;
//         return 1;
//     }

//     std::cout << "=== Test Busbar API (DLL/Static Library) ===" << std::endl;

//     // ========== 2. 读取地图文件 ==========
//     std::ifstream infile(argv[1]);
//     if (!infile.is_open()) {
//         std::cerr << "Failed to open map file: " << argv[1] << std::endl;
//         return 1;
//     }

//     std::cout << "Map file: " << argv[1] << std::endl;

//     std::string header;
//     uint64_t x, y, z, xsize, ysize, zsize;

//     infile >> header >> xsize >> ysize >> zsize;
//     std::cout << "Grid size: " << xsize << " x " << ysize << " x " << zsize << std::endl;

//     // 创建体素类型数组（预处理表格式）
//     size_t grid_size = xsize * ysize * zsize;
//     uint16_t* voxel_types = new uint16_t[grid_size];

//     // 初始化为 0（可通行）
//     for (size_t i = 0; i < grid_size; ++i) {
//         voxel_types[i] = 0;
//     }

//     // 读取障碍物，高4位设为1表示实体
//     size_t obstacle_count = 0;
//     while (infile >> x >> y >> z) {
//         voxel_types[x + y * xsize + z * xsize * ysize] = 0x10;  // 高4位=1
//         obstacle_count++;
//     }
//     infile.close();

//     std::cout << "Loaded " << obstacle_count << " obstacle voxels" << std::endl;

//     // ========== 3. 解析起点和终点 ==========
//     int start_x = atoi(argv[2]);
//     int start_y = atoi(argv[3]);
//     int start_z = atoi(argv[4]);
//     int end_x = atoi(argv[5]);
//     int end_y = atoi(argv[6]);
//     int end_z = atoi(argv[7]);

//     std::cout << "Start: [" << start_x << ", " << start_y << ", " << start_z << "]" << std::endl;
//     std::cout << "End:   [" << end_x << ", " << end_y << ", " << end_z << "]" << std::endl;

//     // ========== 4. 配置参数 ==========
//     bool available_types[7] = {
//         true,  // BEGIN
//         true,  // STRAIGHT
//         true,  // FLAT_BEND
//         true,  // VERTICAL_BEND  
//         true,  // TWIST
//         true,  // BEND_45
//         true   // END
//     };

//     float width = 16.0f;
//     float thickness = 2.0f;
//     float min_begin_length = 5.0f;
//     float clearance = 0.0f;
//     float flat_bend_f = 1.0f;
//     float vertical_bend_v = 1.0f;
//     float twist_t = 1.0f;
//     float bend_b = 1.0f;
//     float heuristic_weight = 2.0f;

//     std::cout << "\nBusbar config: W=" << width
//         << ", H=" << thickness
//         << ", C=" << clearance << std::endl;

//     // ========== 5. 准备输出数组 ==========
//     const int MAX_SEGMENTS = 1000;
//     float total_cost;
//     int segment_count;
//     int* segment_types = new int[MAX_SEGMENTS];
//     int* start_pos_x = new int[MAX_SEGMENTS];
//     int* start_pos_y = new int[MAX_SEGMENTS];
//     int* start_pos_z = new int[MAX_SEGMENTS];
//     float* start_normal_x = new float[MAX_SEGMENTS];
//     float* start_normal_y = new float[MAX_SEGMENTS];
//     float* start_normal_z = new float[MAX_SEGMENTS];
//     int* end_pos_x = new int[MAX_SEGMENTS];
//     int* end_pos_y = new int[MAX_SEGMENTS];
//     int* end_pos_z = new int[MAX_SEGMENTS];
//     float* end_normal_x = new float[MAX_SEGMENTS];
//     float* end_normal_y = new float[MAX_SEGMENTS];
//     float* end_normal_z = new float[MAX_SEGMENTS];
//     float* bend_angles = new float[MAX_SEGMENTS];

//     // ========== 6. 调用 API ==========
//     std::cout << "\n=== Calling planBusbarPath API ===" << std::endl;

//     // 默认法向 (0, 0, 1)
//     float input_start_nx = 0.0f, input_start_ny = 0.0f, input_start_nz = 1.0f;
//     float input_end_nx = 0.0f, input_end_ny = 0.0f, input_end_nz = 1.0f;

//     // 默认切向 (0, 0, 0) 表示不指定
//     float input_start_tx = 0.0f, input_start_ty = 0.0f, input_start_tz = 0.0f;
//     float input_end_tx = 0.0f, input_end_ty = 0.0f, input_end_tz = 0.0f;

//     // 必经区域（默认不启用）
//     int mandatory_min_x = 0, mandatory_min_y = 0, mandatory_min_z = 0;
//     int mandatory_max_x = 0, mandatory_max_y = 0, mandatory_max_z = 0;
//     bool mandatory_enabled = false;

//     bool success = planBusbarPath(
//         start_x, start_y, start_z,
//         input_start_nx, input_start_ny, input_start_nz,
//         input_start_tx, input_start_ty, input_start_tz,
//         end_x, end_y, end_z,
//         input_end_nx, input_end_ny, input_end_nz,
//         input_end_tx, input_end_ty, input_end_tz,
//         mandatory_min_x, mandatory_min_y, mandatory_min_z,
//         mandatory_max_x, mandatory_max_y, mandatory_max_z,
//         mandatory_enabled,
//         static_cast<int>(xsize),
//         static_cast<int>(ysize),
//         static_cast<int>(zsize),
//         voxel_types,
//         available_types,
//         width, thickness, min_begin_length, clearance,
//         flat_bend_f, vertical_bend_v, twist_t, bend_b,
//         heuristic_weight,
//         "test_busbar_api.log",
//         &total_cost,
//         &segment_count,
//         segment_types,
//         start_pos_x, start_pos_y, start_pos_z,
//         start_normal_x, start_normal_y, start_normal_z,
//         end_pos_x, end_pos_y, end_pos_z,
//         end_normal_x, end_normal_y, end_normal_z,
//         bend_angles
//     );

//     // ========== 7. 输出结果 ==========
//     std::cout << "\n=== Planning Result ===" << std::endl;
//     std::cout << "Success: " << (success ? "YES" : "NO") << std::endl;
//     std::cout << "Total cost: " << total_cost << std::endl;
//     std::cout << "Segment count: " << segment_count << std::endl;

//     if (success && segment_count > 0) {
//         std::cout << "\nSegment sequence:" << std::endl;
//         for (int i = 0; i < segment_count; ++i) {
//             std::cout << "  " << i << ": ";

//             // 类型名称
//             switch (segment_types[i]) {
//             case 0: std::cout << "BEGIN"; break;
//             case 1: std::cout << "STRAIGHT"; break;
//             case 2: std::cout << "FLAT_BEND"; break;
//             case 3: std::cout << "VERTICAL_BEND"; break;
//             case 4: std::cout << "TWIST"; break;
//             case 5: std::cout << "BEND_45"; break;
//             case 6: std::cout << "END"; break;
//             default: std::cout << "UNKNOWN(" << segment_types[i] << ")";
//             }

//             // 位置信息
//             std::cout << " | Start:[" << start_pos_x[i] << "," << start_pos_y[i] << "," << start_pos_z[i] << "]";
//             std::cout << " -> End:[" << end_pos_x[i] << "," << end_pos_y[i] << "," << end_pos_z[i] << "]";

//             // 角度（如果是弯段）
//             if (bend_angles[i] != 0.0f) {
//                 std::cout << " | Angle=" << (bend_angles[i] * 180.0f / 3.14159f) << "°";
//             }

//             std::cout << std::endl;
//         }
//     }
//     else {
//         std::cerr << "Planning failed or returned no segments!" << std::endl;
//     }

//     // ========== 9. 释放内存 ==========
//     delete[] voxel_types;
//     delete[] segment_types;
//     delete[] start_pos_x;
//     delete[] start_pos_y;
//     delete[] start_pos_z;
//     delete[] start_normal_x;
//     delete[] start_normal_y;
//     delete[] start_normal_z;
//     delete[] end_pos_x;
//     delete[] end_pos_y;
//     delete[] end_pos_z;
//     delete[] end_normal_x;
//     delete[] end_normal_y;
//     delete[] end_normal_z;
//     delete[] bend_angles;

//     return success ? 0 : 1;
// }