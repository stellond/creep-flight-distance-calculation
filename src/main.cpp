#include "busbar_planner.hpp"
#include "voxel_distance_calculator.hpp"
#include "debug_logger.hpp"
#include "debug_export.hpp"
#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <string>
#include <chrono>

// +++ 新增：C API 头（你项目里已有 voxel_distance_api.cpp，所以通常也会有对应头）
#include "voxel_distance_api.hpp"

// ...existing code...

// === 新增：调用 CalculateFlightDistance 并输出路径信息 ===
static void ExportWorldPathToObj(const std::string& path, const float* coords, int count)
{
    std::ofstream ofs(path, std::ios::out);
    if (!ofs.is_open()) {
        std::cerr << "Failed to open obj: " << path << "\n";
        return;
    }

    for (int i = 0; i < count; ++i) {
        const float x = coords[i * 3 + 0];
        const float y = coords[i * 3 + 1];
        const float z = coords[i * 3 + 2];
        ofs << "v " << x << " " << y << " " << z << "\n";
    }

    ofs << "l";
    for (int i = 0; i < count; ++i) {
        ofs << " " << (i + 1);
    }
    ofs << "\n";
}

static void runFlightViaApi(int argc, char const* argv[])
{
    // 用法（尽量少参数，先跑通）：
    // program flight_api xsize ysize zsize offset_x offset_y offset_z voxel_size [threshold]
    if (argc < 8) {
        std::cout << "Usage: program flight_api xsize ysize zsize offset_x offset_y offset_z voxel_size [threshold]\n";
        return;
    }

    const int xsize = std::atoi(argv[1]);
    const int ysize = std::atoi(argv[2]);
    const int zsize = std::atoi(argv[3]);

    const float offset_x = static_cast<float>(std::atof(argv[4]));
    const float offset_y = static_cast<float>(std::atof(argv[5]));
    const float offset_z = static_cast<float>(std::atof(argv[6]));
    const float voxel_size = static_cast<float>(std::atof(argv[7]));

    double threshold = -1.0; // <0 表示无限制（与 voxel_distance_api.cpp 内部一致）
    if (argc >= 9) threshold = std::atof(argv[8]);

    // 注意：当前 voxel_distance_api.cpp 里 fileMode=1，会忽略你传入的 component/voxel_types/mesh 数据
    // 但 xsize/ysize/zsize/offset/voxel_size/threshold 仍然会被用到，因此 main 侧必须传对
    const int* component_A_coords = nullptr;
    int component_A_count = 0;
    const int* component_B_coords = nullptr;
    int component_B_count = 0;
    const uint16_t* voxel_types = nullptr;

    const IniInPutStruct* inputDataA = nullptr;
    size_t inputCountA = 0;
    const IniInPutStruct* inputDataB = nullptr;
    size_t inputCountB = 0;
    const IniInPutStruct* pInputDataGlobal = nullptr;
    size_t inputDataGlobalSize = 0;

    double out_distance = 0.0;
    int out_start_x = 0, out_start_y = 0, out_start_z = 0;
    int out_end_x = 0, out_end_y = 0, out_end_z = 0;
    float rangeXMin = 0;
    float rangeXMax = 0;
    float rangeYMin = 0;
    float rangeYMax = 0;
    float rangeZMin = 0;
    float rangeZMax = 0;

    // 路径点：API 会把世界坐标写到 float[3*N]
    // 先给一个相对大的容量，避免不够（你也可以做“两次调用”先拿 count 再分配，但当前 API 不支持只查 count）
    const int kMaxPathPts = 200000; // 视你的场景规模调整
    std::vector<float> path_coords(static_cast<size_t>(kMaxPathPts) * 3u, 0.0f);
    int out_path_count = 0;

    auto t0 = std::chrono::high_resolution_clock::now();

    int ok = CalculateFlightDistance(
        component_A_coords,
        component_A_count,
        component_B_coords,
        component_B_count,
        xsize, ysize, zsize,
        voxel_types,
        threshold,
        inputDataA, inputCountA,
        inputDataB, inputCountB,
        pInputDataGlobal, inputDataGlobalSize,
        offset_x, offset_y, offset_z,
        rangeXMin, rangeXMax,
        rangeYMin, rangeYMax,
        rangeZMin, rangeZMax,
        &out_distance,
        &out_start_x, &out_start_y, &out_start_z,
        &out_end_x, &out_end_y, &out_end_z,
        path_coords.data(),
        &out_path_count,
        voxel_size
    );

    auto t1 = std::chrono::high_resolution_clock::now();
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

    std::cout << "=== FlightDistance via C API ===\n";
    std::cout << "Call ok: " << (ok ? "YES" : "NO") << "\n";
    std::cout << "Time: " << ms << " ms\n";

    if (!ok) {
        const char* err = VoxelGetLastError();
        std::cout << "VoxelGetLastError: " << (err ? err : "(null)") << "\n";
    }

    std::cout << "Distance(world): " << out_distance << "\n";
    std::cout << "Start voxel: (" << out_start_x << ", " << out_start_y << ", " << out_start_z << ")\n";
    std::cout << "End voxel: (" << out_end_x << ", " << out_end_y << ", " << out_end_z << ")\n";
    std::cout << "Path count: " << out_path_count << "\n";

    // out_path_count 约定：
    //  -1: exceed threshold（voxel_distance_api.cpp 里这么写的）
    //   0: no path
    //  >0: 有路径点
    if (out_path_count > 0) {
        if (out_path_count > kMaxPathPts) {
            std::cerr << "WARNING: path_count(" << out_path_count << ") > buffer(" << kMaxPathPts
                      << "), output truncated.\n";
            out_path_count = kMaxPathPts;
        }

        // 输出路径点（世界坐标）
        for (int i = 0; i < out_path_count; ++i) {
            float x = path_coords[i * 3 + 0];
            float y = path_coords[i * 3 + 1];
            float z = path_coords[i * 3 + 2];
            std::cout << "  [" << i << "] (" << x << ", " << y << ", " << z << ")\n";
        }

        // 写 txt
        {
            std::ofstream ofs("flight_path_world.txt");
            ofs << "# x y z (world)\n";
            for (int i = 0; i < out_path_count; ++i) {
                ofs << path_coords[i * 3 + 0] << " "
                    << path_coords[i * 3 + 1] << " "
                    << path_coords[i * 3 + 2] << "\n";
            }
        }

        // 写 obj（折线）
        ExportWorldPathToObj("debug_output/flight_path_world.obj", path_coords.data(), out_path_count);

        std::cout << "Exported:\n";
        std::cout << "  debug_output/flight_path_world.txt\n";
        std::cout << "  debug_output/flight_path_world.obj\n";
    }
}

// ...existing code...

int main(int argc, char const* argv[]) {
    if (argc < 2) {
        std::cout << "Usage:\n";
        std::cout << "  Flight via API: program flight_api xsize ysize zsize offset_x offset_y offset_z voxel_size [threshold]\n";
        return 0;
    }

    std::string mode = argv[1];

    // if (mode == "flight_api") {
        runFlightViaApi(argc - 1, argv + 1);
    // }
    // else if (mode == "plan") {
    //     std::cerr << "[Disabled] mode=plan (runPathPlanning is not linked in this build)\n";
    //     return 1;
    // }
    // else if (mode == "flight" || mode == "creep") {
    //     std::cerr << "[Disabled] mode=flight/creep (runDistanceCalculation is not linked in this build)\n";
    //     return 1;
    // }
    // else {
    //     std::cerr << "Unknown mode: " << mode << "\n";
    //     std::cerr << "Available modes: flight_api\n";
    //     return 1;
    // }

    return 0;
}
