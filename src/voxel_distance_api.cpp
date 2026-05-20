#include "voxel_distance_api.hpp"
#include "voxel_distance_calculator.hpp" 
#include "geometry_utils.hpp"
#include <cstring>
#include <string>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <tuple>

using namespace VoxelDistance;

// ============================================
// 线程局部错误信息
// ============================================
static thread_local char g_last_error[512] = { 0 };

// static void SetError(const char* msg) {
//     if (msg) {
//         strncpy(g_last_error, msg, sizeof(g_last_error) - 1);
//         g_last_error[sizeof(g_last_error) - 1] = '\0';
//     }
// }

static void ClearError() {
    g_last_error[0] = '\0';
}

static void DllLog(const std::string& msg) {
    std::ofstream ofs("C:\\temp\\voxel_dll_log.txt", std::ios::app);
    ofs << msg << std::endl;
}

static void SetError(const char* msg) {
    if (msg) {
        // 1) 保留到线程局部 last_error，供外部 VoxelGetLastError 读取
        strncpy(g_last_error, msg, sizeof(g_last_error) - 1);
        g_last_error[sizeof(g_last_error) - 1] = '\0';

        // 2) 同时写入日志，便于你在 C:\temp\voxel_dll_log.txt 查看
        DllLog(std::string("[DLL][SetError] ") + g_last_error);
    } else {
        // 也记录一下空错误（可选）
        DllLog("[DLL][SetError] (null)");
    }
}

// ============================================
// 内部辅助函数
// ============================================

// 世界坐标投影点 → 最近体素索引
static Voxel WorldToNearestVoxel(
    const Vector3& p,
    const Vector3& offset_vec,
    float voxel_size)
{
    float fx = (p.x() - offset_vec.x()) / voxel_size - 0.5f;
    float fy = (p.y() - offset_vec.y()) / voxel_size - 0.5f;
    float fz = (p.z() - offset_vec.z()) / voxel_size - 0.5f;

    Voxel v;
    v.x = static_cast<int>(std::round(fx));
    v.y = static_cast<int>(std::round(fy));
    v.z = static_cast<int>(std::round(fz));
    return v;
}

static Vector3 VoxelToWorld(
    const Voxel& v,
    const Vector3& offset_vec,
    float voxel_size)
{
    return Vector3(
        (v.x + 0.5f) * voxel_size,
        (v.y + 0.5f) * voxel_size,
        (v.z + 0.5f) * voxel_size
    ) + offset_vec;
}

static int ClampInt(int v, int lo, int hi)
{
    return std::max(lo, std::min(v, hi));
}

static bool BuildSearchAABBFromWorldRange(
    float rangeXMin,
    float rangeXMax,
    float rangeYMin,
    float rangeYMax,
    float rangeZMin,
    float rangeZMax,
    const Vector3& offset_vec,
    float voxel_size,
    int xsize,
    int ysize,
    int zsize,
    int& outMinX,
    int& outMinY,
    int& outMinZ,
    int& outMaxX,
    int& outMaxY,
    int& outMaxZ)
{
    if (!(voxel_size > 0.0f)) return false;

    const float minX = std::min(rangeXMin, rangeXMax);
    const float maxX = std::max(rangeXMin, rangeXMax);
    const float minY = std::min(rangeYMin, rangeYMax);
    const float maxY = std::max(rangeYMin, rangeYMax);
    const float minZ = std::min(rangeZMin, rangeZMax);
    const float maxZ = std::max(rangeZMin, rangeZMax);

    if (!(maxX > minX && maxY > minY && maxZ > minZ)) {
        return false;
    }

    auto worldToVoxelMin = [&](float world, float offset, int upper) {
        const float coarse = (world - offset) / voxel_size - 0.5f;
        return ClampInt((int)std::floor(coarse), 0, upper);
    };
    auto worldToVoxelMax = [&](float world, float offset, int upper) {
        const float coarse = (world - offset) / voxel_size - 0.5f;
        return ClampInt((int)std::ceil(coarse), 0, upper);
    };

    outMinX = worldToVoxelMin(minX, offset_vec.x(), xsize - 1);
    outMinY = worldToVoxelMin(minY, offset_vec.y(), ysize - 1);
    outMinZ = worldToVoxelMin(minZ, offset_vec.z(), zsize - 1);
    outMaxX = worldToVoxelMax(maxX, offset_vec.x(), xsize - 1);
    outMaxY = worldToVoxelMax(maxY, offset_vec.y(), ysize - 1);
    outMaxZ = worldToVoxelMax(maxZ, offset_vec.z(), zsize - 1);

    return outMinX <= outMaxX && outMinY <= outMaxY && outMinZ <= outMaxZ;
}

static bool InVoxelAABB(
    const Voxel& v,
    int minx,
    int miny,
    int minz,
    int maxx,
    int maxy,
    int maxz)
{
    return v.x >= minx && v.x <= maxx &&
           v.y >= miny && v.y <= maxy &&
           v.z >= minz && v.z <= maxz;
}

static VoxelSet FilterSetToAABB(
    const VoxelSet& input,
    int minx,
    int miny,
    int minz,
    int maxx,
    int maxy,
    int maxz)
{
    VoxelSet out;
    out.reserve(input.size());
    for (const auto& v : input) {
        if (InVoxelAABB(v, minx, miny, minz, maxx, maxy, maxz)) {
            out.insert(v);
        }
    }
    return out;
}

static VoxelSet FilterSetToExpandedAABB(
    const VoxelSet& input,
    int minx,
    int miny,
    int minz,
    int maxx,
    int maxy,
    int maxz,
    int pad,
    int xsize,
    int ysize,
    int zsize)
{
    const int exMinX = ClampInt(minx - pad, 0, xsize - 1);
    const int exMinY = ClampInt(miny - pad, 0, ysize - 1);
    const int exMinZ = ClampInt(minz - pad, 0, zsize - 1);
    const int exMaxX = ClampInt(maxx + pad, 0, xsize - 1);
    const int exMaxY = ClampInt(maxy + pad, 0, ysize - 1);
    const int exMaxZ = ClampInt(maxz + pad, 0, zsize - 1);
    return FilterSetToAABB(input, exMinX, exMinY, exMinZ, exMaxX, exMaxY, exMaxZ);
}

static TriangleMesh FilterMeshToWorldAABB(
    const TriangleMesh& mesh,
    float minx,
    float miny,
    float minz,
    float maxx,
    float maxy,
    float maxz)
{
    TriangleMesh out;
    out.reserve(mesh.size());

    for (const auto& tri : mesh) {
        const float triMinX = std::min(tri.a.x(), std::min(tri.b.x(), tri.c.x()));
        const float triMinY = std::min(tri.a.y(), std::min(tri.b.y(), tri.c.y()));
        const float triMinZ = std::min(tri.a.z(), std::min(tri.b.z(), tri.c.z()));
        const float triMaxX = std::max(tri.a.x(), std::max(tri.b.x(), tri.c.x()));
        const float triMaxY = std::max(tri.a.y(), std::max(tri.b.y(), tri.c.y()));
        const float triMaxZ = std::max(tri.a.z(), std::max(tri.b.z(), tri.c.z()));

        const bool overlap =
            triMaxX >= minx && triMinX <= maxx &&
            triMaxY >= miny && triMinY <= maxy &&
            triMaxZ >= minz && triMinZ <= maxz;
        if (overlap) {
            out.push_back(tri);
        }
    }
    return out;
}

static bool IsLineCollisionFreeGeom(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int samples_voxel,
    const TriangleMesh& mesh,
    const Vector3& offset_vec,
    float voxel_size,
    double mesh_safe_epsilon)
{
    // 1) 先用现有的体素版判断，快速过滤明显穿体素障碍的直线
    if (!PathUtils::IsLineCollisionFree(a, b, obstacles, xsize, ysize, zsize, samples_voxel)) {
        return false;
    }

    // 2) 再用几何 mesh 做精细检查
    Vector3 P0 = VoxelToWorld(a, offset_vec, voxel_size);
    Vector3 P1 = VoxelToWorld(b, offset_vec, voxel_size);

    if (GeometryUtils::SegmentCollidesWithMesh(P0, P1, mesh, mesh_safe_epsilon)) {
        return false;   // 在几何上穿过/贴太近圆弧等障碍
    }

    return true;
}

// 将路径体素写成一条折线 OBJ（世界坐标）
static void DumpPathToObj(
    const std::string& path,
    const std::vector<Voxel>& voxels,
    const Vector3& offset_vec,
    float voxel_size)
{
    if (voxels.empty()) return;

    std::ofstream ofs(path, std::ios::out);
    if (!ofs.is_open()) {
        DllLog("[DLL] DumpPathToObj: failed to open " + path);
        return;
    }

    // voxel -> world
    auto voxelToWorld = [&](const Voxel& v) {
        // return Vector3(
        //     (v.x + 0.0f) * voxel_size,
        //     (v.y + 0.0f) * voxel_size,
        //     (v.z + 0.0f) * voxel_size
        // ) + offset_vec;
        return VoxelToWorld(v, offset_vec, voxel_size);
        };

    // 顶点
    for (size_t i = 0; i < voxels.size(); ++i) {
        Vector3 p = voxelToWorld(voxels[i]);
        ofs << "v " << p.x() << " " << p.y() << " " << p.z() << "\n";
    }

    // 一条折线：l 1 2 3 ... n
    ofs << "l";
    for (size_t i = 0; i < voxels.size(); ++i) {
        ofs << " " << (i + 1);
    }
    ofs << "\n";

    ofs.close();
    DllLog("[DLL] DumpPathToObj: wrote " + std::to_string(voxels.size()) +
        " vertices to " + path);
}

// 构造一条：首尾用几何端点（贴零件表面），中间用体素中心 的世界坐标路径
static std::vector<Vector3> BuildGeomMixedPath(
    const DistanceResult& result,
    const Vector3& offset_vec,
    float voxel_size)
{
    std::vector<Vector3> geomPath;
    if (!result.success || result.path.size() < 2) {
        return geomPath;
    }

    const size_t n = result.path.size();
    geomPath.reserve(n);

    // v1: 几何起点（表面点）
    geomPath.push_back(result.geom_start);

    // v2..v_{n-1}: 中间体素中心（注意：用 result.path，而不是 result.geom_path）
    for (size_t i = 1; i + 1 < n; ++i) {
        geomPath.push_back(VoxelToWorld(result.path[i], offset_vec, voxel_size));
    }

    // v_n: 几何终点（表面点）
    geomPath.push_back(result.geom_end);

    return geomPath;
}

// 导出一条世界坐标折线为 OBJ（v + l）
static void DumpWorldPathToObj(
    const std::string& path,
    const std::vector<Vector3>& worldPath)
{
    if (worldPath.empty()) {
        DllLog("[DLL] DumpWorldPathToObj: empty worldPath");
        return;
    }

    std::ofstream ofs(path, std::ios::out);
    if (!ofs.is_open()) {
        DllLog("[DLL] DumpWorldPathToObj: failed to open " + path);
        return;
    }

    for (const auto& p : worldPath) {
        ofs << "v " << p.x() << " " << p.y() << " " << p.z() << "\n";
    }

    ofs << "l";
    for (size_t i = 0; i < worldPath.size(); ++i) {
        ofs << " " << (i + 1);
    }
    ofs << "\n";

    ofs.close();
    DllLog("[DLL] DumpWorldPathToObj: wrote "
        + std::to_string(worldPath.size()) + " vertices to " + path);
}

// 导出一条：首尾用几何端点（贴零件表面），中间用体素中心 的世界坐标路径
static void DumpGeomMixedPathToObj(
    const std::string& path,
    const DistanceResult& result,
    const Vector3& offset_vec,
    float voxel_size)
{
    auto geomPath = BuildGeomMixedPath(result, offset_vec, voxel_size);
    if (geomPath.empty()) {
        DllLog("[DLL] DumpGeomMixedPathToObj: invalid path");
        return;
    }

    std::ofstream ofs(path, std::ios::out);
    if (!ofs.is_open()) {
        DllLog("[DLL] DumpGeomMixedPathToObj: failed to open " + path);
        return;
    }

    // 顶点
    for (const auto& p : geomPath) {
        ofs << "v " << p.x() << " " << p.y() << " " << p.z() << "\n";
    }

    // 折线：l 1 2 ... n
    ofs << "l";
    for (size_t i = 0; i < geomPath.size(); ++i) {
        ofs << " " << (i + 1);
    }
    ofs << "\n";

    ofs.close();
    DllLog("[DLL] DumpGeomMixedPathToObj: wrote " +
        std::to_string(geomPath.size()) + " vertices to " + path);
}

// 对一条几何折线做“细分采样”长度计算（局部加细）
// points: 按顺序的折线顶点（世界坐标）
// maxSegLen: 细分后的每小段最大长度（越小越精细）
static double ComputeRefinedPolylineLength(
    const std::vector<Vector3>& points,
    double maxSegLen)
{
    if (points.size() < 2) return 0.0;
    if (maxSegLen <= 0.0) maxSegLen = 1.0; // 防御

    double total = 0.0;
    for (size_t i = 0; i + 1 < points.size(); ++i) {
        Vector3 A = points[i];
        Vector3 B = points[i + 1];
        Vector3 d = B - A;
        double segLen = d.norm();
        if (segLen <= 0.0) continue;

        int numSub = static_cast<int>(std::ceil(segLen / maxSegLen));
        if (numSub < 1) numSub = 1;

        Vector3 step = d * (1.0 / numSub);

        Vector3 prev = A;
        for (int k = 1; k <= numSub; ++k) {
            Vector3 cur = A + step * static_cast<float>(k);
            total += (cur - prev).norm();
            prev = cur;
        }
    }
    return total;
}

static void TrimPathInsideMeshEnds(
    std::vector<Voxel>& path,
    const TriangleMesh& meshA,
    const TriangleMesh& meshB,
    const Vector3& offset_vec,
    float voxel_size);

static void RemoveConsecutiveDuplicates(std::vector<Vector3>& p, double eps);

struct ApiProcessedCandidate {
    DistanceResult result;
    std::vector<Vector3> final_geom_path;
    double final_length = std::numeric_limits<double>::infinity();
    bool valid = false;
};

struct ApiPointCacheValue {
    float sd = std::numeric_limits<float>::infinity();
    Vector3 closest = Vector3(0, 0, 0);
};

struct ApiPointKey {
    uint32_t xbits = 0;
    uint32_t ybits = 0;
    uint32_t zbits = 0;

    bool operator==(const ApiPointKey& other) const {
        return xbits == other.xbits && ybits == other.ybits && zbits == other.zbits;
    }
};

struct ApiPointKeyHash {
    size_t operator()(const ApiPointKey& k) const {
        size_t h = size_t(k.xbits);
        h = h * 1315423911u + size_t(k.ybits);
        h = h * 1315423911u + size_t(k.zbits);
        return h;
    }
};

struct ApiSegKey {
    ApiPointKey a;
    ApiPointKey b;
    uint32_t epsBits = 0;

    bool operator==(const ApiSegKey& other) const {
        return a == other.a && b == other.b && epsBits == other.epsBits;
    }
};

struct ApiSegKeyHash {
    size_t operator()(const ApiSegKey& k) const {
        size_t h = ApiPointKeyHash{}(k.a);
        h = h * 1315423911u + ApiPointKeyHash{}(k.b);
        h = h * 1315423911u + size_t(k.epsBits);
        return h;
    }
};

struct ApiGeomCache {
    std::unordered_map<ApiPointKey, ApiPointCacheValue, ApiPointKeyHash> meshA_sd;
    std::unordered_map<ApiPointKey, ApiPointCacheValue, ApiPointKeyHash> meshB_sd;
    std::unordered_map<ApiPointKey, ApiPointCacheValue, ApiPointKeyHash> scene_sd;
    std::unordered_map<ApiSegKey, bool, ApiSegKeyHash> scene_seg_collide;
};

static ApiPointKey MakeApiPointKey(const Vector3& p)
{
    ApiPointKey key{};
    const float px = p.x();
    const float py = p.y();
    const float pz = p.z();
    std::memcpy(&key.xbits, &px, sizeof(uint32_t));
    std::memcpy(&key.ybits, &py, sizeof(uint32_t));
    std::memcpy(&key.zbits, &pz, sizeof(uint32_t));
    return key;
}

static ApiSegKey MakeApiSegKey(const Vector3& A, const Vector3& B, double eps)
{
    ApiPointKey ka = MakeApiPointKey(A);
    ApiPointKey kb = MakeApiPointKey(B);
    if (std::tie(ka.xbits, ka.ybits, ka.zbits) > std::tie(kb.xbits, kb.ybits, kb.zbits)) {
        std::swap(ka, kb);
    }
    ApiSegKey key{};
    key.a = ka;
    key.b = kb;
    const float feps = static_cast<float>(eps);
    std::memcpy(&key.epsBits, &feps, sizeof(uint32_t));
    return key;
}

static ApiProcessedCandidate RunFlightCandidatePostprocess(
    const DistanceResult& input_result,
    bool okG,
    bool okA,
    bool okB,
    const TriangleMesh& sceneMesh,
    const TriangleMesh& meshA,
    const TriangleMesh& meshB,
    const Vector3& offset_vec,
    float voxel_size,
    const std::string& tag,
    ApiGeomCache* geomCache)
{
    ApiProcessedCandidate out;
    out.result = input_result;
    if (!out.result.success || out.result.path.empty()) {
        return out;
    }

    auto lenOf = [&](const std::vector<Vector3>& p) {
        double L = 0.0;
        for (size_t i = 0; i + 1 < p.size(); ++i) {
            L += (p[i + 1] - p[i]).norm();
        }
        return L;
    };

    auto getCachedSignedDistance = [&](const Vector3& P,
                                       const TriangleMesh& mesh,
                                       std::unordered_map<ApiPointKey, ApiPointCacheValue, ApiPointKeyHash>& cache,
                                       Vector3& closest) -> float {
        if (!geomCache) {
            return GeometryUtils::signedDistanceToMesh(P, mesh, &closest, nullptr);
        }
        const ApiPointKey key = MakeApiPointKey(P);
        auto it = cache.find(key);
        if (it != cache.end()) {
            closest = it->second.closest;
            return it->second.sd;
        }
        ApiPointCacheValue value;
        value.sd = GeometryUtils::signedDistanceToMesh(P, mesh, &value.closest, nullptr);
        cache.emplace(key, value);
        closest = value.closest;
        return value.sd;
    };

    auto getCachedSignedDistanceEndpoint = [&](const Vector3& P,
                                               const TriangleMesh& mesh,
                                               std::unordered_map<ApiPointKey, ApiPointCacheValue, ApiPointKeyHash>& cache,
                                               Vector3& closest) -> float {
        if (!geomCache) {
            return GeometryUtils::signedDistanceToMeshForEndpoint(P, mesh, &closest, nullptr);
        }
        const ApiPointKey key = MakeApiPointKey(P);
        auto it = cache.find(key);
        if (it != cache.end()) {
            closest = it->second.closest;
            return it->second.sd;
        }
        ApiPointCacheValue value;
        value.sd = GeometryUtils::signedDistanceToMeshForEndpoint(P, mesh, &value.closest, nullptr);
        cache.emplace(key, value);
        closest = value.closest;
        return value.sd;
    };

    auto getCachedSceneSegCollision = [&](const Vector3& A, const Vector3& B, double eps) -> bool {
        if (!geomCache) {
            return GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, eps);
        }
        const ApiSegKey key = MakeApiSegKey(A, B, eps);
        auto it = geomCache->scene_seg_collide.find(key);
        if (it != geomCache->scene_seg_collide.end()) {
            return it->second;
        }
        const bool hit = GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, eps);
        geomCache->scene_seg_collide.emplace(key, hit);
        return hit;
    };

    if (okA && okB && out.result.path.size() >= 2) {
        auto voxelToWorld = [&](const Voxel& v) {
            return Vector3(
                (v.x + 0.5f) * voxel_size,
                (v.y + 0.5f) * voxel_size,
                (v.z + 0.5f) * voxel_size
            ) + offset_vec;
        };

        TrimPathInsideMeshEnds(out.result.path, meshA, meshB, offset_vec, voxel_size);

        size_t n = out.result.path.size();

        {
            const Voxel& v0 = out.result.path[0];
            Vector3 P0 = voxelToWorld(v0);

            Vector3 closestA;
            float sdA = getCachedSignedDistance(P0, meshA, geomCache->meshA_sd, closestA);

            if (std::isfinite(sdA)) {
                out.result.geom_start = closestA;
            } else {
                out.result.geom_start = P0;
            }
        }

        {
            const Voxel& v_last = out.result.path[n - 1];
            Vector3 P_last = voxelToWorld(v_last);

            Vector3 closestB;
            float sdB = getCachedSignedDistance(P_last, meshB, geomCache->meshB_sd, closestB);

            if (std::isfinite(sdB)) {
                out.result.geom_end = closestB;
            } else {
                out.result.geom_end = P_last;
            }
        }

        {
            double totalLen = 0.0;
            if (n == 2) {
                totalLen = (out.result.geom_end - out.result.geom_start).norm();
            }
            else {
                Vector3 prev = out.result.geom_start;
                for (size_t i = 0; i < n; ++i) {
                    Vector3 cur = voxelToWorld(out.result.path[i]);
                    totalLen += (cur - prev).norm();
                    prev = cur;
                }
                totalLen += (out.result.geom_end - prev).norm();
            }

            out.result.distance = totalLen;
        }

        out.result.geom_path.clear();
        out.result.geom_path.reserve(n);
        out.result.geom_path.emplace_back(
            static_cast<float>(out.result.start_point.x),
            static_cast<float>(out.result.start_point.y),
            static_cast<float>(out.result.start_point.z));

        for (size_t i = 0; i < n; ++i) {
            const Voxel& v = out.result.path[i];
            out.result.geom_path.emplace_back(
                static_cast<float>(v.x),
                static_cast<float>(v.y),
                static_cast<float>(v.z));
        }

        out.result.geom_path.emplace_back(
            static_cast<float>(out.result.end_point.x),
            static_cast<float>(out.result.end_point.y),
            static_cast<float>(out.result.end_point.z));

        {
            std::vector<Vector3> geomPathWorld;
            geomPathWorld.reserve(n);

            geomPathWorld.push_back(out.result.geom_start);

            auto voxelToWorld2 = [&](const Voxel& v) {
                return VoxelToWorld(v, offset_vec, voxel_size);
            };
            for (size_t i = 1; i + 1 < n; ++i) {
                const Voxel& v = out.result.path[i];
                Vector3 w = voxelToWorld2(v);
                geomPathWorld.push_back(w);
            }

            geomPathWorld.push_back(out.result.geom_end);

            double baseLen = lenOf(geomPathWorld);
            double bestLen = baseLen;
            std::vector<Vector3> bestPath = geomPathWorld;

            if (okG) {
                double mesh_safe_epsilon = voxel_size * 0.001;

                int snap_count = 0;
                std::vector<bool> isAttached(bestPath.size(), false);
                auto cornerPath = VoxelDistance::PathUtils::AttachCornersToMeshFeaturesInTube(
                    bestPath, sceneMesh,
                    okA ? &meshA : nullptr,
                    okB ? &meshB : nullptr,
                    voxel_size,
                    isAttached,
                    6.0, &snap_count );

                double cornerLen = lenOf(cornerPath);
                if (cornerPath.size() >= 2) {
                    baseLen  = cornerLen;
                    bestPath = std::move(cornerPath);
                }

                try {
                    auto p = VoxelDistance::PathUtils::ShortcutPathFinalGeom(
                        bestPath, sceneMesh, mesh_safe_epsilon);

                    if (p.size() >= 2 && okA && okB) {

                        auto segFreeGeom = [&](const Vector3& A, const Vector3& B) {
                            Vector3 AB = B - A;
                            double AB_len = AB.norm();
                            if (AB_len < 1e-6) return true;

                            double shrink = voxel_size * 0.005;
                            if (shrink * 2 >= AB_len * 0.9) return true;

                            Vector3 dir = AB * float(1.0 / AB_len);
                            Vector3 A2 = A + dir * float(shrink);
                            Vector3 B2 = B - dir * float(shrink);
                            double eps = 0.0f;

                            if (getCachedSceneSegCollision(A, B, eps))
                                return false;

                            const int   samples    = 7;
                            const float inside_tol = float(-0.02 * voxel_size);

                            for (int i = 1; i < samples - 1; ++i) {
                                double t = double(i) / samples;
                                Vector3 P = A + (B - A) * float(t);

                                Vector3 closest;
                                float sd = getCachedSignedDistanceEndpoint(
                                    P, sceneMesh, geomCache->scene_sd, closest);

                                if (!std::isfinite(sd)) continue;
                                if (sd < inside_tol)
                                    return false;
                            }

                            return true;
                        };

                        const size_t n = p.size();

                        int     bestIdxA   = -1;
                        Vector3 bestProjA;
                        float   bestSdA    = 0.0f;

                        for (size_t i = 1; i < n - 1; ++i) {
                            const Vector3& Pi = p[i];

                            Vector3 projA;
                            float   sdA = getCachedSignedDistance(
                                Pi,
                                meshA,
                                geomCache->meshA_sd,
                                projA);

                            if (!std::isfinite(sdA)) continue;
                            if (sdA < 0.0f) continue;

                            if (!segFreeGeom(projA, Pi)) continue;

                            bestIdxA   = static_cast<int>(i);
                            bestProjA  = projA;
                            bestSdA    = sdA;
                        }

                        if (bestIdxA > 0) {
                            std::vector<Vector3> newP;
                            newP.reserve(n - static_cast<size_t>(bestIdxA) + 1);

                            newP.push_back(bestProjA);
                            for (size_t k = static_cast<size_t>(bestIdxA); k < n; ++k) {
                                newP.push_back(p[k]);
                            }
                            p.swap(newP);
                        } else {
                            const Vector3 v0 = p[1];
                            Vector3 closestA;
                            float sdA = getCachedSignedDistance(
                                v0,
                                meshA,
                                geomCache->meshA_sd,
                                closestA);

                            if (std::isfinite(sdA)) {
                                if (segFreeGeom(closestA, v0)) {
                                    p[0] = closestA;
                                }
                            }
                        }

                        const size_t n2 = p.size();

                        int     bestIdxB   = -1;
                        Vector3 bestProjB;
                        float   bestSdB    = 0.0f;

                        if (n2 >= 2) {
                            for (int j = static_cast<int>(n2) - 2; j >= 1; --j) {
                                const Vector3& Pj = p[static_cast<size_t>(j)];

                                Vector3 projB;
                                float   sdB = getCachedSignedDistance(
                                    Pj,
                                    meshB,
                                    geomCache->meshB_sd,
                                    projB);

                                if (!std::isfinite(sdB)) continue;
                                if (sdB < 0.0f) continue;

                                if (!segFreeGeom(Pj, projB)) continue;

                                bestIdxB   = j;
                                bestProjB  = projB;
                                bestSdB    = sdB;
                                break;
                            }
                        }

                        if (bestIdxB >= 0 && bestIdxB < static_cast<int>(p.size()) - 1) {
                            std::vector<Vector3> newP;
                            newP.reserve(static_cast<size_t>(bestIdxB) + 2);

                            for (int k = 0; k <= bestIdxB; ++k) {
                                newP.push_back(p[static_cast<size_t>(k)]);
                            }
                            newP.push_back(bestProjB);
                            p.swap(newP);
                        } else {
                            const Vector3 v_last = p[p.size() - 2];
                            Vector3 closestB;
                            float sdB = getCachedSignedDistance(
                                v_last,
                                meshB,
                                geomCache->meshB_sd,
                                closestB);

                            if (std::isfinite(sdB)) {
                                if (segFreeGeom(v_last, closestB)) {
                                    p[p.size() - 1] = closestB;
                                }
                            }
                        }
                    }

                    {
                        auto p2 = VoxelDistance::PathUtils::FinalContinuousShortcutGeom(
                            p, sceneMesh, /*safe_epsilon=*/voxel_size * 0.001);

                        double L2 = lenOf(p2);
                        if (p2.size() >= 2 && L2 + 1e-6 < lenOf(p)) {
                            p.swap(p2);
                        }
                    }

                    double L = lenOf(p);
                    if (p.size() >= 2 && L + 1e-6 < baseLen) {
                        bestLen  = L;
                        bestPath = std::move(p);
                    }
                } catch (...) {
                    DllLog("[DLL][" + tag + "] geom shortcut/optimize threw");
                }

                if (bestLen + 1e-6 < baseLen) {
                    out.result.distance = bestLen;
                    out.final_geom_path   = bestPath;
                } else {
                    if (out.final_geom_path.empty())
                        out.final_geom_path = geomPathWorld;
                }
            } else {
                if (out.final_geom_path.empty())
                    out.final_geom_path = geomPathWorld;
            }
        }
    }

    if (out.final_geom_path.empty()) {
        out.final_geom_path = BuildGeomMixedPath(out.result, offset_vec, voxel_size);
    }

    if (!out.final_geom_path.empty()) {
        RemoveConsecutiveDuplicates(out.final_geom_path, /*eps=*/1e-4);
        out.final_length = lenOf(out.final_geom_path);
    } else {
        out.final_length = out.result.distance;
    }

    DllLog("[DLL][" + tag + "] postprocessed path_size=" + std::to_string(out.result.path.size()) +
           " final_geom_size=" + std::to_string(out.final_geom_path.size()) +
           " final_length=" + std::to_string(out.final_length));
    out.valid = out.result.success && !out.result.path.empty() && std::isfinite(out.final_length);
    return out;
}

static int FillOutput(
    const DistanceResult& result,
    double* out_distance,
    int* out_start_x, int* out_start_y, int* out_start_z,
    int* out_end_x, int* out_end_y, int* out_end_z,
    float* out_path_coords,
    int* out_path_count,
    const std::vector<Vector3>* worldPath = nullptr)
{
    // 检查输出指针
    if (!out_distance || !out_path_count) {
        SetError("Output pointer is null");
        return 0;
    }

    // === 用几何路径(worldPath)直接算距离 ===
    if (worldPath && !worldPath->empty()) {
        double totalLen = 0.0;
        const auto& pts = *worldPath;
        for (size_t i = 0; i + 1 < pts.size(); ++i) {
            const Vector3& A = pts[i];
            const Vector3& B = pts[i + 1];
            totalLen += (B - A).norm();
        }
        *out_distance = totalLen;
    } else {
        // 没有几何路径时，退回体素路径算出来的 result.distance
        *out_distance = result.distance;
    }

    // 如果超出阈值，设置特殊值
    if (result.exceeded_threshold) {
        *out_path_count = -1;  // 特殊值表示超出阈值
        SetError("Distance exceeds threshold");
        return 0;
    }

    if (!result.success) {
        *out_path_count = 0;
        SetError("No path found between components");
        return 0;
    }

    // 填充起点和终点
    if (out_start_x && out_start_y && out_start_z) {
        *out_start_x = result.start_point.x;
        *out_start_y = result.start_point.y;
        *out_start_z = result.start_point.z;
    }

    if (out_end_x && out_end_y && out_end_z) {
        *out_end_x = result.end_point.x;
        *out_end_y = result.end_point.y;
        *out_end_z = result.end_point.z;
    }

        // 优先使用世界坐标路径（例如 Flight 几何路径）
    if (worldPath && !worldPath->empty()) {
        int path_count = static_cast<int>(worldPath->size());
        *out_path_count = path_count;

        if (out_path_coords && path_count > 0) {
            for (int i = 0; i < path_count; ++i) {
                const auto& p = (*worldPath)[i];
                out_path_coords[i * 3 + 0] = p.x();
                out_path_coords[i * 3 + 1] = p.y();
                out_path_coords[i * 3 + 2] = p.z();
            }
        }
        return 1;
    }

    DllLog("[DLL] FillOutput: filling modified path failed");

    // 填充路径
    int path_count = static_cast<int>(result.path.size());
    *out_path_count = path_count;

    if (out_path_coords && path_count > 0) {
        for (int i = 0; i < path_count; ++i) {
            out_path_coords[i * 3 + 0] = result.path[i].x;
            out_path_coords[i * 3 + 1] = result.path[i].y;
            out_path_coords[i * 3 + 2] = result.path[i].z;
        }
    }
    return 1;
}

// --- 工具函数：判断一个 uint16_t 体素类型值是否表示“有障碍计数”(high5>0)---
inline bool IsAnyObstacleVoxel_u16(uint16_t v)
{
    // bit11-15: 障碍计数(包含绝缘件). >0 即有障碍信息
    constexpr uint16_t MASK_HIGH5  = 0xF800;
    constexpr uint16_t SHIFT_HIGH5 = 11;
    return (((v & MASK_HIGH5) >> SHIFT_HIGH5) > 0);
}

// --- 工具函数：判断一个 uint16_t 体素类型值是否表示“纯障碍”---
// 规则：高5位(bit11-15)>0 且 次高5位(bit6-10)==0
inline bool IsPureObstacleVoxel_u16(uint16_t v)
{
    constexpr uint16_t MASK_HIGH5  = 0xF800; // bit11-15
    constexpr uint16_t SHIFT_HIGH5 = 11;

    constexpr uint16_t MASK_MID5   = 0x07C0; // bit6-10
    constexpr uint16_t SHIFT_MID5  = 6;

    const uint16_t high5 = (v & MASK_HIGH5) >> SHIFT_HIGH5;
    const uint16_t mid5  = (v & MASK_MID5)  >> SHIFT_MID5;

    return (high5 > 0) && (mid5 == 0);
}

inline bool IsAnyObstacleAt(const uint16_t* voxel_types, int xsize, int ysize, int zsize, int x, int y, int z)
{
    if (x < 0 || x >= xsize || y < 0 || y >= ysize || z < 0 || z >= zsize) return true;
    const int idx = x + y * xsize + z * xsize * ysize;
    return IsAnyObstacleVoxel_u16(voxel_types[idx]);
}

inline bool IsPureObstacleAt(const uint16_t* voxel_types, int xsize, int ysize, int zsize, int x, int y, int z)
{
    if (x < 0 || x >= xsize || y < 0 || y >= ysize || z < 0 || z >= zsize) return true;
    const int idx = x + y * xsize + z * xsize * ysize;
    return IsPureObstacleVoxel_u16(voxel_types[idx]);
}

static Voxel FindNearestNonObstacleVoxel26(
    const Voxel& seed,
    const uint16_t* voxel_types,
    int xsize, int ysize, int zsize,
    int max_radius)
{
    if (!IsAnyObstacleAt(voxel_types, xsize, ysize, zsize, seed.x, seed.y, seed.z)) {
        return seed;
    }

    // 逐圈扩展：半径 r 的盒子壳层上找第一个非障碍点（确定性：按 z,y,x 顺序）
    for (int r = 1; r <= max_radius; ++r) {
        int minx = std::max(0, seed.x - r), maxx = std::min(xsize - 1, seed.x + r);
        int miny = std::max(0, seed.y - r), maxy = std::min(ysize - 1, seed.y + r);
        int minz = std::max(0, seed.z - r), maxz = std::min(zsize - 1, seed.z + r);

        for (int z = minz; z <= maxz; ++z)
        for (int y = miny; y <= maxy; ++y)
        for (int x = minx; x <= maxx; ++x) {
            // 只检查“壳层”（至少一维在边界上），避免重复扫内部
            if (x != minx && x != maxx && y != miny && y != maxy && z != minz && z != maxz) continue;

            if (!IsAnyObstacleAt(voxel_types, xsize, ysize, zsize, x, y, z)) {
                return Voxel(x, y, z);
            }
        }
    }

    // 找不到就原样返回（上层可以决定是否失败）
    return seed;
}

// 将路径两端位于零件内部的体素点裁剪掉：
// - 从头开始删：只要点在 mesh 内部(signedDistance < 0)，就删掉，至少保留 >=2 个点
// - 从尾开始删：同理
static void TrimPathInsideMeshEnds(
    std::vector<Voxel>& path,
    const TriangleMesh& meshA,
    const TriangleMesh& meshB,
    const Vector3& offset_vec,
    float voxel_size)
{
    if (path.size() < 2) return;

    auto voxelToWorld = [&](const Voxel& v) {
        return VoxelToWorld(v, offset_vec, voxel_size);
    };

    auto isInside = [&](const Vector3& p, const TriangleMesh& mesh) -> bool {
        Vector3 closest;
        // 注意：signedDistanceToMesh 的符号约定必须与你的实现一致
        float sd = GeometryUtils::signedDistanceToMeshForEndpoint(p, mesh, &closest, nullptr);
        return std::isfinite(sd) && (sd < 0.0f);
    };

    // 头部裁剪（meshA）
    while (path.size() >= 3) {
        Vector3 p0 = voxelToWorld(path.front());
        if (!isInside(p0, meshA)) break;
        path.erase(path.begin());
    }

    // 尾部裁剪（meshB）
    while (path.size() >= 3) {
        Vector3 pN = voxelToWorld(path.back());
        if (!isInside(pN, meshB)) break;
        path.pop_back();
    }
}
// ------

// 统一的“文件模式输入”缓存：7份数据各一个变量（都放在一个结构体里，便于管理生命周期）
struct FileInputs7 {
    // 1) 全局体素ijk（可选：你要用就读；当前算法不需要它）
    std::vector<int> global_ijk_xyz; // [x,y,z,...]

    // 2) 零件A体素ijk
    std::vector<int> partA_ijk_xyz;

    // 3) 零件B体素ijk
    std::vector<int> partB_ijk_xyz;

    // 4) 零件A三角面（IniInPutStruct 数组）
    std::vector<IniInPutStruct> partA_tris;

    // 5) 零件B三角面（IniInPutStruct 数组）
    std::vector<IniInPutStruct> partB_tris;

    // 6) 全局三角面（IniInPutStruct 数组）
    std::vector<IniInPutStruct> global_tris;

    // 7) uint16体素类型（由 voxel_pos 三列拼回来）
    std::vector<uint16_t> voxel_types_u16;
};

static bool ReadAllBytes(const std::string& path, std::vector<uint8_t>& out, std::string* err)
{
    out.clear();
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs.is_open()) {
        if (err) *err = "failed to open: " + path;
        return false;
    }
    ifs.seekg(0, std::ios::end);
    std::streamoff n = ifs.tellg();
    if (n <= 0) {
        if (err) *err = "empty file: " + path;
        return false;
    }
    ifs.seekg(0, std::ios::beg);
    out.resize((size_t)n);
    ifs.read(reinterpret_cast<char*>(out.data()), n);
    return true;
}

// 从文本文件加载体素类型数据，格式：每行 "high5 mid5 low" 三个整数，分别占 5,5,6 位。容忍空行和注释行（#开头）。
static bool LoadVoxelTypes_HighMidLow_Txt(
    const std::string& path,
    int xsize, int ysize, int zsize,
    std::vector<uint16_t>& out_types,
    std::string* err)
{
    const size_t total = (size_t)xsize * (size_t)ysize * (size_t)zsize;
    out_types.clear();
    out_types.reserve(total);

    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        if (err) *err = "failed to open: " + path;
        return false;
    }

    std::string line;
    unsigned int high5, mid5, low;
    size_t n = 0;

    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') continue;

        std::istringstream iss(line);
        if (!(iss >> high5 >> mid5 >> low)) {
            continue; // 容忍空行/脏行
        }

        if (high5 > 31u || mid5 > 31u || low > 63u) {
            // 超范围，直接报错，避免 silent 数据错位
            if (err) {
                *err = "value out of range at line " + std::to_string(n + 1) +
                       " (high5=" + std::to_string(high5) +
                       " mid5=" + std::to_string(mid5) +
                       " low=" + std::to_string(low) + ")";
            }
            return false;
        }

        uint16_t v = (uint16_t)((high5 << 11) | (mid5 << 6) | (low & 63u));
        out_types.push_back(v);
        ++n;

        if (n == total) break; // 多余行忽略
    }

    if (n != total) {
        if (err) {
            *err = "voxel_types count mismatch: parsed=" + std::to_string(n) +
                   " expected=" + std::to_string(total) +
                   " file=" + path;
        }
        return false;
    }

    return true;
}

// 从文本文件加载体素坐标数据，格式：每行 "x y z" 三个整数。容忍空行和注释行（#开头）。输出格式：[x0,y0,z0, x1,y1,z1, ...]
static bool LoadVoxelXYZ_Txt(
    const std::string& path,
    std::vector<int>& out_xyz,   // [x0,y0,z0, ...]
    std::string* err)
{
    out_xyz.clear();
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        if (err) *err = "failed to open: " + path;
        return false;
    }

    std::string line;
    int x, y, z;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') continue;
        std::istringstream iss(line);
        if (!(iss >> x >> y >> z)) continue;
        out_xyz.push_back(x);
        out_xyz.push_back(y);
        out_xyz.push_back(z);
    }

    if (out_xyz.empty()) {
        if (err) *err = "no xyz parsed: " + path;
        return false;
    }
    return true;
}

// 从 OBJ 文件解析成 IniInPutStruct 三角面数组（只支持 v / vn / f 三角面；非三角会自动扇形三角化）
static bool LoadObjAsIniTriangles(
    const std::string& path,
    std::vector<IniInPutStruct>& out_tris,
    std::string* err)
{
    out_tris.clear();

    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        if (err) *err = "failed to open obj: " + path;
        return false;
    }

    struct V3 { float x=0, y=0, z=0; };
    std::vector<V3> positions; positions.reserve(1024);
    std::vector<V3> normals;   normals.reserve(1024);

    auto parseIndex = [](const std::string& s, int& vi, int& ni) -> bool {
        // 支持：v, v//n, v/t/n, v/t
        vi = 0; ni = 0;
        if (s.empty()) return false;

        int a=0,b=0,c=0;
        int slashCount = 0;
        for (char ch : s) if (ch == '/') ++slashCount;

        if (slashCount == 0) {
            try { vi = std::stoi(s); } catch (...) { return false; }
            return true;
        }

        // 拆分
        std::string p1, p2, p3;
        size_t p = 0;
        size_t pSlash = s.find('/', p);
        p1 = s.substr(0, pSlash);
        p = pSlash + 1;

        pSlash = s.find('/', p);
        if (pSlash == std::string::npos) {
            p2 = s.substr(p);
        } else {
            p2 = s.substr(p, pSlash - p);
            p = pSlash + 1;
            p3 = s.substr(p);
        }

        try { if (!p1.empty()) vi = std::stoi(p1); } catch (...) { return false; }
        // p2 是 vt，忽略
        try { if (!p3.empty()) ni = std::stoi(p3); } catch (...) { /* ignore */ }

        return true;
    };

    auto toZeroBased = [](int idx1based, int n) -> int {
        // OBJ: 正数1-based；负数表示相对末尾
        if (idx1based > 0) return idx1based - 1;
        if (idx1based < 0) return n + idx1based;
        return -1;
    };

    std::string line;
    size_t lineNo = 0;

    while (std::getline(ifs, line)) {
        ++lineNo;
        if (line.empty()) continue;
        if (line[0] == '#') continue;

        std::istringstream iss(line);
        std::string tag;
        iss >> tag;
        if (tag == "v") {
            V3 p;
            if (!(iss >> p.x >> p.y >> p.z)) continue;
            positions.push_back(p);
        } else if (tag == "vn") {
            V3 n;
            if (!(iss >> n.x >> n.y >> n.z)) continue;
            normals.push_back(n);
        } else if (tag == "f") {
            // 收集一整面的顶点（支持多边形，后面扇形三角化）
            std::vector<int> face_vi;
            std::vector<int> face_ni;
            face_vi.reserve(8);
            face_ni.reserve(8);

            std::string tok;
            while (iss >> tok) {
                int vi=0, ni=0;
                if (!parseIndex(tok, vi, ni)) continue;
                int v0 = toZeroBased(vi, (int)positions.size());
                int n0 = (ni != 0) ? toZeroBased(ni, (int)normals.size()) : -1;
                if (v0 < 0 || v0 >= (int)positions.size()) continue;
                face_vi.push_back(v0);
                face_ni.push_back(n0);
            }
            if (face_vi.size() < 3) continue;

            // 扇形三角化：(0, i, i+1)
            for (size_t i = 1; i + 1 < face_vi.size(); ++i) {
                IniInPutStruct tri{};
                const V3& p0 = positions[face_vi[0]];
                const V3& p1 = positions[face_vi[i]];
                const V3& p2 = positions[face_vi[i + 1]];

                tri.vertex1 = PointF{ p0.x, p0.y, p0.z };
                tri.vertex2 = PointF{ p1.x, p1.y, p1.z };
                tri.vertex3 = PointF{ p2.x, p2.y, p2.z };
                tri.index1  = face_vi[0];
                tri.index2  = face_vi[i];
                tri.index3  = face_vi[i + 1];

                // 法向：优先用 vn(如果三点都有)，否则用几何叉积
                V3 n{0,0,0};
                int n0 = face_ni[0], n1 = face_ni[i], n2 = face_ni[i + 1];
                if (n0 >= 0 && n1 >= 0 && n2 >= 0 &&
                    n0 < (int)normals.size() && n1 < (int)normals.size() && n2 < (int)normals.size()) {
                    n.x = (normals[n0].x + normals[n1].x + normals[n2].x) / 3.0f;
                    n.y = (normals[n0].y + normals[n1].y + normals[n2].y) / 3.0f;
                    n.z = (normals[n0].z + normals[n1].z + normals[n2].z) / 3.0f;
                } else {
                    // cross(p1-p0, p2-p0)
                    float ax = p1.x - p0.x, ay = p1.y - p0.y, az = p1.z - p0.z;
                    float bx = p2.x - p0.x, by = p2.y - p0.y, bz = p2.z - p0.z;
                    n.x = ay*bz - az*by;
                    n.y = az*bx - ax*bz;
                    n.z = ax*by - ay*bx;
                    float L = std::sqrt(n.x*n.x + n.y*n.y + n.z*n.z);
                    if (L > 1e-20f) { n.x/=L; n.y/=L; n.z/=L; }
                }
                tri.normal = PointF{ n.x, n.y, n.z };

                out_tris.push_back(tri);
            }
        }
    }

    if (out_tris.empty()) {
        if (err) *err = "no triangles parsed from obj: " + path;
        return false;
    }
    return true;
}

static bool LoadIniTrianglesAsTriangleMesh(
    const IniInPutStruct* tris,
    size_t triCount,
    TriangleMesh& outMesh)
{
    outMesh.clear();
    if (!tris || triCount == 0) return false;

    outMesh.reserve(triCount);
    for (size_t i = 0; i < triCount; ++i) {
        const IniInPutStruct& t = tris[i];

        Triangle tri;
        tri.a = Vector3(t.vertex1.x, t.vertex1.y, t.vertex1.z);
        tri.b = Vector3(t.vertex2.x, t.vertex2.y, t.vertex2.z);
        tri.c = Vector3(t.vertex3.x, t.vertex3.y, t.vertex3.z);

        outMesh.push_back(tri);
    }
    return !outMesh.empty();
}

// 计算三角面网格的 AABB，并打印日志（调试用）
static void LogMeshAABB(const char* tag, const TriangleMesh& mesh)
{
    if (mesh.empty()) {
        DllLog(std::string("[DLL][AABB] ") + tag + " mesh empty");
        return;
    }
    Vector3 mn( std::numeric_limits<float>::infinity(),
                std::numeric_limits<float>::infinity(),
                std::numeric_limits<float>::infinity());
    Vector3 mx(-std::numeric_limits<float>::infinity(),
               -std::numeric_limits<float>::infinity(),
               -std::numeric_limits<float>::infinity());

    for (const auto& tri : mesh) {
        const Vector3 vs[3] = { tri.a, tri.b, tri.c }; // 视你的 Triangle 定义：若字段不同请告诉我
        for (const auto& p : vs) {
            mn = Vector3(std::min(mn.x(), p.x()), std::min(mn.y(), p.y()), std::min(mn.z(), p.z()));
            mx = Vector3(std::max(mx.x(), p.x()), std::max(mx.y(), p.y()), std::max(mx.z(), p.z()));
        }
    }
    DllLog(std::string("[DLL][AABB] ") + tag + " min=("
        + std::to_string(mn.x()) + "," + std::to_string(mn.y()) + "," + std::to_string(mn.z()) + ") max=("
        + std::to_string(mx.x()) + "," + std::to_string(mx.y()) + "," + std::to_string(mx.z()) + ")");
}

// 从 voxel_info.txt 里加载网格信息（尺寸、原点、步长）。格式示例：
// Grid Size (Nx Ny Nz): 1173 1203 148
// Global BBox Min (x y z): 742.097 -511.445 -149.99
// Voxel Size (Step): 1 1 1
struct GridInfoFromFile
{
    int nx = 0, ny = 0, nz = 0;
    float minx = 0, miny = 0, minz = 0;
    float step = 0; // 只用一个步长；如果你将来需要 xyz 各向异性再扩展
};

static bool LoadGridInfo_VoxelInfoTxt(const std::string& path, GridInfoFromFile& out, std::string* err)
{
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        if (err) *err = "open failed: " + path;
        return false;
    }

    std::string line;
    bool gotSize = false, gotMin = false, gotStep = false;

    while (std::getline(ifs, line)) {
        // Grid Size (Nx Ny Nz): 1173 1203 148
        if (line.find("Grid Size") != std::string::npos) {
            int a=0,b=0,c=0;
            if (std::sscanf(line.c_str(), "Grid Size (Nx Ny Nz): %d %d %d", &a, &b, &c) == 3) {
                out.nx = a; out.ny = b; out.nz = c;
                gotSize = true;
            }
            continue;
        }

        // Global BBox Min (x y z): 742.097 -511.445 -149.99
        if (line.find("Global BBox Min") != std::string::npos) {
            float x=0,y=0,z=0;
            if (std::sscanf(line.c_str(), "Global BBox Min (x y z): %f %f %f", &x, &y, &z) == 3) {
                out.minx = x; out.miny = y; out.minz = z;
                gotMin = true;
            }
            continue;
        }

        // Voxel Size (Step): 1 1 1
        if (line.find("Voxel Size") != std::string::npos) {
            float sx=0, sy=0, sz=0;
            if (std::sscanf(line.c_str(), "Voxel Size (Step): %f %f %f", &sx, &sy, &sz) == 3) {
                // 这里先要求各向同性，否则容易引入更多坐标系问题
                if (std::fabs(sx - sy) > 1e-6f || std::fabs(sx - sz) > 1e-6f) {
                    if (err) *err = "anisotropic voxel step not supported yet";
                    return false;
                }
                out.step = sx;
                gotStep = true;
            }
            continue;
        }
    }

    if (!gotSize || !gotMin || !gotStep) {
        if (err) *err = "parse failed: missing Grid Size / BBox Min / Voxel Size";
        return false;
    }
    if (out.nx <= 0 || out.ny <= 0 || out.nz <= 0 || !(out.step > 0.0f)) {
        if (err) *err = "invalid values in voxel_info";
        return false;
    }
    return true;
}

// 去重
static void RemoveConsecutiveDuplicates(std::vector<Vector3>& p, double eps)
{
    if (p.size() <= 1) return;
    std::vector<Vector3> out;
    out.reserve(p.size());
    auto distP = [](const Vector3& a, const Vector3& b) {
        double dx = double(b.x() - a.x());
        double dy = double(b.y() - a.y());
        double dz = double(b.z() - a.z());
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    };
    out.push_back(p.front());
    for (size_t i = 1; i < p.size(); ++i) {
        if (distP(p[i], out.back()) > eps) {
            out.push_back(p[i]);
        }
    }
    p.swap(out);
}

// ============================================
// C 接口实现
// ============================================

extern "C" {

    VOXEL_API int CalculateFlightDistance(
        const int* component_A_coords,
        int component_A_count,
        const int* component_B_coords,
        int component_B_count,
        int xsize,
        int ysize,
        int zsize,
        const uint16_t* voxel_types,
        double threshold,
        const IniInPutStruct* inputDataA,
        size_t inputCountA,
        const IniInPutStruct* inputDataB,
        size_t inputCountB,
        const IniInPutStruct* pInputDataGlobal,
        size_t  inputDataGlobalSize,
        float offset_x,
        float offset_y,
        float offset_z,
        float rangeXMin,
        float rangeXMax,
        float rangeYMin,
        float rangeYMax,
        float rangeZMin,
        float rangeZMax,
        double* out_distance,
        int* out_start_x,
        int* out_start_y,
        int* out_start_z,
        int* out_end_x,
        int* out_end_y,
        int* out_end_z,
        float* out_path_coords,
        int* out_path_count,
        float voxel_size)
    {
        ClearError();

        auto t0 = std::chrono::steady_clock::now();
        DllLog("[DLL] start CalculateFlightDistance");

        try {
            // ============================================================
            // fileMode：在函数内部读文件内容，存到 7 个变量里，然后把参数指向这些变量
            // 触发条件：component_A_count < 0 （不改接口，老调用方不受影响）
            // 路径来源：你这里先“硬编码路径”。如需可配置，再改成读取某个txt/ini。
            // ============================================================
            const bool fileMode = 1; // 强制开启，方便调试。正式发布时可以改成条件选项

            FileInputs7 fi;

            if (fileMode) {
                const std::string path_voxel_info = "D:\\ningde\\test\\voxel_info.txt";

                GridInfoFromFile gi;
                std::string gerr;
                if (LoadGridInfo_VoxelInfoTxt(path_voxel_info, gi, &gerr)) {
                    // 覆盖网格与坐标系（关键！）
                    xsize = gi.nx;
                    ysize = gi.ny;
                    zsize = gi.nz;

                    offset_x = gi.minx;
                    offset_y = gi.miny;
                    offset_z = gi.minz;

                    voxel_size = gi.step;

                    DllLog("[DLL][fileMode] voxel_info loaded & applied: "
                           "grid=(" + std::to_string(xsize) + "," + std::to_string(ysize) + "," + std::to_string(zsize) + ") "
                           "offset=(" + std::to_string(offset_x) + "," + std::to_string(offset_y) + "," + std::to_string(offset_z) + ") "
                           "voxel_size=" + std::to_string(voxel_size));
                } else {
                    DllLog("[DLL][fileMode] voxel_info load failed: " + gerr +
                           " (WILL use external x/y/z size + offset + voxel_size)");
                }

                // ====== 你按实际文件名修改这里（7份输入） ======
                const std::string path_voxel_pos_u16 = "D:\\ningde\\test\\voxel_pos.txt"; // 三列 high5 mid5 low
                const std::string path_global_ijk    = "D:\\ningde\\test\\voxel_pos_ijk.txt"; // 全局ijk(可选)
                // const std::string path_partA_ijk     = "D:\\ningde\\test\\voxel_pos_ijk_20260326_210015.txt";
                const std::vector<std::string> paths_partA_ijk = {
                    "D:\\ningde\\test\\voxel_pos_ijk_20260412_204124.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_210323.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_210324.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_210325.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_202528.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_202529.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_202530.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_202531.txt",
                };
                // const std::string path_partB_ijk     = "D:\\ningde\\test\\voxel_pos_ijk_20260407_202036.txt";
                const std::vector<std::string> paths_partB_ijk = {
                    "D:\\ningde\\test\\voxel_pos_ijk_20260412_204125.txt",
                    "D:\\ningde\\test\\voxel_pos_ijk_20260412_204126.txt",
                    "D:\\ningde\\test\\voxel_pos_ijk_20260412_204127.txt",
                    "D:\\ningde\\test\\voxel_pos_ijk_20260412_204128.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_210330.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_202532.txt",
                    // "D:\\ningde\\test\\voxel_pos_ijk_20260326_202533.txt",
                };

                // const std::string path_partA_obj     = "D:\\ningde\\test\\SF-CEL-000000-252L-1.1--type-1-2.obj";
                const std::vector<std::string> paths_partA_obj = {
                    "D:\\ningde\\test\\520201-01573.1--type-1-2.obj",
                    // "D:\\ningde\\test\\260100-00056.1--type-1-3.obj",
                    // "D:\\ningde\\test\\200200-000127.3--type-1-4.obj",
                    // "D:\\ningde\\test\\230100-00020--type-1-5.obj",
                    // "D:\\ningde\\test\\520405-00213-01--type-1-2.obj",
                    // "D:\\ningde\\test\\260100-00056.3--type-1-3.obj",
                    // "D:\\ningde\\test\\200200-00162.20--type-1-4.obj",
                    // "D:\\ningde\\test\\200200-00162.27--type-1-5.obj",
                };
                // const std::string path_partB_obj     = "D:\\ningde\\test\\Part\\200200-00153.7--type-1-3.obj";
                const std::vector<std::string> paths_partB_obj = {
                    "D:\\ningde\\test\\582601-00139-01--type-1-3.obj",
                    "D:\\ningde\\test\\500110-00061-04-16.8--type-1-4.obj",
                    "D:\\ningde\\test\\200100-00068.6--type-1-5.obj",
                    "D:\\ningde\\test\\1-6.obj",
                    // "D:\\ningde\\test\\520503-00162-01.1--type-1-10.obj",
                    // "D:\\ningde\\test\\200200-00162.19--type-1-6.obj",
                    // "D:\\ningde\\test\\520405-00212-01--type-1-7.obj",
                };
                const std::string path_global_obj    = "D:\\ningde\\test\\PartMergeAll.obj";
                // ===============================================

                std::string err;

                // (7) uint16：voxel_pos 三列拼回
                if (!LoadVoxelTypes_HighMidLow_Txt(path_voxel_pos_u16, xsize, ysize, zsize, fi.voxel_types_u16, &err)) {
                    SetError(("Load voxel_pos failed: " + err).c_str());
                    return 0;
                }

                // (1) 全局ijk（可选，不影响主算法）：读不到也不失败
                (void)LoadVoxelXYZ_Txt(path_global_ijk, fi.global_ijk_xyz, &err);

                // (2)(3) 零件 A/B ijk
                fi.partA_ijk_xyz.clear();
                for (const auto& path_partA_ijk : paths_partA_ijk) {
                    std::vector<int> tmp_ijk;
                    if (!LoadVoxelXYZ_Txt(path_partA_ijk, tmp_ijk, &err)) {
                        SetError(("Load partA ijk failed: " + err + " file=" + path_partA_ijk).c_str());
                        return 0;
                    }
                    fi.partA_ijk_xyz.insert(fi.partA_ijk_xyz.end(), tmp_ijk.begin(), tmp_ijk.end());
                }

                fi.partB_ijk_xyz.clear();
                for (const auto& path_partB_ijk : paths_partB_ijk) {
                    std::vector<int> tmp_ijk;
                    if (!LoadVoxelXYZ_Txt(path_partB_ijk, tmp_ijk, &err)) {
                        SetError(("Load partB ijk failed: " + err + " file=" + path_partB_ijk).c_str());
                        return 0;
                    }
                    fi.partB_ijk_xyz.insert(fi.partB_ijk_xyz.end(), tmp_ijk.begin(), tmp_ijk.end());
                }

                // (4)(5)(6) 三角面：OBJ -> IniInPutStruct[]
                // 这里建议：如果某个 obj 不存在就直接失败（否则端点修正/全局几何 shortcut 会不可用且你不好排查）
                fi.partA_tris.clear();
                for (const auto& path_partA_obj : paths_partA_obj) {
                    std::vector<IniInPutStruct> tmp_tris;
                    if (!LoadObjAsIniTriangles(path_partA_obj, tmp_tris, &err)) {
                        SetError(("Load partA obj failed: " + err + " file=" + path_partA_obj).c_str());
                        return 0;
                    }
                    fi.partA_tris.insert(fi.partA_tris.end(), tmp_tris.begin(), tmp_tris.end());
                }

                fi.partB_tris.clear();
                for (const auto& path_partB_obj : paths_partB_obj) {
                    std::vector<IniInPutStruct> tmp_tris;
                    if (!LoadObjAsIniTriangles(path_partB_obj, tmp_tris, &err)) {
                        SetError(("Load partB obj failed: " + err + " file=" + path_partB_obj).c_str());
                        return 0;
                    }
                    fi.partB_tris.insert(fi.partB_tris.end(), tmp_tris.begin(), tmp_tris.end());
                }

                if (!LoadObjAsIniTriangles(path_global_obj, fi.global_tris, &err)) {
                    SetError(("Load global obj failed: " + err).c_str());
                    return 0;
                }

                // 覆盖参数：A/B 体素点 + voxel_types
                voxel_types        = fi.voxel_types_u16.data();
                component_A_coords = fi.partA_ijk_xyz.data();
                component_A_count  = (int)(fi.partA_ijk_xyz.size() / 3);
                component_B_coords = fi.partB_ijk_xyz.data();
                component_B_count  = (int)(fi.partB_ijk_xyz.size() / 3);

                // 覆盖参数：三角面数组（IniInPutStruct*）
                inputDataA = fi.partA_tris.data();
                inputCountA = fi.partA_tris.size();

                inputDataB = fi.partB_tris.data();
                inputCountB = fi.partB_tris.size();

                pInputDataGlobal = fi.global_tris.data();
                inputDataGlobalSize = fi.global_tris.size();

                DllLog("[DLL][fileMode] loaded: voxel_types=" + std::to_string(fi.voxel_types_u16.size()) +
                       " A_vox=" + std::to_string(component_A_count) +
                       " B_vox=" + std::to_string(component_B_count) +
                       " triA=" + std::to_string(inputCountA) +
                       " triB=" + std::to_string(inputCountB) +
                       " triG=" + std::to_string(inputDataGlobalSize));
            }

            // 参数验证
            if (!component_A_coords || component_A_count <= 0) {
                SetError("Invalid component A data");
                return 0;
            }

            if (!component_B_coords || component_B_count <= 0) {
                SetError("Invalid component B data");
                return 0;
            }

            if (xsize <= 0 || ysize <= 0 || zsize <= 0) {
                SetError("Invalid voxel space size");
                return 0;
            }

            if (!voxel_types) { 
                SetError("voxel_types array is null"); 
                return 0; 
            }

            // 处理阈值参数(负数表示无限制)
            // 约定：threshold 是“世界长度”单位，先转换到“体素长度”单位再给内部 A*
            double actual_threshold;
            if (threshold < 0.0) {
                actual_threshold = 80.0f;
            } else {
                // voxel_size > 0 时：体素长度 = 世界长度 / voxel_size
                if (voxel_size > 0.0f) {
                    actual_threshold = threshold / static_cast<double>(voxel_size);
                } else {
                    // 防御：voxel_size 不合法时退回直接使用 threshold
                    actual_threshold = threshold;
                }
            }

            // 输出所有参数
            std::cout << "[DLL] Parameters:\n"
                << "  grid = (" << xsize << ", " << ysize << ", " << zsize << ")\n"
                << "  offset = (" << offset_x << ", " << offset_y << ", " << offset_z << ")\n"
                << "  voxel_size = " << voxel_size << "\n"
                << "  threshold_world = " << threshold << "\n"
                << "  threshold_voxel = " << actual_threshold << "\n"
                << "  component_A_count = " << component_A_count << "\n"
                << "  component_B_count = " << component_B_count << "\n"
                << "  inputCountA(tris) = " << inputCountA << "\n"
                << "  inputCountB(tris) = " << inputCountB << "\n"
                << "  inputDataGlobalSize(tris) = " << inputDataGlobalSize << "\n"
                << std::endl; 

            
            DllLog("[DLL] using threshold_world=" + std::to_string(threshold) +
                   " threshold_voxel=" + std::to_string(actual_threshold));

            const int total = xsize * ysize * zsize;
            std::vector<bool> obstacle_vec(total, false);
            std::vector<bool> pure_obstacle_vec(total, false);

            // bit11-15：障碍计数（包含绝缘件）>0 即障碍
            constexpr uint16_t MASK_OBSTACLE_COUNT  = 0xF800;
            constexpr uint16_t SHIFT_OBSTACLE_COUNT = 11;

            size_t obst_cnt = 0;
            size_t pure_obst_cnt = 0;
            for (int i = 0; i < total; ++i) {
                uint16_t v = voxel_types[i];

                uint16_t obstacle_count = (v & MASK_OBSTACLE_COUNT) >> SHIFT_OBSTACLE_COUNT;
                bool is_obst = (obstacle_count > 0);
                obstacle_vec[i] = is_obst;
                if (is_obst) ++obst_cnt;

                bool is_pure = IsPureObstacleVoxel_u16(v);
                pure_obstacle_vec[i] = is_pure;
                if (is_pure) ++pure_obst_cnt;
            }
            DllLog("[DLL] obst_cnt=" + std::to_string(obst_cnt) +
                   " pure_obst_cnt=" + std::to_string(pure_obst_cnt));

            VoxelSet comp_A = VoxelUtils::FromCoordArray(component_A_coords, component_A_count);
            VoxelSet comp_B = VoxelUtils::FromCoordArray(component_B_coords, component_B_count);
            VoxelSet obst = VoxelUtils::FromBoolVector(obstacle_vec, xsize, ysize, zsize);
            VoxelSet pure_obst = VoxelUtils::FromBoolVector(pure_obstacle_vec, xsize, ysize, zsize);

            DllLog("[DLL] comp_A size=" + std::to_string(comp_A.size()) +
                " comp_B size=" + std::to_string(comp_B.size()));

            if (!comp_A.empty()) {
                auto v = *comp_A.begin();
                DllLog("[DLL] sample A voxel: (" + std::to_string(v.x) + " ," + std::to_string(v.y) + " ," + std::to_string(v.z) + ")");
            }
            if (!comp_B.empty()) {
                auto v = *comp_B.begin();
                DllLog("[DLL] sample B voxel: (" + std::to_string(v.x) + " ," + std::to_string(v.y) + " ," + std::to_string(v.z) + ")");
            }

            // 计算
            // DistanceResult result = FlightDistanceCalculator::Calculate(
            //     comp_A, comp_B, pure_obst, xsize, ysize, zsize, actual_threshold);

            Vector3 offset_vec(static_cast<float>(offset_x),
            static_cast<float>(offset_y),
            static_cast<float>(offset_z));

            bool use_search_aabb = false;
            int search_minx = 0, search_miny = 0, search_minz = 0;
            int search_maxx = xsize - 1, search_maxy = ysize - 1, search_maxz = zsize - 1;
            if (BuildSearchAABBFromWorldRange(
                    rangeXMin, rangeXMax,
                    rangeYMin, rangeYMax,
                    rangeZMin, rangeZMax,
                    offset_vec, voxel_size,
                    xsize, ysize, zsize,
                    search_minx, search_miny, search_minz,
                    search_maxx, search_maxy, search_maxz)) {
                use_search_aabb = true;

                const size_t oldA = comp_A.size();
                const size_t oldB = comp_B.size();
                const size_t oldObst = obst.size();
                const size_t oldPureObst = pure_obst.size();
                const int obstacle_pad_voxels = 2;
                comp_A = FilterSetToAABB(comp_A, search_minx, search_miny, search_minz, search_maxx, search_maxy, search_maxz);
                comp_B = FilterSetToAABB(comp_B, search_minx, search_miny, search_minz, search_maxx, search_maxy, search_maxz);
                obst = FilterSetToExpandedAABB(
                    obst,
                    search_minx, search_miny, search_minz,
                    search_maxx, search_maxy, search_maxz,
                    obstacle_pad_voxels,
                    xsize, ysize, zsize);
                pure_obst = FilterSetToExpandedAABB(
                    pure_obst,
                    search_minx, search_miny, search_minz,
                    search_maxx, search_maxy, search_maxz,
                    obstacle_pad_voxels,
                    xsize, ysize, zsize);

                DllLog("[DLL] search_aabb voxel=(" +
                    std::to_string(search_minx) + "," + std::to_string(search_miny) + "," + std::to_string(search_minz) +
                    ")->(" +
                    std::to_string(search_maxx) + "," + std::to_string(search_maxy) + "," + std::to_string(search_maxz) +
                    "), filtered A=" + std::to_string(oldA) + "->" + std::to_string(comp_A.size()) +
                    " B=" + std::to_string(oldB) + "->" + std::to_string(comp_B.size()) +
                    " obst=" + std::to_string(oldObst) + "->" + std::to_string(obst.size()) +
                    " pure_obst=" + std::to_string(oldPureObst) + "->" + std::to_string(pure_obst.size()) +
                    " pad=" + std::to_string(obstacle_pad_voxels));

                if (comp_A.empty() || comp_B.empty()) {
                    SetError("Search AABB excludes component voxels");
                    return 0;
                }
            }

            // 提前加载 Global mesh（用于 3x 子体素标记 + 几何shortcut）
            TriangleMesh sceneMesh;
            bool okG = false;
            if (pInputDataGlobal && inputDataGlobalSize > 0) {
                if (fileMode) {
                    okG = LoadIniTrianglesAsTriangleMesh(pInputDataGlobal, inputDataGlobalSize, sceneMesh);
                } else {
                    okG = loadObjAsTriangleMesh(pInputDataGlobal, inputDataGlobalSize, sceneMesh);
                }
                DllLog(std::string("[DLL] load Global mesh (pre-calc): okG=") + (okG ? "1" : "0"));
                LogMeshAABB("Global(sceneMesh)", sceneMesh);
                if (okG && use_search_aabb) {
                    const float mesh_pad = voxel_size * 2.0f;
                    const float worldMinX = offset_vec.x() + search_minx * voxel_size - mesh_pad;
                    const float worldMinY = offset_vec.y() + search_miny * voxel_size - mesh_pad;
                    const float worldMinZ = offset_vec.z() + search_minz * voxel_size - mesh_pad;
                    const float worldMaxX = offset_vec.x() + (search_maxx + 1) * voxel_size + mesh_pad;
                    const float worldMaxY = offset_vec.y() + (search_maxy + 1) * voxel_size + mesh_pad;
                    const float worldMaxZ = offset_vec.z() + (search_maxz + 1) * voxel_size + mesh_pad;

                    const size_t oldSceneTris = sceneMesh.size();
                    sceneMesh = FilterMeshToWorldAABB(
                        sceneMesh,
                        worldMinX, worldMinY, worldMinZ,
                        worldMaxX, worldMaxY, worldMaxZ);

                    DllLog("[DLL] sceneMesh cropped by search_aabb: tris=" +
                        std::to_string(oldSceneTris) + "->" + std::to_string(sceneMesh.size()) +
                        " world_box=(" +
                        std::to_string(worldMinX) + "," + std::to_string(worldMinY) + "," + std::to_string(worldMinZ) +
                        ")->(" +
                        std::to_string(worldMaxX) + "," + std::to_string(worldMaxY) + "," + std::to_string(worldMaxZ) +
                        ") mesh_pad=" + std::to_string(mesh_pad));
                }
            } else {
                DllLog("[DLL] no Global mesh (pre-calc)");
            }

            TriangleMesh meshA, meshB;

            bool okA = false, okB = false;
            if (fileMode) {
                okA = LoadIniTrianglesAsTriangleMesh(inputDataA, inputCountA, meshA);
                okB = LoadIniTrianglesAsTriangleMesh(inputDataB, inputCountB, meshB);
            } else {
                okA = loadObjAsTriangleMesh(inputDataA, inputCountA, meshA);
                okB = loadObjAsTriangleMesh(inputDataB, inputCountB, meshB);
            }

            int g_refine_scale = 4; // 子体素优化的细化程度

            auto t1 = std::chrono::steady_clock::now();
            double ms1 = std::chrono::duration<double, std::milli>(t1 - t0).count();
            DllLog("[DLL] pre-calc time: " + std::to_string(ms1) + " ms");

            // 计算：走最终入口（coarse + 按需局部3x + mesh 优化）
            DistanceResult result = FlightDistanceCalculator::CalculateEx(
                comp_A, comp_B, obst,
                xsize, ysize, zsize,
                actual_threshold,
                voxel_types,
                okG ? &sceneMesh : nullptr,
                okA ? &meshA : nullptr,
                okB ? &meshB : nullptr,
                offset_vec,
                voxel_size,
                g_refine_scale,
                30,
                /*refine_dilate_rings=*/4,
                use_search_aabb,
                search_minx, search_miny, search_minz,
                search_maxx, search_maxy, search_maxz); // 先不启用全局几何 shortcut，专注测试局部3x和端点修正 

            DllLog("[DLL] raw result.distance=" + std::to_string(result.distance) +
                " success=" + (result.success ? "1" : "0") +
                " path_size=" + std::to_string(result.path.size()) +
                " exceeded_threshold=" + (result.exceeded_threshold ? "1" : "0"));

            auto t2 = std::chrono::steady_clock::now();
            double ms2 = std::chrono::duration<double, std::milli>(t2 - t1).count();
            DllLog("[DLL] A* calc time: " + std::to_string(ms2) + " ms");

            std::vector<std::pair<std::string, DistanceResult>> raw_candidates;
            if (result.has_astar_candidate && !result.astar_candidate_path.empty()) {
                DistanceResult cand = result;
                cand.success = true;
                cand.exceeded_threshold = false;
                cand.distance = result.astar_candidate_distance;
                cand.path = result.astar_candidate_path;
                cand.start_point = cand.path.front();
                cand.end_point = cand.path.back();
                raw_candidates.push_back({"AStar", std::move(cand)});
            }
            if (result.has_theta_candidate && !result.theta_candidate_path.empty()) {
                DistanceResult cand = result;
                cand.success = true;
                cand.exceeded_threshold = false;
                cand.distance = result.theta_candidate_distance;
                cand.path = result.theta_candidate_path;
                cand.start_point = cand.path.front();
                cand.end_point = cand.path.back();
                raw_candidates.push_back({"Theta", std::move(cand)});
            }
            if (raw_candidates.empty()) {
                raw_candidates.push_back({"Default", result});
            }

            std::vector<ApiProcessedCandidate> processed;
            processed.reserve(raw_candidates.size());
            ApiGeomCache geomCache;
            geomCache.meshA_sd.reserve(4096);
            geomCache.meshB_sd.reserve(4096);
            geomCache.scene_sd.reserve(8192);
            geomCache.scene_seg_collide.reserve(8192);
            for (auto& entry : raw_candidates) {
                DllLog("[DLL] processing candidate=" + entry.first +
                       " raw_distance=" + std::to_string(entry.second.distance) +
                       " raw_path_size=" + std::to_string(entry.second.path.size()));
                auto tCandidate0 = std::chrono::steady_clock::now();
                processed.push_back(RunFlightCandidatePostprocess(
                    entry.second,
                    okG, okA, okB,
                    sceneMesh, meshA, meshB,
                    offset_vec, voxel_size,
                    entry.first,
                    &geomCache));
                auto tCandidate1 = std::chrono::steady_clock::now();
                DllLog("[DLL] candidate=" + entry.first + " postprocess_ms=" +
                    std::to_string(std::chrono::duration<double, std::milli>(tCandidate1 - tCandidate0).count()));
            }

            const ApiProcessedCandidate* chosen = nullptr;
            for (const auto& cand : processed) {
                if (!cand.valid) continue;
                if (!chosen || cand.final_length + 1e-6 < chosen->final_length) {
                    chosen = &cand;
                }
            }

            if (!chosen) {
                DllLog("[DLL] no valid postprocessed candidate, fallback to raw result");
                ApiProcessedCandidate fallback = RunFlightCandidatePostprocess(
                    result, okG, okA, okB, sceneMesh, meshA, meshB, offset_vec, voxel_size, "Fallback", &geomCache);
                if (fallback.valid) {
                    return FillOutput(fallback.result,
                        out_distance,
                        out_start_x, out_start_y, out_start_z,
                        out_end_x, out_end_y, out_end_z,
                        out_path_coords, out_path_count,
                        &fallback.final_geom_path);
                }
                return FillOutput(result,
                    out_distance,
                    out_start_x, out_start_y, out_start_z,
                    out_end_x, out_end_y, out_end_z,
                    out_path_coords, out_path_count,
                    nullptr);
            }

            DllLog("[DLL] selected candidate final_length=" + std::to_string(chosen->final_length) +
                   " path_size=" + std::to_string(chosen->result.path.size()));

            return FillOutput(chosen->result,
                out_distance,
                out_start_x, out_start_y, out_start_z,
                out_end_x, out_end_y, out_end_z,
                out_path_coords, out_path_count,
                &chosen->final_geom_path);

        }
        catch (const std::bad_alloc&) {
            SetError("Out of memory");
            return 0;
        }
        catch (const std::exception& e) {
            SetError(e.what());
            return 0;
        }
        catch (...) {
            SetError("Unknown exception occurred");
            return 0;
        }
    }

    VOXEL_API int CalculateCreepDistance(
        const int* component_A_coords,
        int component_A_count,
        const int* component_B_coords,
        int component_B_count,
        int xsize,
        int ysize,
        int zsize,
        const bool* obstacles,
        double threshold,
        double* out_distance,
        int* out_start_x,
        int* out_start_y,
        int* out_start_z,
        int* out_end_x,
        int* out_end_y,
        int* out_end_z,
        float* out_path_coords,
        int* out_path_count)
    {
        ClearError();

        try {
            // 参数验证
            if (!component_A_coords || component_A_count <= 0) {
                SetError("Invalid component A data");
                return 0;
            }

            if (!component_B_coords || component_B_count <= 0) {
                SetError("Invalid component B data");
                return 0;
            }

            if (xsize <= 0 || ysize <= 0 || zsize <= 0) {
                SetError("Invalid voxel space size");
                return 0;
            }

            if (!obstacles) {
                SetError("Obstacles array is null");
                return 0;
            }

            double actual_threshold = (threshold < 0.0) ?
                std::numeric_limits<double>::infinity() : threshold;

            // 转换输入数据
            std::vector<bool> obstacle_vec(xsize * ysize * zsize);
            for (int i = 0; i < xsize * ysize * zsize; ++i) {
                obstacle_vec[i] = (obstacles[i] != 0);
            }

            VoxelSet comp_A = VoxelUtils::FromCoordArray(component_A_coords, component_A_count);
            VoxelSet comp_B = VoxelUtils::FromCoordArray(component_B_coords, component_B_count);
            VoxelSet obst = VoxelUtils::FromBoolVector(obstacle_vec, xsize, ysize, zsize);

            // 计算
            DistanceResult result = CreepDistanceCalculator::Calculate(
                comp_A, comp_B, obst, xsize, ysize, zsize, actual_threshold);

            // 填充输出
            return FillOutput(result,
                out_distance,
                out_start_x, out_start_y, out_start_z,
                out_end_x, out_end_y, out_end_z,
                out_path_coords, out_path_count);

        }
        catch (const std::bad_alloc&) {
            SetError("Out of memory");
            return 0;
        }
        catch (const std::exception& e) {
            SetError(e.what());
            return 0;
        }
        catch (...) {
            SetError("Unknown exception occurred");
            return 0;
        }
    }

    // ============================================
    // 添加缺失的 GetLastError 函数实现
    // ============================================
    VOXEL_API const char* VoxelGetLastError(void) {
        return g_last_error;
    }
} // extern "C"
