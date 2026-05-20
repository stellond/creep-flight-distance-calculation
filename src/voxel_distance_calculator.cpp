#include "voxel_distance_calculator.hpp"
#include <queue>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <fstream>
#include <string>
#include <utility>
#include <chrono>
#include <thread>
#include <atomic>
#include <cstdint>
#include <cstring>
#include "geometry_utils.hpp"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace VoxelDistance {

struct GlobalMinusABCache {
    const TriangleMesh* globalMeshPtr = nullptr;
    const TriangleMesh* meshAPtr = nullptr;
    const TriangleMesh* meshBPtr = nullptr;
    size_t globalMeshSize = 0;
    size_t meshASize = 0;
    size_t meshBSize = 0;
    TriangleMesh cachedMesh;
    bool valid = false;
};

bool operator!=(const Voxel& lhs, const Voxel& rhs) {
    return !(lhs == rhs);
}

// ============================================
// VoxelNeighborhood 实现
// ============================================

std::vector<Neighbor> VoxelNeighborhood::Get26Neighbors(const Voxel& center) {
    std::vector<Neighbor> neighbors;
    neighbors.reserve(26);

    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (dx == 0 && dy == 0 && dz == 0) continue;

                double dist = std::sqrt(dx*dx + dy*dy + dz*dz);
                neighbors.push_back({
                    Voxel(center.x + dx, center.y + dy, center.z + dz),
                    dist
                });
            }
        }
    }

    return neighbors;
}

std::vector<Voxel> VoxelNeighborhood::Get6FaceNeighbors(const Voxel& center) {
    return {
        Voxel(center.x + 1, center.y, center.z),
        Voxel(center.x - 1, center.y, center.z),
        Voxel(center.x, center.y + 1, center.z),
        Voxel(center.x, center.y - 1, center.z),
        Voxel(center.x, center.y, center.z + 1),
        Voxel(center.x, center.y, center.z - 1)
    };
}

// ============================================
// VoxelUtils 实现
// ============================================

VoxelSet VoxelUtils::ExtractBoundary(const VoxelSet& component) {
    VoxelSet boundary;

    for (const auto& voxel : component) {
        auto neighbors = VoxelNeighborhood::Get26Neighbors(voxel);
        for (const auto& neighbor : neighbors) {
            if (component.find(neighbor.voxel) == component.end()) {
                boundary.insert(voxel);
                break;
            }
        }
    }

    return boundary;
}

VoxelSet VoxelUtils::ExtractSurface(const VoxelSet& obstacles) {
    VoxelSet surface;

    for (const auto& voxel : obstacles) {
        auto face_neighbors = VoxelNeighborhood::Get6FaceNeighbors(voxel);
        for (const auto& neighbor : face_neighbors) {
            if (obstacles.find(neighbor) == obstacles.end()) {
                surface.insert(voxel);
                break;
            }
        }
    }

    return surface;
}

double VoxelUtils::MinEuclideanDistance(const Voxel& voxel, const VoxelSet& target_set) {
    if (target_set.empty()) {
        return std::numeric_limits<double>::infinity();
    }

    double min_dist = std::numeric_limits<double>::infinity();

    for (const auto& target : target_set) {
        double dx = voxel.x - target.x;
        double dy = voxel.y - target.y;
        double dz = voxel.z - target.z;
        double dist = std::sqrt(dx*dx + dy*dy + dz*dz);
        min_dist = std::min(min_dist, dist);
    }

    return min_dist;
}

VoxelSet VoxelUtils::FromBoolArray(const bool* array, int xsize, int ysize, int zsize) {
    VoxelSet result;

    for (int z = 0; z < zsize; ++z) {
        for (int y = 0; y < ysize; ++y) {
            for (int x = 0; x < xsize; ++x) {
                int idx = x + y * xsize + z * xsize * ysize;
                if (array[idx]) {
                    result.insert(Voxel(x, y, z));
                }
            }
        }
    }

    return result;
}

VoxelSet VoxelUtils::FromCoordArray(const int* coords, int count) {
    VoxelSet result;

    for (int i = 0; i < count; ++i) {
        result.insert(Voxel(coords[i*3], coords[i*3+1], coords[i*3+2]));
    }

    return result;
}

bool VoxelUtils::IsInBounds(const Voxel& v, int xsize, int ysize, int zsize) {
    return v.x >= 0 && v.x < xsize &&
           v.y >= 0 && v.y < ysize &&
           v.z >= 0 && v.z < zsize;
}

// ============================================
// FlightDistanceCalculator 实现
// ============================================

std::vector<Voxel> FlightDistanceCalculator::ReconstructPath(
    const std::unordered_map<Voxel, Voxel, Voxel::Hash>& came_from_A,
    const std::unordered_map<Voxel, Voxel, Voxel::Hash>& came_from_B,
    const Voxel& meeting_point)
{
    std::vector<Voxel> path;

    // 从起点到相遇点的路径
    std::vector<Voxel> path_from_start;
    Voxel current = meeting_point;

    path_from_start.push_back(current);

    // 只要 came_from_A 中有记录就继续
    while (true) {
        auto it = came_from_A.find(current);
        if (it == came_from_A.end()) break;
        const Voxel& p = it->second;
        path_from_start.push_back(p);
        if (p == current) break; // 防御：避免自环
        current = p;
    }

    // 反转路径
    std::reverse(path_from_start.begin(), path_from_start.end());

    // 从相遇点到终点的路径（不包含 meeting_point）
    std::vector<Voxel> path_to_end;
    current = meeting_point;

    while (true) {
        auto it = came_from_B.find(current);
        if (it == came_from_B.end()) break;
        const Voxel& p = it->second;
        path_to_end.push_back(p);
        if (p == current) break;
        current = p;
    }

    // 合并路径
    path = path_from_start;
    path.insert(path.end(), path_to_end.begin(), path_to_end.end());

    return path;
}

static void LogPathDebug(const std::string& msg)
{
    static const int kEnable = 1;
    if (!kEnable) return;

    static std::ofstream ofs;
    static bool inited = false;

    if (!inited) {
        inited = true;
        ofs.open("C:\\temp\\voxel_path_debug.txt", std::ios::out | std::ios::app);
    }
    if (!ofs.is_open()) return;

    ofs << msg << "\n"; // 不要用 std::endl（会flush）
}

static bool DebugPathHitsVoxelObstacle(
    const std::vector<Voxel>& path,
    const VoxelSet& obstacles,
    const VoxelSet& component_A,
    const VoxelSet& component_B)
{
    if (path.empty()) {
        LogPathDebug("[RAW] path is EMPTY");
        return false;
    }

    bool hit_obstacle = false;
    Voxel hit_v;
    size_t hit_idx = size_t(-1);

    for (size_t i = 0; i < path.size(); ++i) {
        const auto& v = path[i];

        if (component_A.find(v) != component_A.end() ||
            component_B.find(v) != component_B.end()) {
            continue;
        }

        if (obstacles.find(v) != obstacles.end()) {
            hit_obstacle = true;
            hit_v = v;
            hit_idx = i;
            break;
        }
    }

    LogPathDebug("======================================");
    LogPathDebug("[RAW] path size = " + std::to_string(path.size()));
    LogPathDebug(std::string("[RAW] hit_obstacle = ") + (hit_obstacle ? "TRUE" : "FALSE"));

    if (hit_obstacle) {
        LogPathDebug("[RAW] first_hit idx=" + std::to_string(hit_idx) +
            " voxel=(" + std::to_string(hit_v.x) + "," +
                         std::to_string(hit_v.y) + "," +
                         std::to_string(hit_v.z) + ")");
    }

    // 默认不要全量 dump（太慢，文件也巨大）
    const size_t kDumpWindow = 200;
    const bool kDumpOnHitOnly = true;

    if (!hit_obstacle && kDumpOnHitOnly) {
        return false;
    }

    size_t beg = 0, end = path.size();
    if (hit_obstacle) {
        beg = (hit_idx > kDumpWindow) ? (hit_idx - kDumpWindow) : 0;
        end = std::min(path.size(), hit_idx + kDumpWindow + 1);
    } else {
        // 不命中时就只 dump 头尾各一小段
        end = std::min(path.size(), kDumpWindow);
    }

    for (size_t i = beg; i < end; ++i) {
        const auto& v = path[i];
        LogPathDebug("[RAW] idx=" + std::to_string(i) +
            " voxel=(" + std::to_string(v.x) + "," +
                         std::to_string(v.y) + "," +
                         std::to_string(v.z) + ")");
    }

    if (!hit_obstacle && path.size() > kDumpWindow) {
        // 再补尾巴
        size_t tail_beg = (path.size() > kDumpWindow) ? (path.size() - kDumpWindow) : 0;
        for (size_t i = tail_beg; i < path.size(); ++i) {
            const auto& v = path[i];
            LogPathDebug("[RAW][TAIL] idx=" + std::to_string(i) +
                " voxel=(" + std::to_string(v.x) + "," +
                             std::to_string(v.y) + "," +
                             std::to_string(v.z) + ")");
        }
    }

    return hit_obstacle;
}

// 在这里添加 FixPathSegmentsStrict 的前向声明，让 Calculate 可以用
static std::vector<Voxel> FixPathSegmentsStrict(
    const std::vector<Voxel>& path,
    const VoxelSet& obstacles,
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    int xsize, int ysize, int zsize);

static std::vector<Voxel> OptimizeCornersAlongAC(
    const std::vector<Voxel>& path,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize);

static void DebugSampleSegmentFloor(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int samples,
    const std::string& tag)
{
    LogPathDebug("========== DebugSampleSegmentFloor " + tag + " ==========");
    LogPathDebug("  a=(" + std::to_string(a.x) + "," +
                       std::to_string(a.y) + "," +
                       std::to_string(a.z) + ")");
    LogPathDebug("  b=(" + std::to_string(b.x) + "," +
                       std::to_string(b.y) + "," +
                       std::to_string(b.z) + ")");

    double ax = (double)a.x;
    double ay = (double)a.y;
    double az = (double)a.z;
    double bx = (double)b.x;
    double by = (double)b.y;
    double bz = (double)b.z;

    for (int i = 0; i <= samples; ++i) {
        double t = (double)i / samples;
        double fx = ax + t * (bx - ax);
        double fy = ay + t * (by - ay);
        double fz = az + t * (bz - az);

        int vx = (int)std::floor(fx);
        int vy = (int)std::floor(fy);
        int vz = (int)std::floor(fz);
        Voxel v(vx, vy, vz);

        bool inb = VoxelUtils::IsInBounds(v, xsize, ysize, zsize);
        bool is_obs = inb && (obstacles.find(v) != obstacles.end());

        LogPathDebug(
            "[SAMPLE] t=" + std::to_string(t) +
            " f=(" + std::to_string(fx) + "," +
                      std::to_string(fy) + "," +
                      std::to_string(fz) + ")" +
            " voxel=(" + std::to_string(vx) + "," +
                         std::to_string(vy) + "," +
                         std::to_string(vz) + ")" +
            " in_bounds=" + (inb ? "1" : "0") +
            " obstacle=" + (is_obs ? "1" : "0"));
    }
}

static inline bool IsFaceNeighbor(const Voxel& a, const Voxel& b)
{
    const int dx = std::abs(a.x - b.x);
    const int dy = std::abs(a.y - b.y);
    const int dz = std::abs(a.z - b.z);
    return (dx + dy + dz) == 1; // 6面邻居
}

// ==========================
// 局部 Nx 细分 patch 搜索
// ==========================

struct SubN {
    int sx, sy, sz; // 子体素全局坐标：范围 [0, N*xsize), etc.
    SubN() : sx(0), sy(0), sz(0) {}
    SubN(int x, int y, int z) : sx(x), sy(y), sz(z) {}
    bool operator==(const SubN& o) const { return sx == o.sx && sy == o.sy && sz == o.sz; }
    struct Hash {
        size_t operator()(const SubN& v) const noexcept {
            size_t h = 1469598103934665603ull;
            auto mix = [&](size_t a) { h ^= a + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2); };
            mix((size_t)v.sx); mix((size_t)v.sy); mix((size_t)v.sz);
            return h;
        }
    };
};

static inline bool IsSubNInBounds(const SubN& s, int xsize, int ysize, int zsize, int g_refine_scale) {
    return s.sx >= 0 && s.sx < g_refine_scale * xsize &&
           s.sy >= 0 && s.sy < g_refine_scale * ysize &&
           s.sz >= 0 && s.sz < g_refine_scale * zsize;
}

static inline Voxel SubNToCoarse(const SubN& s, int g_refine_scale) {
    return Voxel(s.sx / g_refine_scale, s.sy / g_refine_scale, s.sz / g_refine_scale);
}

static inline SubN CoarseToSubNCenter(const Voxel& v, int g_refine_scale) {
    // 子体素中心取 floor(scale/2)
    int center = g_refine_scale / 2;
    return SubN(v.x * g_refine_scale + center, v.y * g_refine_scale + center, v.z * g_refine_scale + center);
}

static inline double HeuristicSubN_CoarseUnits(const SubN& a, const SubN& b, int g_refine_scale) {
    // 子体素步长 = 1/scale coarse单位
    const double dx = double(a.sx - b.sx);
    const double dy = double(a.sy - b.sy);
    const double dz = double(a.sz - b.sz);
    return std::sqrt(dx*dx + dy*dy + dz*dz) * (1.0 / double(g_refine_scale));
}

// patch：用 coarse voxel 集合定义哪些 coarse voxel 被细分为 Nx
static VoxelSet BuildRefinePatchCoarse_26Buffer(
    const VoxelSet& refine_core,
    int xsize, int ysize, int zsize,
    int buffer_rings = 1)
{
    VoxelSet patch = refine_core;
    if (buffer_rings <= 0) return patch;

    std::vector<Voxel> frontier(refine_core.begin(), refine_core.end());
    for (int r = 0; r < buffer_rings; ++r) {
        std::vector<Voxel> next;
        for (const auto& c : frontier) {
            auto nbs = VoxelNeighborhood::Get26Neighbors(c);
            for (const auto& nb : nbs) {
                const Voxel& v = nb.voxel;
                if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) continue;
                if (patch.insert(v).second) next.push_back(v);
            }
        }
        frontier.swap(next);
        if (frontier.empty()) break;
    }
    return patch;
}

// ===== 统一 uint16 voxel_types 编码解释（coarse + sub 都用这套）=====
// bit11-15: high5
// bit6-10 : mid5
static inline uint16_t U16_High5(uint16_t v) { return (v >> 11) & 0x1F; }
static inline uint16_t U16_Mid5 (uint16_t v) { return (v >>  6) & 0x1F; }

static inline bool U16_IsPureObstacle(uint16_t v) {
    return U16_High5(v) > 0;
}

// 生成一个“障碍”编码（保证 high5>0）
// mid5 置0即可
static inline uint16_t U16_MakePureObstacle() {
    return uint16_t(1u << 11); // high5=1
}

static inline bool U16_IsComponent(uint16_t v) {
    return U16_Mid5(v) > 0;
}

static inline size_t IndexXYZ(int x, int y, int z, int xsize, int ysize, int zsize) {
    (void)zsize;
    return (size_t)x + (size_t)y * (size_t)xsize + (size_t)z * (size_t)xsize * (size_t)ysize;
}

static VoxelSet Dilate26(
    const VoxelSet& seeds,
    int xsize, int ysize, int zsize,
    int rings)
{
    VoxelSet out = seeds;
    if (rings <= 0 || seeds.empty()) return out;

    std::vector<Voxel> frontier(seeds.begin(), seeds.end());
    for (int r = 0; r < rings; ++r) {
        std::vector<Voxel> next;
        for (const auto& v : frontier) {
            auto nbs = VoxelNeighborhood::Get26Neighbors(v);
            for (const auto& nb : nbs) {
                const Voxel& u = nb.voxel;
                if (!VoxelUtils::IsInBounds(u, xsize, ysize, zsize)) continue;
                if (out.insert(u).second) next.push_back(u);
            }
        }
        frontier.swap(next);
        if (frontier.empty()) break;
    }
    return out;
}

// ---------- Nx 子体素中心 -> 世界坐标 ----------
static inline Vector3 SubNCenterToWorld(
    const SubN& s,
    const Vector3& offset_vec,
    float voxel_size,
    int g_refine_scale)
{
    // 子体素中心(以 coarse voxel 为单位)： (sx + 0.5)/N
    const float gx = (float(s.sx) + 0.5f) *1.0f / g_refine_scale;
    const float gy = (float(s.sy) + 0.5f) *1.0f / g_refine_scale;
    const float gz = (float(s.sz) + 0.5f) *1.0f / g_refine_scale;

    return Vector3(
        gx * voxel_size + offset_vec.x(),
        gy * voxel_size + offset_vec.y(),
        gz * voxel_size + offset_vec.z());
}

struct SubGridNU16 {
    int minCx = 0, minCy = 0, minCz = 0;
    int maxCx = -1, maxCy = -1, maxCz = -1; // inclusive
    int sxSize = 0, sySize = 0, szSize = 0; // in sub-voxels
    std::vector<uint16_t> data;             // uint16 per sub-voxel
};

static bool ComputePatchAABB(const VoxelSet& patch, int& minx,int& miny,int& minz,int& maxx,int& maxy,int& maxz) {
    if (patch.empty()) return false;
    auto it = patch.begin();
    minx = maxx = it->x;
    miny = maxy = it->y;
    minz = maxz = it->z;
    for (const auto& v : patch) {
        minx = std::min(minx, v.x); maxx = std::max(maxx, v.x);
        miny = std::min(miny, v.y); maxy = std::max(maxy, v.y);
        minz = std::min(minz, v.z); maxz = std::max(maxz, v.z);
    }
    return true;
}

static inline bool SubNToLocalIndex(
    const SubN& s,
    const SubGridNU16& grid,
    int& lx, int& ly, int& lz,
    int g_refine_scale)
{
    const int cx = s.sx / g_refine_scale;
    const int cy = s.sy / g_refine_scale;
    const int cz = s.sz / g_refine_scale;

    if (cx < grid.minCx || cx > grid.maxCx) return false;
    if (cy < grid.minCy || cy > grid.maxCy) return false;
    if (cz < grid.minCz || cz > grid.maxCz) return false;

    const int scx = cx - grid.minCx;
    const int scy = cy - grid.minCy;
    const int scz = cz - grid.minCz;

    lx = scx * g_refine_scale + (s.sx % g_refine_scale);
    ly = scy * g_refine_scale + (s.sy % g_refine_scale);
    lz = scz * g_refine_scale + (s.sz % g_refine_scale);

    return (lx >= 0 && lx < grid.sxSize &&
            ly >= 0 && ly < grid.sySize &&
            lz >= 0 && lz < grid.szSize);
}

static inline size_t SubLocalFlatIndex(const SubGridNU16& g, int lx, int ly, int lz) {
    return (size_t)lx + (size_t)ly * (size_t)g.sxSize + (size_t)lz * (size_t)g.sxSize * (size_t)g.sySize;
}

static inline Vector3 CoarseCornerToWorld(
    int cx, int cy, int cz,          // coarse voxel corner integer coords
    float ox, float oy, float oz,    // local offset within voxel [0,1]
    const Vector3& offset_vec,
    float voxel_size)
{
    return Vector3(
        (float(cx) + ox) * voxel_size + offset_vec.x(),
        (float(cy) + oy) * voxel_size + offset_vec.y(),
        (float(cz) + oz) * voxel_size + offset_vec.z());
}

// ==============================
// Strict geometry: AABB vs Triangle (SAT) + Mesh BVH
// ==============================
struct AABB3 {
    Vector3 bmin;
    Vector3 bmax;
};

static inline AABB3 AabbFromTri(const Triangle& t) {
    AABB3 b;
    const float minx = std::min(t.a.x(), std::min(t.b.x(), t.c.x()));
    const float miny = std::min(t.a.y(), std::min(t.b.y(), t.c.y()));
    const float minz = std::min(t.a.z(), std::min(t.b.z(), t.c.z()));
    const float maxx = std::max(t.a.x(), std::max(t.b.x(), t.c.x()));
    const float maxy = std::max(t.a.y(), std::max(t.b.y(), t.c.y()));
    const float maxz = std::max(t.a.z(), std::max(t.b.z(), t.c.z()));
    b.bmin = Vector3(minx, miny, minz);
    b.bmax = Vector3(maxx, maxy, maxz);
    return b;
}

static inline AABB3 AabbUnion(const AABB3& a, const AABB3& b) {
    AABB3 r;
    r.bmin = Vector3(std::min(a.bmin.x(), b.bmin.x()),
                     std::min(a.bmin.y(), b.bmin.y()),
                     std::min(a.bmin.z(), b.bmin.z()));
    r.bmax = Vector3(std::max(a.bmax.x(), b.bmax.x()),
                     std::max(a.bmax.y(), b.bmax.y()),
                     std::max(a.bmax.z(), b.bmax.z()));
    return r;
}

static inline bool AabbOverlap(const AABB3& a, const AABB3& b) {
    if (a.bmax.x() < b.bmin.x() || a.bmin.x() > b.bmax.x()) return false;
    if (a.bmax.y() < b.bmin.y() || a.bmin.y() > b.bmax.y()) return false;
    if (a.bmax.z() < b.bmin.z() || a.bmin.z() > b.bmax.z()) return false;
    return true;
}

static inline Vector3 AabbCenter(const AABB3& b) { return (b.bmin + b.bmax) * 0.5f; }
static inline Vector3 AabbHalf  (const AABB3& b) { return (b.bmax - b.bmin) * 0.5f; }

static inline void FindMinMax(float x0, float x1, float x2, float& mn, float& mx) {
    mn = std::min(x0, std::min(x1, x2));
    mx = std::max(x0, std::max(x1, x2));
}

static inline bool AxisTestSAT(const Vector3& L, const Vector3& v0, const Vector3& v1, const Vector3& v2, const Vector3& half) {
    const float ax = std::fabs(L.x());
    const float ay = std::fabs(L.y());
    const float az = std::fabs(L.z());
    if (ax < 1e-8f && ay < 1e-8f && az < 1e-8f) return true;

    const float p0 = v0.dot(L);
    const float p1 = v1.dot(L);
    const float p2 = v2.dot(L);
    const float mn = std::min(p0, std::min(p1, p2));
    const float mx = std::max(p0, std::max(p1, p2));

    const float r = half.x() * ax + half.y() * ay + half.z() * az;
    return !(mn > r || mx < -r);
}

// Strict: AABB(center,half) intersects triangle (SAT)
static inline bool AabbIntersectsTriangleSAT(const Vector3& C, const Vector3& H, const Triangle& tri) {
    Vector3 v0 = tri.a - C;
    Vector3 v1 = tri.b - C;
    Vector3 v2 = tri.c - C;

    Vector3 e0 = v1 - v0;
    Vector3 e1 = v2 - v1;
    Vector3 e2 = v0 - v2;

    const Vector3 X(1.0f, 0.0f, 0.0f);
    const Vector3 Y(0.0f, 1.0f, 0.0f);
    const Vector3 Z(0.0f, 0.0f, 1.0f);

    // 9 axes = edge x axis
    if (!AxisTestSAT(e0.cross(X), v0, v1, v2, H)) return false;
    if (!AxisTestSAT(e0.cross(Y), v0, v1, v2, H)) return false;
    if (!AxisTestSAT(e0.cross(Z), v0, v1, v2, H)) return false;

    if (!AxisTestSAT(e1.cross(X), v0, v1, v2, H)) return false;
    if (!AxisTestSAT(e1.cross(Y), v0, v1, v2, H)) return false;
    if (!AxisTestSAT(e1.cross(Z), v0, v1, v2, H)) return false;

    if (!AxisTestSAT(e2.cross(X), v0, v1, v2, H)) return false;
    if (!AxisTestSAT(e2.cross(Y), v0, v1, v2, H)) return false;
    if (!AxisTestSAT(e2.cross(Z), v0, v1, v2, H)) return false;

    // 3 face normals of AABB: x,y,z
    float mn, mx;
    FindMinMax(v0.x(), v1.x(), v2.x(), mn, mx);
    if (mn > H.x() || mx < -H.x()) return false;
    FindMinMax(v0.y(), v1.y(), v2.y(), mn, mx);
    if (mn > H.y() || mx < -H.y()) return false;
    FindMinMax(v0.z(), v1.z(), v2.z(), mn, mx);
    if (mn > H.z() || mx < -H.z()) return false;

    // triangle plane normal
    Vector3 n = e0.cross(v2 - v0);
    if (!AxisTestSAT(n, v0, v1, v2, H)) return false;

    return true;
}

struct MeshBVHNode {
    AABB3 box;
    int left = -1;
    int right = -1;
    int start = 0;
    int count = 0; // >0 leaf
};

struct MeshBVH {
    std::vector<MeshBVHNode> nodes;
    std::vector<int> prim; // triangle indices
    int root = -1;
};

static inline int LongestAxis(const AABB3& b) {
    const float ex = b.bmax.x() - b.bmin.x();
    const float ey = b.bmax.y() - b.bmin.y();
    const float ez = b.bmax.z() - b.bmin.z();
    if (ex >= ey && ex >= ez) return 0;
    if (ey >= ex && ey >= ez) return 1;
    return 2;
}

static AABB3 ComputeBoundsRange(const TriangleMesh& mesh, const std::vector<int>& prim, int start, int count) {
    AABB3 b = AabbFromTri(mesh[prim[start]]);
    for (int i = 1; i < count; ++i) {
        b = AabbUnion(b, AabbFromTri(mesh[prim[start + i]]));
    }
    return b;
}

static int BuildBVHRec(MeshBVH& out, const TriangleMesh& mesh, int start, int count, int leafCount, int g_refine_scale) {
    MeshBVHNode n;
    n.start = start;
    n.count = count;
    n.box = ComputeBoundsRange(mesh, out.prim, start, count);

    const int idx = (int)out.nodes.size();
    out.nodes.push_back(n);

    if (count <= leafCount) return idx;

    const int axis = LongestAxis(n.box);
    const int mid = start + count / 2;

    auto centroid = [&](int triId) -> float {
        const Triangle& t = mesh[triId];
        const float cx = (t.a.x() + t.b.x() + t.c.x()) * (1.0f / g_refine_scale);
        const float cy = (t.a.y() + t.b.y() + t.c.y()) * (1.0f / g_refine_scale);
        const float cz = (t.a.z() + t.b.z() + t.c.z()) * (1.0f / g_refine_scale);
        return axis == 0 ? cx : (axis == 1 ? cy : cz);
    };

    std::nth_element(
        out.prim.begin() + start,
        out.prim.begin() + mid,
        out.prim.begin() + (start + count),
        [&](int ia, int ib) { return centroid(ia) < centroid(ib); });

    const int leftCount = mid - start;
    const int rightCount = count - leftCount;

    out.nodes[idx].count = 0; // interior
    out.nodes[idx].start = 0;

    const int L = BuildBVHRec(out, mesh, start, leftCount, leafCount, g_refine_scale);
    const int R = BuildBVHRec(out, mesh, mid, rightCount, leafCount, g_refine_scale);
    out.nodes[idx].left = L;
    out.nodes[idx].right = R;
    out.nodes[idx].box = AabbUnion(out.nodes[L].box, out.nodes[R].box);
    return idx;
}

static MeshBVH BuildMeshBVH_Local(const TriangleMesh& mesh, int g_refine_scale, int leafTriCount = 8) {
    MeshBVH bvh;
    bvh.prim.resize((int)mesh.size());
    for (int i = 0; i < (int)mesh.size(); ++i) bvh.prim[i] = i;
    bvh.nodes.reserve(std::max<size_t>(1, mesh.size() / std::max(1, leafTriCount)));
    if (!mesh.empty()) {
        bvh.root = BuildBVHRec(bvh, mesh, 0, (int)mesh.size(), std::max(1, leafTriCount), g_refine_scale);
    }
    return bvh;
}

static bool AabbIntersectsMeshBVH_Strict(
    const Vector3& C, const Vector3& H,
    const MeshBVH& bvh,
    const TriangleMesh& mesh)
{
    if (bvh.root < 0) return false;
    AABB3 q;
    q.bmin = Vector3(C.x() - H.x(), C.y() - H.y(), C.z() - H.z());
    q.bmax = Vector3(C.x() + H.x(), C.y() + H.y(), C.z() + H.z());

    int stack[256];
    int sp = 0;
    stack[sp++] = bvh.root;

    while (sp) {
        const int ni = stack[--sp];
        const MeshBVHNode& node = bvh.nodes[ni];
        if (!AabbOverlap(q, node.box)) continue;

        if (node.count > 0) {
            for (int i = 0; i < node.count; ++i) {
                const int triId = bvh.prim[node.start + i];
                if (AabbIntersectsTriangleSAT(C, H, mesh[triId])) return true;
            }
        } else {
            if (node.left >= 0) stack[sp++] = node.left;
            if (node.right >= 0) stack[sp++] = node.right;
        }
    }
    return false;
}

static inline bool RayIntersectsTriangle_MT(
    const Vector3& orig,
    const Vector3& dir,
    const Triangle& tri,
    float& outT)
{
    // Möller–Trumbore
    const Vector3 v0v1 = tri.b - tri.a;
    const Vector3 v0v2 = tri.c - tri.a;
    const Vector3 pvec = dir.cross(v0v2);
    const float det = v0v1.dot(pvec);

    // 近似平行
    if (std::fabs(det) < 1e-8f) return false;
    const float invDet = 1.0f / det;

    const Vector3 tvec = orig - tri.a;
    const float u = tvec.dot(pvec) * invDet;
    if (u < -1e-6f || u > 1.0f + 1e-6f) return false;

    const Vector3 qvec = tvec.cross(v0v1);
    const float v = dir.dot(qvec) * invDet;
    if (v < -1e-6f || u + v > 1.0f + 1e-6f) return false;

    const float t = v0v2.dot(qvec) * invDet;
    if (t <= 1e-6f) return false; // 只计射线前方交点

    outT = t;
    return true;
}

static int RaycastCountIntersectionsBVH(
    const Vector3& orig,
    const Vector3& dir,
    const MeshBVH& bvh,
    const TriangleMesh& mesh)
{
    if (bvh.root < 0) return 0;

    // 射线-AABB 相交测试（slabs）
    auto RayHitsAabb = [&](const AABB3& box) -> bool {
        float tmin = -std::numeric_limits<float>::infinity();
        float tmax =  std::numeric_limits<float>::infinity();

        auto slab = [&](float o, float d, float bmin, float bmax) -> bool {
            if (std::fabs(d) < 1e-12f) {
                return (o >= bmin && o <= bmax);
            }
            const float inv = 1.0f / d;
            float t1 = (bmin - o) * inv;
            float t2 = (bmax - o) * inv;
            if (t1 > t2) std::swap(t1, t2);
            tmin = std::max(tmin, t1);
            tmax = std::min(tmax, t2);
            return tmax >= tmin;
        };

        if (!slab(orig.x(), dir.x(), box.bmin.x(), box.bmax.x())) return false;
        if (!slab(orig.y(), dir.y(), box.bmin.y(), box.bmax.y())) return false;
        if (!slab(orig.z(), dir.z(), box.bmin.z(), box.bmax.z())) return false;

        // 只关心前向
        return tmax > 1e-6f;
    };

    // 遍历 BVH
    int stack[256];
    int sp = 0;
    stack[sp++] = bvh.root;

    int hits = 0;

    while (sp) {
        const int ni = stack[--sp];
        const MeshBVHNode& node = bvh.nodes[ni];
        if (!RayHitsAabb(node.box)) continue;

        if (node.count > 0) {
            for (int i = 0; i < node.count; ++i) {
                const int triId = bvh.prim[node.start + i];
                float t;
                if (RayIntersectsTriangle_MT(orig, dir, mesh[triId], t)) {
                    ++hits;
                }
            }
        } else {
            if (node.left >= 0) stack[sp++] = node.left;
            if (node.right >= 0) stack[sp++] = node.right;
        }
    }

    return hits;
}

static bool IsPointInsideMeshBVH(
    const Vector3& p,
    const MeshBVH& bvh,
    const TriangleMesh& mesh)
{
    // 固定非轴对齐方向，避免退化
    Vector3 dir(1.0f, 0.37f, 0.11f);
    const float n = dir.norm();
    if (n > 1e-12f) dir = dir * (1.0f / n);

    const int cnt = RaycastCountIntersectionsBVH(p, dir, bvh, mesh);
    return (cnt & 1) == 1;
}

// 子体素小立方体占用测试（近似但比“薄壳”强很多）
// - 采样：中心 + 8角点
// - 再补：12条棱与 mesh 是否相交（用 SegmentCollidesWithMesh）
static bool IsSubCellOccupiedByMesh(
    const Voxel& coarseCell,
    int dx, int dy, int dz,
    const TriangleMesh& mesh,
    const MeshBVH& bvh,
    const Vector3& offset_vec,
    float voxel_size,
    double eps_world,
    int g_refine_scale)
{
    const float s0x = float(dx) * 1.0f / g_refine_scale;
    const float s0y = float(dy) * 1.0f / g_refine_scale;
    const float s0z = float(dz) * 1.0f / g_refine_scale;
    const float s1x = float(dx + 1) * 1.0f / g_refine_scale;
    const float s1y = float(dy + 1) * 1.0f / g_refine_scale;
    const float s1z = float(dz + 1) * 1.0f / g_refine_scale;

    const float xs[2] = { s0x, s1x };
    const float ys[2] = { s0y, s1y };
    const float zs[2] = { s0z, s1z };

    Vector3 corners[8];
    int idx = 0;
    for (int iz = 0; iz < 2; ++iz)
    for (int iy = 0; iy < 2; ++iy)
    for (int ix = 0; ix < 2; ++ix) {
        corners[idx++] = CoarseCornerToWorld(
            coarseCell.x, coarseCell.y, coarseCell.z,
            xs[ix], ys[iy], zs[iz],
            offset_vec, voxel_size);
    }

    float minx = corners[0].x(), miny = corners[0].y(), minz = corners[0].z();
    float maxx = minx, maxy = miny, maxz = minz;
    for (int i = 1; i < 8; ++i) {
        minx = std::min(minx, corners[i].x());
        miny = std::min(miny, corners[i].y());
        minz = std::min(minz, corners[i].z());
        maxx = std::max(maxx, corners[i].x());
        maxy = std::max(maxy, corners[i].y());
        maxz = std::max(maxz, corners[i].z());
    }
    const float inf = float(std::max(0.0, eps_world * 1.0));
    AABB3 box;
    box.bmin = Vector3(minx - inf, miny - inf, minz - inf);
    box.bmax = Vector3(maxx + inf, maxy + inf, maxz + inf);

    const Vector3 C = AabbCenter(box);
    const Vector3 H = AabbHalf(box);

    if (AabbIntersectsMeshBVH_Strict(C, H, bvh, mesh)) {
        return true;
    }
    return false;
}

static bool IsSubCellOccupiedByMesh(
    const Voxel& coarseCell,     // coarse voxel index
    int dx, int dy, int dz,      // sub index in {0,1,2}
    const TriangleMesh& mesh,
    const Vector3& offset_vec,
    float voxel_size,
    double eps_world,
    int g_refine_scale)
{
    static const TriangleMesh* s_meshPtr = nullptr;
    static MeshBVH s_bvh;

    if (s_meshPtr != &mesh) {
        s_meshPtr = &mesh;
        s_bvh = BuildMeshBVH_Local(mesh, g_refine_scale, /*leafTriCount=*/8);
        LogPathDebug("[RefineBVH] rebuild BVH for mesh, tris=" + std::to_string(mesh.size()) +
                     " nodes=" + std::to_string(s_bvh.nodes.size()));
    }

    return IsSubCellOccupiedByMesh(
        coarseCell, dx, dy, dz,
        mesh, s_bvh,
        offset_vec, voxel_size, eps_world, g_refine_scale);
}

// 提取：在 patch 内的“障碍表面 coarse voxel”（6 邻域有非障碍）
static VoxelSet ExtractObstacleSurfaceInPatch(
    const VoxelSet& obstacles,      // 全局 coarse 障碍
    const VoxelSet& patch,          // refine 范围
    int xsize, int ysize, int zsize)
{
    VoxelSet surf;
    surf.reserve(patch.size());
    for (const auto& v : patch) {
        if (obstacles.find(v) == obstacles.end()) continue;

        auto n6 = VoxelNeighborhood::Get6FaceNeighbors(v);
        bool isSurf = false;
        for (const auto& nb : n6) {
            if (!VoxelUtils::IsInBounds(nb, xsize, ysize, zsize)) {
                // 贴外边的障碍也算“表面”
                isSurf = true;
                break;
            }
            if (obstacles.find(nb) == obstacles.end()) {
                // 邻居不是障碍 → 在障碍外表面
                isSurf = true;
                break;
            }
        }
        if (isSurf) {
            surf.insert(v);
        }
    }
    return surf;
}

// 生成 patch 内子体素标记：对“coarse 障碍体素”做细分占用；非障碍体素默认全 free。
// 这样就能实现：coarse 标障碍，但只有占用到的子体素被标障碍。
static SubGridNU16 BuildSubTypesU16_ByMeshOccupancyInPatch(
    const VoxelSet& patch_coarse,
    const VoxelSet& obstacles_coarse,     // 你的 obst（或 pure_obst）
    const TriangleMesh& sceneMesh,
    const Vector3& offset_vec,
    float voxel_size,
    double eps_world,
    int g_refine_scale)
{
    SubGridNU16 g;
    int minx, miny, minz, maxx, maxy, maxz;
    if (!ComputePatchAABB(patch_coarse, minx, miny, minz, maxx, maxy, maxz)) return g;

    g.minCx = minx; g.minCy = miny; g.minCz = minz;
    g.maxCx = maxx; g.maxCy = maxy; g.maxCz = maxz;
    g.sxSize = g_refine_scale * (g.maxCx - g.minCx + 1);
    g.sySize = g_refine_scale * (g.maxCy - g.minCy + 1);
    g.szSize = g_refine_scale * (g.maxCz - g.minCz + 1);

    const size_t total = (size_t)g.sxSize * (size_t)g.sySize * (size_t)g.szSize;
    g.data.assign(total, uint16_t(0));

    const uint16_t kObs = U16_MakePureObstacle();
    const MeshBVH subTypesBVH = BuildMeshBVH_Local(sceneMesh, g_refine_scale, /*leafTriCount=*/8);
    LogPathDebug("[RefineBVH] BuildSubTypes local BVH tris=" + std::to_string(sceneMesh.size()) +
                 " nodes=" + std::to_string(subTypesBVH.nodes.size()));

    // 只对 coarse 障碍体素做细判（非障碍体素全free，省很多时间）
    int freeCount = 0;
    std::vector<Voxel> occupiedCoarse;
    occupiedCoarse.reserve(patch_coarse.size());
    for (const auto& c : patch_coarse) {
        if (obstacles_coarse.find(c) == obstacles_coarse.end()) {
            freeCount++;
            continue;
        }
        occupiedCoarse.push_back(c);
    }

    const unsigned hw = std::thread::hardware_concurrency();
    const size_t workerCount = std::max<size_t>(1, std::min<size_t>(
        occupiedCoarse.size(),
        hw == 0 ? 4u : hw));
    std::atomic<size_t> nextIndex{0};
    std::vector<std::thread> workers;
    workers.reserve(workerCount);

    auto worker = [&]() {
        for (;;) {
            const size_t idxVoxel = nextIndex.fetch_add(1, std::memory_order_relaxed);
            if (idxVoxel >= occupiedCoarse.size()) break;

            const Voxel& c = occupiedCoarse[idxVoxel];
            for (int dz = 0; dz < g_refine_scale; ++dz)
            for (int dy = 0; dy < g_refine_scale; ++dy)
            for (int dx = 0; dx < g_refine_scale; ++dx) {
                const bool occ = IsSubCellOccupiedByMesh(
                    c, dx, dy, dz,
                    sceneMesh, subTypesBVH,
                    offset_vec,
                    voxel_size,
                    eps_world,
                    g_refine_scale);

                if (!occ) continue;

                SubN s(c.x * g_refine_scale + dx, c.y * g_refine_scale + dy, c.z * g_refine_scale + dz);
                int lx, ly, lz;
                if (!SubNToLocalIndex(s, g, lx, ly, lz, g_refine_scale)) continue;
                g.data[SubLocalFlatIndex(g, lx, ly, lz)] = kObs;
            }
        }
    };

    for (size_t i = 0; i < workerCount; ++i) {
        workers.emplace_back(worker);
    }
    for (auto& t : workers) {
        t.join();
    }

    LogPathDebug("[RefineBVH] BuildSubTypesU16_ByMeshOccupancyInPatch: patch coarse voxels=" + std::to_string(patch_coarse.size()) +
                 " occupied coarse voxels=" + std::to_string(occupiedCoarse.size()) +
                 " free coarse voxels=" + std::to_string(freeCount) +
                 " workers=" + std::to_string(workerCount) +
                 " subvoxels per coarse=" + std::to_string(g_refine_scale * g_refine_scale * g_refine_scale) +
                 " total subvoxels=" + std::to_string(total));

    return g;
}

static inline bool IsSubNBlocked_BySubTypesU16(
    const SubN& s,
    const VoxelSet& patch_coarse,
    const SubGridNU16& subTypes,
    const VoxelSet& obstacles_inner,
    int xsize, int ysize, int zsize,
    int g_refine_scale)
{
    if (!IsSubNInBounds(s, xsize, ysize, zsize, g_refine_scale)) return true;

    Voxel c = SubNToCoarse(s, g_refine_scale);
    if (patch_coarse.find(c) == patch_coarse.end()) return true; // patch 外不可走

    if (obstacles_inner.find(c) != obstacles_inner.end()) return true; // patch 内的 coarse 障碍直接不可走

    int lx, ly, lz;
    if (!SubNToLocalIndex(s, subTypes, lx, ly, lz, g_refine_scale)) return true;

    const uint16_t t = subTypes.data[SubLocalFlatIndex(subTypes, lx, ly, lz)];
    return U16_IsPureObstacle(t);
}

static std::vector<SubN> AStarSubNPatch6_MultiStartGoal(
    const std::vector<SubN>& starts,
    const std::vector<SubN>& goals,
    const VoxelSet& patch_coarse,
    const SubGridNU16& subTypes,
    const VoxelSet& obstacles_inner,
    int xsize, int ysize, int zsize,
    double threshold_coarse_units,
    int g_refine_scale,
    size_t max_expand = 2'000'000)
{
    if (starts.empty() || goals.empty()) return {};

    std::unordered_set<SubN, SubN::Hash> goalset;
    goalset.reserve(goals.size() * 2);
    for (const auto& g : goals) goalset.insert(g);

    struct Node { SubN v; double g; double f; };
    struct Cmp { bool operator()(const Node& a, const Node& b) const { return a.f > b.f; } };
    std::priority_queue<Node, std::vector<Node>, Cmp> open;
    std::unordered_map<SubN, double, SubN::Hash> gbest;
    std::unordered_map<SubN, SubN, SubN::Hash> parent;

    auto h = [&](const SubN& /*v*/) { return 0.0; };

    for (const auto& s : starts) {
        if (IsSubNBlocked_BySubTypesU16(s, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) continue;
        if (gbest.find(s) != gbest.end()) continue;
        gbest[s] = 0.0;
        parent[s] = s;
        open.push(Node{ s, 0.0, h(s) });
    }

    static const int dirs[6][3] = {
        { 1, 0, 0}, {-1, 0, 0},
        { 0, 1, 0}, { 0,-1, 0},
        { 0, 0, 1}, { 0, 0,-1}
    };

    size_t expanded = 0;
    while (!open.empty()) {
        Node cur = open.top(); open.pop();
        if (++expanded > max_expand) break;

        auto itg = gbest.find(cur.v);
        if (itg == gbest.end() || cur.g > itg->second) continue;
        if (cur.g > threshold_coarse_units) continue;

        if (goalset.find(cur.v) != goalset.end()) {
            std::vector<SubN> path;
            SubN t = cur.v;
            path.push_back(t);
            while (true) {
                auto itp = parent.find(t);
                if (itp == parent.end()) break;
                const SubN& p = itp->second;
                if (p == t) break;
                t = p;
                path.push_back(t);
            }
            std::reverse(path.begin(), path.end());
            return path;
        }

        for (int k = 0; k < 6; ++k) {
            SubN nxt(cur.v.sx + dirs[k][0], cur.v.sy + dirs[k][1], cur.v.sz + dirs[k][2]);
            if (IsSubNBlocked_BySubTypesU16(nxt, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) continue;

            const double step = 1.0f / g_refine_scale;
            const double ng = cur.g + step;

            auto it = gbest.find(nxt);
            if (it == gbest.end() || ng < it->second) {
                gbest[nxt] = ng;
                parent[nxt] = cur.v;
                open.push(Node{ nxt, ng, ng + h(nxt) });
            }
        }
    }

    return {};
}

// 边界体素 -> Nx seed：用中心子体素（可扩展为周围多个）
static std::vector<SubN> BoundaryToSubNSeeds_FreeInSubGrid(
    const VoxelSet& boundary,
    const VoxelSet& patch_coarse,
    const SubGridNU16& subTypes,
    const VoxelSet& obstacles_inner,
    int xsize, int ysize, int zsize,
    int g_refine_scale)
{
    std::vector<SubN> seeds;
    seeds.reserve(boundary.size() * 10);

    for (const auto& v : boundary) {
        // 展开该 coarse voxel 的 scale^N 子体素
        for (int dz = 0; dz < g_refine_scale; ++dz)
        for (int dy = 0; dy < g_refine_scale; ++dy)
        for (int dx = 0; dx < g_refine_scale; ++dx) {
            SubN s(v.x * g_refine_scale + dx, v.y * g_refine_scale + dy, v.z * g_refine_scale + dz);
            if (!IsSubNBlocked_BySubTypesU16(s, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) {
                seeds.push_back(s);
            }
        }
    }

    std::sort(seeds.begin(), seeds.end(), [](const SubN& a, const SubN& b){
        if (a.sx != b.sx) return a.sx < b.sx;
        if (a.sy != b.sy) return a.sy < b.sy;
        return a.sz < b.sz;
    });
    seeds.erase(std::unique(seeds.begin(), seeds.end(), [](const SubN& a, const SubN& b){
        return a.sx==b.sx && a.sy==b.sy && a.sz==b.sz;
    }), seeds.end());

    return seeds;
}

static std::vector<Voxel> SampleBoundarySpatialBuckets_Local(const VoxelSet& b, int bx, int by, int bz)
{
    std::vector<Voxel> out;
    if (b.empty()) return out;
    if (bx < 1) bx = 1; if (by < 1) by = 1; if (bz < 1) bz = 1;

    int minx, miny, minz, maxx, maxy, maxz;
    auto it0 = b.begin();
    minx = maxx = it0->x; miny = maxy = it0->y; minz = maxz = it0->z;
    for (const auto& v : b) {
        minx = std::min(minx, v.x); maxx = std::max(maxx, v.x);
        miny = std::min(miny, v.y); maxy = std::max(maxy, v.y);
        minz = std::min(minz, v.z); maxz = std::max(maxz, v.z);
    }

    const int sx = std::max(1, maxx - minx + 1);
    const int sy = std::max(1, maxy - miny + 1);
    const int sz = std::max(1, maxz - minz + 1);

    const int nb = bx * by * bz;
    out.resize(nb);
    std::vector<char> filled(nb, 0);

    auto bucketIndex = [&](const Voxel& v) -> int {
        int ix = (v.x - minx) * bx / sx; if (ix >= bx) ix = bx - 1;
        int iy = (v.y - miny) * by / sy; if (iy >= by) iy = by - 1;
        int iz = (v.z - minz) * bz / sz; if (iz >= bz) iz = bz - 1;
        return ix + iy * bx + iz * bx * by;
    };

    for (const auto& v : b) {
        int id = bucketIndex(v);
        if (!filled[id]) { out[id] = v; filled[id] = 1; }
    }

    std::vector<Voxel> compact;
    compact.reserve(nb);
    for (int i = 0; i < nb; ++i) if (filled[i]) compact.push_back(out[i]);
    if (compact.empty()) compact.push_back(*b.begin());
    return compact;
}

static std::pair<Voxel, Voxel> FindClosestPair_Approx(
    const std::vector<Voxel>& aSamp,
    const std::vector<Voxel>& bSamp)
{
    double best = std::numeric_limits<double>::infinity();
    Voxel bestA, bestB;

    for (const auto& a : aSamp) {
        for (const auto& b : bSamp) {
            const double dx = double(a.x - b.x);
            const double dy = double(a.y - b.y);
            const double dz = double(a.z - b.z);
            const double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 < best) {
                best = d2;
                bestA = a;
                bestB = b;
            }
        }
    }
    return {bestA, bestB};
}

static inline bool InAABB(const Voxel& v, int minx,int miny,int minz,int maxx,int maxy,int maxz)
{
    return v.x >= minx && v.x <= maxx &&
           v.y >= miny && v.y <= maxy &&
           v.z >= minz && v.z <= maxz;
}

static VoxelSet FilterSetByAABB(const VoxelSet& s, int minx,int miny,int minz,int maxx,int maxy,int maxz)
{
    VoxelSet out;
    for (const auto& v : s) if (InAABB(v,minx,miny,minz,maxx,maxy,maxz)) out.insert(v);
    return out;
}

static TriangleMesh FilterMeshToWorldAABB_Local(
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
        if (overlap) out.push_back(tri);
    }
    return out;
}

// 算法
struct MRNode {
    uint8_t level; // 0=coarse, 1=fine(2x)
    int x, y, z;   // coarse: [0,xsize) ; fine: [0,2*xsize)
    bool operator==(const MRNode& o) const {
        return level==o.level && x==o.x && y==o.y && z==o.z;
    }
    struct Hash {
        size_t operator()(const MRNode& n) const noexcept {
            size_t h = 1469598103934665603ull;
            auto mix = [&](size_t a) { h ^= a + 0x9e3779b97f4a7c15ull + (h<<6) + (h>>2); };
            mix((size_t)n.level);
            mix((size_t)n.x);
            mix((size_t)n.y);
            mix((size_t)n.z);
            return h;
        }
    };
};

static inline Voxel MRToCoarse(const MRNode& n) {
    if (n.level == 0) return Voxel(n.x,n.y,n.z);
    return Voxel(n.x/2, n.y/2, n.z/2);
}

static inline bool IsMRInBounds(const MRNode& n, int xsize,int ysize,int zsize) {
    if (n.level == 0) return VoxelUtils::IsInBounds(Voxel(n.x,n.y,n.z), xsize, ysize, zsize);
    return (n.x>=0 && n.x<2*xsize && n.y>=0 && n.y<2*ysize && n.z>=0 && n.z<2*zsize);
}

static inline double MRHeuristicCoarseUnits(const MRNode& a, const MRNode& b) {
    // 用 “coarse坐标系中的浮点位置”算欧式距离，保证不高估
    auto pos = [&](const MRNode& n) -> Vector3 {
        if (n.level == 0) return Vector3(float(n.x)+0.5f, float(n.y)+0.5f, float(n.z)+0.5f);
        return Vector3((float(n.x)+0.5f)/2.0f, (float(n.y)+0.5f)/2.0f, (float(n.z)+0.5f)/2.0f);
    };
    Vector3 pa = pos(a), pb = pos(b);
    const double dx = double(pb.x() - pa.x());
    const double dy = double(pb.y() - pa.y());
    const double dz = double(pb.z() - pa.z());
    return std::sqrt(dx*dx + dy*dy + dz*dz);
}

static inline bool IsDiagonalCornerCutBlocked(
    const Voxel& from,
    const Voxel& to,
    const VoxelSet& obstacles)
{
    const int dx = to.x - from.x;
    const int dy = to.y - from.y;
    const int dz = to.z - from.z;

    const int adx = std::abs(dx);
    const int ady = std::abs(dy);
    const int adz = std::abs(dz);

    // 只处理 26 邻域一步
    if (adx > 1 || ady > 1 || adz > 1) return true;

    const int sum = adx + ady + adz;
    if (sum <= 1) return false; // 6邻域不可能穿角

    // 对角移动：要求对应的“轴向相邻格”都不是障碍
    // 2D对角：检查两个轴向邻居
    // 3D对角：检查三个轴向邻居
    if (adx == 1) {
        Voxel vx(from.x + dx, from.y, from.z);
        if (obstacles.find(vx) != obstacles.end()) return true;
    }
    if (ady == 1) {
        Voxel vy(from.x, from.y + dy, from.z);
        if (obstacles.find(vy) != obstacles.end()) return true;
    }
    if (adz == 1) {
        Voxel vz(from.x, from.y, from.z + dz);
        if (obstacles.find(vz) != obstacles.end()) return true;
    }

    return false;
}

static std::vector<Voxel> MRPathToCoarseCompressed(const std::vector<MRNode>& mrpath)
{
    std::vector<Voxel> out;
    out.reserve(mrpath.size());
    for (const auto& n : mrpath) {
        Voxel c = MRToCoarse(n);
        if (out.empty() || !(out.back() == c)) out.push_back(c);
    }
    return out;
}
// -------------------------------------------------------------------

// ====== 统一的调试输出开关（只写文件，不打控制台）======
static inline std::string B2S(bool v) { return v ? "1" : "0"; }

static inline void LogVoxelSetAABB(const char* tag, const VoxelSet& s) {
    if (s.empty()) {
        LogPathDebug(std::string(tag) + " empty");
        return;
    }
    int minx, miny, minz, maxx, maxy, maxz;
    auto it = s.begin();
    minx = maxx = it->x; miny = maxy = it->y; minz = maxz = it->z;
    for (const auto& v : s) {
        minx = std::min(minx, v.x); maxx = std::max(maxx, v.x);
        miny = std::min(miny, v.y); maxy = std::max(maxy, v.y);
        minz = std::min(minz, v.z); maxz = std::max(maxz, v.z);
    }
    LogPathDebug(std::string(tag) + " size=" + std::to_string(s.size()) +
        " AABB=[(" + std::to_string(minx) + "," + std::to_string(miny) + "," + std::to_string(minz) + ")-(" +
                      std::to_string(maxx) + "," + std::to_string(maxy) + "," + std::to_string(maxz) + ")]");
}

static inline void LogSubGridInfo(const char* tag, const SubGridNU16& g) {
    LogPathDebug(std::string(tag) +
        " coarseAABB=[(" + std::to_string(g.minCx) + "," + std::to_string(g.minCy) + "," + std::to_string(g.minCz) + ")-(" +
                         std::to_string(g.maxCx) + "," + std::to_string(g.maxCy) + "," + std::to_string(g.maxCz) + ")]" +
        " subSize=(" + std::to_string(g.sxSize) + "," + std::to_string(g.sySize) + "," + std::to_string(g.szSize) + ")" +
        " data=" + std::to_string(g.data.size()));
}

// 统计 subTypes：多少是纯障碍
static inline void LogSubTypesStats(const char* tag, const SubGridNU16& g) {
    if (g.data.empty()) {
        LogPathDebug(std::string(tag) + " subTypes empty");
        return;
    }
    size_t obs = 0;
    for (uint16_t v : g.data) {
        if (U16_IsPureObstacle(v)) ++obs;
    }
    LogPathDebug(std::string(tag) + " subTypes stats: total=" + std::to_string(g.data.size()) +
                 " pureObs=" + std::to_string(obs) +
                 " free=" + std::to_string(g.data.size() - obs) +
                 " obsRatio=" + std::to_string(double(obs) / double(g.data.size())));
}

static inline double CoarseUnitsLenOfSubPath(const std::vector<SubN>& spath, int g_refine_scale) {
    if (spath.size() < 2) return 0.0;
    return double(spath.size() - 1) * (1.0 / g_refine_scale);
}

static void DumpRefinePathWorldToLog(
    const std::vector<SubN>& spath,
    const Vector3& offset_vec,
    float voxel_size,
    int g_refine_scale)
{
    LogPathDebug("======================================");
    LogPathDebug("[REFINE_PATH_WORLD] BEGIN n=" + std::to_string(spath.size()));

    for (size_t i = 0; i < spath.size(); ++i) {
        const Vector3 Pw = SubNCenterToWorld(spath[i], offset_vec, voxel_size, g_refine_scale);
        LogPathDebug("[REFINE_PATH_WORLD] i=" + std::to_string(i) +
                     " world=(" + std::to_string(Pw.x()) + "," +
                                   std::to_string(Pw.y()) + "," +
                                   std::to_string(Pw.z()) + ")");
    }

    LogPathDebug("[REFINE_PATH_WORLD] END");
    LogPathDebug("======================================");
}


// ==========================
// MixedRes: coarse + Nx fine（patch内）
// ==========================

struct MRNodeN {
    uint8_t level; // 0=coarse, 1=fine(Nx)
    int x, y, z;   // coarse: [0,xsize) ; fine: [0,N*xsize)
    bool operator==(const MRNodeN& o) const { return level==o.level && x==o.x && y==o.y && z==o.z; }
    struct Hash {
        size_t operator()(const MRNodeN& n) const noexcept {
            size_t h = 1469598103934665603ull;
            auto mix = [&](size_t a) { h ^= a + 0x9e3779b97f4a7c15ull + (h<<6) + (h>>2); };
            mix((size_t)n.level); mix((size_t)n.x); mix((size_t)n.y); mix((size_t)n.z);
            return h;
        }
    };
};

static inline Voxel MRNToCoarse(const MRNodeN& n, int g_refine_scale) {
    if (n.level == 0) return Voxel(n.x,n.y,n.z);
    return Voxel(n.x/g_refine_scale, n.y/g_refine_scale, n.z/g_refine_scale);
}

static inline Vector3 MRNPosCoarseUnits(const MRNodeN& n, int g_refine_scale) {
    if (n.level == 0) {
        // coarse voxel center
        return Vector3(float(n.x) + 0.5f,
                       float(n.y) + 0.5f,
                       float(n.z) + 0.5f);
    } else {
        // fine subvoxel center, 单位仍是 coarse
        return Vector3((float(n.x) + 0.5f) / g_refine_scale,
                       (float(n.y) + 0.5f) / g_refine_scale,
                       (float(n.z) + 0.5f) / g_refine_scale);
    }
}

static inline SubN MRNToSubN(const MRNodeN& n) {
    return SubN(n.x, n.y, n.z);
}

static inline bool IsMRNInBounds(const MRNodeN& n, int xsize,int ysize,int zsize, int g_refine_scale) {
    if (n.level == 0) return VoxelUtils::IsInBounds(Voxel(n.x,n.y,n.z), xsize, ysize, zsize);
    return (n.x>=0 && n.x<g_refine_scale*xsize && n.y>=0 && n.y<g_refine_scale*ysize && n.z>=0 && n.z<g_refine_scale*zsize);
}

static std::vector<MRNodeN> BoundaryToMRNSeeds(
    const VoxelSet& boundary,
    const VoxelSet& obstacles_pure,
    const VoxelSet& patch_coarse_x,
    const SubGridNU16& subTypes,
    const VoxelSet& obstacles_inner,
    int xsize,int ysize,int zsize,
    int g_refine_scale)
{
    std::vector<MRNodeN> out;
    out.reserve(boundary.size() * 10);

    for (const auto& v : boundary) {
        // coarse seed（必须free）
        if (obstacles_pure.find(v) == obstacles_pure.end()) {
            out.push_back(MRNodeN{0, v.x, v.y, v.z});
        }

        // patch 内：加 Nx 子体素 seeds（只加 free 的）
        if (patch_coarse_x.find(v) != patch_coarse_x.end()) {
            for (int dz=0; dz<g_refine_scale; ++dz)
            for (int dy=0; dy<g_refine_scale; ++dy)
            for (int dx=0; dx<g_refine_scale; ++dx) {
                SubN s(v.x*g_refine_scale+dx, v.y*g_refine_scale+dy, v.z*g_refine_scale+dz);
                if (!IsSubNBlocked_BySubTypesU16(s, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) {
                    out.push_back(MRNodeN{1, s.sx, s.sy, s.sz});
                }
            }
        }
    }

    std::sort(out.begin(), out.end(), [](const MRNodeN& a, const MRNodeN& b){
        if (a.level != b.level) return a.level < b.level;
        if (a.x != b.x) return a.x < b.x;
        if (a.y != b.y) return a.y < b.y;
        return a.z < b.z;
    });
    out.erase(std::unique(out.begin(), out.end(), [](const MRNodeN& a, const MRNodeN& b){
        return a.level==b.level && a.x==b.x && a.y==b.y && a.z==b.z;
    }), out.end());

    return out;
}

static std::vector<Voxel> MRNPathToCoarseCompressed(const std::vector<MRNodeN>& path, int g_refine_scale)
{
    std::vector<Voxel> out;
    out.reserve(path.size());
    for (const auto& n : path) {
        Voxel c = MRNToCoarse(n, g_refine_scale);
        if (out.empty() || !(out.back() == c)) out.push_back(c);
    }
    return out;
}

static inline bool IsFineStepValid_NoCornerCut_SubN(
    const SubN& a,
    const SubN& b,
    const VoxelSet& patch_coarse,
    const SubGridNU16& subTypes,
    const VoxelSet& obstacles_inner,
    int xsize, int ysize, int zsize,
    int g_refine_scale)
{
    const int dx = b.sx - a.sx;
    const int dy = b.sy - a.sy;
    const int dz = b.sz - a.sz;
    const int adx = std::abs(dx), ady = std::abs(dy), adz = std::abs(dz);
    if (adx > 1 || ady > 1 || adz > 1) return false;
    if (adx == 0 && ady == 0 && adz == 0) return false;

    // 终点必须可走
    if (IsSubNBlocked_BySubTypesU16(b, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) return false;

    const int sum = adx + ady + adz;
    if (sum <= 1) return true; // 6邻域，不会穿角

    // 对角步：要求对应轴向一步都可走
    if (adx == 1) {
        SubN ax(a.sx + (dx > 0 ? 1 : -1), a.sy, a.sz);
        if (IsSubNBlocked_BySubTypesU16(ax, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) return false;
    }
    if (ady == 1) {
        SubN ay(a.sx, a.sy + (dy > 0 ? 1 : -1), a.sz);
        if (IsSubNBlocked_BySubTypesU16(ay, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) return false;
    }
    if (adz == 1) {
        SubN az(a.sx, a.sy, a.sz + (dz > 0 ? 1 : -1));
        if (IsSubNBlocked_BySubTypesU16(az, patch_coarse, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) return false;
    }

    return true;
}

static std::vector<MRNodeN> filterNxVoxel(
    const std::vector<MRNodeN>& goals,
    const VoxelSet& patch_coarse_x,
    const SubGridNU16& subTypes,
    const VoxelSet& obstacles_inner,
    int xsize, int ysize, int zsize,
    int g_refine_scale
) {
    std::vector<MRNodeN> goals_clean;
    goals_clean.reserve(goals.size());

    for (const auto& goal : goals) {
        // coarse level 的直接保留
        if (goal.level == 0) {
            goals_clean.push_back(goal);
            continue;
        }

        // fine level (Nx)：检查这个子体素本身是否被 mesh 占用
        SubN s(goal.x, goal.y, goal.z);
        
        // 如果这个 Nx 子体素本身是障碍，就过滤掉
        if (IsSubNBlocked_BySubTypesU16(s, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) {
            continue;  // 丢弃这个 goal
        }

        // 否则保留
        goals_clean.push_back(goal);
    }

    LogPathDebug("[RefineNx][Goals Filter] original goals=" + std::to_string(goals.size()) +
                 " after filter=" + std::to_string(goals_clean.size()));

    return goals_clean;
}

static std::vector<MRNodeN> FilterGoalsByMeshIntersection(
    const std::vector<MRNodeN>& goals,
    const TriangleMesh* GlobalMesh,
    const TriangleMesh* mesh,
    const Vector3& offset_vec,
    float voxel_size,
    double eps_world,
    int g_refine_scale,
    const VoxelSet& obstacles_pure,   // 新增：用来判断空气体素
    int xsize, int ysize, int zsize)  // 新增：bounds
{
    std::vector<MRNodeN> out;
    out.reserve(goals.size());
    if (!mesh) return out;
    std::unordered_map<Voxel, std::pair<float, float>, Voxel::Hash> air_side_cache;
    air_side_cache.reserve(std::max<size_t>(goals.size() * 2, 256));

    // --- 零件 BVH（用来判“必须相交”） ---
    static const TriangleMesh* s_partPtr = nullptr;
    static MeshBVH s_partBVH;
    if (s_partPtr != mesh) {
        s_partPtr = mesh;
        s_partBVH = BuildMeshBVH_Local(*mesh, g_refine_scale, /*leafTriCount=*/8);
    }

    // --- 全局障碍 BVH（用来判“不能相交”），可能为空 ---
    static const TriangleMesh* s_globalPtr = nullptr;
    static MeshBVH s_globalBVH;
    bool hasGlobal = (GlobalMesh != nullptr);
    if (hasGlobal && s_globalPtr != GlobalMesh) {
        s_globalPtr = GlobalMesh;
        s_globalBVH = BuildMeshBVH_Local(*GlobalMesh, g_refine_scale, /*leafTriCount=*/8);
    }

    auto aabbIntersectsMesh = [&](const AABB3& box,
            const MeshBVH& bvh,
            const TriangleMesh& m) -> bool
    {
        const Vector3 C = AabbCenter(box);
        const Vector3 H = AabbHalf(box);
        return AabbIntersectsMeshBVH_Strict(C, H, bvh, m);
    };

    auto keepSeed = [&](const MRNodeN& node, const AABB3& box) -> bool
    {
        // 1) 必须和零件 mesh 相交（否则不在零件表面）
        if (!aabbIntersectsMesh(box, s_partBVH, *mesh))
            return false;

        // 2) 没 Global 就直接保留
        if (!hasGlobal)
            return true;

        // 3) AABB 不和 Global 相交，也直接保留
        if (!aabbIntersectsMesh(box, s_globalBVH, *GlobalMesh))
            return true;

        // 4) AABB 同时和 part/global 相交：
        //    使用“六邻域空气体素中心”来判断零件外侧 / 障碍外侧

        // 4.1 seed 对应 coarse voxel
        Voxel c;
        if (node.level == 0) {
            c = Voxel(node.x, node.y, node.z);
        } else {
            SubN s(node.x, node.y, node.z);
            c = SubNToCoarse(s, g_refine_scale);
        }

        auto n6 = VoxelNeighborhood::Get6FaceNeighbors(c);

        const float tol = float(eps_world);

        bool hasAnyAir      = false;
        bool hasPartOuter   = false;
        bool hasGlobalOuter = false;

        for (const auto& nb : n6) {
            const Voxel& n = nb;

            if (!VoxelUtils::IsInBounds(n, xsize, ysize, zsize))
                continue;

            // 这里只知道 coarse 障碍集合，没有组件集合；
            // 粗略认为：不在 coarse 障碍格 => 空气
            if (obstacles_pure.find(n) != obstacles_pure.end())
                continue;

            hasAnyAir = true;

            // 空气体素中心 -> 世界坐标
            Vector3 P(
                (float(n.x) + 0.5f) * voxel_size + offset_vec.x(),
                (float(n.y) + 0.5f) * voxel_size + offset_vec.y(),
                (float(n.z) + 0.5f) * voxel_size + offset_vec.z());

            float sd_p, sd_g;
            auto itAir = air_side_cache.find(n);
            if (itAir != air_side_cache.end()) {
                sd_p = itAir->second.first;
                sd_g = itAir->second.second;
            } else {
                Vector3 cp, cg;
                sd_p = GeometryUtils::signedDistanceToMeshForEndpoint(P, *mesh,       &cp, nullptr);
                sd_g = GeometryUtils::signedDistanceToMeshForEndpoint(P, *GlobalMesh, &cg, nullptr);
                air_side_cache.emplace(n, std::make_pair(sd_p, sd_g));
            }

            bool out_p = std::isfinite(sd_p) && sd_p >  tol;
            bool out_g = std::isfinite(sd_g) && sd_g >  tol;

            // 空气方向上，明显更靠近零件壳
            if (out_p && (!out_g || sd_p + tol < sd_g)) {
                hasPartOuter = true;
            }

            // 空气方向上，明显更靠近设备壳
            if (out_g && (!out_p || sd_g + tol < sd_p)) {
                hasGlobalOuter = true;
            }
        }

        if (!hasAnyAir) {
            // 理论上表面体素应该有空气邻居；没有就保守：保留
            return true;
        }

        // 只有“没有任何空气方向零件在外”且“存在空气方向设备在外”时，才判为“设备外侧” → 丢弃
        if (!hasPartOuter && hasGlobalOuter) {
            return false;
        }

        // 其它情况（零件更外 / 接壤 / 模糊）都保留
        return true;
    };

    for (const auto& g : goals) {

        // ---- 先构造这个 seed 对应的 AABB ----
        AABB3 box;

        if (g.level == 0) {
            // coarse voxel 整个 [0,1]^3
            Voxel c(g.x, g.y, g.z);

            Vector3 corner0 = CoarseCornerToWorld(
                c.x, c.y, c.z,
                0.0f, 0.0f, 0.0f,
                offset_vec, voxel_size);
            Vector3 corner1 = CoarseCornerToWorld(
                c.x, c.y, c.z,
                1.0f, 1.0f, 1.0f,
                offset_vec, voxel_size);

            float minx = std::min(corner0.x(), corner1.x());
            float miny = std::min(corner0.y(), corner1.y());
            float minz = std::min(corner0.z(), corner1.z());
            float maxx = std::max(corner0.x(), corner1.x());
            float maxy = std::max(corner0.y(), corner1.y());
            float maxz = std::max(corner0.z(), corner1.z());

            const float inf = float(std::max(0.0, eps_world));
            box.bmin = Vector3(minx - inf, miny - inf, minz - inf);
            box.bmax = Vector3(maxx + inf, maxy + inf, maxz + inf);
        }
        else {
            // fine (Nx) 子体素 AABB
            SubN s(g.x, g.y, g.z);
            Voxel c = SubNToCoarse(s, g_refine_scale);
            const int dx = s.sx % g_refine_scale;
            const int dy = s.sy % g_refine_scale;
            const int dz = s.sz % g_refine_scale;

            const float s0x = float(dx) *1.0f / g_refine_scale;
            const float s0y = float(dy) *1.0f / g_refine_scale;
            const float s0z = float(dz) *1.0f / g_refine_scale;
            const float s1x = float(dx + 1) *1.0f / g_refine_scale;
            const float s1y = float(dy + 1) *1.0f / g_refine_scale;
            const float s1z = float(dz + 1) *1.0f / g_refine_scale;

            Vector3 corners[8];
            int idx = 0;
            const float xs[2] = { s0x, s1x };
            const float ys[2] = { s0y, s1y };
            const float zs[2] = { s0z, s1z };
            for (int iz = 0; iz < 2; ++iz)
            for (int iy = 0; iy < 2; ++iy)
            for (int ix = 0; ix < 2; ++ix) {
                corners[idx++] = CoarseCornerToWorld(
                    c.x, c.y, c.z,
                    xs[ix], ys[iy], zs[iz],
                    offset_vec, voxel_size);
            }

            float minx = corners[0].x(), miny = corners[0].y(), minz = corners[0].z();
            float maxx = minx, maxy = miny, maxz = minz;
            for (int i = 1; i < 8; ++i) {
                minx = std::min(minx, corners[i].x());
                miny = std::min(miny, corners[i].y());
                minz = std::min(minz, corners[i].z());
                maxx = std::max(maxx, corners[i].x());
                maxy = std::max(maxy, corners[i].y());
                maxz = std::max(maxz, corners[i].z());
            }

            const float inf = float(std::max(0.0, eps_world));
            box.bmin = Vector3(minx - inf, miny - inf, minz - inf);
            box.bmax = Vector3(maxx + inf, maxy + inf, maxz + inf);
        }

        // ---- 按“必须与零件相交 + 不与 global 相交”筛选 ----
        if (keepSeed(g, box)) {
            out.push_back(g);
        }
    }

    LogPathDebug("[FilterGoalsByMeshIntersection] in=" + std::to_string(goals.size()) +
                 " out=" + std::to_string(out.size()));
    return out;
}

static std::vector<MRNodeN> MRAStar_Mixed_Coarse_SubN(
    const VoxelSet& boundary_A,
    const VoxelSet& boundary_B,
    const VoxelSet& obstacles_pure,
    const VoxelSet& obstacles_inner,
    const VoxelSet& patch_coarse_x,
    const SubGridNU16& subTypes,
    int xsize,int ysize,int zsize,
    double threshold_coarse_units,
    MRNodeN* outHitGoal,
    double* outBestG,
    std::vector<MRNodeN>* outPathAStar,
    MRNodeN* outHitGoalAStar,
    double* outBestGAStar,
    std::vector<MRNodeN>* outPathTheta,
    MRNodeN* outHitGoalTheta,
    double* outBestGTheta,
    const TriangleMesh* meshA,        // +++ 新增
    const TriangleMesh* meshB,        // +++ 新增
    const TriangleMesh* GlobalMesh,   // +++ 新增
    const Vector3& offset_vec,        // +++ 新增（用于 AABB->world）
    float voxel_size,                 // +++ 新增
    double eps_world,                 // +++ 新增
    int g_refine_scale,              // +++ 新增
    bool use_search_aabb,
    int search_minx,
    int search_miny,
    int search_minz,
    int search_maxx,
    int search_maxy,
    int search_maxz,
    size_t max_expand = 50'000'000)
{
    if (outHitGoal) *outHitGoal = MRNodeN{0,0,0,0};
    if (outBestG)   *outBestG   = std::numeric_limits<double>::infinity();
    if (outHitGoalAStar) *outHitGoalAStar = MRNodeN{0,0,0,0};
    if (outBestGAStar)   *outBestGAStar   = std::numeric_limits<double>::infinity();
    if (outHitGoalTheta) *outHitGoalTheta = MRNodeN{0,0,0,0};
    if (outBestGTheta)   *outBestGTheta   = std::numeric_limits<double>::infinity();
    if (outPathAStar) outPathAStar->clear();
    if (outPathTheta) outPathTheta->clear();

    auto NodeInsideSearchAABB = [&](const MRNodeN& n) -> bool {
        if (!use_search_aabb) return true;
        Voxel c = MRNToCoarse(n, g_refine_scale);
        return InAABB(c, search_minx, search_miny, search_minz, search_maxx, search_maxy, search_maxz);
    };

    // seeds
    std::vector<MRNodeN> starts = BoundaryToMRNSeeds(boundary_A, obstacles_pure, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale);
    std::vector<MRNodeN> goals  = BoundaryToMRNSeeds(boundary_B, obstacles_pure, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale);

    starts = filterNxVoxel(starts, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale);
    goals  = filterNxVoxel(goals,  patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale);

    // ---- 修正：如果某个 coarse voxel 存在 fine(level=1) seed，那么移除该 coarse voxel 对应的 level=0 seed，
    //            否则 coarse seed 会被覆盖导致搜索冗余或被意外替换 ----
    {
            std::unordered_set<Voxel, Voxel::Hash> coarseWithFine;
            coarseWithFine.reserve(starts.size() + goals.size());
    
            for (const auto& s : starts) {
                if (s.level == 1) coarseWithFine.insert(MRNToCoarse(s, g_refine_scale));
            }
            for (const auto& g : goals) {
                if (g.level == 1) coarseWithFine.insert(MRNToCoarse(g, g_refine_scale));
            }
    
            if (!coarseWithFine.empty()) {
                auto removeCovered = [&](std::vector<MRNodeN>& vec){
                    std::vector<MRNodeN> tmp;
                    tmp.reserve(vec.size());
                    for (const auto& n : vec) {
                        if (n.level == 0) {
                            Voxel c = MRNToCoarse(n, g_refine_scale);
                            if (coarseWithFine.find(c) != coarseWithFine.end()) {
                                // 跳过被细分覆盖的 coarse seed
                                continue;
                            }
                        }
                        tmp.push_back(n);
                    }
                    vec.swap(tmp);
                };
    
                removeCovered(starts);
                removeCovered(goals);
                LogPathDebug("[RefineNx] removed coarse seeds covered by fine seeds, starts=" + std::to_string(starts.size()) +
                             " goals=" + std::to_string(goals.size()));
            }
        }

    // 在 GlobalMesh 里面把 MeshA 和 MeshB 剔除，生成一个本地副本
    const TriangleMesh* globalForFilter = GlobalMesh; // 默认直接用原来的
    TriangleMesh globalMinusAB;                       // 剔除 A/B 之后的 mesh

    if (GlobalMesh != nullptr && (meshA != nullptr || meshB != nullptr))
    {
        static GlobalMinusABCache s_globalMinusABCache;
        const size_t sizeA = meshA ? meshA->size() : 0;
        const size_t sizeB = meshB ? meshB->size() : 0;
        const bool cacheHit =
            s_globalMinusABCache.valid &&
            s_globalMinusABCache.globalMeshPtr == GlobalMesh &&
            s_globalMinusABCache.meshAPtr == meshA &&
            s_globalMinusABCache.meshBPtr == meshB &&
            s_globalMinusABCache.globalMeshSize == GlobalMesh->size() &&
            s_globalMinusABCache.meshASize == sizeA &&
            s_globalMinusABCache.meshBSize == sizeB;

        if (cacheHit) {
            globalMinusAB = s_globalMinusABCache.cachedMesh;
            LogPathDebug("[RefineNx][GlobalMinusAB] cache hit tris=" + std::to_string(globalMinusAB.size()));
        } else {
            globalMinusAB.reserve(GlobalMesh->size());

            struct PointKey {
                uint32_t xbits;
                uint32_t ybits;
                uint32_t zbits;

                bool operator==(const PointKey& other) const {
                    return xbits == other.xbits && ybits == other.ybits && zbits == other.zbits;
                }
            };
            struct PointKeyHash {
                size_t operator()(const PointKey& k) const {
                    size_t h = size_t(k.xbits);
                    h = h * 1315423911u + size_t(k.ybits);
                    h = h * 1315423911u + size_t(k.zbits);
                    return h;
                }
            };
            auto MakePointKey = [](const Vector3& p) -> PointKey {
                PointKey key{};
                const float px = p.x();
                const float py = p.y();
                const float pz = p.z();
                std::memcpy(&key.xbits, &px, sizeof(uint32_t));
                std::memcpy(&key.ybits, &py, sizeof(uint32_t));
                std::memcpy(&key.zbits, &pz, sizeof(uint32_t));
                return key;
            };
            std::unordered_map<PointKey, float, PointKeyHash> meshA_sd_cache;
            std::unordered_map<PointKey, float, PointKeyHash> meshB_sd_cache;
            meshA_sd_cache.reserve(std::min<size_t>(GlobalMesh->size() * 3, size_t(1) << 20));
            meshB_sd_cache.reserve(std::min<size_t>(GlobalMesh->size() * 3, size_t(1) << 20));

            auto triNearPart = [&](const Triangle& tri, const TriangleMesh* partMesh) -> bool {
                if (!partMesh) return false;

                auto* sd_cache = (partMesh == meshA) ? &meshA_sd_cache : &meshB_sd_cache;
                auto getSignedDistance = [&](const Vector3& p) -> float {
                    const PointKey key = MakePointKey(p);
                    auto it = sd_cache->find(key);
                    if (it != sd_cache->end()) return it->second;

                    Vector3 closest;
                    const float d = GeometryUtils::signedDistanceToMeshForEndpoint(p, *partMesh, &closest, nullptr);
                    sd_cache->emplace(key, d);
                    return d;
                };

                float d, best = std::numeric_limits<float>::infinity();

                d = getSignedDistance(tri.a);
                if (std::isfinite(d)) best = std::min(best, std::fabs(d));

                d = getSignedDistance(tri.b);
                if (std::isfinite(d)) best = std::min(best, std::fabs(d));

                d = getSignedDistance(tri.c);
                if (std::isfinite(d)) best = std::min(best, std::fabs(d));

                const float remove_eps = 1e-5;
                return best < remove_eps;
            };

            size_t removedA = 0, removedB = 0, kept = 0;
            for (const auto& tri : *GlobalMesh) {
                bool remove = false;
                if (meshA && triNearPart(tri, meshA)) { remove = true; ++removedA; }
                else if (meshB && triNearPart(tri, meshB)) { remove = true; ++removedB; }

                if (remove) continue;
                globalMinusAB.push_back(tri);
                ++kept;
            }

            LogPathDebug("[RefineNx][GlobalMinusAB] cache miss src_tris=" + std::to_string(GlobalMesh->size()) +
                         " kept=" + std::to_string(kept) +
                         " removedA=" + std::to_string(removedA) +
                         " removedB=" + std::to_string(removedB));

            s_globalMinusABCache.globalMeshPtr = GlobalMesh;
            s_globalMinusABCache.meshAPtr = meshA;
            s_globalMinusABCache.meshBPtr = meshB;
            s_globalMinusABCache.globalMeshSize = GlobalMesh->size();
            s_globalMinusABCache.meshASize = sizeA;
            s_globalMinusABCache.meshBSize = sizeB;
            s_globalMinusABCache.cachedMesh = globalMinusAB;
            s_globalMinusABCache.valid = true;
        }

        globalForFilter = &globalMinusAB;
    }

    // 再用 mesh 做严格筛选
    if (meshA != nullptr) {
        starts = FilterGoalsByMeshIntersection(starts, globalForFilter, meshA, offset_vec, voxel_size, eps_world, g_refine_scale, obstacles_pure, xsize, ysize, zsize);
    }
    if (meshB != nullptr) {
        goals = FilterGoalsByMeshIntersection(goals, globalForFilter, meshB, offset_vec, voxel_size, eps_world, g_refine_scale, obstacles_pure, xsize, ysize, zsize);
    }

    // // ========================== 【改动1：优先细网格起点/终点】 ==========================
    // std::sort(starts.begin(), starts.end(), [](const MRNodeN& a, const MRNodeN& b) {
    //     return a.level > b.level; // level=1 排在最前面
    // });
    // std::sort(goals.begin(), goals.end(), [](const MRNodeN& a, const MRNodeN& b) {
    //     return a.level > b.level;
    // });

    LogPathDebug("[RefineNx] starts=" + std::to_string(starts.size()) +
                 " goals=" + std::to_string(goals.size()));
                 
    // // ================================================================================
    // // 导出 起点 A (starts) → start_A.obj   
    // // ================================================================================
    // std::ofstream objStartA("C:\\temp\\start_A.obj");
    // if (objStartA.is_open())
    // {
    //     objStartA << "# All Start Nodes A (Coarse + Fine)\n";
    //     size_t baseIndex1 = 1;
    
    //     // 完全和你项目一模一样的立方体写入函数
    //     auto writeCube = [&](const Vector3& originWorld, float sideWorld, size_t& baseIdx)
    //     {
    //         const float ox = originWorld.x();
    //         const float oy = originWorld.y();
    //         const float oz = originWorld.z();
    //         const float s  = sideWorld;
    
    //         objStartA << "v " << ox     << " " << oy     << " " << oz     << "\n";
    //         objStartA << "v " << ox + s << " " << oy     << " " << oz     << "\n";
    //         objStartA << "v " << ox + s << " " << oy + s << " " << oz     << "\n";
    //         objStartA << "v " << ox     << " " << oy + s << " " << oz     << "\n";
    //         objStartA << "v " << ox     << " " << oy     << " " << oz + s << "\n";
    //         objStartA << "v " << ox + s << " " << oy     << " " << oz + s << "\n";
    //         objStartA << "v " << ox + s << " " << oy + s << " " << oz + s << "\n";
    //         objStartA << "v " << ox     << " " << oy + s << " " << oz + s << "\n";
    
    //         const size_t v0 = baseIdx + 0;
    //         const size_t v1 = baseIdx + 1;
    //         const size_t v2 = baseIdx + 2;
    //         const size_t v3 = baseIdx + 3;
    //         const size_t v4 = baseIdx + 4;
    //         const size_t v5 = baseIdx + 5;
    //         const size_t v6 = baseIdx + 6;
    //         const size_t v7 = baseIdx + 7;
    
    //         objStartA << "f " << v0 << " " << v1 << " " << v2 << "\n";
    //         objStartA << "f " << v0 << " " << v2 << " " << v3 << "\n";
    //         objStartA << "f " << v4 << " " << v6 << " " << v5 << "\n";
    //         objStartA << "f " << v4 << " " << v7 << " " << v6 << "\n";
    //         objStartA << "f " << v1 << " " << v5 << " " << v6 << "\n";
    //         objStartA << "f " << v1 << " " << v6 << " " << v2 << "\n";
    //         objStartA << "f " << v0 << " " << v3 << " " << v7 << "\n";
    //         objStartA << "f " << v0 << " " << v7 << " " << v4 << "\n";
    //         objStartA << "f " << v3 << " " << v2 << " " << v6 << "\n";
    //         objStartA << "f " << v3 << " " << v6 << " " << v7 << "\n";
    //         objStartA << "f " << v0 << " " << v4 << " " << v5 << "\n";
    //         objStartA << "f " << v0 << " " << v5 << " " << v1 << "\n";
    
    //         baseIdx += 8;
    //     };
    
    //     // 体素->世界坐标 完全复用你项目公式
    //     auto voxelToWorldCenter = [&](float vx, float vy, float vz) -> Vector3
    //     {
    //         return Vector3(
    //             vx * voxel_size,
    //             vy * voxel_size,
    //             vz * voxel_size
    //         ) + offset_vec;
    //     };
    
    //     for (const MRNodeN& node : starts)
    //     {
    //         Vector3 centerWorld;
    //         float cubeSide;
    
    //         if (node.level == 0)
    //         {
    //             // 粗网格 level0：和你 coarse 体素完全一致
    //             float cx = node.x + 0.5f;
    //             float cy = node.y + 0.5f;
    //             float cz = node.z + 0.5f;
    //             centerWorld = voxelToWorldCenter(cx, cy, cz);
    //             cubeSide = voxel_size;
    //         }
    //         else
    //         {
    //             // 细网格 level1：和你 sub 子体素完全一致
    //             float cx = node.x + 0.5f;
    //             float cy = node.y + 0.5f;
    //             float cz = node.z + 0.5f;
    
    //             centerWorld = Vector3(
    //                 cx * voxel_size / float(g_refine_scale),
    //                 cy * voxel_size / float(g_refine_scale),
    //                 cz * voxel_size / float(g_refine_scale)
    //             ) + offset_vec;
    
    //             cubeSide = voxel_size / float(g_refine_scale);
    //         }
    
    //         // 立方体原点，严格原公式：中心减半边长
    //         Vector3 originWorld = centerWorld - Vector3(0.5f * cubeSide,
    //                                                      0.5f * cubeSide,
    //                                                      0.5f * cubeSide);
    
    //         writeCube(originWorld, cubeSide, baseIndex1);
    //     }
    
    //     objStartA.close();
    //     LogPathDebug("[OBJ] 全部起点A导出完成 -> Start_All_A.obj");
    // }

    // // ================================================================================
    // // 导出 终点 B (goals) → goal_B.obj
    // // ================================================================================
    // std::ofstream objGoalB("C:\\temp\\goal_B.obj");
    // if (objGoalB.is_open())
    // {
    //     objGoalB << "# All Goal Nodes B (Coarse + Fine)\n";
    //     size_t baseIndex1 = 1;
    
    //     auto writeCube = [&](const Vector3& originWorld, float sideWorld, size_t& baseIdx)
    //     {
    //         const float ox = originWorld.x();
    //         const float oy = originWorld.y();
    //         const float oz = originWorld.z();
    //         const float s  = sideWorld;
    
    //         objGoalB << "v " << ox     << " " << oy     << " " << oz     << "\n";
    //         objGoalB << "v " << ox + s << " " << oy     << " " << oz     << "\n";
    //         objGoalB << "v " << ox + s << " " << oy + s << " " << oz     << "\n";
    //         objGoalB << "v " << ox     << " " << oy + s << " " << oz     << "\n";
    //         objGoalB << "v " << ox     << " " << oy     << " " << oz + s << "\n";
    //         objGoalB << "v " << ox + s << " " << oy     << " " << oz + s << "\n";
    //         objGoalB << "v " << ox + s << " " << oy + s << " " << oz + s << "\n";
    //         objGoalB << "v " << ox     << " " << oy + s << " " << oz + s << "\n";
    
    //         const size_t v0 = baseIdx + 0;
    //         const size_t v1 = baseIdx + 1;
    //         const size_t v2 = baseIdx + 2;
    //         const size_t v3 = baseIdx + 3;
    //         const size_t v4 = baseIdx + 4;
    //         const size_t v5 = baseIdx + 5;
    //         const size_t v6 = baseIdx + 6;
    //         const size_t v7 = baseIdx + 7;
    
    //         objGoalB << "f " << v0 << " " << v1 << " " << v2 << "\n";
    //         objGoalB << "f " << v0 << " " << v2 << " " << v3 << "\n";
    //         objGoalB << "f " << v4 << " " << v6 << " " << v5 << "\n";
    //         objGoalB << "f " << v4 << " " << v7 << " " << v6 << "\n";
    //         objGoalB << "f " << v1 << " " << v5 << " " << v6 << "\n";
    //         objGoalB << "f " << v1 << " " << v6 << " " << v2 << "\n";
    //         objGoalB << "f " << v0 << " " << v3 << " " << v7 << "\n";
    //         objGoalB << "f " << v0 << " " << v7 << " " << v4 << "\n";
    //         objGoalB << "f " << v3 << " " << v2 << " " << v6 << "\n";
    //         objGoalB << "f " << v3 << " " << v6 << " " << v7 << "\n";
    //         objGoalB << "f " << v0 << " " << v4 << " " << v5 << "\n";
    //         objGoalB << "f " << v0 << " " << v5 << " " << v1 << "\n";
    
    //         baseIdx += 8;
    //     };
    
    //     auto voxelToWorldCenter = [&](float vx, float vy, float vz) -> Vector3
    //     {
    //         return Vector3(
    //             vx * voxel_size,
    //             vy * voxel_size,
    //             vz * voxel_size
    //         ) + offset_vec;
    //     };
    
    //     for (const MRNodeN& node : goals)
    //     {
    //         Vector3 centerWorld;
    //         float cubeSide;
    
    //         if (node.level == 0)
    //         {
    //             float cx = node.x + 0.5f;
    //             float cy = node.y + 0.5f;
    //             float cz = node.z + 0.5f;
    //             centerWorld = voxelToWorldCenter(cx, cy, cz);
    //             cubeSide = voxel_size;
    //         }
    //         else
    //         {
    //             float cx = node.x + 0.5f;
    //             float cy = node.y + 0.5f;
    //             float cz = node.z + 0.5f;
    
    //             centerWorld = Vector3(
    //                 cx * voxel_size / float(g_refine_scale),
    //                 cy * voxel_size / float(g_refine_scale),
    //                 cz * voxel_size / float(g_refine_scale)
    //             ) + offset_vec;
    
    //             cubeSide = voxel_size / float(g_refine_scale);
    //         }
    
    //         Vector3 originWorld = centerWorld - Vector3(0.5f * cubeSide,
    //                                                      0.5f * cubeSide,
    //                                                      0.5f * cubeSide);
    
    //         writeCube(originWorld, cubeSide, baseIndex1);
    //     }
    
    //     objGoalB.close();
    //     LogPathDebug("[OBJ] 全部终点B导出完成 -> Goal_All_B.obj");
    // }
    // // ========================= 输出完毕 =========================

        // ============================================================
    // FIX: outside-air flood fill (coarse) to reject interior cavities
    // ============================================================
    std::vector<uint8_t> outside_air((size_t)xsize * (size_t)ysize * (size_t)zsize, uint8_t(0));

    auto flat = [&](int x, int y, int z) -> size_t {
        return (size_t)x + (size_t)y * (size_t)xsize + (size_t)z * (size_t)xsize * (size_t)ysize;
    };

    std::queue<Voxel> q;
    auto tryPush = [&](int x, int y, int z) {
        Voxel v(x,y,z);
        if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) return;
        if (obstacles_pure.count(v)) return; // solid
        size_t id = flat(x,y,z);
        if (outside_air[id]) return;
        outside_air[id] = 1;
        q.push(v);
    };

    // seed BFS with boundary faces
    for (int z=0; z<zsize; ++z)
    for (int y=0; y<ysize; ++y) { tryPush(0,y,z); tryPush(xsize-1,y,z); }
    for (int z=0; z<zsize; ++z)
    for (int x=0; x<xsize; ++x) { tryPush(x,0,z); tryPush(x,ysize-1,z); }
    for (int y=0; y<ysize; ++y)
    for (int x=0; x<xsize; ++x) { tryPush(x,y,0); tryPush(x,y,zsize-1); }

    static const int dirs6[6][3] = {
        { 1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}
    };
    while (!q.empty()) {
        Voxel cur = q.front(); q.pop();
        for (int k=0;k<6;++k) {
            Voxel nx(cur.x+dirs6[k][0], cur.y+dirs6[k][1], cur.z+dirs6[k][2]);
            if (!VoxelUtils::IsInBounds(nx, xsize, ysize, zsize)) continue;
            if (obstacles_pure.count(nx)) continue;
            size_t id = flat(nx.x,nx.y,nx.z);
            if (outside_air[id]) continue;
            outside_air[id] = 1;
            q.push(nx);
        }
    }

    auto IsOutsideCoarse = [&](const Voxel& v) -> bool {
        if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) return false;
        if (obstacles_pure.count(v)) return false;
        return outside_air[flat(v.x,v.y,v.z)] != 0;
    };

    auto FilterSeedsOutside = [&](std::vector<MRNodeN>& vec, const char* tag) {
        size_t before = vec.size();
        vec.erase(std::remove_if(vec.begin(), vec.end(), [&](const MRNodeN& n){
            Voxel c = MRNToCoarse(n, g_refine_scale);
            return !IsOutsideCoarse(c);
        }), vec.end());
        LogPathDebug(std::string("[OutsideAir] ") + tag + " before=" + std::to_string(before) +
                     " after=" + std::to_string(vec.size()));
    };

    FilterSeedsOutside(starts, "starts");
    FilterSeedsOutside(goals,  "goals");

    if (use_search_aabb) {
        auto filterByAABB = [&](std::vector<MRNodeN>& vec, const char* tag) {
            const size_t before = vec.size();
            vec.erase(std::remove_if(vec.begin(), vec.end(), [&](const MRNodeN& n) {
                return !NodeInsideSearchAABB(n);
            }), vec.end());
            LogPathDebug(std::string("[SearchAABB] ") + tag + " before=" + std::to_string(before) +
                         " after=" + std::to_string(vec.size()));
        };
        filterByAABB(starts, "starts");
        filterByAABB(goals, "goals");
    }
    
    if (starts.empty() || goals.empty()) return {};

    std::unordered_set<MRNodeN, MRNodeN::Hash> goalset;
    goalset.reserve(goals.size() * 2);
    for (const auto& g : goals) goalset.insert(g);
    
    std::vector<Vector3> goalPos;
    goalPos.reserve(goals.size());
    for (const auto& g : goals) {
        goalPos.push_back(MRNPosCoarseUnits(g, g_refine_scale));
    }

    enum class SearchMode : uint8_t { AStar = 0, Theta = 1 };

    std::unordered_map<MRNodeN, double, MRNodeN::Hash> heu_cache;
    std::unordered_map<MRNodeN, uint8_t, MRNodeN::Hash> blocked_cache;
    std::unordered_map<MRNodeN, Vector3, MRNodeN::Hash> world_pos_cache;

    struct LOSKey {
        MRNodeN a;
        MRNodeN b;
        bool operator==(const LOSKey& other) const {
            return a == other.a && b == other.b;
        }
    };
    struct LOSKeyHash {
        size_t operator()(const LOSKey& k) const {
            size_t h1 = MRNodeN::Hash{}(k.a);
            size_t h2 = MRNodeN::Hash{}(k.b);
            return h1 * 1315423911u + h2;
        }
    };
    std::unordered_map<LOSKey, uint8_t, LOSKeyHash> los_cache;

    const size_t seedCount = starts.size() + goals.size();
    const size_t reserveHint = std::max<size_t>(seedCount * 4, 1024);
    heu_cache.reserve(reserveHint);
    blocked_cache.reserve(reserveHint);
    world_pos_cache.reserve(reserveHint);
    los_cache.reserve(std::max<size_t>(reserveHint * 2, 2048));
    
    auto Heu = [&](const MRNodeN& n) -> double {
        auto itCache = heu_cache.find(n);
        if (itCache != heu_cache.end()) return itCache->second;
        if (goalPos.empty()) return 0.0;
        Vector3 pn = MRNPosCoarseUnits(n, g_refine_scale);
        double best = std::numeric_limits<double>::infinity();
        for (const auto& pg : goalPos) {
            double dx = double(pg.x() - pn.x());
            double dy = double(pg.y() - pn.y());
            double dz = double(pg.z() - pn.z());
            best = std::min(best, sqrt(dx*dx + dy*dy + dz*dz));
        }
        heu_cache.emplace(n, best);
        return best;
    };
    
    auto IsBlocked = [&](const MRNodeN& n) -> bool {
        auto itCache = blocked_cache.find(n);
        if (itCache != blocked_cache.end()) return itCache->second != 0;

        if (!NodeInsideSearchAABB(n)) {
            blocked_cache.emplace(n, uint8_t(1));
            return true;
        }
        if (!IsMRNInBounds(n, xsize, ysize, zsize, g_refine_scale)) return true;
        if (n.level == 0) {
            Voxel c(n.x,n.y,n.z);
            const bool blocked = obstacles_pure.count(c) != 0;
            blocked_cache.emplace(n, blocked ? 1 : 0);
            return blocked;
        } else {
            SubN s(n.x,n.y,n.z);
            const bool blocked = IsSubNBlocked_BySubTypesU16(s, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale);
            blocked_cache.emplace(n, blocked ? 1 : 0);
            return blocked;
        }
    };

    auto NodeLess = [](const MRNodeN& lhs, const MRNodeN& rhs) -> bool {
        if (lhs.level != rhs.level) return lhs.level < rhs.level;
        if (lhs.x != rhs.x) return lhs.x < rhs.x;
        if (lhs.y != rhs.y) return lhs.y < rhs.y;
        return lhs.z < rhs.z;
    };

    auto GetWorldPos = [&](const MRNodeN& n) -> Vector3 {
        auto it = world_pos_cache.find(n);
        if (it != world_pos_cache.end()) return it->second;

        Vector3 w;
        if (n.level == 0) {
            w = CoarseCornerToWorld(n.x, n.y, n.z, 0.5f, 0.5f, 0.5f, offset_vec, (float)voxel_size);
        } else {
            double s = 1.0 / g_refine_scale;
            int cx = n.x / g_refine_scale;
            int cy = n.y / g_refine_scale;
            int cz = n.z / g_refine_scale;
            float ox = (n.x % g_refine_scale) * s + 0.5 * s;
            float oy = (n.y % g_refine_scale) * s + 0.5 * s;
            float oz = (n.z % g_refine_scale) * s + 0.5 * s;
            w = CoarseCornerToWorld(cx, cy, cz, ox, oy, oz, offset_vec, (float)voxel_size);
        }

        world_pos_cache.emplace(n, w);
        return w;
    };
    
    // ==================== 你自己的高精度线段碰撞 ====================
    auto segFreeGeom = [&](const Vector3& A, const Vector3& B) -> bool
    {
        Vector3 AB = B - A;
        double AB_len = AB.norm();
        if (AB_len < 1e-6) return true;
    
        double shrink = voxel_size * 0.05;
        if (shrink * 2 >= AB_len * 0.9) shrink = 0.0;
    
        Vector3 dir = AB * float(1.0 / (AB_len > 1e-12 ? AB_len : 1.0));
        Vector3 A2 = (shrink > 0) ? (A + dir * float(shrink)) : A;
        Vector3 B2 = (shrink > 0) ? (B - dir * float(shrink)) : B;
    
        if (GeometryUtils::SegmentCollidesWithMesh(A2, B2, globalMinusAB, 0.0f)) {
            return false;
        }
    
        const int samples = 7;
        const float inside_tol = float(-0.01 * voxel_size);
        for (int i = 1; i < samples-1; ++i) {
            double t = double(i)/samples;
            Vector3 P = A2 + (B2 - A2) * float(t);
            Vector3 closest;
            float sd = GeometryUtils::signedDistanceToMeshForEndpoint(P, globalMinusAB, &closest, nullptr);
            if (std::isfinite(sd) && sd < inside_tol) return false;
        }
        return true;
    };
    
    // ==================== 【正确】跨Level LOS —— 写在循环外面！====================
    auto LineOfSight = [&](const MRNodeN& a, const MRNodeN& b) -> bool
    {
        LOSKey key;
        if (NodeLess(a, b)) {
            key = LOSKey{a, b};
        } else {
            key = LOSKey{b, a};
        }

        auto it = los_cache.find(key);
        if (it != los_cache.end()) return it->second != 0;

        Vector3 wA = GetWorldPos(a);
        Vector3 wB = GetWorldPos(b);
        const bool ok = segFreeGeom(wA, wB);
        los_cache.emplace(key, ok ? 1 : 0);
        return ok;
    };
    
    static const int dirs26[26][3] = {
        {-1,-1,-1},{0,-1,-1},{1,-1,-1},
        {-1, 0,-1},{0, 0,-1},{1, 0,-1},
        {-1, 1,-1},{0, 1,-1},{1, 1,-1},
        {-1,-1, 0},{0,-1, 0},{1,-1, 0},
        {-1, 0, 0},          {1, 0, 0},
        {-1, 1, 0},{0, 1, 0},{1, 1, 0},
        {-1,-1, 1},{0,-1, 1},{1,-1, 1},
        {-1, 0, 1},{0, 0, 1},{1, 0, 1},
        {-1, 1, 1},{0, 1, 1},{1, 1, 1}
    };
    
    auto reconstructPath = [&](const std::unordered_map<MRNodeN, MRNodeN, MRNodeN::Hash>& parent_map,
                               const MRNodeN& goal_node) {
        std::vector<MRNodeN> path;
        for (MRNodeN t = goal_node;;) {
            path.push_back(t);
            auto itp = parent_map.find(t);
            if (itp == parent_map.end() || itp->second == t) break;
            t = itp->second;
        }
        std::reverse(path.begin(), path.end());
        return path;
    };

    struct QN {
        MRNodeN v;
        double g;
        double f;
    };
    struct Cmp { bool operator()(const QN& a, const QN& b) const { return a.f > b.f; } };

    auto runSearch = [&](SearchMode mode, MRNodeN* outGoal, double* outBest) -> std::vector<MRNodeN> {
        std::priority_queue<QN, std::vector<QN>, Cmp> open;
        std::unordered_map<MRNodeN, double, MRNodeN::Hash> gbest;
        std::unordered_map<MRNodeN, MRNodeN, MRNodeN::Hash> parent;
        gbest.reserve(reserveHint);
        parent.reserve(reserveHint);

        auto relax = [&](const MRNodeN& nxt, double stepCost, const MRNodeN& curNode, double curBestG) {
            if (!NodeInsideSearchAABB(nxt)) return;
            if (IsBlocked(nxt)) return;

            MRNodeN prev = curNode;
            double newG = curBestG + stepCost;

            if (mode == SearchMode::Theta) {
                auto itp = parent.find(curNode);
                if (itp != parent.end()) prev = itp->second;

                if (LineOfSight(prev, nxt)) {
                    Vector3 wp = GetWorldPos(prev);
                    Vector3 wn = GetWorldPos(nxt);
                    double dx = wp.x() - wn.x();
                    double dy = wp.y() - wn.y();
                    double dz = wp.z() - wn.z();

                    auto itgp = gbest.find(prev);
                    if (itgp == gbest.end()) return;
                    newG = itgp->second + sqrt(dx*dx + dy*dy + dz*dz);
                } else {
                    prev = curNode;
                }
            }

            auto itOld = gbest.find(nxt);
            if (itOld == gbest.end() || newG < itOld->second) {
                gbest[nxt] = newG;
                parent[nxt] = prev;
                open.push({nxt, newG, newG + Heu(nxt)});
            }
        };

        for (const auto& s : starts) {
            if (IsBlocked(s)) continue;
            if (gbest.find(s) != gbest.end()) continue;
            gbest[s] = 0.0;
            parent[s] = s;
            open.push({s, 0.0, Heu(s)});
        }

        size_t expanded = 0;
        while (!open.empty()) {
            QN cur = open.top(); open.pop();
            if (++expanded > max_expand) break;

            auto itg = gbest.find(cur.v);
            if (itg == gbest.end() || cur.g > itg->second) continue;
            if (cur.g > threshold_coarse_units) continue;
            const double curBestG = itg->second;

            if (goalset.count(cur.v)) {
                if (outGoal) *outGoal = cur.v;
                if (outBest) *outBest = cur.g;
                return reconstructPath(parent, cur.v);
            }

            const double fine_step = 1.0 / (double)g_refine_scale;

            if (cur.v.level == 0) {
                const Voxel from(cur.v.x, cur.v.y, cur.v.z);
                for (int k = 0; k < 26; ++k) {
                    MRNodeN nxt{0,
                        cur.v.x + dirs26[k][0],
                        cur.v.y + dirs26[k][1],
                        cur.v.z + dirs26[k][2]};

                    const Voxel to(nxt.x, nxt.y, nxt.z);
                    if (IsDiagonalCornerCutBlocked(from, to, obstacles_pure)) continue;

                    double step = sqrt((double)
                        dirs26[k][0]*dirs26[k][0] +
                        dirs26[k][1]*dirs26[k][1] +
                        dirs26[k][2]*dirs26[k][2]);
                    relax(nxt, step, cur.v, curBestG);
                }

                Voxel c(cur.v.x, cur.v.y, cur.v.z);
                if (patch_coarse_x.count(c)) {
                    double cost = fine_step * 0.25;
                    for (int dz=0; dz<g_refine_scale; dz++)
                    for (int dy=0; dy<g_refine_scale; dy++)
                    for (int dx=0; dx<g_refine_scale; dx++) {
                        MRNodeN nxt{1, c.x*g_refine_scale+dx, c.y*g_refine_scale+dy, c.z*g_refine_scale+dz};
                        relax(nxt, cost, cur.v, curBestG);
                    }
                }
            } else {
                const SubN a(cur.v.x, cur.v.y, cur.v.z);
                for (int k = 0; k < 26; ++k) {
                    int dx = dirs26[k][0];
                    int dy = dirs26[k][1];
                    int dz = dirs26[k][2];
                    MRNodeN nxt{1, cur.v.x+dx, cur.v.y+dy, cur.v.z+dz};
                    SubN b(nxt.x, nxt.y, nxt.z);

                    if (IsSubNBlocked_BySubTypesU16(b, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) continue;
                    if (!IsFineStepValid_NoCornerCut_SubN(a, b, patch_coarse_x, subTypes, obstacles_inner, xsize, ysize, zsize, g_refine_scale)) continue;

                    double step = (1.0/g_refine_scale) * sqrt((double)dx*dx+dy*dy+dz*dz);
                    relax(nxt, step, cur.v, curBestG);
                }

                Voxel c(cur.v.x/g_refine_scale, cur.v.y/g_refine_scale, cur.v.z/g_refine_scale);
                MRNodeN up{0, c.x, c.y, c.z};
                relax(up, fine_step * 0.75, cur.v, curBestG);
            }
        }

        if (outGoal) *outGoal = MRNodeN{0,0,0,0};
        if (outBest) *outBest = std::numeric_limits<double>::infinity();
        return {};
    };

    MRNodeN hit_goal_astar{0,0,0,0};
    MRNodeN hit_goal_theta{0,0,0,0};
    double best_g_astar = std::numeric_limits<double>::infinity();
    double best_g_theta = std::numeric_limits<double>::infinity();
    std::vector<MRNodeN> path_astar = runSearch(SearchMode::AStar, &hit_goal_astar, &best_g_astar);
    std::vector<MRNodeN> path_theta = runSearch(SearchMode::Theta, &hit_goal_theta, &best_g_theta);

    const bool found_astar = !path_astar.empty();
    const bool found_theta = !path_theta.empty();

    if (found_astar) {
        if (outPathAStar) *outPathAStar = path_astar;
        if (outHitGoalAStar) *outHitGoalAStar = hit_goal_astar;
        if (outBestGAStar) *outBestGAStar = best_g_astar;
    }
    if (found_theta) {
        if (outPathTheta) *outPathTheta = path_theta;
        if (outHitGoalTheta) *outHitGoalTheta = hit_goal_theta;
        if (outBestGTheta) *outBestGTheta = best_g_theta;
    }

    if (!found_astar && !found_theta) {
        return {};
    }

    const bool use_theta = found_theta && (!found_astar || best_g_theta < best_g_astar);
    const MRNodeN& chosen_goal = use_theta ? hit_goal_theta : hit_goal_astar;
    const double chosen_g = use_theta ? best_g_theta : best_g_astar;

    if (outHitGoal) *outHitGoal = chosen_goal;
    if (outBestG)   *outBestG   = chosen_g;

    LogPathDebug(std::string("[MRA*] candidate_astar=") + (found_astar ? "1" : "0") +
                 " g=" + (std::isfinite(best_g_astar) ? std::to_string(best_g_astar) : std::string("inf")) +
                 " candidate_theta=" + (found_theta ? "1" : "0") +
                 " g=" + (std::isfinite(best_g_theta) ? std::to_string(best_g_theta) : std::string("inf")) +
                 " chosen=" + (use_theta ? "theta" : "astar"));

    return use_theta ? path_theta : path_astar;
}

// ===== 新增：导出 patch 内所有 coarse + sub 障碍体素 =====
static void DumpCoarseAndSubVoxelsInPatchToWorldObj(
    const std::string& objPath,
    const VoxelSet&   patch_coarse,      // 只导出 patch 内
    const VoxelSet&   obstacles_coarse,  // 全局 coarse 障碍
    const SubGridNU16& subTypes,         // Nx 子体素占用
    int                g_refine_scale,
    const Vector3&     offset_vec,
    float              voxel_size,
    size_t             max_coarse_voxels = 50000000,
    size_t             max_sub_voxels    = 100000000)
{
    std::ofstream ofs(objPath, std::ios::out);
    if (!ofs.is_open()) {
        LogPathDebug(std::string("[OBJ] FAILED to open: ") + objPath);
        return;
    }

    ofs << "# patch coarse+sub obstacles in WORLD coordinates\n";

    auto writeCube = [&](const Vector3& originWorld, float sideWorld, size_t& baseIndex1)
    {
        const float ox = originWorld.x();
        const float oy = originWorld.y();
        const float oz = originWorld.z();
        const float s  = sideWorld;

        ofs << "v " << ox     << " " << oy     << " " << oz     << "\n";
        ofs << "v " << ox + s << " " << oy     << " " << oz     << "\n";
        ofs << "v " << ox + s << " " << oy + s << " " << oz     << "\n";
        ofs << "v " << ox     << " " << oy + s << " " << oz     << "\n";
        ofs << "v " << ox     << " " << oy     << " " << oz + s << "\n";
        ofs << "v " << ox + s << " " << oy     << " " << oz + s << "\n";
        ofs << "v " << ox + s << " " << oy + s << " " << oz + s << "\n";
        ofs << "v " << ox     << " " << oy + s << " " << oz + s << "\n";

        const size_t v0 = baseIndex1 + 0;
        const size_t v1 = baseIndex1 + 1;
        const size_t v2 = baseIndex1 + 2;
        const size_t v3 = baseIndex1 + 3;
        const size_t v4 = baseIndex1 + 4;
        const size_t v5 = baseIndex1 + 5;
        const size_t v6 = baseIndex1 + 6;
        const size_t v7 = baseIndex1 + 7;

        ofs << "f " << v0 << " " << v1 << " " << v2 << "\n";
        ofs << "f " << v0 << " " << v2 << " " << v3 << "\n";
        ofs << "f " << v4 << " " << v6 << " " << v5 << "\n";
        ofs << "f " << v4 << " " << v7 << " " << v6 << "\n";
        ofs << "f " << v1 << " " << v5 << " " << v6 << "\n";
        ofs << "f " << v1 << " " << v6 << " " << v2 << "\n";
        ofs << "f " << v0 << " " << v3 << " " << v7 << "\n";
        ofs << "f " << v0 << " " << v7 << " " << v4 << "\n";
        ofs << "f " << v3 << " " << v2 << " " << v6 << "\n";
        ofs << "f " << v3 << " " << v6 << " " << v7 << "\n";
        ofs << "f " << v0 << " " << v4 << " " << v5 << "\n";
        ofs << "f " << v0 << " " << v5 << " " << v1 << "\n";

        baseIndex1 += 8;
    };

    size_t baseIndex1 = 1;

    // 体素 -> 世界坐标
    auto voxelToWorld = [&](int vx, int vy, int vz) -> Vector3 {
        return Vector3(
            (vx + 0.5f) * voxel_size,
            (vy + 0.5f) * voxel_size,
            (vz + 0.5f) * voxel_size
        ) + offset_vec;
    };

    // 1) patch 内 coarse 障碍 voxel：cube 边长 = voxel_size
    ofs << "o coarse_in_patch\n";
    size_t coarse_written = 0;
    for (const auto& c : patch_coarse) {
        if (coarse_written >= max_coarse_voxels) break;
        if (obstacles_coarse.find(c) == obstacles_coarse.end()) continue;

        Vector3 originWorld = voxelToWorld(c.x, c.y, c.z) - Vector3(0.5f * voxel_size,
                                                                     0.5f * voxel_size,
                                                                     0.5f * voxel_size);
        // writeCube(originWorld, voxel_size, baseIndex1);
        ++coarse_written;
    }

    // 2) patch 内 subTypes 子体素障碍：cube 边长 = voxel_size / N
    ofs << "o sub_in_patch\n";
    size_t sub_written = 0;

    if (!subTypes.data.empty() && g_refine_scale > 0) {
        const float subSize = voxel_size / float(g_refine_scale);

        for (int lz = 0; lz < subTypes.szSize; ++lz) {
            for (int ly = 0; ly < subTypes.sySize; ++ly) {
                for (int lx = 0; lx < subTypes.sxSize; ++lx) {
                    if (sub_written >= max_sub_voxels) break;

                    size_t idx = SubLocalFlatIndex(subTypes, lx, ly, lz);
                    uint16_t v = subTypes.data[idx];
                    if (!U16_IsPureObstacle(v)) continue;

                    int scx = lx / g_refine_scale;
                    int scy = ly / g_refine_scale;
                    int scz = lz / g_refine_scale;
                    int dx  = lx % g_refine_scale;
                    int dy  = ly % g_refine_scale;
                    int dz  = lz % g_refine_scale;

                    int cx = subTypes.minCx + scx;
                    int cy = subTypes.minCy + scy;
                    int cz = subTypes.minCz + scz;

                    Voxel cv(cx, cy, cz);
                    if (patch_coarse.find(cv) == patch_coarse.end()) continue;

                    // 子体素中心在体素坐标： (cx + (dx+0.5)/N, ...)
                    float vx = float(cx) + (float(dx) + 0.5f) / float(g_refine_scale);
                    float vy = float(cy) + (float(dy) + 0.5f) / float(g_refine_scale);
                    float vz = float(cz) + (float(dz) + 0.5f) / float(g_refine_scale);

                    Vector3 centerWorld = Vector3(
                        vx * voxel_size,
                        vy * voxel_size,
                        vz * voxel_size
                    ) + offset_vec;

                    Vector3 originWorld = centerWorld - Vector3(0.5f * subSize,
                                                                0.5f * subSize,
                                                                0.5f * subSize);

                    writeCube(originWorld, subSize, baseIndex1);
                    ++sub_written;
                }
                if (sub_written >= max_sub_voxels) break;
            }
            if (sub_written >= max_sub_voxels) break;
        }
    }

    ofs.close();
    LogPathDebug("[OBJ] DumpCoarseAndSubVoxelsInPatchToWorldObj wrote coarse=" +
                 std::to_string(coarse_written) +
                 " sub=" + std::to_string(sub_written) +
                 " to " + objPath);
}



DistanceResult FlightDistanceCalculator::CalculateEx(
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    const VoxelSet& obstacles_pure,
    int xsize, int ysize, int zsize,
    double threshold_voxel_units,
    const uint16_t* voxel_types_u16,
    const TriangleMesh* sceneMesh,
    const TriangleMesh* MeshA,
    const TriangleMesh* MeshB,
    const Vector3& offset_vec,
    float voxel_size,
    int g_refine_scale,
    int threshold_length,
    int refine_dilate_rings)
{
    return CalculateEx(
        component_A, component_B, obstacles_pure,
        xsize, ysize, zsize,
        threshold_voxel_units,
        voxel_types_u16,
        sceneMesh, MeshA, MeshB,
        offset_vec, voxel_size,
        g_refine_scale,
        threshold_length,
        refine_dilate_rings,
        false, 0, 0, 0, 0, 0, 0);
}

DistanceResult FlightDistanceCalculator::CalculateEx(
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    const VoxelSet& obstacles_pure,
    int xsize, int ysize, int zsize,
    double threshold_voxel_units,
    const uint16_t* voxel_types_u16,
    const TriangleMesh* sceneMesh,
    const TriangleMesh* MeshA,
    const TriangleMesh* MeshB,
    const Vector3& offset_vec,
    float voxel_size,
    int g_refine_scale,
    int threshold_length,
    int refine_dilate_rings,
    bool use_search_aabb,
    int search_minx,
    int search_miny,
    int search_minz,
    int search_maxx,
    int search_maxy,
    int search_maxz)
{
    LogPathDebug("==================================================");
    LogPathDebug("[CalculateEx] ENTER"
        " grid=(" + std::to_string(xsize) + "," + std::to_string(ysize) + "," + std::to_string(zsize) + ")" +
        " threshold=" + std::to_string(threshold_voxel_units) +
        " voxel_size=" + std::to_string(voxel_size) +
        " rings=" + std::to_string(refine_dilate_rings) +
        " use_search_aabb=" + B2S(use_search_aabb) +
        " hasGlobalMesh=" + B2S(sceneMesh != nullptr) +
        " hasMeshA=" + B2S(MeshA != nullptr) +
        " hasMeshB=" + B2S(MeshB != nullptr) +
        " hasVoxelTypes=" + B2S(voxel_types_u16 != nullptr));
    if (use_search_aabb) {
        LogPathDebug("[CalculateEx] search_aabb=(" +
            std::to_string(search_minx) + "," + std::to_string(search_miny) + "," + std::to_string(search_minz) +
            ")->(" +
            std::to_string(search_maxx) + "," + std::to_string(search_maxy) + "," + std::to_string(search_maxz) + ")");
    }

    const bool canMR = (sceneMesh != nullptr && voxel_size > 0.0f);
    if (!canMR) {
        LogPathDebug("[CalculateEx] no mesh/voxel_size, fallback to coarse Calculate()");
        return FlightDistanceCalculator::Calculate(component_A, component_B, obstacles_pure, xsize, ysize, zsize, threshold_voxel_units);
    }

    // 开关：启用“零件A外扩patch + Nx细化 + 混合Dijkstra”
    const bool isRefine = true;
    if (!isRefine) {
        LogPathDebug("[CalculateEx] refine disabled, run original coarse Calculate()");
        return FlightDistanceCalculator::Calculate(component_A, component_B, obstacles_pure, xsize, ysize, zsize, threshold_voxel_units);
    }

    // 1) 边界
    VoxelSet boundary_A = VoxelUtils::ExtractBoundary(component_A);
    VoxelSet boundary_B = VoxelUtils::ExtractBoundary(component_B);
    if (use_search_aabb) {
        boundary_A = FilterSetByAABB(
            boundary_A,
            search_minx, search_miny, search_minz,
            search_maxx, search_maxy, search_maxz);
        boundary_B = FilterSetByAABB(
            boundary_B,
            search_minx, search_miny, search_minz,
            search_maxx, search_maxy, search_maxz);
    }
    if (boundary_A.empty() || boundary_B.empty()) {
        LogPathDebug("[RefineNx] boundary_A/B empty, fallback coarse");
        return FlightDistanceCalculator::Calculate(component_A, component_B, obstacles_pure, xsize, ysize, zsize, threshold_voxel_units);
    }

    // 2) patch = boundary_A 外扩 threshold（暂定30mm；后续改参数传入）
    const double refine_mm = double(threshold_length);
    const double vs = (voxel_size > 1e-9f) ? double(voxel_size) : 1.0;
    int rings = (int)std::ceil(refine_mm / vs);
    rings = std::max(1, std::min(rings, 40)); // 防爆上限

    VoxelSet patch_coarse_x = Dilate26(boundary_A, xsize, ysize, zsize, rings);
    if (use_search_aabb) {
        patch_coarse_x = FilterSetByAABB(
            patch_coarse_x,
            search_minx, search_miny, search_minz,
            search_maxx, search_maxy, search_maxz);
    }

    LogPathDebug("[RefineNx] refine_mm=" + std::to_string(refine_mm) +
                 " voxel_size=" + std::to_string(voxel_size) +
                 " -> rings=" + std::to_string(rings));
    LogVoxelSetAABB("[RefineNx] boundary_A", boundary_A);
    LogVoxelSetAABB("[RefineNx] boundary_B", boundary_B);
    LogVoxelSetAABB("[RefineNx] patch_coarse_x", patch_coarse_x);

    // 3) 构建 Nx subTypes（只对 coarse 障碍体素细判）
    const double epsN_world = double(voxel_size) * 0.01 *1.0f / g_refine_scale;
    LogPathDebug("[RefineNx] build SubGridNU16 epsN_world=" + std::to_string(epsN_world));

    const long long t0 = (long long)std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count();

    // 新增：只细分障碍表面 coarse voxel
    VoxelSet obst_surf_in_patch = ExtractObstacleSurfaceInPatch(
        obstacles_pure,      // 全局障碍
        patch_coarse_x,      // refine patch
        xsize, ysize, zsize);

    VoxelSet obstacles_inner;
    for (const auto& v : obstacles_pure) {
        if (patch_coarse_x.find(v) == patch_coarse_x.end()) continue; // 只关心 patch 内
        if (obst_surf_in_patch.find(v) != obst_surf_in_patch.end()) continue; // 剔除外壳
        obstacles_inner.insert(v);
    }
    LogPathDebug("[RefineNx] obstacles_pure count=" + std::to_string(obstacles_pure.size()));
    LogVoxelSetAABB("[RefineNx] obst_surf_in_patch", obst_surf_in_patch);
    LogVoxelSetAABB("[RefineNx] obstacles_inner", obstacles_inner);
    LogPathDebug("[RefineNx] obstacles_inner (in patch but not surface) count=" + std::to_string(obstacles_inner.size()));

    const TriangleMesh* sceneMeshForPatch = sceneMesh;
    TriangleMesh sceneMeshPatchLocal;
    if (sceneMesh != nullptr && !patch_coarse_x.empty()) {
        int patchMinX, patchMinY, patchMinZ, patchMaxX, patchMaxY, patchMaxZ;
        if (ComputePatchAABB(patch_coarse_x, patchMinX, patchMinY, patchMinZ, patchMaxX, patchMaxY, patchMaxZ)) {
            const float meshPadWorld = voxel_size * 2.0f;
            const float worldMinX = offset_vec.x() + patchMinX * voxel_size - meshPadWorld;
            const float worldMinY = offset_vec.y() + patchMinY * voxel_size - meshPadWorld;
            const float worldMinZ = offset_vec.z() + patchMinZ * voxel_size - meshPadWorld;
            const float worldMaxX = offset_vec.x() + (patchMaxX + 1) * voxel_size + meshPadWorld;
            const float worldMaxY = offset_vec.y() + (patchMaxY + 1) * voxel_size + meshPadWorld;
            const float worldMaxZ = offset_vec.z() + (patchMaxZ + 1) * voxel_size + meshPadWorld;

            sceneMeshPatchLocal = FilterMeshToWorldAABB_Local(
                *sceneMesh,
                worldMinX, worldMinY, worldMinZ,
                worldMaxX, worldMaxY, worldMaxZ);
            sceneMeshForPatch = &sceneMeshPatchLocal;

            LogPathDebug("[RefineNx] sceneMesh patch crop tris=" +
                std::to_string(sceneMesh->size()) + "->" + std::to_string(sceneMeshPatchLocal.size()) +
                " patch_world=(" +
                std::to_string(worldMinX) + "," + std::to_string(worldMinY) + "," + std::to_string(worldMinZ) +
                ")->(" +
                std::to_string(worldMaxX) + "," + std::to_string(worldMaxY) + "," + std::to_string(worldMaxZ) + ")");
        }
    }

    SubGridNU16 subTypes = BuildSubTypesU16_ByMeshOccupancyInPatch(
        patch_coarse_x,
        // obstacles_pure,
        obst_surf_in_patch,   // 只细化 patch 内的障碍表面体素
        *sceneMeshForPatch,
        offset_vec,
        voxel_size,
        epsN_world,
        g_refine_scale);

    LogSubGridInfo("[RefineNx] subTypes", subTypes);
    LogSubTypesStats("[RefineNx] subTypes", subTypes);

    const long long t1 = (long long)std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count();
    LogPathDebug("[Time] BuildSubTypes ms=" + std::to_string(t1 - t0));
    std::cout << "Time: BuildSubTypes ms=" << (t1 - t0) << std::endl;

    if (subTypes.data.empty()) {
        LogPathDebug("[RefineNx][FAIL] subTypes empty, fallback coarse");
        return FlightDistanceCalculator::Calculate(component_A, component_B, obstacles_pure, xsize, ysize, zsize, threshold_voxel_units);
    }

        // // 调试：导出 patch 内所有 coarse+sub 障碍体素
        // DumpCoarseAndSubVoxelsInPatchToWorldObj(
        //     "C:\\temp\\refine_obstacles_patch_world.obj",
        //     patch_coarse_x,
        //     obstacles_pure,
        //     subTypes,
        //     g_refine_scale,
        //     offset_vec,
        //     voxel_size,
        //     /*max_coarse_voxels=*/50000000,
        //     /*max_sub_voxels=*/100000000);

    // 4) 混合分辨率最短路：coarse + patch内Nx
    MRNodeN hitGoal;
    double bestG = std::numeric_limits<double>::infinity();
    MRNodeN hitGoalAStar;
    double bestGAStar = std::numeric_limits<double>::infinity();
    MRNodeN hitGoalTheta;
    double bestGTheta = std::numeric_limits<double>::infinity();
    std::vector<MRNodeN> mrNpathAStar;
    std::vector<MRNodeN> mrNpathTheta;

    std::vector<MRNodeN> mrNpath = MRAStar_Mixed_Coarse_SubN(
        boundary_A, boundary_B,
        obstacles_pure,
        obstacles_inner,
        patch_coarse_x,
        subTypes,
        xsize, ysize, zsize,
        threshold_voxel_units,
        &hitGoal, &bestG,
        &mrNpathAStar, &hitGoalAStar, &bestGAStar,
        &mrNpathTheta, &hitGoalTheta, &bestGTheta,
        MeshA, MeshB, sceneMeshForPatch, offset_vec, voxel_size, epsN_world, g_refine_scale,
        use_search_aabb,
        search_minx, search_miny, search_minz,
        search_maxx, search_maxy, search_maxz);

    const long long t2 = (long long)std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count();
    LogPathDebug("[Time] MRAStar_Mixed_Coarse_SubN ms=" + std::to_string(t2 - t1));
    std::cout << "Time: MRAStar_Mixed_Coarse_SubN ms=" << (t2 - t1) << std::endl;

    LogPathDebug("[RefineNx] Mixed Dijkstra ms=" + std::to_string(t2 - t1) +
                 " path.size=" + std::to_string(mrNpath.size()) +
                 " bestG=" + (std::isfinite(bestG) ? std::to_string(bestG) : std::string("inf")) +
                 " hitGoal=(" + std::to_string(hitGoal.level) + "," +
                               std::to_string(hitGoal.x) + "," +
                               std::to_string(hitGoal.y) + "," +
                               std::to_string(hitGoal.z) + ")");

    if (mrNpath.empty() && mrNpathAStar.empty() && mrNpathTheta.empty()) {
        LogPathDebug("[RefineNx] not found, fallback coarse");
        return FlightDistanceCalculator::Calculate(component_A, component_B, obstacles_pure, xsize, ysize, zsize, threshold_voxel_units);
    }

    DistanceResult result;

    if (!mrNpathAStar.empty()) {
        result.has_astar_candidate = true;
        result.astar_candidate_distance = bestGAStar;
        result.astar_candidate_path = MRNPathToCoarseCompressed(mrNpathAStar, g_refine_scale);
    }
    if (!mrNpathTheta.empty()) {
        result.has_theta_candidate = true;
        result.theta_candidate_distance = bestGTheta;
        result.theta_candidate_path = MRNPathToCoarseCompressed(mrNpathTheta, g_refine_scale);
    }

    if (!result.has_astar_candidate && !result.has_theta_candidate) {
        LogPathDebug("[RefineNx] no raw candidate path after MR search, fallback coarse");
        return FlightDistanceCalculator::Calculate(component_A, component_B, obstacles_pure, xsize, ysize, zsize, threshold_voxel_units);
    }

    const bool prefer_astar = result.has_astar_candidate &&
        (!result.has_theta_candidate || bestGAStar <= bestGTheta);

    const std::vector<Voxel>& default_path =
        prefer_astar ? result.astar_candidate_path : result.theta_candidate_path;
    const double default_dist =
        prefer_astar ? bestGAStar : bestGTheta;

    result.success = !default_path.empty();
    result.exceeded_threshold = false;
    result.distance = default_dist;
    result.path = default_path;
    if (!result.path.empty()) {
        result.start_point = result.path.front();
        result.end_point = result.path.back();
        result.geom_path.clear();
        result.geom_path.reserve(result.path.size());
        for (const auto& v : result.path) {
            result.geom_path.emplace_back(float(v.x), float(v.y), float(v.z));
        }
    }

    LogPathDebug("[RefineNx] raw candidates only: astar_size=" +
                 std::to_string(result.astar_candidate_path.size()) +
                 " theta_size=" + std::to_string(result.theta_candidate_path.size()) +
                 " default=" + std::string(prefer_astar ? "astar" : "theta"));
    return result;
}


// 把一组体素（障碍/零件等）导出成 OBJ：每个体素一个小立方体（12个三角形）
// 说明：OBJ 会比较大；建议只导出 obstacles 的 surface 或限制数量。
static void DumpVoxelsToObj_Cubes(
    const std::string& objPath,
    const VoxelSet& voxels,
    float cube_size = 1.0f,
    size_t max_voxels = 200000)
{
    std::ofstream ofs(objPath, std::ios::out);
    if (!ofs.is_open()) {
        LogPathDebug(std::string("[OBJ] FAILED to open: ") + objPath);
        return;
    }

    ofs << "# voxel cubes\n";
    ofs << "# count=" << voxels.size() << " max_dump=" << max_voxels << "\n";

    // 一个 cube 8 顶点，12 三角形（用 f 三角面）
    // 顶点顺序：
    // 0:(0,0,0) 1:(1,0,0) 2:(1,1,0) 3:(0,1,0)
    // 4:(0,0,1) 5:(1,0,1) 6:(1,1,1) 7:(0,1,1)
    auto writeCube = [&](float ox, float oy, float oz, size_t baseIndex1) {
        const float s = cube_size;

        // v
        ofs << "v " << ox     << " " << oy     << " " << oz     << "\n"; // 1
        ofs << "v " << ox + s << " " << oy     << " " << oz     << "\n"; // 2
        ofs << "v " << ox + s << " " << oy + s << " " << oz     << "\n"; // 3
        ofs << "v " << ox     << " " << oy + s << " " << oz     << "\n"; // 4
        ofs << "v " << ox     << " " << oy     << " " << oz + s << "\n"; // 5
        ofs << "v " << ox + s << " " << oy     << " " << oz + s << "\n"; // 6
        ofs << "v " << ox + s << " " << oy + s << " " << oz + s << "\n"; // 7
        ofs << "v " << ox     << " " << oy + s << " " << oz + s << "\n"; // 8

        // 12 triangles (OBJ 1-based)
        const size_t v0 = baseIndex1 + 0;
        const size_t v1 = baseIndex1 + 1;
        const size_t v2 = baseIndex1 + 2;
        const size_t v3 = baseIndex1 + 3;
        const size_t v4 = baseIndex1 + 4;
        const size_t v5 = baseIndex1 + 5;
        const size_t v6 = baseIndex1 + 6;
        const size_t v7 = baseIndex1 + 7;

        // bottom z
        ofs << "f " << v0 << " " << v1 << " " << v2 << "\n";
        ofs << "f " << v0 << " " << v2 << " " << v3 << "\n";
        // top z
        ofs << "f " << v4 << " " << v6 << " " << v5 << "\n";
        ofs << "f " << v4 << " " << v7 << " " << v6 << "\n";
        // +x
        ofs << "f " << v1 << " " << v5 << " " << v6 << "\n";
        ofs << "f " << v1 << " " << v6 << " " << v2 << "\n";
        // -x
        ofs << "f " << v0 << " " << v3 << " " << v7 << "\n";
        ofs << "f " << v0 << " " << v7 << " " << v4 << "\n";
        // +y
        ofs << "f " << v3 << " " << v2 << " " << v6 << "\n";
        ofs << "f " << v3 << " " << v6 << " " << v7 << "\n";
        // -y
        ofs << "f " << v0 << " " << v4 << " " << v5 << "\n";
        ofs << "f " << v0 << " " << v5 << " " << v1 << "\n";
    };

    size_t written = 0;
    size_t vertBase1 = 1; // OBJ 顶点从 1 开始

    for (const auto& v : voxels) {
        if (written >= max_voxels) break;
        // cube 放在体素格 [x,x+1] etc
        writeCube(float(v.x), float(v.y), float(v.z), vertBase1);
        vertBase1 += 8;
        ++written;
    }

    ofs.close();
    LogPathDebug("[OBJ] wrote " + std::to_string(written) + " voxel-cubes to " + objPath);
}

// 只导出障碍表面（6-neighbor surface），文件更小更易看
static void DumpObstaclesSurfaceToObj(
    const std::string& objPath,
    const VoxelSet& obstacles,
    size_t max_voxels = 200000)
{
    VoxelSet surf = VoxelUtils::ExtractSurface(obstacles);
    LogPathDebug("[OBJ] obstacles=" + std::to_string(obstacles.size()) +
                 " surface=" + std::to_string(surf.size()));
    DumpVoxelsToObj_Cubes(objPath, surf, /*cube_size=*/1.0f, max_voxels);
}




DistanceResult FlightDistanceCalculator::Calculate(
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    double threshold)
{
    DistanceResult result;

    if (component_A.empty() || component_B.empty()) {
        return result;
    }

    // 提取边界
    VoxelSet boundary_A = VoxelUtils::ExtractBoundary(component_A);
    VoxelSet boundary_B = VoxelUtils::ExtractBoundary(component_B);

    // 快速估算，如果估算距离都超过阈值，直接返回
    double estimated_dist = FastEstimator::EstimateDistance(boundary_A, boundary_B);
    if (estimated_dist > threshold) {
        result.distance = estimated_dist;
        result.exceeded_threshold = true;
        return result;
    }

    // 双向A*搜索
    std::priority_queue<SearchNode, std::vector<SearchNode>, std::greater<SearchNode>> open_A;
    std::priority_queue<SearchNode, std::vector<SearchNode>, std::greater<SearchNode>> open_B;

    std::unordered_map<Voxel, double, Voxel::Hash> g_cost_A;
    std::unordered_map<Voxel, double, Voxel::Hash> g_cost_B;
    std::unordered_map<Voxel, Voxel, Voxel::Hash> parent_A;
    std::unordered_map<Voxel, Voxel, Voxel::Hash> parent_B;

    // 强化判定函数：在 A* 扩展过程中，严格检查每一步的可行性，防止穿墙
    auto IsStepValidStrict = [&](const Voxel& from, const Voxel& to) -> bool {
        if (!VoxelUtils::IsInBounds(to, xsize, ysize, zsize)) return false;
        if (obstacles.find(to) != obstacles.end()) return false; // 终点格是障碍格：直接不允许
        // 严格检查 from->to 线段经过的每个体素格：防止 26 邻域对角穿角
        // return PathUtils::IsLineCollisionFreeStrict(from, to, obstacles, xsize, ysize, zsize, /*samples=*/12);
        return PathUtils::IsLineCollisionFreeStrict(from, to, obstacles, xsize, ysize, zsize, /*samples=*/12);
    };

    // 快速版判定函数：只检查终点格，不做多点采样，效率更高但可能有少量穿墙风险
    auto IsStepValidFast = [&](const Voxel& from, const Voxel& to) -> bool {
        if (!VoxelUtils::IsInBounds(to, xsize, ysize, zsize)) return false;
        if (obstacles.find(to) != obstacles.end()) return false;

        // 防“对角穿角/穿薄片边缘”的廉价规则（不做多点采样）
        if (IsDiagonalCornerCutBlocked(from, to, obstacles)) return false;

        return true;
    };

        // 从 boundary 中抽样 K 个点用于启发式（避免每次 O(|boundary|) 扫描）
    auto SampleBoundarySpatialBuckets = [&](const VoxelSet& b, int bx, int by, int bz) {
        std::vector<Voxel> out;
        if (b.empty()) return out;
        if (bx < 1) bx = 1; if (by < 1) by = 1; if (bz < 1) bz = 1;

        int minx, miny, minz, maxx, maxy, maxz;
        auto it0 = b.begin();
        minx = maxx = it0->x; miny = maxy = it0->y; minz = maxz = it0->z;
        for (const auto& v : b) {
            minx = std::min(minx, v.x); maxx = std::max(maxx, v.x);
            miny = std::min(miny, v.y); maxy = std::max(maxy, v.y);
            minz = std::min(minz, v.z); maxz = std::max(maxz, v.z);
        }

        const int sx = std::max(1, maxx - minx + 1);
        const int sy = std::max(1, maxy - miny + 1);
        const int sz = std::max(1, maxz - minz + 1);

        const int nb = bx * by * bz;
        out.resize(nb);
        std::vector<char> filled(nb, 0);

        auto bucketIndex = [&](const Voxel& v) -> int {
            int ix = (v.x - minx) * bx / sx; if (ix >= bx) ix = bx - 1;
            int iy = (v.y - miny) * by / sy; if (iy >= by) iy = by - 1;
            int iz = (v.z - minz) * bz / sz; if (iz >= bz) iz = bz - 1;
            return ix + iy * bx + iz * bx * by;
        };

        for (const auto& v : b) {
            int id = bucketIndex(v);
            if (!filled[id]) {
                out[id] = v;
                filled[id] = 1;
            }
        }

        // 压缩掉没填充的桶
        std::vector<Voxel> compact;
        compact.reserve(nb);
        for (int i = 0; i < nb; ++i) if (filled[i]) compact.push_back(out[i]);
        if (compact.empty()) compact.push_back(*b.begin());
        return compact;
    };

    // 64个桶（4*4*4）比“unordered_set 间隔采样”稳定很多
    const auto sampA = SampleBoundarySpatialBuckets(boundary_A, 6, 6, 6);
    const auto sampB = SampleBoundarySpatialBuckets(boundary_B, 6, 6, 6);

    auto HeuToSamples = [&](const Voxel& v, const std::vector<Voxel>& samp) -> double {
        double best = std::numeric_limits<double>::infinity();
        for (const auto& t : samp) {
            const double dx = double(v.x - t.x);
            const double dy = double(v.y - t.y);
            const double dz = double(v.z - t.z);
            const double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d < best) best = d;
        }
        return best;
    };

    auto hA = [&](const Voxel& v) { return HeuToSamples(v, sampB); }; // A侧估到B
    auto hB = [&](const Voxel& v) { return HeuToSamples(v, sampA); }; // B侧估到A

    // 初始化A侧：跳过落在障碍里的边界体素（解决组件/障碍冲突）
    size_t A_boundary_total = boundary_A.size();
    size_t A_filtered_oob = 0;
    size_t A_filtered_obstacle = 0;
    size_t A_pushed = 0;

        // 记录初始化入队的 portal（可选）
    std::vector<Voxel> initA_portals_dump;
    std::vector<Voxel> initB_portals_dump;
    const int kPortalRings = 5; // 从 seed 向外扩展多少层格子作为 portal 候选，经验值；过大可能爆炸，过小可能找不到可行路径

        // 局部工具：seed(可在障碍内) -> strict portals(free)，不使用函数指针，直接捕获 IsStepValidStrict
    auto CollectStrictPortalsFromSeed = [&](const Voxel& seed,
                                           std::vector<std::pair<Voxel, double>>& out_portals)
    {
        out_portals.clear();
        if (!VoxelUtils::IsInBounds(seed, xsize, ysize, zsize)) return;

        std::unordered_set<Voxel, Voxel::Hash> vis;
        vis.reserve((size_t)kPortalRings * 64);

        std::vector<Voxel> frontier;
        frontier.push_back(seed);
        vis.insert(seed);

        for (int r = 1; r <= kPortalRings; ++r) {
            std::vector<Voxel> next;
            next.reserve(frontier.size() * 26);

            for (const auto& v : frontier) {
                auto nbs = VoxelNeighborhood::Get26Neighbors(v);
                for (const auto& nb : nbs) {
                    const Voxel& u = nb.voxel;
                    if (!VoxelUtils::IsInBounds(u, xsize, ysize, zsize)) continue;
                    if (!vis.insert(u).second) continue;

                    // portal 必须是 free
                    if (obstacles.find(u) == obstacles.end()) {
                        // 关键：seed->portal 必须 strict 无穿薄片
                        if (IsStepValidStrict(seed, u)) {
                            const double dx = double(u.x - seed.x);
                            const double dy = double(u.y - seed.y);
                            const double dz = double(u.z - seed.z);
                            const double g0 = std::sqrt(dx * dx + dy * dy + dz * dz);
                            out_portals.emplace_back(u, g0);
                        }
                    }
                    next.push_back(u);
                }
            }

            frontier.swap(next);
            if (frontier.empty()) break;
        }
    };

    bool isSecondRound = false; 


    for (const auto& voxel : boundary_A) {
        if (!VoxelUtils::IsInBounds(voxel, xsize, ysize, zsize)) {
            ++A_filtered_oob;
            continue;
        }
        Voxel seed = voxel;
        if (obstacles.find(voxel) != obstacles.end()) {
            ++A_filtered_obstacle;
            continue;
        }
        double h = hA(voxel);
        open_A.push({ voxel, 0.0, h, voxel, true });
        g_cost_A[voxel] = 0.0;
        parent_A.emplace(voxel, voxel);
        ++A_pushed;
    }

    // 第二轮：initNoFree -> conflict seeds 生成 portals 入 open
    if (open_A.empty()) {
        isSecondRound = true;
        VoxelSet conflictSeedsA;
        conflictSeedsA.reserve(boundary_A.size() / 2 + 16);
        for (const auto& v : boundary_A) {
            if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) continue;
            if (obstacles.find(v) != obstacles.end()) conflictSeedsA.insert(v);
        }

        // portal->best g 去重（保证严格最短初始化）
        std::unordered_map<Voxel, double, Voxel::Hash> bestPortalG;
        bestPortalG.reserve(conflictSeedsA.size() * 2 + 16);

        std::vector<std::pair<Voxel, double>> portals;
        for (const auto& seed : conflictSeedsA) {
            CollectStrictPortalsFromSeed(seed, portals);
            for (const auto& pr : portals) {
                const Voxel& p = pr.first;
                const double g0 = pr.second;
                auto it = bestPortalG.find(p);
                if (it == bestPortalG.end() || g0 < it->second) bestPortalG[p] = g0;
            }
        }

        for (const auto& kv : bestPortalG) {
            const Voxel& p = kv.first;
            const double g0 = kv.second;
            const double h = hA(p);

            open_A.push({ p, g0, g0 + h, p, true });
            g_cost_A[p] = g0;
            parent_A[p] = p;
            ++A_pushed;

            if (initA_portals_dump.size() < 2000) initA_portals_dump.push_back(p);
        }

        LogPathDebug("[A*][INIT_PORTAL_FALLBACK] A conflictSeeds=" + std::to_string(conflictSeedsA.size()) +
                     " portals=" + std::to_string(bestPortalG.size()));
    }

        // （调试）记录 B 侧初始化入队的所有 seed 坐标，便于离线查看
    std::vector<Voxel> openB_seeds;
    openB_seeds.reserve(boundary_B.size());

    // 初始化B侧：同理
    size_t B_boundary_total = boundary_B.size();
    size_t B_filtered_oob = 0;
    size_t B_filtered_obstacle = 0;
    size_t B_pushed = 0;

    for (const auto& voxel : boundary_B) {
        if (!VoxelUtils::IsInBounds(voxel, xsize, ysize, zsize)) {
            ++B_filtered_oob;
            continue;
        }
        Voxel seed = voxel;
        if (obstacles.find(voxel) != obstacles.end()) {
            ++B_filtered_obstacle;
            continue;
        }
        double h = hB(voxel);
        open_B.push({ voxel, 0.0, h, voxel, false });
        g_cost_B[voxel] = 0.0;
        parent_B.emplace(voxel, voxel);
        ++B_pushed;
        
        openB_seeds.push_back(voxel);
    }

    if (open_B.empty()) {
        isSecondRound = true;
        VoxelSet conflictSeedsB;
        conflictSeedsB.reserve(boundary_B.size() / 2 + 16);
        for (const auto& v : boundary_B) {
            if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) continue;
            if (obstacles.find(v) != obstacles.end()) conflictSeedsB.insert(v);
        }

        std::unordered_map<Voxel, double, Voxel::Hash> bestPortalG;
        bestPortalG.reserve(conflictSeedsB.size() * 2 + 16);

        std::vector<std::pair<Voxel, double>> portals;
        for (const auto& seed : conflictSeedsB) {
            CollectStrictPortalsFromSeed(seed, portals);
            for (const auto& pr : portals) {
                const Voxel& p = pr.first;
                const double g0 = pr.second;
                auto it = bestPortalG.find(p);
                if (it == bestPortalG.end() || g0 < it->second) bestPortalG[p] = g0;
            }
        }

        for (const auto& kv : bestPortalG) {
            const Voxel& p = kv.first;
            const double g0 = kv.second;
            const double h = hB(p);

            open_B.push({ p, g0, g0 + h, p, false });
            g_cost_B[p] = g0;
            parent_B[p] = p;
            ++B_pushed;

            if (initB_portals_dump.size() < 2000) initB_portals_dump.push_back(p);
        }

        LogPathDebug("[A*][INIT_PORTAL_FALLBACK] B conflictSeeds=" + std::to_string(conflictSeedsB.size()) +
                     " portals=" + std::to_string(bestPortalG.size()));
    }


    LogPathDebug(
        "[A*][INIT_FILTER] A: boundary_total=" + std::to_string(A_boundary_total) +
        " filtered_oob=" + std::to_string(A_filtered_oob) +
        " filtered_obstacle=" + std::to_string(A_filtered_obstacle) +
        " pushed=" + std::to_string(A_pushed));

    LogPathDebug(
        "[A*][INIT_FILTER] B: boundary_total=" + std::to_string(B_boundary_total) +
        " filtered_oob=" + std::to_string(B_filtered_oob) +
        " filtered_obstacle=" + std::to_string(B_filtered_obstacle) +
        " pushed=" + std::to_string(B_pushed));

    if (open_A.empty() || open_B.empty()) {
        // 记录“起点/终点 seed 全被障碍占用”，供 CalculateEx 决定是否触发细化
        result.coarse_init_no_free_seed_A = open_A.empty();
        result.coarse_init_no_free_seed_B = open_B.empty();

        LogPathDebug("[A*] init failed: all boundary voxels are blocked by obstacles."
                     " open_A=" + std::to_string(open_A.size()) +
                     " open_B=" + std::to_string(open_B.size()));
        result.exceeded_threshold = true;
        return result;
    }
    LogPathDebug("[A*] Init voxel counts: "
        " open_A=" + std::to_string(open_A.size()) +
        " open_B=" + std::to_string(open_B.size()));

    double best_cost = std::numeric_limits<double>::infinity();
    Voxel meeting_point;
    bool found_path = false;

    // ===== A* 进度追踪（写文件日志，避免控制台干扰）=====
    const int kLogEveryPop = 100000;  // 每弹出多少个节点打印一次（可调小：200；可调大：10000）
    size_t popA = 0, popB = 0;

    auto LogPop = [&](char side,
                      const SearchNode& cur,
                      size_t popCount,
                      size_t openSize,
                      size_t gSizeThis,
                      size_t gSizeOther,
                      double best) {
        if (kLogEveryPop <= 0) return;
        if ((popCount % size_t(kLogEveryPop)) != 0) return;

        LogPathDebug(std::string("[A*][POP ") + side + "] pop=" + std::to_string(popCount) +
            " cur=(" + std::to_string(cur.voxel.x) + "," + std::to_string(cur.voxel.y) + "," + std::to_string(cur.voxel.z) + ")" +
            " f=" + std::to_string(cur.f_cost) +
            " parent=(" + std::to_string(cur.parent.x) + "," + std::to_string(cur.parent.y) + "," + std::to_string(cur.parent.z) + ")" +
            " open=" + std::to_string(openSize) +
            " g_this=" + std::to_string(gSizeThis) +
            " g_other=" + std::to_string(gSizeOther) +
            " best=" + (std::isfinite(best) ? std::to_string(best) : std::string("inf")));
    };

    auto LogMeet = [&](char side, const Voxel& meet, double total, double best) {
        LogPathDebug(std::string("[A*][MEET ") + side + "] meet=(" +
            std::to_string(meet.x) + "," + std::to_string(meet.y) + "," + std::to_string(meet.z) + ")" +
            " total=" + std::to_string(total) +
            " best=" + std::to_string(best));
    };

    // 双向搜索
    while (!open_A.empty() || !open_B.empty()) {
        // 防止：已经找到 best 但仍然继续 pop 上千万次才结束
        if (found_path) {
            const double fA = open_A.empty() ? std::numeric_limits<double>::infinity() : open_A.top().f_cost;
            const double fB = open_B.empty() ? std::numeric_limits<double>::infinity() : open_B.top().f_cost;

            if (fA >= best_cost && fB >= best_cost) {
                LogPathDebug("[A*][STOP] best=" + std::to_string(best_cost) +
                             " fA=" + std::to_string(fA) +
                             " fB=" + std::to_string(fB) +
                             " popA=" + std::to_string(popA) +
                             " popB=" + std::to_string(popB));
                break;
            }
        }

        // 扩展A侧
        if (!open_A.empty()) {
            SearchNode current = open_A.top();
            open_A.pop();

            ++popA;

            LogPop('A', current, popA, open_A.size(), g_cost_A.size(), g_cost_B.size(), best_cost);

            // 如果当前节点的g_cost已经超过阈值，提前终止
            if (current.g_cost > threshold) {
                continue;
            }

            if (current.g_cost >= best_cost) {
                continue;
            }

            // 检查是否与B侧相遇
            auto it_B = g_cost_B.find(current.voxel);
            if (it_B != g_cost_B.end()) {
                // A侧最后一步合法？
                if (!IsStepValidFast(current.parent, current.voxel)) {
                    continue;
                }

                // B侧最后一步也必须合法（否则终点附近可能穿薄片）
                auto itPB = parent_B.find(current.voxel);
                if (itPB != parent_B.end()) {
                    const Voxel& pB = itPB->second;
                    if (pB != current.voxel) { // seed 的自指 parent 跳过
                        if (!IsStepValidFast(pB, current.voxel)) {
                            continue;
                        }
                    }
                }

                double total_cost = current.g_cost + it_B->second;
                if (total_cost < best_cost) {
                    best_cost = total_cost;
                    meeting_point = current.voxel;
                    found_path = true;

                    //// 找到路径且在阈值内，可以继续搜索看是否有更好的
                    // if (total_cost <= threshold) {
                    //     continue;
                    // }
                    // else {
                    //     // 超过阈值，直接退出
                    //     break;
                    // }
                    LogMeet('A', meeting_point, total_cost, best_cost);
                }
                continue;
            }

            if (g_cost_A[current.voxel] < current.g_cost) {
                continue;
            }

            // 扩展邻居
            // （可选）邻居统计：只在同样的间隔打印一次，避免太吵
            int nb_total = 0, nb_inbounds = 0, nb_notobs = 0, nb_stepok = 0, nb_pushed = 0;

            auto neighbors = VoxelNeighborhood::Get26Neighbors(current.voxel);
            for (const auto& neighbor : neighbors) {
                ++nb_total;
                const Voxel& nxt = neighbor.voxel;

                if (!VoxelUtils::IsInBounds(nxt, xsize, ysize, zsize)) {
                    continue;
                }
                ++nb_inbounds;

                if (obstacles.find(nxt) != obstacles.end()) {
                    continue;
                }
                ++nb_notobs;

                if (IsFaceNeighbor(current.voxel, nxt) &&
                    component_A.find(nxt) != component_A.end()) {
                    continue;
                }

                if (!IsStepValidFast(current.voxel, nxt)) {
                    continue;
                }
                ++nb_stepok;

                double new_g = current.g_cost + neighbor.distance;
                if (new_g > threshold) {
                    continue;
                }

                auto it = g_cost_A.find(nxt);
                if (it == g_cost_A.end() || new_g < it->second) {
                    g_cost_A[nxt] = new_g;
                    parent_A[nxt] = current.voxel;
                    double h = hA(nxt);
                    open_A.push({ nxt, new_g, new_g + h, current.voxel, true });
                    ++nb_pushed;
                }
            }

            if (kLogEveryPop > 0 && (popA % size_t(kLogEveryPop)) == 0) {
                LogPathDebug("[A*][EXPAND A] nb_total=" + std::to_string(nb_total) +
                    " inb=" + std::to_string(nb_inbounds) +
                    " free=" + std::to_string(nb_notobs) +
                    " step_ok=" + std::to_string(nb_stepok) +
                    " pushed=" + std::to_string(nb_pushed));
            }
        }

        // 扩展B侧（对称）
        if (!open_B.empty()) {
            SearchNode current = open_B.top();
            open_B.pop();

            ++popB;

            LogPop('B', current, popB, open_B.size(), g_cost_B.size(), g_cost_A.size(), best_cost);

            if (current.g_cost > threshold) {
                continue;
            }

            if (current.g_cost >= best_cost) {
                continue;
            }

            auto it_A = g_cost_A.find(current.voxel);
            if (it_A != g_cost_A.end()) {
                // 【强化判定】：检查这一跳是否穿墙
                if (!IsStepValidFast(current.parent, current.voxel)) {
                    continue;
                }

                auto itPA = parent_A.find(current.voxel);
                if (itPA != parent_A.end()) {
                    const Voxel& pA = itPA->second;
                    if (pA != current.voxel) {
                        if (!IsStepValidFast(pA, current.voxel)) {
                            continue;
                        }
                    }
                }

                double total_cost = current.g_cost + it_A->second;
                if (total_cost < best_cost) {
                    best_cost = total_cost;
                    meeting_point = current.voxel;
                    found_path = true;

                    // if (total_cost <= threshold) {
                    //     continue;
                    // }
                    // else {
                    //     break;
                    // }
                    LogMeet('B', meeting_point, total_cost, best_cost);
                }
                continue;
            }

            if (g_cost_B[current.voxel] < current.g_cost) {
                continue;
            }

            int nb_total = 0, nb_inbounds = 0, nb_notobs = 0, nb_stepok = 0, nb_pushed = 0;

            auto neighbors = VoxelNeighborhood::Get26Neighbors(current.voxel);
            for (const auto& neighbor : neighbors) {
                ++nb_total;
                const Voxel& nxt = neighbor.voxel;

                if (!VoxelUtils::IsInBounds(nxt, xsize, ysize, zsize)) {
                    continue;
                }
                ++nb_inbounds;

                if (obstacles.find(nxt) != obstacles.end()) {
                    continue;
                }
                ++nb_notobs;

                if (IsFaceNeighbor(current.voxel, nxt) &&
                    component_B.find(nxt) != component_B.end()) {
                    continue;
                }

                if (!IsStepValidFast(current.voxel, nxt)) {
                    continue;
                }
                ++nb_stepok;

                double new_g = current.g_cost + neighbor.distance;
                if (new_g > threshold) {
                    continue;
                }

                auto it = g_cost_B.find(nxt);
                if (it == g_cost_B.end() || new_g < it->second) {
                    g_cost_B[nxt] = new_g;
                    parent_B[nxt] = current.voxel;
                    double h = hB(nxt);
                    open_B.push({ nxt, new_g, new_g + h, current.voxel, false });
                    ++nb_pushed;
                }
            }

            if (kLogEveryPop > 0 && (popB % size_t(kLogEveryPop)) == 0) {
                LogPathDebug("[A*][EXPAND B] nb_total=" + std::to_string(nb_total) +
                    " inb=" + std::to_string(nb_inbounds) +
                    " free=" + std::to_string(nb_notobs) +
                    " step_ok=" + std::to_string(nb_stepok) +
                    " pushed=" + std::to_string(nb_pushed));
            }
        }
    }

    LogPathDebug("[A*][AFTER_LOOP] found_path=" + std::string(found_path ? "1" : "0") +
        " best_cost=" + (std::isfinite(best_cost) ? std::to_string(best_cost) : std::string("inf")) +
        " open_A=" + std::to_string(open_A.size()) +
        " open_B=" + std::to_string(open_B.size()) +
        " popA=" + std::to_string(popA) +
        " popB=" + std::to_string(popB));

    // 构建结果
    if (found_path && best_cost <= threshold) {
        // 如果发生过第二轮 portal fallback：这条路径仅用于 UB（长度上界），不要填 path（否则后处理会把它当有效路径修补/拉直）
        if (isSecondRound) {
            result.success = false;                 // 表示“不是最终有效 coarse 路径”
            result.distance = best_cost;            // 但长度有效，可作为 UB
            result.exceeded_threshold = false;
            result.path.clear();
            result.geom_path.clear();
            result.ub_only = true;                  // 细化阶段根据这个标记决定是否使用这个结果作为 UB

            LogPathDebug("[A*][UB_ONLY] isSecondRound=1, return UB distance only: " + std::to_string(best_cost));
            return result;
        }


        result.success = true;
        result.distance = best_cost;
        result.exceeded_threshold = false;
        result.path = ReconstructPath(parent_A, parent_B, meeting_point);

        bool hit_voxel_obstacle = DebugPathHitsVoxelObstacle(result.path, obstacles, component_A, component_B);
        // 在这里打个断点，看 hit_voxel_obstacle 是 true 还是 false

        // 1) 先对 A* 原始路径做逐段“严格 3 体素安全距离”的修补
        auto fixed_segments = FixPathSegmentsStrict(
            result.path, obstacles, component_A, component_B, xsize, ysize, zsize);

        LogPathDebug("[AFTER_SEG_FIX] path size = " + std::to_string(fixed_segments.size()));
        DebugPathHitsVoxelObstacle(fixed_segments, obstacles, component_A, component_B);

        if (!result.path.empty()) {  // 进行路径拉直
            result.path = std::move(fixed_segments);

            result.start_point = result.path.front();
            result.end_point = result.path.back();

            // 2) 额外构建一条浮点几何路径（格子坐标即可，先不考虑 voxel_size）
            result.geom_path.clear();
            result.geom_path.reserve(result.path.size());
            for (const auto& v : result.path) {
                result.geom_path.emplace_back(
                    static_cast<float>(v.x),
                    static_cast<float>(v.y),
                    static_cast<float>(v.z));
            }
        }
    }
    else if (found_path && best_cost > threshold) {
        // UB-only 时同样只返回距离（但标 exceeded）
        if (isSecondRound) {
            result.success = false;
            result.distance = best_cost;
            result.exceeded_threshold = true;
            result.path.clear();
            result.geom_path.clear();
            result.ub_only = true;

            LogPathDebug("[A*][UB_ONLY] isSecondRound=1, UB exceeds threshold. best_cost=" + std::to_string(best_cost));
            return result;
        }

        // 找到了路径但超过阈值
        result.success = false;
        result.distance = best_cost;
        result.exceeded_threshold = true;
        // 不填充路径

        LogPathDebug("[A*] Path exceeds threshold: best_cost=" + std::to_string(best_cost) +
                     " threshold=" + std::to_string(threshold));
    }
    else {
        // 未找到路径或距离太远
        result.exceeded_threshold = true;
        LogPathDebug("[A*] No path found within threshold. best_cost=" + std::to_string(best_cost) +
                        " threshold=" + std::to_string(threshold));
    }

    return result;
}


std::vector<Voxel> CreepDistanceCalculator::ReconstructPath(
    const std::unordered_map<Voxel, Voxel, Voxel::Hash>& came_from_A,
    const std::unordered_map<Voxel, Voxel, Voxel::Hash>& came_from_B,
    const Voxel& meeting_point)
{
    std::vector<Voxel> path;

    // 从起点到相遇点的路径
    std::vector<Voxel> path_from_start;
    Voxel current = meeting_point;

    while (came_from_A.find(current) != came_from_A.end()) {
        path_from_start.push_back(current);
        current = came_from_A.at(current);
    }
    path_from_start.push_back(current);

    std::reverse(path_from_start.begin(), path_from_start.end());

    // 从相遇点到终点的路径
    std::vector<Voxel> path_to_end;
    current = meeting_point;

    while (came_from_B.find(current) != came_from_B.end()) {
        current = came_from_B.at(current);
        path_to_end.push_back(current);
    }

    // 合并路径
    path = path_from_start;
    path.insert(path.end(), path_to_end.begin(), path_to_end.end());

    return path;
}


DistanceResult CreepDistanceCalculator::Calculate(
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    double threshold)
{
    DistanceResult result;

    // 提取表面
    VoxelSet surface = VoxelUtils::ExtractSurface(obstacles);

    // 部件在表面上的部分
    VoxelSet surface_A, surface_B;
    for (const auto& v : component_A) {
        if (surface.find(v) != surface.end()) {
            surface_A.insert(v);
        }
    }
    for (const auto& v : component_B) {
        if (surface.find(v) != surface.end()) {
            surface_B.insert(v);
        }
    }

    if (surface_A.empty() || surface_B.empty()) {
        return result;
    }

    // 快速估算
    double estimated_dist = FastEstimator::EstimateDistance(surface_A, surface_B);
    if (estimated_dist > threshold) {
        result.distance = estimated_dist;
        result.exceeded_threshold = true;
        return result;
    }

    // 双向Dijkstra
    std::priority_queue<SearchNode, std::vector<SearchNode>, std::greater<SearchNode>> open_A;
    std::priority_queue<SearchNode, std::vector<SearchNode>, std::greater<SearchNode>> open_B;

    std::unordered_map<Voxel, double, Voxel::Hash> cost_A;
    std::unordered_map<Voxel, double, Voxel::Hash> cost_B;
    std::unordered_map<Voxel, Voxel, Voxel::Hash> parent_A;
    std::unordered_map<Voxel, Voxel, Voxel::Hash> parent_B;

    for (const auto& voxel : surface_A) {
        open_A.push({ voxel, 0.0, voxel });
        cost_A[voxel] = 0.0;
    }

    for (const auto& voxel : surface_B) {
        open_B.push({ voxel, 0.0, voxel });
        cost_B[voxel] = 0.0;
    }

    double best_cost = std::min(threshold, std::numeric_limits<double>::infinity());
    Voxel meeting_point;
    bool found_path = false;

    while (!open_A.empty() || !open_B.empty()) {
        if (!open_A.empty()) {
            SearchNode current = open_A.top();
            open_A.pop();

            if (current.cost > threshold) {
                break;
            }

            if (current.cost >= best_cost) {
                break;
            }

            auto it_B = cost_B.find(current.voxel);
            if (it_B != cost_B.end()) {
                double total = current.cost + it_B->second;
                if (total < best_cost) {
                    best_cost = total;
                    meeting_point = current.voxel;
                    found_path = true;

                    if (total <= threshold) {
                        continue;
                    }
                    else {
                        break;
                    }
                }
                continue;
            }

            if (cost_A[current.voxel] < current.cost) {
                continue;
            }

            auto neighbors = VoxelNeighborhood::Get26Neighbors(current.voxel);
            for (const auto& neighbor : neighbors) {
                if (surface.find(neighbor.voxel) == surface.end()) {
                    continue;
                }

                double new_cost = current.cost + neighbor.distance;

                if (new_cost > threshold) {
                    continue;
                }

                auto it = cost_A.find(neighbor.voxel);
                if (it == cost_A.end() || new_cost < it->second) {
                    cost_A[neighbor.voxel] = new_cost;
                    parent_A[neighbor.voxel] = current.voxel;
                    open_A.push({ neighbor.voxel, new_cost, current.voxel });
                }
            }
        }

        if (!open_B.empty()) {
            SearchNode current = open_B.top();
            open_B.pop();

            if (current.cost > threshold) {
                break;
            }

            if (current.cost >= best_cost) {
                break;
            }

            auto it_A = cost_A.find(current.voxel);
            if (it_A != cost_A.end()) {
                double total = current.cost + it_A->second;
                if (total < best_cost) {
                    best_cost = total;
                    meeting_point = current.voxel;
                    found_path = true;

                    if (total <= threshold) {
                        continue;
                    }
                    else {
                        break;
                    }
                }
                continue;
            }

            if (cost_B[current.voxel] < current.cost) {
                continue;
            }

            auto neighbors = VoxelNeighborhood::Get26Neighbors(current.voxel);
            for (const auto& neighbor : neighbors) {
                if (surface.find(neighbor.voxel) == surface.end()) {
                    continue;
                }

                double new_cost = current.cost + neighbor.distance;

                if (new_cost > threshold) {
                    continue;
                }

                auto it = cost_B.find(neighbor.voxel);
                if (it == cost_B.end() || new_cost < it->second) {
                    cost_B[neighbor.voxel] = new_cost;
                    parent_B[neighbor.voxel] = current.voxel;
                    open_B.push({ neighbor.voxel, new_cost, current.voxel });
                }
            }
        }
    }

    if (found_path && best_cost <= threshold) {
        result.success = true;
        result.distance = best_cost;
        result.exceeded_threshold = false;
        result.path = ReconstructPath(parent_A, parent_B, meeting_point);

        if (!result.path.empty()) {
            result.start_point = result.path.front();
            result.end_point = result.path.back();
        }
    }
    else if (found_path && best_cost > threshold) {
        result.success = false;
        result.distance = best_cost;
        result.exceeded_threshold = true;
    }
    else {
        result.exceeded_threshold = true;
    }

    return result;
}

// ============================================
// FastEstimator 实现
// ============================================

double FastEstimator::EstimateDistance(
    const VoxelSet& component_A,
    const VoxelSet& component_B)
{
    if (component_A.empty() || component_B.empty()) {
        return std::numeric_limits<double>::infinity();
    }

    Voxel seed_A = *component_A.begin();
    Voxel closest_B = FindClosestVoxel(seed_A, component_B);
    Voxel closest_A = FindClosestVoxel(closest_B, component_A);

    double dx = closest_A.x - closest_B.x;
    double dy = closest_A.y - closest_B.y;
    double dz = closest_A.z - closest_B.z;

    return std::sqrt(dx*dx + dy*dy + dz*dz);
}

Voxel FastEstimator::FindClosestVoxel(const Voxel& seed, const VoxelSet& targets) {
    Voxel closest;
    double min_dist = std::numeric_limits<double>::infinity();

    for (const auto& target : targets) {
        double dx = seed.x - target.x;
        double dy = seed.y - target.y;
        double dz = seed.z - target.z;
        double dist = std::sqrt(dx*dx + dy*dy + dz*dz);

        if (dist < min_dist) {
            min_dist = dist;
            closest = target;
        }
    }

    return closest;
}

// 严格检查一条体素段是否安全（带 0.3 体素安全距离）
static bool IsSegmentSafeStrict(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    int xsize, int ysize, int zsize)
{
    // 只要一端在 A 或 B 上，就视为“端点段”，不做 0.3 体素严格判定
    if (component_A.find(a) != component_A.end() ||
        component_B.find(a) != component_B.end() ||
        component_A.find(b) != component_A.end() ||
        component_B.find(b) != component_B.end()) {
        return true;
    }

    int samples = 100;
    return PathUtils::IsLineCollisionFreeStrict(a, b, obstacles, xsize, ysize, zsize, samples);
}

// 在以 a 为中心的局部小盒子里，对 a->b 做 6 邻域 BFS，寻找不穿 obstacles 的最短路径
static bool LocalBFSFixSegment(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int max_radius,
    std::vector<Voxel>& out_path)
{
    out_path.clear();

    int min_x = std::max(0, a.x - max_radius);
    int max_x = std::min(xsize - 1, a.x + max_radius);
    int min_y = std::max(0, a.y - max_radius);
    int max_y = std::min(ysize - 1, a.y + max_radius);
    int min_z = std::max(0, a.z - max_radius);
    int max_z = std::min(zsize - 1, a.z + max_radius);

    auto in_local = [&](const Voxel& v) {
        return v.x >= min_x && v.x <= max_x &&
            v.y >= min_y && v.y <= max_y &&
            v.z >= min_z && v.z <= max_z;
        };

    if (!in_local(a) || !in_local(b)) {
        return false;
    }

    std::queue<Voxel> q;
    std::unordered_map<Voxel, Voxel, Voxel::Hash> parent;
    std::unordered_set<Voxel, Voxel::Hash> visited;

    q.push(a);
    visited.insert(a);

    static const int dirs[6][3] = {
        { 1, 0, 0}, {-1, 0, 0},
        { 0, 1, 0}, { 0,-1, 0},
        { 0, 0, 1}, { 0, 0,-1}
    };

    bool found = false;

    while (!q.empty()) {
        Voxel cur = q.front();
        q.pop();

        if (cur == b) {
            found = true;
            break;
        }

        for (int k = 0; k < 6; ++k) {
            Voxel nxt(cur.x + dirs[k][0],
                cur.y + dirs[k][1],
                cur.z + dirs[k][2]);

            if (!VoxelUtils::IsInBounds(nxt, xsize, ysize, zsize)) continue;
            if (!in_local(nxt)) continue;

            if (obstacles.find(nxt) != obstacles.end()) continue;

            if (visited.find(nxt) != visited.end()) continue;
            visited.insert(nxt);
            parent[nxt] = cur;
            q.push(nxt);
        }
    }

    if (!found) {
        return false;
    }

    std::vector<Voxel> rev;
    Voxel cur = b;
    rev.push_back(cur);
    while (cur.x != a.x || cur.y != a.y || cur.z != a.z) {
        cur = parent[cur];
        rev.push_back(cur);
    }
    std::reverse(rev.begin(), rev.end());

    out_path = std::move(rev);
    return true;
}

// 对原始 path 的每一对相邻点做严格检查，如果段不安全，尝试用局部 BFS 路径替代
static std::vector<Voxel> FixPathSegmentsStrict(
    const std::vector<Voxel>& path,
    const VoxelSet& obstacles,
    const VoxelSet& component_A,
    const VoxelSet& component_B,
    int xsize, int ysize, int zsize)
{
    if (path.size() < 2) return path;

    std::vector<Voxel> fixed;
    fixed.reserve(path.size() * 2);

    for (size_t i = 0; i + 1 < path.size(); ++i) {
        const Voxel& a = path[i];
        const Voxel& b = path[i + 1];

        fixed.push_back(a);

        if (IsSegmentSafeStrict(a, b, obstacles, component_A, component_B, xsize, ysize, zsize)) {
            continue;
        }

        LogPathDebug("[SEG_STRICT_BAD] idx=" + std::to_string(i) +
            " a=(" + std::to_string(a.x) + "," +
            std::to_string(a.y) + "," +
            std::to_string(a.z) + ")" +
            " b=(" + std::to_string(b.x) + "," +
            std::to_string(b.y) + "," +
            std::to_string(b.z) + ")");

        std::vector<Voxel> local;
        bool fixed_ok = false;

        int radius = 2; // 不够可以调 3
        if (LocalBFSFixSegment(a, b, obstacles, xsize, ysize, zsize, radius, local)) {
            if (local.size() >= 2) {
                for (size_t k = 1; k + 1 < local.size(); ++k) {
                    fixed.push_back(local[k]);
                }
            }
            fixed_ok = true;

            LogPathDebug("[SEG_STRICT_FIXED] idx=" + std::to_string(i) +
                " added=" + std::to_string(
                    local.size() > 2 ? (local.size() - 2) : 0));
        }

        if (!fixed_ok) {
            LogPathDebug("[SEG_STRICT_FIX_FAILED] idx=" + std::to_string(i) +
                " a=(" + std::to_string(a.x) + "," +
                std::to_string(a.y) + "," +
                std::to_string(a.z) + ")" +
                " b=(" + std::to_string(b.x) + "," +
                std::to_string(b.y) + "," +
                std::to_string(b.z) + ")");
        }
    }

    fixed.push_back(path.back());
    return fixed;
}

bool PathUtils::IsLineCollisionFreeStrict(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int samples)
{
    double ax = (double)a.x;
    double ay = (double)a.y;
    double az = (double)a.z;
    double bx = (double)b.x;
    double by = (double)b.y;
    double bz = (double)b.z;

    for (int i = 0; i <= samples; ++i) {
        double t = (double)i / samples;
        double fx = ax + t * (bx - ax);
        double fy = ay + t * (by - ay);
        double fz = az + t * (bz - az);

        // 关键：用 floor，把“点所在的体素格”当成碰撞判定
        int vx = (int)std::floor(fx);
        int vy = (int)std::floor(fy);
        int vz = (int)std::floor(fz);
        Voxel v(vx, vy, vz);

        if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) {
            return false; // 出界视作碰撞
        }
        if (obstacles.find(v) != obstacles.end()) {
            return false; // 采样点所在格是障碍 → 碰撞
        }
    }

    return true;
}

// 为 ShortcutPathFinal 使用的稍微宽松的判障：
// 允许在靠近终点 b 的最后 allow_end_samples 个采样点踩在障碍体素上，
// 其余中间采样点仍然严格不能进 obstacles。
bool PathUtils::IsLineCollisionFreeRelaxedForShortcut(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int samples,
    int allow_end_samples)
{
    // 基于 strict 版本的实现做改造
    const double ax = (double)a.x;
    const double ay = (double)a.y;
    const double az = (double)a.z;
    const double bx = (double)b.x;
    const double by = (double)b.y;
    const double bz = (double)b.z;

    if (samples < 1) samples = 1;
    if (allow_end_samples < 0) allow_end_samples = 0;
    if (allow_end_samples > samples) allow_end_samples = samples;

    for (int i = 0; i <= samples; ++i) {
        double t = (double)i / samples;
        double fx = ax + t * (bx - ax);
        double fy = ay + t * (by - ay);
        double fz = az + t * (bz - az);

        int vx = (int)std::floor(fx);
        int vy = (int)std::floor(fy);
        int vz = (int)std::floor(fz);
        Voxel v(vx, vy, vz);

        if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) {
            return false;
        }

        // 判断当前采样点距离终点有多近
        // i 越接近 samples，点越接近 b
        bool is_end_region = (samples - i) < allow_end_samples;

        if (obstacles.find(v) != obstacles.end()) {
            if (is_end_region) {
                // 终点附近踩到障碍：允许，跳过继续
                continue;
            } else {
                // 中间任何地方踩障碍：视为碰撞
                return false;
            }
        }
    }
    return true;
}

bool PathUtils::IsLineCollisionFreeAllowEndVoxel(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int samples)
{
    double ax = (double)a.x;
    double ay = (double)a.y;
    double az = (double)a.z;
    double bx = (double)b.x;
    double by = (double)b.y;
    double bz = (double)b.z;

    if (samples < 1) samples = 1;

    for (int i = 0; i <= samples; ++i) {
        double t = (double)i / samples;
        double fx = ax + t * (bx - ax);
        double fy = ay + t * (by - ay);
        double fz = az + t * (bz - az);

        int vx = (int)std::floor(fx);
        int vy = (int)std::floor(fy);
        int vz = (int)std::floor(fz);
        Voxel v(vx, vy, vz);

        if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) {
            return false;
        }

        // 终点格：允许在障碍里，直接跳过
        if (v.x == b.x && v.y == b.y && v.z == b.z) {
            continue;
        }

        if (obstacles.find(v) != obstacles.end()) {
            return false;
        }
    }
    return true;
}

bool PathUtils::IsLineCollisionFree(
    const Voxel& a,
    const Voxel& b,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize,
    int samples)
{
    // 采样从 a 到 b 的直线，检查是否经过障碍物
    double ax = static_cast<double>(a.x);
    double ay = static_cast<double>(a.y);
    double az = static_cast<double>(a.z);
    double bx = static_cast<double>(b.x);
    double by = static_cast<double>(b.y);
    double bz = static_cast<double>(b.z);

    for (int i = 0; i <= samples; ++i) {
        double t = static_cast<double>(i) / samples;
        int x = static_cast<int>(std::round(ax + t * (bx - ax)));
        int y = static_cast<int>(std::round(ay + t * (by - ay)));
        int z = static_cast<int>(std::round(az + t * (bz - az)));

        Voxel v(x, y, z);
        if (!VoxelUtils::IsInBounds(v, xsize, ysize, zsize)) {
            return false; // 出界视为碰撞
        }
        if (obstacles.find(v) != obstacles.end()) {
            return false; // 碰到障碍
        }
    }
    return true;
}

std::vector<Voxel> PathUtils::ShortcutPath(
    const std::vector<Voxel>& path,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize)
{
    if (path.size() <= 2) return path;

    const int samples = 200; // 采样越细，越严格，但也稍慢一点
    const size_t n = path.size();

    std::vector<Voxel> new_path;
    new_path.reserve(n);
    size_t i = 0;

    while (i < n - 1) {
        // 当前起点必然保留
        new_path.push_back(path[i]);

        // 从尽可能远的 j 开始尝试，优先直接连到终点
        size_t j_best = i + 1;
        for (size_t j = n - 1; j > i + 0; --j) {
            if (PathUtils::IsLineCollisionFreeStrict(
                    path[i], path[j],
                    obstacles,
                    xsize, ysize, zsize,
                    samples)) {
                j_best = j;
                break;
            }
        }

        // 前进到能到达的最远 j_best
        i = j_best;
    }

    // 最后一个点（终点）补上
    if (new_path.empty() || !(new_path.back() == path.back())) {
        new_path.push_back(path.back());
    }

    return new_path;
}

std::vector<Vector3> PathUtils::ShortcutPathFinal(
    const std::vector<Vector3>& path,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize)
{
    const size_t n = path.size();
    if (n <= 2) return path;

    const int line_samples = 200;   // 判障采样密度
    const int path_samples = 200;   // 每轮在整段上采样的个数

    LogPathDebug("======== ShortcutPathFinal BEGIN (uniform,float) ========");
    LogPathDebug("  input path size = " + std::to_string(n));

    // 直接复制一份浮点路径
    std::vector<Vector3> fpath = path;

    // 1) 预计算每一段的长度和整个折线的总长度（用 Vector3）
    std::vector<double> seg_len(n - 1, 0.0);
    std::vector<double> prefix_len(n, 0.0);
    double total_len = 0.0;

    auto distP = [](const Vector3& a, const Vector3& b) {
        const double dx = double(b.x() - a.x());
        const double dy = double(b.y() - a.y());
        const double dz = double(b.z() - a.z());
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    };

    for (size_t i = 0; i + 1 < n; ++i) {
        seg_len[i] = distP(fpath[i], fpath[i + 1]);
        total_len += seg_len[i];
        prefix_len[i + 1] = total_len;
    }

    if (total_len <= 0.0) {
        LogPathDebug("  total_len <= 0, return original path");
        return path;
    }

    // 2) 弧长采样：s in [0, total_len]，得到折线上对应的 Vector3 点
    auto samplePointOnPath = [&](double s) -> Vector3 {
        if (s <= 0.0)  return fpath.front();
        if (s >= total_len) return fpath.back();

        size_t seg_idx = 0;
        while (seg_idx + 1 < n && prefix_len[seg_idx + 1] < s) {
            ++seg_idx;
        }
        if (seg_idx >= n - 1) {
            return fpath.back();
        }

        const double seg_start_s = prefix_len[seg_idx];
        const double local = s - seg_start_s;
        const double L = seg_len[seg_idx];
        double t = (L > 1e-9) ? (local / L) : 0.0;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;

        const Vector3& P0 = fpath[seg_idx];
        const Vector3& P1 = fpath[seg_idx + 1];

        return P0 + (P1 - P0) * float(t);
    };

    // Vector3 -> Voxel，用于判障
    auto pointToVoxel = [&](const Vector3& p) -> Voxel {
        int vx = static_cast<int>(std::floor(p.x()));
        int vy = static_cast<int>(std::floor(p.y()));
        int vz = static_cast<int>(std::floor(p.z()));
        return Voxel(vx, vy, vz);
    };

    // 判障：输入连续点 A/B，内部转成 voxel 段
    auto isFreeAM = [&](const Vector3& aP, const Vector3& bP, bool allow_end_voxel) {
        Voxel a = pointToVoxel(aP);
        Voxel b = pointToVoxel(bP);

        int  allow_end = 10;
        bool ok = false;

        if (allow_end_voxel) {
            ok = PathUtils::IsLineCollisionFreeAllowEndVoxel(
                a, b, obstacles, xsize, ysize, zsize, line_samples);
        } else {
            ok = PathUtils::IsLineCollisionFreeRelaxedForShortcut(
                a, b, obstacles, xsize, ysize, zsize, line_samples, allow_end);
        }

        return ok;
    };

    std::vector<Vector3> new_fpath;
    new_fpath.reserve(n);

    // 当前弧长位置 & 连续点
    double   sa = 0.0;
    Vector3  A  = fpath.front();
    new_fpath.push_back(A);

    // 3) 主循环
    while (sa < total_len - 1e-6) {
        int local_samples = path_samples;
        if (local_samples < 1) local_samples = 1;

        bool    found_M = false;
        Vector3 bestM;
        double  best_s = sa;

        for (int k = local_samples; k >= 1; --k) {
            double alpha = double(k) / double(local_samples);
            double sM = sa + alpha * (total_len - sa);
            if (sM <= sa + 1e-9) continue;

            Vector3 MP = samplePointOnPath(sM);
            Voxel   M  = pointToVoxel(MP);

            if (!VoxelUtils::IsInBounds(M, xsize, ysize, zsize)) {
                continue;
            }

            bool M_in_obs = (obstacles.find(M) != obstacles.end());
            bool allow_end_voxel = false;

            if (M_in_obs) {
                Voxel Avox = pointToVoxel(A);
                int dx = Avox.x - M.x;
                int dy = Avox.y - M.y;
                int dz = Avox.z - M.z;

                int step_x = (dx > 0) ? 1 : (dx < 0 ? -1 : 0);
                int step_y = (dy > 0) ? 1 : (dy < 0 ? -1 : 0);
                int step_z = (dz > 0) ? 1 : (dz < 0 ? -1 : 0);

                Voxel next(M.x + step_x, M.y + step_y, M.z + step_z);

                bool surface_ok = false;
                if (VoxelUtils::IsInBounds(next, xsize, ysize, zsize) &&
                    obstacles.find(next) == obstacles.end()) {
                    surface_ok = true;
                }

                if (!surface_ok) {
                    continue;
                } else {
                    allow_end_voxel = true;
                }
            }

            if (isFreeAM(A, MP, allow_end_voxel)) {
                bestM  = MP;
                best_s = sM;
                found_M = true;
                break;
            }
        }

        if (found_M) {
            if (new_fpath.empty() ||
                distP(bestM, new_fpath.back()) > 1e-6) {
                new_fpath.push_back(bestM);
            }
            A  = bestM;
            sa = best_s;
        } else {
            // fallback: 下一个原控制点
            size_t seg_idx = 0;
            while (seg_idx + 1 < n && prefix_len[seg_idx + 1] <= sa + 1e-6) {
                ++seg_idx;
            }

            if (seg_idx + 1 < n) {
                Vector3 fallbackP = fpath[seg_idx + 1];
                if (new_fpath.empty() ||
                    distP(fallbackP, new_fpath.back()) > 1e-6) {
                    new_fpath.push_back(fallbackP);
                }
                A  = fallbackP;
                sa = prefix_len[seg_idx + 1];
            } else {
                break;
            }
        }

        if (total_len - sa < 1e-6) {
            break;
        }
    }

    if (distP(new_fpath.back(), fpath.back()) > 1e-6) {
        new_fpath.push_back(fpath.back());
    }

    LogPathDebug("  output float path size = " + std::to_string(new_fpath.size()));
    for (size_t i = 0; i < new_fpath.size(); ++i) {
        const auto& p = new_fpath[i];
        LogPathDebug("    [OUT " + std::to_string(i) + "] = ("
            + std::to_string(p.x()) + ","
            + std::to_string(p.y()) + ","
            + std::to_string(p.z()) + ")");
    }
    LogPathDebug("======== ShortcutPathFinal END (uniform,float) ========");
    return new_fpath;
}

std::vector<Vector3> PathUtils::ShortcutPathFinalGeom(
    const std::vector<Vector3>& pathWorld,
    const TriangleMesh& sceneMesh,
    double safe_epsilon)
{
    const size_t n = pathWorld.size();
    if (n <= 2) return pathWorld;

    if (safe_epsilon <= 0.0) safe_epsilon = 1.0;

    LogPathDebug("======== ShortcutPathFinalGeom BEGIN ========");
    LogPathDebug("  input points = " + std::to_string(n) + ", safe_epsilon = " + std::to_string(safe_epsilon));

    // 1) 预计算每一段的长度和整条折线总长度（世界坐标）
    std::vector<double> seg_len(n - 1, 0.0);
    std::vector<double> prefix_len(n, 0.0);
    double total_len = 0.0;

    auto distP = [](const Vector3& a, const Vector3& b) {
        const double dx = double(b.x() - a.x());
        const double dy = double(b.y() - a.y());
        const double dz = double(b.z() - a.z());
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    };

    for (size_t i = 0; i + 1 < n; ++i) {
        seg_len[i] = distP(pathWorld[i], pathWorld[i + 1]);
        total_len += seg_len[i];
        prefix_len[i + 1] = total_len;
    }

    LogPathDebug("  total_len = " + std::to_string(total_len));
    if (total_len <= 0.0) {
        LogPathDebug("  total_len <= 0, return original");
        LogPathDebug("======== ShortcutPathFinalGeom END ========");
        return pathWorld;
    }

    // 2) 弧长采样：s in [0, total_len]，得到折线上对应的 Vector3 点
    auto samplePointOnPath = [&](double s) -> Vector3 {
        if (s <= 0.0)  return pathWorld.front();
        if (s >= total_len) return pathWorld.back();

        size_t seg_idx = 0;
        while (seg_idx + 1 < n && prefix_len[seg_idx + 1] < s) {
            ++seg_idx;
        }
        if (seg_idx >= n - 1) {
            return pathWorld.back();
        }

        const double seg_start_s = prefix_len[seg_idx];
        const double local = s - seg_start_s;
        const double L = seg_len[seg_idx];
        double t = (L > 1e-9) ? (local / L) : 0.0;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;

        const Vector3& P0 = pathWorld[seg_idx];
        const Vector3& P1 = pathWorld[seg_idx + 1];
        return P0 + (P1 - P0) * float(t);
    };

    // 3) 判障：给定连续点 A/B，检查线段 AB 是否与 sceneMesh 相交
    auto isSegmentFreeGeom = [&](const Vector3& A_in,
        const Vector3& B_in,
        double shrinkA,   // A 端缩进的世界长度
        double shrinkB)   // B 端缩进的世界长度
        -> bool
    {
        Vector3 AB = B_in - A_in;
        double  L  = AB.norm();
        if (L < 1e-6) return false;

        // 计算真正用于检测的 A', B' （首尾缩进）
        double shrink_total = shrinkA + shrinkB;
        if (shrink_total >= L * 0.9) {
            // 缩太多就放弃这条连线
            return false;
        }

        Vector3 dir = AB * float(1.0 / L);
        Vector3 A = A_in + dir * float(shrinkA);
        Vector3 B = B_in - dir * float(shrinkB);

        // 先用 SegmentCollidesWithMesh 做一次粗判
        double safe_epsilon_for_segment = 0.0f;
        if (GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, safe_epsilon_for_segment)) {
            LogPathDebug("[ShortcutGeom] collide: A=(" +
                std::to_string(A.x()) + "," + std::to_string(A.y()) + "," + std::to_string(A.z()) +
                ") B=(" + std::to_string(B.x()) + "," + std::to_string(B.y()) + "," + std::to_string(B.z()) + ")");
            return false;
        }

        int samples = 7; // 额外的内部采样数，越大越严格但也更慢
        for (int i = 1; i <= samples - 1; ++i) {
            double t = double(i) / samples;
            Vector3 sampleP = A + (B - A) * float(t);
            Vector3 closest;
            float   sd = GeometryUtils::signedDistanceToMeshForEndpoint(sampleP, sceneMesh, &closest, nullptr);
            if (std::isfinite(sd) && sd < 0.0f) {
                LogPathDebug("[ShortcutGeom] collide(sample inside): A=(" +
                    std::to_string(A.x()) + "," + std::to_string(A.y()) + "," + std::to_string(A.z()) +
                    ") B=(" + std::to_string(B.x()) + "," + std::to_string(B.y()) + "," + std::to_string(B.z()) +
                    ") sample_t=" + std::to_string(t) + " sd=" + std::to_string(sd));
                return false;
            }
        }

        return true;
    };

    std::vector<Vector3> newPath;
    newPath.reserve(n);

    // 当前弧长位置 & 连续点
    double  sa = 0.0;
    Vector3 A  = pathWorld.front();
    newPath.push_back(A);

    const int path_samples = 100;   // 为每一段 AM 在弧长上尝试的采样数
    const double shrink_end  = safe_epsilon * 1.5;  

    LogPathDebug("[ShortcutDebug] start, original points: " + std::to_string(n) + ", total length: " + std::to_string(total_len));

    // 主循环：在整个弧长 [0, total_len] 上，从当前 A 出发，寻找能到达的最远 M
    while (sa < total_len - 1e-6) {
        int local_samples = path_samples;
        if (local_samples < 1) local_samples = 1;

        bool    found_M = false;
        Vector3 bestM;
        double  best_s = sa;

        {   // 尝试直接连接到后面原路径上的控制点（如果它们在 A 的前面且可行的话），优先找到最远的那个
            // 当前 A 所在的大致段索引（按 prefix_len 反推）
            size_t seg_idx = 0;
            while (seg_idx + 1 < n && prefix_len[seg_idx + 1] <= sa + 1e-6) {
                ++seg_idx;
            }
    
            // 从后往前扫描所有控制点 j（保留最后一个点 pathWorld.back()）
            for (size_t j = n - 1; j > seg_idx; --j) {
                const Vector3& M = pathWorld[j];
    
                // j==n-1 表示终点，首尾都在障碍壳上：两端都缩 shrink_end
                double shrinkA = shrink_end;
                double shrinkB = shrink_end;
    
                if (!isSegmentFreeGeom(A, M, shrinkA, shrinkB)) {
                    LogPathDebug("[ShortcutGeomFail] seg_idx=" + std::to_string(seg_idx) + "cannot connect to orig j=" +
                                 std::to_string(j) + " s=" + std::to_string(prefix_len[j]));
                    continue;
                }
    
                bestM  = M;
                best_s = prefix_len[j];
                found_M = true;
    
                LogPathDebug("[ShortcutGeomSucc] seg_idx=" + std::to_string(seg_idx) + "connect to orig j=" +
                             std::to_string(j) + " s=" + std::to_string(best_s));
                break; 
            }
        }

        // 从远到近尝试每个候选 M，优先找到最远的那个（如果有的话）
        if (!found_M) {
            for (int k = local_samples; k >= 1; --k) {
                double alpha = double(k) / double(local_samples);
                double sM = sa + alpha * (total_len - sa);
                if (sM <= sa + 1e-9) continue;

                Vector3 M = samplePointOnPath(sM);

                double shrinkA = shrink_end;
                double shrinkB = shrink_end;

                if (!isSegmentFreeGeom(A, M, shrinkA, shrinkB))
                    continue;

                bestM  = M;
                best_s = sM;
                found_M = true;
                LogPathDebug("[ShortcutGeom] connect sample s=" +
                             std::to_string(best_s));
                break;  // 从远到近，第一个可行的就是“最远可行”
            }
        }

        if (found_M) {
            // 接入最远可行点 bestM
            LogPathDebug("[ShortcutDebug] successfully from s=" + std::to_string(sa) + " to s=" + std::to_string(best_s) );

            if (newPath.empty() ||
                distP(bestM, newPath.back()) > 1e-6) {
                newPath.push_back(bestM);
            }
            A  = bestM;
            sa = best_s;
        } else {
            // 找不到更远的 M：退回到“下一个原路径点”
            size_t seg_idx = 0;
            while (seg_idx + 1 < n && prefix_len[seg_idx + 1] <= sa + 1e-6) {
                ++seg_idx;
            }

            if (seg_idx + 1 < n) {
                Vector3 fallbackP = pathWorld[seg_idx + 1];

                // 这里可选：如果你也想对这一步做几何判段，可以加一层 isSegmentFreeGeom
                // double shrinkA = shrink_end;
                // double shrinkB = shrink_end;
                // if (!isSegmentFreeGeom(A, fallbackP, shrinkA, shrinkB)) {
                //     LogPathDebug("[ShortcutGeom] fallback A->next orig collide, stop");
                //     break;
                // }

                LogPathDebug("[ShortcutDebug] fallback to next orig point idx=" +
                             std::to_string(seg_idx + 1) +
                             " s=" + std::to_string(prefix_len[seg_idx + 1]));

                if (newPath.empty() ||
                    distP(fallbackP, newPath.back()) > 1e-6) {
                    newPath.push_back(fallbackP);
                }
                A  = fallbackP;
                sa = prefix_len[seg_idx + 1];
            } else {
                break;
            }
        }

        if (total_len - sa < 1e-6) {
            LogPathDebug("[ShortcutGeom] reached total_len");
            break;
        }
    }

    // 确保终点在路径里
    if (distP(newPath.back(), pathWorld.back()) > 1e-6) {
        newPath.push_back(pathWorld.back());
    }

    LogPathDebug("[ShortcutDebug] finished. new points: " + std::to_string(newPath.size()));
    LogPathDebug("======== ShortcutPathFinalGeom END ========");
    
    return newPath;
}

// 最终连续拉直：在连续弧长空间上做“最远可行点”shortcut
// - inPath: 输入路径，世界坐标
// - sceneMesh: 全局障碍壳（不含 A/B，自行减掉或直接传原 mesh）
// - safe_epsilon: 安全间隙（世界单位），控制贴壳程度
std::vector<Vector3> PathUtils::FinalContinuousShortcutGeom(
    const std::vector<Vector3>& inPath,
    const TriangleMesh& sceneMesh,
    double safe_epsilon)
{
    if (inPath.size() <= 2)
        return inPath;
    if (safe_epsilon <= 0.0)
        safe_epsilon = 1.0;

    std::vector<Vector3> out = inPath;

    auto distP = [](const Vector3& a, const Vector3& b) {
        const double dx = double(b.x() - a.x());
        const double dy = double(b.y() - a.y());
        const double dz = double(b.z() - a.z());
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    };

    // 判障（保留你的逻辑，但稍微放松一点）
    auto isSegmentFreeGeom = [&](const Vector3& A_in, const Vector3& B_in) -> bool {
        Vector3 AB = B_in - A_in;
        double  L  = AB.norm();
        if (L < 1e-6) return false;

        const double shrink = safe_epsilon * 3.0; // ⚠️ 比你原来更合理
        if (shrink * 2.0 >= L * 0.95) return false;

        Vector3 dir = AB * float(1.0 / L);
        Vector3 A = A_in + dir * float(shrink);
        Vector3 B = B_in - dir * float(shrink);

        if (GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, 0.0f))
            return false;

        const int   samples    = 6;
        const float inside_tol = float(-0.2 * safe_epsilon);

        for (int i = 1; i < samples - 1; ++i) {
            double t = double(i) / samples;
            Vector3 P = A + (B - A) * float(t);

            Vector3 closest;
            float sd = GeometryUtils::signedDistanceToMeshForEndpoint(
                P, sceneMesh, &closest, nullptr);

            if (!std::isfinite(sd)) continue;
            if (sd < inside_tol)
                return false;
        }

        return true;
    };

    const int MAX_ITERS = 5;
    const double MIN_REL_GAIN = 1e-6;

    for (int it = 0; it < MAX_ITERS; ++it) {
        bool improved_any = false;

        for (size_t i = 1; i + 1 < out.size(); ++i) {
            Vector3 A = out[i-1];
            Vector3 B = out[i];
            Vector3 C = out[i+1];

            double oldLen = distP(A, B) + distP(B, C);

            bool found = false;
            Vector3 bestM1, bestM2;
            double bestNew = oldLen;

            // 采样密度（可以调）
            const int SAMPLES_AB = 10;
            const int SAMPLES_BC = 10;

            for (int s1 = 1; s1 <= SAMPLES_AB; ++s1) {
                double t1 = double(s1) / double(SAMPLES_AB + 1);

                // 稍微偏向 B（更容易削角）
                t1 = std::pow(t1, 0.7);

                Vector3 M1 = A + (B - A) * float(t1);

                for (int s2 = 1; s2 <= SAMPLES_BC; ++s2) {
                    double t2 = double(s2) / double(SAMPLES_BC + 1);
                    t2 = std::pow(t2, 0.7);

                    Vector3 M2 = B + (C - B) * float(t2);

                    // 关键：只检查中间段
                    if (!isSegmentFreeGeom(M1, M2))
                        continue;

                    double newLen = distP(A, M1) + distP(M1, M2) + distP(M2, C);
                    double gain   = oldLen - newLen;
                    double rel    = gain / std::max(1e-6, oldLen);

                    if (rel <= MIN_REL_GAIN)
                        continue;

                    if (!found || newLen < bestNew) {
                        found   = true;
                        bestNew = newLen;
                        bestM1  = M1;
                        bestM2  = M2;
                    }
                }
            }

            if (found) {
                // 替换 B 为 M1, M2
                out[i] = bestM1;
                out.insert(out.begin() + i + 1, bestM2);

                improved_any = true;

                ++i; // 跳过刚插入的点，避免重复处理
            }
        }

        if (!improved_any)
            break;
    }

    // 保证首尾不动
    if (!out.empty()) {
        if ((out.front() - inPath.front()).norm() > 1e-6f)
            out.front() = inPath.front();
        if ((out.back() - inPath.back()).norm() > 1e-6f)
            out.back() = inPath.back();
    }

    return out;
}

std::vector<Vector3> PathUtils::OptimizeWithEndpoints(
    std::vector<Vector3> path,
    const TriangleMesh& sceneMesh,
    const TriangleMesh& meshA,
    const TriangleMesh& meshB,
    double eps)
{
    auto isFree = [&](const Vector3& A, const Vector3& B) {
        return !GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, eps);
    };

    auto length = [&](const std::vector<Vector3>& p) {
        double L = 0;
        for (int i = 0; i + 1 < p.size(); ++i)
            L += (p[i+1] - p[i]).norm();
        return L;
    };

    float radius = 5.0f;

    for (int iter = 0; iter < 10; ++iter)
    {
        double bestLen = length(path);

        // =========================
        // 🔥 起点优化（在 meshA 上滑动）
        // =========================
        Vector3 bestStart = path.front();

        for (int k = 0; k < 30; ++k)
        {
            Vector3 randDir(
                float(rand())/RAND_MAX*2-1,
                float(rand())/RAND_MAX*2-1,
                float(rand())/RAND_MAX*2-1
            );

            Vector3 cand = bestStart + randDir.normalized() * radius;

            Vector3 proj;
            float dist;
            GeometryUtils::closestPointOnMesh(cand, meshA, proj, dist);

            if (!isFree(proj, path[1])) continue;

            auto old = path.front();
            path.front() = proj;

            double L = length(path);
            if (L < bestLen)
            {
                bestLen = L;
                bestStart = proj;
            }

            path.front() = old;
        }

        path.front() = bestStart;

        // =========================
        // 🔥 终点优化（在 meshB 上滑动）
        // =========================
        Vector3 bestEnd = path.back();

        for (int k = 0; k < 30; ++k)
        {
            Vector3 randDir(
                float(rand())/RAND_MAX*2-1,
                float(rand())/RAND_MAX*2-1,
                float(rand())/RAND_MAX*2-1
            );

            Vector3 cand = bestEnd + randDir.normalized() * radius;

            Vector3 proj;
            float dist;
            GeometryUtils::closestPointOnMesh(cand, meshB, proj, dist);

            if (!isFree(path[path.size()-2], proj)) continue;

            auto old = path.back();
            path.back() = proj;

            double L = length(path);
            if (L < bestLen)
            {
                bestLen = L;
                bestEnd = proj;
            }

            path.back() = old;
        }

        path.back() = bestEnd;

        // =========================
        // 🔥 路径优化（用你现在这套）
        // =========================
        path = PathUtils::OptimizePathGlobal(path, sceneMesh, eps);

        radius *= 0.7f;
    }

    return path;
}

std::vector<Vector3> PathUtils::SnapNearObstaclesToSurface(
    const std::vector<Vector3>& inputPath,
    const TriangleMesh& sceneMesh,
    double voxel_size,
    double max_snap_dist_factor /* = 1.0 */)
{
    if (inputPath.size() <= 2) return inputPath;

    std::vector<Vector3> path = inputPath;
    const double max_snap_dist = voxel_size * max_snap_dist_factor;
    const double safe_eps     = voxel_size * 0.05; // 判段安全余量

    auto isFree = [&](const Vector3& A, const Vector3& B) {
        return !GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, safe_eps);
    };

    for (size_t i = 1; i + 1 < path.size(); ++i) { // 不动首尾
        Vector3& P = path[i];

        Vector3 closest;
        float   sd = 0.0f;
        // 你目前有个 signedDistanceToMesh，也有 closestPointOnMesh
        // 这里用 signedDistanceToMesh：既得到距离，也得到投影点
        sd = GeometryUtils::signedDistanceToMesh(P, sceneMesh, &closest, nullptr);

        if (!std::isfinite(sd)) continue;

        // 只处理“离壳子够近”的点
        if (std::fabs(sd) > max_snap_dist) continue;

        Vector3 newP = closest;

        // 防止吸附后把段推入几何内部：检查前后两段都无碰撞
        if (!isFree(path[i-1], newP)) continue;
        if (!isFree(newP, path[i+1])) continue;

        P = newP;
    }

    return path;
}

void PathUtils::OptimizeEndpoint(
    Vector3& endpoint,
    const Vector3& neighbor,
    const TriangleMesh& meshEndpoint,
    const TriangleMesh& sceneMesh,
    double eps)
{
    auto isFree = [&](const Vector3& A, const Vector3& B) {
        return !GeometryUtils::SegmentCollidesWithMesh(A, B, sceneMesh, eps);
    };

    for (int iter = 0; iter < 20; ++iter)
    {
        Vector3 closest;
        float dist;
        GeometryUtils::closestPointOnMesh(endpoint, meshEndpoint, closest, dist);

        // 🔥 切向方向（沿表面滑动）
        Vector3 normal = endpoint - closest;
        float n = normal.norm();
        if (n < 1e-6f) break;
        normal = normal /  n;

        Vector3 toNeighbor = (neighbor - endpoint).normalized();

        // 投影到切平面（关键！）
        Vector3 tangent = toNeighbor - normal * toNeighbor.dot(normal);

        float tn = tangent.norm();
        if (tn < 1e-6f) break;
        tangent = tangent /  tn;

        float step = eps * 2.0f;

        for (int ls = 0; ls < 5; ++ls)
        {
            Vector3 cand = endpoint + tangent * step;

            // 投影回 mesh（保证在表面）
            Vector3 proj;
            float d;
            GeometryUtils::closestPointOnMesh(cand, meshEndpoint, proj, d);

            if (isFree(proj, neighbor))
            {
                endpoint = proj;
                break;
            }

            step *= 0.5f;
        }
    }
}

std::vector<Vector3> PathUtils::OptimizePathGlobal(
    const std::vector<Vector3>& inputPath,
    const TriangleMesh& mesh,
    double eps)
{
    if (inputPath.size() <= 2) return inputPath;

    std::vector<Vector3> path = inputPath;

    auto isFree = [&](const Vector3& A, const Vector3& B) {
        if (GeometryUtils::SegmentCollidesWithMesh(A, B, mesh, eps)) {
            return false;
        }

        Vector3 mid = (A + B) * 0.5f;
        Vector3 closest;
        float   sd = GeometryUtils::signedDistanceToMeshForEndpoint(mid, mesh, &closest, nullptr);
        if (std::isfinite(sd) && sd < 0.0f) {
            return false;
        }

        return true;
    };

    auto length = [&](const std::vector<Vector3>& p) {
        double L = 0;
        for (int i = 0; i + 1 < p.size(); ++i)
            L += (p[i+1] - p[i]).norm();
        return L;
    };

    const int MAX_ITER = 20;

    for (int iter = 0; iter < MAX_ITER; ++iter)
    {
        bool improved = false;

        // =========================
        // 1️⃣ 全局 shortcut（必须保留）
        // =========================
        for (int i = 0; i < (int)path.size(); ++i)
        {
            for (int j = (int)path.size()-1; j > i+1; --j)
            {
                if (isFree(path[i], path[j]))
                {
                    path.erase(path.begin()+i+1, path.begin()+j);
                    improved = true;
                    break;
                }
            }
        }

        // =========================
        // 2️⃣ 连续优化（确定性）
        // =========================
        for (int i = 1; i < (int)path.size()-1; ++i)
        {
            Vector3 prev = path[i-1];
            Vector3 cur  = path[i];
            Vector3 next = path[i+1];

            Vector3 d1 = (prev - cur);
            Vector3 d2 = (next - cur);

            float n1 = d1.norm();
            float n2 = d2.norm();
            if (n1 < 1e-6f || n2 < 1e-6f) continue;

            d1 = d1 / n1;
            d2 = d2 / n2;

            Vector3 dir = d1 + d2;
            float nd = dir.norm();
            if (nd < 1e-6f) continue;
            dir = dir / nd;

            // 🔥 线搜索（关键）
            float step = float(eps * 2.0);
            bool moved = false;

            for (int ls = 0; ls < 5; ++ls)
            {
                Vector3 cand = cur + dir * step;

                if (isFree(prev, cand) && isFree(cand, next))
                {
                    double oldLen = (cur - prev).norm() + (next - cur).norm();
                    double newLen = (cand - prev).norm() + (next - cand).norm();

                    if (newLen < oldLen)
                    {
                        path[i] = cand;
                        improved = true;
                        moved = true;
                        break;
                    }
                }

                step *= 0.5f; // 🔥 回退（避免穿模）
            }

            // 反方向也试一下（防止局部反向）
            if (!moved)
            {
                step = float(eps * 2.0);
                for (int ls = 0; ls < 5; ++ls)
                {
                    Vector3 cand = cur - dir * step;

                    if (isFree(prev, cand) && isFree(cand, next))
                    {
                        double oldLen = (cur - prev).norm() + (next - cur).norm();
                        double newLen = (cand - prev).norm() + (next - cand).norm();

                        if (newLen < oldLen)
                        {
                            path[i] = cand;
                            improved = true;
                            break;
                        }
                    }

                    step *= 0.5f;
                }
            }
        }

        // =========================
        // 3️⃣ 贴障优化（让路径更短）
        // =========================
        for (int i = 1; i < (int)path.size()-1; ++i)
        {
            Vector3 closest;
            float dist;

            GeometryUtils::closestPointOnMesh(path[i], mesh, closest, dist);

            if (dist > eps) continue;

            Vector3 dir = closest - path[i];
            float n = dir.norm();
            if (n < 1e-6f) continue;
            dir = dir / n;

            Vector3 cand = path[i] + dir * (dist - eps * 0.2f);

            if (isFree(path[i-1], cand) && isFree(cand, path[i+1]))
            {
                path[i] = cand;
                improved = true;
            }
        }

        // =========================
        // 4️⃣ 删点
        // =========================
        for (int i = 1; i < (int)path.size()-1; )
        {
            if (isFree(path[i-1], path[i+1]))
            {
                path.erase(path.begin()+i);
                improved = true;
            }
            else i++;
        }

        if (!improved) break;
    }

    return path;
}

// 对整条路径做局部折角优化：对每个 A-B-C，把 B 沿 AC 方向平移，直到即将碰撞为止
static std::vector<Voxel> OptimizeCornersAlongAC(
    const std::vector<Voxel>& path,
    const VoxelSet& obstacles,
    int xsize, int ysize, int zsize)
{
    if (path.size() <= 2) return path;

    const int line_samples = 200;   // 用于 IsLineCollisionFreeStrict 的采样数
    const int move_steps   = 20;    // 每个角最多尝试多少小步
    const double max_move_ratio = 1; // B 最多向 AC 方向移动到距离 A 或 C 的 80% 处，避免完全塌成 AC

    std::vector<Voxel> result = path;

    // 多迭代几轮，直到没有角被改善
    bool improved = true;
    int max_outer_iter = 3;
    int outer_iter = 0;

    while (improved && outer_iter < max_outer_iter) {
        improved = false;
        ++outer_iter;

        for (size_t i = 1; i + 1 < result.size(); ++i) {
            Voxel A = result[i - 1];
            Voxel B = result[i];
            Voxel C = result[i + 1];

            // 先计算一下当前 A-B-C 的长度（用于评估是否改善）
            auto seg_len = [](const Voxel& p, const Voxel& q) {
                double dx = double(q.x - p.x);
                double dy = double(q.y - p.y);
                double dz = double(q.z - p.z);
                return std::sqrt(dx * dx + dy * dy + dz * dz);
            };
            double old_len = seg_len(A, B) + seg_len(B, C);

            // 把 A、B、C 看成 double 点
            double Ax = double(A.x), Ay = double(A.y), Az = double(A.z);
            double Bx = double(B.x), By = double(B.y), Bz = double(B.z);
            double Cx = double(C.x), Cy = double(C.y), Cz = double(C.z);

            // AC 向量
            double ACx = Cx - Ax;
            double ACy = Cy - Ay;
            double ACz = Cz - Az;
            double AC_len2 = ACx * ACx + ACy * ACy + ACz * ACz;
            if (AC_len2 < 1e-6) {
                continue; // A 和 C 几乎重合，不优化这个角
            }

            // 计算 B 在 AC 线段上的投影参数 t0，B0 = A + t0 * AC
            double ABx = Bx - Ax;
            double ABy = By - Ay;
            double ABz = Bz - Az;
            double t0 = (ABx * ACx + ABy * ACy + ABz * ACz) / AC_len2;

            // 把 t0 限制在 [0,1] 内，表示 AC 线段内部
            if (t0 < 0.0) t0 = 0.0;
            if (t0 > 1.0) t0 = 1.0;

            double B0x = Ax + t0 * ACx;
            double B0y = Ay + t0 * ACy;
            double B0z = Az + t0 * ACz;

            // 现在我们让 B 从原始位置向 B0 方向移动，分 move_steps 小步
            double step_x = (B0x - Bx) / move_steps;
            double step_y = (B0y - By) / move_steps;
            double step_z = (B0z - Bz) / move_steps;

            // 控制最大位移比例，避免 B 跑到离 A 或 C 过近位置
            // 这里用 AC 总长度来控制
            double AC_len = std::sqrt(AC_len2);
            double max_move = max_move_ratio * AC_len; // 绝对位移上限

            double moved_len = 0.0;

            double best_Bx = Bx;
            double best_By = By;
            double best_Bz = Bz;
            double best_len = old_len;

            for (int s = 1; s <= move_steps; ++s) {
                double nx = Bx + step_x * s;
                double ny = By + step_y * s;
                double nz = Bz + step_z * s;

                double dx_move = nx - Bx;
                double dy_move = ny - By;
                double dz_move = nz - Bz;
                moved_len = std::sqrt(dx_move * dx_move + dy_move * dy_move + dz_move * dz_move);
                if (moved_len > max_move) {
                    break; // 不再继续，位移太大
                }

                // 把连续坐标映射为体素（这里用 round，更接近“控制点”）
                Voxel Bn(
                    int(std::round(nx)),
                    int(std::round(ny)),
                    int(std::round(nz)));

                // 如果映射后等于 A 或 C，本质上就是删除这个点，交给 Shortcut 来做就行，这里不处理
                if (Bn == A || Bn == C || Bn == B) {
                    continue;
                }

                // 越界或直接落在障碍体素上就跳过这个候选
                if (!VoxelUtils::IsInBounds(Bn, xsize, ysize, zsize)) {
                    continue;
                }
                if (obstacles.find(Bn) != obstacles.end()) {
                    continue;
                }

                // 检查 A-Bn 和 Bn-C 这两段是否都不碰撞（用已有的采样判障）
                if (!PathUtils::IsLineCollisionFree(
                        A, Bn, obstacles, xsize, ysize, zsize, line_samples)) {
                    break; // 再往 B0 方向走大概率也会撞，直接停
                }
                if (!PathUtils::IsLineCollisionFree(
                        Bn, C, obstacles, xsize, ysize, zsize, line_samples)) {
                    break;
                }

                // 计算新两段长度
                double new_len = seg_len(A, Bn) + seg_len(Bn, C);

                // 如果有明显变短，就更新最佳位置
                if (new_len + 1e-6 < best_len) {
                    best_len = new_len;
                    best_Bx = nx;
                    best_By = ny;
                    best_Bz = nz;
                }
            }

            // 如果找到更好的位置，就更新 B
            if (best_len + 1e-6 < old_len) {
                Voxel B_best(
                    int(std::round(best_Bx)),
                    int(std::round(best_By)),
                    int(std::round(best_Bz)));

                // 防御性检查：再次确认两段无碰撞
                if (B_best != A && B_best != C &&
                    VoxelUtils::IsInBounds(B_best, xsize, ysize, zsize) &&
                    obstacles.find(B_best) == obstacles.end() &&
                    PathUtils::IsLineCollisionFree(
                        A, B_best, obstacles, xsize, ysize, zsize, line_samples) &&
                    PathUtils::IsLineCollisionFree(
                        B_best, C, obstacles, xsize, ysize, zsize, line_samples))
                {
                    result[i] = B_best;
                    improved = true;
                }
            }
        }
    }

    return result;
}

// 用于 hash 边（无向）：以两端点坐标为 key
struct EdgeKey {
    Vector3 p0;
    Vector3 p1;
};

static bool operator==(const EdgeKey& a, const EdgeKey& b) {
    // 无向：允许顺序交换
    auto same = [](const Vector3& x, const Vector3& y) {
        return (x - y).normSquared() < 1e-12f;
    };
    return (same(a.p0, b.p0) && same(a.p1, b.p1)) ||
           (same(a.p0, b.p1) && same(a.p1, b.p0));
}

struct EdgeKeyHash {
    size_t operator()(const EdgeKey& e) const noexcept {
        auto hF = [](float v) {
            return std::hash<int>{}(int(std::floor(v * 10000.0f)));
        };
        size_t h = 1469598103934665603ull;
        auto mix = [&](size_t v) {
            h ^= v + 0x9e3779b97f4a7c15ull + (h<<6) + (h>>2);
        };
        mix(hF(e.p0.x())); mix(hF(e.p0.y())); mix(hF(e.p0.z()));
        mix(hF(e.p1.x())); mix(hF(e.p1.y())); mix(hF(e.p1.z()));
        return h;
    }
};

// 预计算：给一个 mesh，找出“锐边”和“锐顶点”
// sharpDeg: 比如 30° / 25°，越小则越少边被判为锐
struct SharpFeatures {
    std::vector<EdgeKey> sharpEdges;
    std::vector<Vector3> sharpCorners; // 锐边上的端点（去重后）
};

static SharpFeatures BuildSharpFeaturesFromMesh(
    const TriangleMesh& mesh,
    double sharpDeg)
{
    SharpFeatures feat;
    const int triCount = (int)mesh.size();
    if (triCount == 0) return feat;

    // 预先算每个三角的法向
    std::vector<Vector3> triN(triCount);
    for (int i = 0; i < triCount; ++i) {
        const Triangle& t = mesh[i];
        Vector3 e0 = t.b - t.a;
        Vector3 e1 = t.c - t.a;
        Vector3 n  = e0.cross(e1);
        float len = n.norm();
        if (len > 1e-12f) n = n * (1.0f / len);
        triN[i] = n;
    }

    // 收集所有边 -> 相邻三角
    std::unordered_map<EdgeKey, std::vector<int>, EdgeKeyHash> edge2tris;
    edge2tris.reserve(triCount * 3);

    auto addEdge = [&](const Vector3& p0, const Vector3& p1, int triId) {
        EdgeKey k{p0,p1};
        auto it = edge2tris.find(k);
        if (it == edge2tris.end()) {
            edge2tris.emplace(k, std::vector<int>{triId});
        } else {
            it->second.push_back(triId);
        }
    };

    for (int ti = 0; ti < triCount; ++ti) {
        const Triangle& t = mesh[ti];
        addEdge(t.a, t.b, ti);
        addEdge(t.b, t.c, ti);
        addEdge(t.c, t.a, ti);
    }

    const double cosThresh = std::cos(sharpDeg * M_PI / 180.0);

    // 判断每条边是否锐边：两侧任意一对三角法向夹角 > sharpDeg
    for (const auto& kv : edge2tris) {
        const EdgeKey& ek = kv.first;
        const auto& adj  = kv.second;
        if (adj.size() < 2) {
            // 边界边（只被一个三角用到），通常也可以视作“锐边”
            feat.sharpEdges.push_back(ek);
            continue;
        }

        bool isSharp = false;
        for (size_t i = 0; i < adj.size() && !isSharp; ++i) {
            for (size_t j = i + 1; j < adj.size(); ++j) {
                const Vector3& n1 = triN[adj[i]];
                const Vector3& n2 = triN[adj[j]];
                double dot = double(n1.x()*n2.x() + n1.y()*n2.y() + n1.z()*n2.z());
                if (dot < cosThresh) { // 夹角 > sharpDeg
                    isSharp = true;
                    break;
                }
            }
        }

        if (isSharp) {
            feat.sharpEdges.push_back(ek);
        }
    }

    // 从锐边提取端点（角点），去重
    std::vector<Vector3>& corners = feat.sharpCorners;
    corners.reserve(feat.sharpEdges.size() * 2);

    auto sameP = [](const Vector3& a, const Vector3& b) {
        return (a - b).normSquared() < 1e-12f;
    };
    for (const auto& e : feat.sharpEdges) {
        corners.push_back(e.p0);
        corners.push_back(e.p1);
    }
    std::sort(corners.begin(), corners.end(),
              [](const Vector3& a, const Vector3& b) {
                  if (a.x() != b.x()) return a.x() < b.x();
                  if (a.y() != b.y()) return a.y() < b.y();
                  return a.z() < b.z();
              });
    corners.erase(std::unique(corners.begin(), corners.end(), sameP), corners.end());

    return feat;
}

static bool IsPointTooCloseToMeshShell(
    const Vector3& P,
    const TriangleMesh* mesh,
    double tol_world)
{
    if (!mesh) return false;
    Vector3 closest;
    float sd = GeometryUtils::signedDistanceToMeshForEndpoint(P, *mesh, &closest, nullptr);
    if (!std::isfinite(sd)) return false;

    return std::fabs(double(sd)) <= tol_world; // 两侧都算“太近”
}

static bool IsPointOnOrInsideMesh(
    const Vector3& P,
    const TriangleMesh* mesh,
    double eps)
{
    if (!mesh) return false;
    Vector3 closest;
    float sd = GeometryUtils::signedDistanceToMeshForEndpoint(P, *mesh, &closest, nullptr);
    if (!std::isfinite(sd)) return false;
    // sd <= eps 视为在表面或内部
    return sd <= float(eps);
}

static void BuildTubeMeshFeaturePoints(
    const std::vector<Vector3>& tubePathWorld,
    const TriangleMesh& sceneMesh,
    const TriangleMesh* meshA,
    const TriangleMesh* meshB,
    double voxel_size,
    double tube_margin_voxels,
    std::vector<Vector3>& outFeatures)
{
    outFeatures.clear();
    if (tubePathWorld.size() < 2) return;

    TubeAABB_World tube = BuildTubeAABBFromWorldPath(
        tubePathWorld, voxel_size, tube_margin_voxels);

    const double edge_step = std::max(voxel_size * 0.5, 1e-6);  // 折线分辨率

    // === 1) 从 sceneMesh 预计算锐边/角点（全局一次，静态缓存）===
    static const TriangleMesh* s_lastMesh = nullptr;
    static SharpFeatures       s_sharpFeat;

    if (s_lastMesh != &sceneMesh) {
        s_lastMesh = &sceneMesh;
        // 例如：两个面法向夹角 > 25° 视为锐边，可根据需要调 20~40
        s_sharpFeat = BuildSharpFeaturesFromMesh(sceneMesh, /*sharpDeg=*/30.0);
        LogPathDebug("[TubeFeatures] BuildSharpFeaturesFromMesh: sharpEdges=" +
                     std::to_string(s_sharpFeat.sharpEdges.size()) +
                     " sharpCorners=" + std::to_string(s_sharpFeat.sharpCorners.size()));
    }

    auto acceptFeaturePoint = [&](const Vector3& p) -> bool {
        if (!InTubeAABB_World(tube, p))
            return false;

        // 关键：不要吸到 A/B 壳上或非常贴近壳的位置
        const double rejectTol = std::max(1e-6, voxel_size * 0.35); // 可调：0.2~0.8

        if (IsPointTooCloseToMeshShell(p, meshA, rejectTol))
            return false;
        if (IsPointTooCloseToMeshShell(p, meshB, rejectTol))
            return false;

        return true;
    };

    // === 2) tube 内的锐角点 ===
    for (const auto& c : s_sharpFeat.sharpCorners) {
        if (acceptFeaturePoint(c)) {
            outFeatures.push_back(c);
        }
    }

    // === 3) tube 内的锐边上等距采样点 ===
    for (const auto& e : s_sharpFeat.sharpEdges) {
        Vector3 P0 = e.p0;
        Vector3 P1 = e.p1;

        // 如果整条边的 AABB 与 tube AABB 完全不相交，直接略过
        float minx = std::min(P0.x(), P1.x());
        float miny = std::min(P0.y(), P1.y());
        float minz = std::min(P0.z(), P1.z());
        float maxx = std::max(P0.x(), P1.x());
        float maxy = std::max(P0.y(), P1.y());
        float maxz = std::max(P0.z(), P1.z());
        if (maxx < tube.bmin.x() || minx > tube.bmax.x() ||
            maxy < tube.bmin.y() || miny > tube.bmax.y() ||
            maxz < tube.bmin.z() || minz > tube.bmax.z()) {
            continue;
        }

        Vector3 d = P1 - P0;
        double  L = d.norm();
        if (L < 1e-6) continue;

        int steps = int(std::ceil(L / edge_step));
        if (steps < 1) steps = 1;

        // 注意：端点 P0/P1 已经通过 sharpCorners 加过，这里只采中间点
        for (int i = 1; i < steps; ++i) {
            double t = double(i) / double(steps);
            Vector3 p = P0 + d * float(t);
            if (acceptFeaturePoint(p)) {
                outFeatures.push_back(p);
            }
        }
    }

    if (outFeatures.empty()) return;

    auto eqP = [](const Vector3& a, const Vector3& b) {
        return (a - b).normSquared() < 1e-10f;
    };
    std::sort(outFeatures.begin(), outFeatures.end(), [](const Vector3& a, const Vector3& b){
        if (a.x() != b.x()) return a.x() < b.x();
        if (a.y() != b.y()) return a.y() < b.y();
        return a.z() < b.z();
    });
    outFeatures.erase(std::unique(outFeatures.begin(), outFeatures.end(), eqP), outFeatures.end());

    LogPathDebug("[TubeFeatures] count=" + std::to_string(outFeatures.size()));
}

static float PointSegmentDistance(
    const Vector3& P,
    const Vector3& A,
    const Vector3& B)
{
    Vector3 AB = B - A;

    float ab2 = AB.x()*AB.x() + AB.y()*AB.y() + AB.z()*AB.z();
    if (ab2 < 1e-12f) return (P - A).norm();

    float t = (P - A).dot(AB) / ab2;
    t = std::max(0.0f, std::min(1.0f, t));

    Vector3 proj = A + AB * t;
    return (P - proj).norm();
}

static int ClassifyFeatureByEdge(
    const Vector3& Q,
    const TriangleMesh& mesh,
    float eps)
{
    // ==============================
    // 第一步：找到 Q 最近的【一条边】
    // ==============================
    float bestDist = eps;
    Vector3 bestA, bestB;
    bool hasEdge = false;

    for (const auto& tri : mesh)
    {
        Vector3 v0 = tri.a;
        Vector3 v1 = tri.b;
        Vector3 v2 = tri.c;

        auto testEdge = [&](const Vector3& a, const Vector3& b)
        {
            float d = PointSegmentDistance(Q, a, b);
            if (d < bestDist)
            {
                bestDist = d;
                bestA = a;
                bestB = b;
                hasEdge = true;
            }
        };

        testEdge(v0, v1);
        testEdge(v1, v2);
        testEdge(v2, v0);
    }

    // 不在任何边上 → 平面
    if (!hasEdge)
        return 2;

    // ==============================
    // 第二步：找到这条边的所有相邻三角形
    // ==============================
    std::vector<Vector3> normals;

    auto isSameEdge = [](const Vector3& a, const Vector3& b,
                         const Vector3& c, const Vector3& d)
    {
        float epsSame = 1e-6f;
        bool fwd = ((a - c).dot(a - c)) < epsSame && ((b - d).dot(b - d)) < epsSame;
        bool rev = ((a - d).dot(a - d)) < epsSame && ((b - c).dot(b - c)) < epsSame;
        return fwd || rev;
    };

    for (const auto& tri : mesh)
    {
        Vector3 v0 = tri.a;
        Vector3 v1 = tri.b;
        Vector3 v2 = tri.c;

        if (isSameEdge(v0, v1, bestA, bestB) ||
            isSameEdge(v1, v2, bestA, bestB) ||
            isSameEdge(v2, v0, bestA, bestB))
        {
            Vector3 n = (v1 - v0).cross(v2 - v0);
            if (n.norm() > 1e-8f) {
                n.normalized();
                normals.push_back(n);
            }
        }
    }

    // ==============================
    // 第三步：判断是平面 / 棱边 / 角点
    // ==============================
    const float planar_thresh = 0.95f;

    // 去重：共面的算同一个
    std::vector<Vector3> uniqueNormals;
    for (const auto& n : normals)
    {
        bool found = false;
        for (const auto& u : uniqueNormals)
        {
            if (fabs(n.dot(u)) > planar_thresh)
            {
                found = true;
                break;
            }
        }
        if (!found)
            uniqueNormals.push_back(n);
    }

    // --- 最终判断 ---
    if (uniqueNormals.size() >= 3) {
        return 0;   // 角点：3个及以上不同面
    }
    else if (uniqueNormals.size() == 2) {
        return 1;   // 棱边：2个不同面
    }
    else {
        return 2;   // 平面：1个面（你的点 100% 走这里！）
    }
}

std::vector<Vector3> PathUtils::AttachCornersToMeshFeaturesInTube(
    std::vector<Vector3>& pathWorld,
    const TriangleMesh& sceneMesh,
    const TriangleMesh* meshA,
    const TriangleMesh* meshB,
    double voxel_size,
    std::vector<bool>& isAttached, // 输出：每个点是否被吸附过
    double tube_margin_voxels,
    int* snap_count)
{
    if (pathWorld.size() < 2) return pathWorld;

    // 1) 用 tube 路径（原路径）构造 tube 内的“边角特征点”
    std::vector<Vector3> features;
    BuildTubeMeshFeaturePoints(
        pathWorld, sceneMesh, meshA, meshB,
        voxel_size, tube_margin_voxels,
        features);

    if (features.empty()) return pathWorld;
    LogPathDebug("[AttachCorners] found " + std::to_string(features.size()) + " tube features");

    // 2) 对路径上的折角点，在附近特征点中找最近的，有限制地吸过去
    std::vector<Vector3> out = pathWorld;

    auto dist3 = [](const Vector3& a, const Vector3& b) {
        double dx = double(b.x() - a.x());
        double dy = double(b.y() - a.y());
        double dz = double(b.z() - a.z());
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    };

    const double angleThreshDeg    = 160.0;                 // 小于视为折角
    const double sharpThreshDeg    = 120.0;                 // 更尖锐折角
    const double maxSnapDist       = voxel_size * 3.0;      // 最大位移
    const double sharpSnapFactor   = 1.5;                   // 尖角位移放大
    const double searchRadius      = voxel_size * 4.0;      // 搜索半径
    const int    maxCandidates     = 8;                     // 候选点数量

    // 判段是否与 sceneMesh 相交 + 采样 inside 检查
    auto isSegmentFree = [&](const Vector3& A, const Vector3& B) -> bool
    {
        Vector3 AB = B - A;
        double AB_len = AB.norm();
        if (AB_len < 1e-6) return true; // 太短的段不判碰撞了

        double shrink = voxel_size * 0.05; // 稍微收缩一点，避免数值误差导致的“擦边”碰撞
        if (shrink * 2 >= AB_len * 0.9) return true; // 收缩后太短了，不判碰撞了

        Vector3 dir = AB * float(1.0 / AB_len);
        Vector3 A2 = A + dir * float(shrink);
        Vector3 B2 = B - dir * float(shrink);

        if (GeometryUtils::SegmentCollidesWithMesh(A2, B2, sceneMesh, 0.0f)) {
            LogPathDebug("[AttachCorners][isSeg] SegmentCollidesWithMesh = TRUE");
            return false;
        }

        const int samples = 7;
        const float inside_tol = float(-0.02 * voxel_size);

        for (int i = 1; i < samples - 1; ++i) {
            double t = double(i) / samples;
            Vector3 P = A2 + (B2 - A2) * float(t);
            Vector3 closest;
            float sd = GeometryUtils::signedDistanceToMeshForEndpoint(P, sceneMesh, &closest, nullptr);
            if (!std::isfinite(sd)) continue;

            if (sd < inside_tol) {
                LogPathDebug("[AttachCorners][isSeg] sample i=" + std::to_string(i) +
                             " sd=" + std::to_string(sd) +
                             " < inside_tol=" + std::to_string(inside_tol));
                return false;
            }
        }

        return true;
    };

    auto segLen = [&](const Vector3& p, const Vector3& q) {
        return dist3(p, q);
    };

    struct Cand { int idx; double d2; };

    auto deg = [](double rad) { return rad * 180.0 / M_PI; };

    int firstSnapIndex = -1;
    int lastSnapIndex  = -1;
    int snapCount = 0;

    std::cout << "All points before snapping:" << std::endl;
    for (size_t i = 0; i < out.size(); ++i) {
        const Vector3& p = out[i];
        std::cout << "  i=" << i << " (" << p.x() << "," << p.y() << "," << p.z() << ")" << std::endl;
    }

    for (size_t i = 1; i + 1 < out.size(); ++i) {
        Vector3 A = out[i-1];
        Vector3 B = out[i];
        Vector3 C = out[i+1];

        if (isAttached[i]) {
            continue; // 已经吸附过的点不再处理了
        }
        // ===== DEBUG：找离当前 B 最近的 feature =====
        double minDist = std::numeric_limits<double>::infinity();
        int    minIdx  = -1;

        for (int k = 0; k < (int)features.size(); ++k) {
            const Vector3& Q = features[k];

            double dx = double(Q.x() - B.x());
            double dy = double(Q.y() - B.y());
            double dz = double(Q.z() - B.z());
            double d  = std::sqrt(dx*dx + dy*dy + dz*dz);

            if (d < minDist) {
                minDist = d;
                minIdx  = k;
            }
        }

        if (minIdx >= 0) {
            const Vector3& Q = features[minIdx];

            std::cout << "[ClosestFeatureToB] i=" << i << " B=(" << B.x() << "," << B.y() << "," << B.z() << ")"
                        << " closestFeature=(" << Q.x() << "," << Q.y() << "," << Q.z() << ")"
                        << " dist=" << minDist
                        << std::endl;
        }
        // ========================================

        // 计算折角角度
        Vector3 u = A - B;
        Vector3 v = C - B;
        double nu = u.norm();
        double nv = v.norm();
        double min_seg_len = voxel_size * 0.5f; // 太短的段不优化了
        if (nu < voxel_size * min_seg_len || nv < min_seg_len) {
            LogPathDebug("[AttachCorners] skip i=" + std::to_string(i) +
                " AB_len=" + std::to_string(nu) +
                " BC_len=" + std::to_string(nv) +
                " < min_seg_len = " + std::to_string(min_seg_len));
            continue;
        }

        u = u * float(1.0 / nu);
        v = v * float(1.0 / nv);
        double dot = double(u.x()*v.x() + u.y()*v.y() + u.z()*v.z());
        dot = std::max(-1.0, std::min(1.0, dot));
        double thetaDeg = deg(std::acos(dot));

        // 几乎直线的不处理
        if (thetaDeg > angleThreshDeg) {
            LogPathDebug("[AttachCorners] skip i=" + std::to_string(i) +
                         " theta=" + std::to_string(thetaDeg));
            continue;
        }

        // 收集 searchRadius 内最近的若干个 feature
        std::vector<Cand> cands;
        cands.reserve(32);
        const double sr2 = searchRadius * searchRadius;

        for (int k = 0; k < (int)features.size(); ++k) {
            const Vector3& Q = features[k];
            double dx = double(Q.x() - B.x());
            double dy = double(Q.y() - B.y());
            double dz = double(Q.z() - B.z());
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 > sr2) continue;
            cands.push_back({k, d2});
        }

        if (cands.empty()) {
            LogPathDebug("[AttachCorners] no feature in radius for i=" +
                         std::to_string(i) + " theta=" + std::to_string(thetaDeg));
            continue;
        }
    
        LogPathDebug("[AttachCorners] i=" + std::to_string(i) +
                     " theta=" + std::to_string(thetaDeg) +
                     " candCount=" + std::to_string(cands.size()));

        std::sort(cands.begin(), cands.end(),
                  [](const Cand& a, const Cand& b){ return a.d2 < b.d2; });
        if ((int)cands.size() > maxCandidates)
            cands.resize(maxCandidates);


        // 平面法向：n = normalize( (A-B) x (C-B) )
        Vector3 n_plane = (A - B).cross(C - B);
        float nlen = n_plane.norm();
        if (nlen > 1e-6f) {
            n_plane = n_plane * (1.0f / nlen);
        } else {
            // 三点几乎共线，没有稳定平面，就退化为原逻辑
            n_plane = Vector3(0,0,0);
        }

        // 把候选拆成：按几何特征优先级分类（0: 多条棱交点, 1: 棱线交点/边上点, 2: 平面内/其他）
        struct PCand { int idx; double d2; double absHeight; int priority; };
        std::vector<PCand> cands_all;
        cands_all.reserve(cands.size());

        // 可接受的“同平面高度偏差”阈值
        const double plane_height_tol = voxel_size * 0.1;  // 例如 0.1 个体素

        // ===== 用法向分类 feature（替换方向 bucket）=====
        const double neigh_radius = std::max(searchRadius, voxel_size * 3.0);

        for (const auto& cd : cands) {
            const Vector3& Q = features[cd.idx];

            double absH = 0.0;
            if (nlen > 0.0f) {
                Vector3 QB = Q - B;
                double h = double(QB.x()*n_plane.x() + QB.y()*n_plane.y() + QB.z()*n_plane.z());
                absH = std::fabs(h);
            }

            int priority = ClassifyFeatureByEdge(
                Q,
                sceneMesh,
                1e-4  
            );

            cands_all.push_back(PCand{ cd.idx, cd.d2, absH, priority });
        }

        LogPathDebug("[AttachCorners]   candCount=" + std::to_string(cands_all.size()));

        // 原 AB+BC 长度
        const double oldLen = segLen(A,B) + segLen(B,C);

        // 允许的最大位移
        double allowedMove = maxSnapDist;
        if (thetaDeg < sharpThreshDeg)
            allowedMove /= sharpSnapFactor;

            // 最小允许与路径上其它点的分离，用于避免两个点吸附到同一位置
        const float min_sep_to_path = std::max(1e-6f, float(voxel_size * 0.01));
        auto IsTooCloseToPath = [&](const Vector3& P) {
            for (size_t kk = 0; kk < out.size(); ++kk) {
                // skip immediate neighbors A (i-1), B (i), C (i+1)
                if (kk == i) continue;
                if ((P - out[kk]).norm() < min_sep_to_path) return true;
            }
            return false;
        };

            // 先尝试“同平面内候选”，如果全失败，再退回“所有候选”
        auto trySnapWithCandList = [&](const std::vector<PCand>& plist,
                                        bool logPlanePrefer) -> std::pair<bool, Vector3>
        {
            bool   snapped_local   = false;
            Vector3 bestTargetLocal = B;
            double bestNewLenLocal  = std::numeric_limits<double>::infinity();

            for (const auto& pc : plist) {
                const Vector3& Q = features[pc.idx];
                LogPathDebug(std::string("[AttachCorners][Rev]   try cand idx=") + std::to_string(pc.idx) +
                            " Q=(" + std::to_string(Q.x()) + "," + std::to_string(Q.y()) + "," + std::to_string(Q.z()) + ")" +
                            (logPlanePrefer ? (" absH=" + std::to_string(pc.absHeight)) : "") +
                            (" pr=" + std::to_string(pc.priority)));                

                // 如果 candidate 太靠近路径上其他点（除了邻居），则跳过
                if (IsTooCloseToPath(Q)) {
                    LogPathDebug("[AttachCorners]   cand too close to existing path point, reject");
                    continue;
                }

                if (IsPointOnOrInsideMesh(Q, meshA, /*eps=*/1e-3)) {
                    LogPathDebug("[AttachCorners]   cand on meshA, reject");
                    continue;
                }
                if (IsPointOnOrInsideMesh(Q, meshB, /*eps=*/1e-3)) {
                    LogPathDebug("[AttachCorners]   cand on meshB, reject");
                    continue;
                }

                double moveLen = dist3(B, Q);
                if (moveLen < 1e-6 || moveLen > allowedMove) {
                    LogPathDebug("[AttachCorners]   cand move too far: move=" +
                                std::to_string(moveLen) +
                                " allowed=" + std::to_string(allowedMove));
                    continue;
                }

                double newLen = segLen(A,Q) + segLen(Q,C);

                if (!isSegmentFree(A, Q)) {
                    LogPathDebug("[AttachCorners]   cand fails A-Q isSegmentFree");
                    continue;
                }
                if (!isSegmentFree(Q, C)) {
                    LogPathDebug("[AttachCorners]   cand fails Q-C isSegmentFree");
                    continue;
                }

                LogPathDebug(std::string("[AttachCorners]   cand OK newLen=") +
                            std::to_string(newLen) +
                            (logPlanePrefer ? (" absH=" + std::to_string(pc.absHeight)) : "") +
                            (" pr=" + std::to_string(pc.priority)));

                if (!snapped_local || newLen + 1e-6 < bestNewLenLocal) {
                    snapped_local    = true;
                    bestNewLenLocal  = newLen;
                    bestTargetLocal  = Q;
                }
            }

            return { snapped_local, bestTargetLocal };
        };

        bool   snapped      = false;
        Vector3 bestTarget  = B;
        double bestNewLen   = std::numeric_limits<double>::infinity();

        // 按优先级 0 -> 1 -> 2 依次尝试（0: 多条棱交点, 1: 棱线/边, 2: 平面内/其他）
        for (int pr = 0; pr <= 2 && !snapped; ++pr) {
            std::vector<PCand> bucket;
            bucket.reserve(cands_all.size());
            for (const auto& pc : cands_all) if (pc.priority == pr) bucket.push_back(pc);
            LogPathDebug(std::string("[AttachCorners] try priority=") + std::to_string(pr) + 
                         " bucketCount=" + std::to_string(bucket.size()));
            if (bucket.empty()) continue;
            auto res = trySnapWithCandList(bucket, /*logPlanePrefer=*/(pr==0));
            if (res.first) {
                snapped    = true;
                bestTarget = res.second;
                break;
            }
        }

        if (snapped) {
            ++snapCount;
            LogPathDebug("[AttachCorners] snap i=" + std::to_string(i) +
                        " angleDeg=" + std::to_string(thetaDeg) +
                        " oldLen=" + std::to_string(oldLen));
            out[i] = bestTarget;
            isAttached[i] = true;

            if (firstSnapIndex < 0)
                firstSnapIndex = (int)i;
            lastSnapIndex = (int)i;
        }
    }

    std::cout << "All points after snapping:" << std::endl;
    for (size_t i = 0; i < out.size(); ++i) {  
        const Vector3& p = out[i];
        std::cout << "  i=" << i << " (" << p.x() << "," << p.y() << "," << p.z() << ")"
                  << (isAttached[i] ? " [snapped]" : "")
                  << std::endl;
    }

    // 反向再来一遍，优先吸附同平面候选（如果之前没吸过的话）   
    for (size_t i = out.size() - 2; i > 0; --i) {
        Vector3 A = out[i+1];
        Vector3 B = out[i];
        Vector3 C = out[i-1];

        if (isAttached[i]) {
            continue; // 已经吸附过的点不再处理了
        }
        // ===== DEBUG：找离当前 B 最近的 feature =====
        double minDist = std::numeric_limits<double>::infinity();
        int    minIdx  = -1;

        for (int k = 0; k < (int)features.size(); ++k) {
            const Vector3& Q = features[k];

            double dx = double(Q.x() - B.x());
            double dy = double(Q.y() - B.y());
            double dz = double(Q.z() - B.z());
            double d  = std::sqrt(dx*dx + dy*dy + dz*dz);

            if (d < minDist) {
                minDist = d;
                minIdx  = k;
            }
        }

        if (minIdx >= 0) {
            const Vector3& Q = features[minIdx];

            std::cout << "[ClosestFeatureToB] i=" << i << " B=(" << B.x() << "," << B.y() << "," << B.z() << ")"
                        << " closestFeature=(" << Q.x() << "," << Q.y() << "," << Q.z() << ")"
                        << " dist=" << minDist
                        << std::endl;
        }
        // ========================================

        // 计算折角角度
        Vector3 u = A - B;
        Vector3 v = C - B;
        double nu = u.norm();
        double nv = v.norm();
        double min_seg_len = voxel_size * 0.5f; // 太短的段不优化了
        if (nu < voxel_size * min_seg_len || nv < min_seg_len) {
            LogPathDebug("[AttachCorners] skip i=" + std::to_string(i) +
                " AB_len=" + std::to_string(nu) +
                " BC_len=" + std::to_string(nv) +
                " < min_seg_len = " + std::to_string(min_seg_len));
            continue;
        }

        u = u * float(1.0 / nu);
        v = v * float(1.0 / nv);
        double dot = double(u.x()*v.x() + u.y()*v.y() + u.z()*v.z());
        dot = std::max(-1.0, std::min(1.0, dot));
        double thetaDeg = deg(std::acos(dot));

        // 几乎直线的不处理
        if (thetaDeg > angleThreshDeg) {
            LogPathDebug("[AttachCorners] skip i=" + std::to_string(i) +
                         " theta=" + std::to_string(thetaDeg));
            continue;
        }

        // 收集 searchRadius 内最近的若干个 feature
        std::vector<Cand> cands;
        cands.reserve(32);
        const double sr2 = searchRadius * searchRadius;

        for (int k = 0; k < (int)features.size(); ++k) {
            const Vector3& Q = features[k];
            double dx = double(Q.x() - B.x());
            double dy = double(Q.y() - B.y());
            double dz = double(Q.z() - B.z());
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 > sr2) continue;
            cands.push_back({k, d2});
        }

        if (cands.empty()) {
            LogPathDebug("[AttachCorners] no feature in radius for i=" +
                         std::to_string(i) + " theta=" + std::to_string(thetaDeg));
            continue;
        }
    
        LogPathDebug("[AttachCorners] i=" + std::to_string(i) +
                     " theta=" + std::to_string(thetaDeg) +
                     " candCount=" + std::to_string(cands.size()));

        std::sort(cands.begin(), cands.end(),
                  [](const Cand& a, const Cand& b){ return a.d2 < b.d2; });
        if ((int)cands.size() > maxCandidates)
            cands.resize(maxCandidates);


        // 平面法向：n = normalize( (A-B) x (C-B) )
        Vector3 n_plane = (A - B).cross(C - B);
        float nlen = n_plane.norm();
        if (nlen > 1e-6f) {
            n_plane = n_plane * (1.0f / nlen);
        } else {
            // 三点几乎共线，没有稳定平面，就退化为原逻辑
            n_plane = Vector3(0,0,0);
        }

        // 把候选拆成：按几何特征优先级分类（0: 多条棱交点, 1: 棱线交点/边上点, 2: 平面内/其他）
        struct PCand { int idx; double d2; double absHeight; int priority; };
        std::vector<PCand> cands_all;
        cands_all.reserve(cands.size());

        // 可接受的“同平面高度偏差”阈值
        const double plane_height_tol = voxel_size * 0.1;  // 例如 0.1 个体素

        // ===== 用法向分类 feature（替换方向 bucket）=====
        const double neigh_radius = std::max(searchRadius, voxel_size * 3.0);

        for (const auto& cd : cands) {
            const Vector3& Q = features[cd.idx];

            double absH = 0.0;
            if (nlen > 0.0f) {
                Vector3 QB = Q - B;
                double h = double(QB.x()*n_plane.x() + QB.y()*n_plane.y() + QB.z()*n_plane.z());
                absH = std::fabs(h);
            }

            int priority = ClassifyFeatureByEdge(
                Q,
                sceneMesh,
                1e-4  
            );

            cands_all.push_back(PCand{ cd.idx, cd.d2, absH, priority });
        }

        LogPathDebug("[AttachCorners]   candCount=" + std::to_string(cands_all.size()));

        // 原 AB+BC 长度
        const double oldLen = segLen(A,B) + segLen(B,C);

        // 允许的最大位移
        double allowedMove = maxSnapDist;
        if (thetaDeg < sharpThreshDeg)
            allowedMove /= sharpSnapFactor;

        // 最小允许与路径上其它点的分离，用于避免两个点吸附到同一位置（反向遍历的副本）
        const float min_sep_to_path_rev = std::max(1e-6f, float(voxel_size * 0.01));
        auto IsTooCloseToPathRev = [&](const Vector3& P) {
            for (size_t kk = 0; kk < out.size(); ++kk) {
                // skip immediate neighbors A (i+1), B (i), C (i-1) in reversed indexing
                if (kk == i) continue;
                if ((P - out[kk]).norm() < min_sep_to_path_rev) return true;
            }
            return false;
        };

            // 先尝试“同平面内候选”，如果全失败，再退回“所有候选”（反向遍历的副本）
        auto trySnapWithCandList = [&](const std::vector<PCand>& plist,
                                        bool logPlanePrefer) -> std::pair<bool, Vector3>
        {
            bool   snapped_local   = false;
            Vector3 bestTargetLocal = B;
            double bestNewLenLocal  = std::numeric_limits<double>::infinity();

            for (const auto& pc : plist) {
                const Vector3& Q = features[pc.idx];
                LogPathDebug(std::string("[AttachCorners][Rev]   try cand idx=") + std::to_string(pc.idx) +
                            " Q=(" + std::to_string(Q.x()) + "," + std::to_string(Q.y()) + "," + std::to_string(Q.z()) + ")" +
                            (logPlanePrefer ? (" absH=" + std::to_string(pc.absHeight)) : "") +
                            (" pr=" + std::to_string(pc.priority)));

                // 如果 candidate 太靠近路径上其他点（除了邻居），则跳过（反向遍历）
                if (IsTooCloseToPathRev(Q)) {
                    LogPathDebug("[AttachCorners]   cand too close to existing path point (rev), reject");
                    continue;
                }

                if (IsPointOnOrInsideMesh(Q, meshA, /*eps=*/1e-3)) {
                    LogPathDebug("[AttachCorners]   cand on meshA, reject");
                    continue;
                }
                if (IsPointOnOrInsideMesh(Q, meshB, /*eps=*/1e-3)) {
                    LogPathDebug("[AttachCorners]   cand on meshB, reject");
                    continue;
                }

                double moveLen = dist3(B, Q);
                if (moveLen < 1e-6 || moveLen > allowedMove) {
                    LogPathDebug("[AttachCorners]   cand move too far: move=" +
                                std::to_string(moveLen) +
                                " allowed=" + std::to_string(allowedMove));
                    continue;
                }

                double newLen = segLen(A,Q) + segLen(Q,C);

                if (!isSegmentFree(A, Q)) {
                    LogPathDebug("[AttachCorners]   cand fails A-Q isSegmentFree");
                    continue;
                }
                if (!isSegmentFree(Q, C)) {
                    LogPathDebug("[AttachCorners]   cand fails Q-C isSegmentFree");
                    continue;
                }

                LogPathDebug(std::string("[AttachCorners]   cand OK newLen=") +
                            std::to_string(newLen) +
                            (logPlanePrefer ? (" absH=" + std::to_string(pc.absHeight)) : ""));

                if (!snapped_local || newLen + 1e-6 < bestNewLenLocal) {
                    snapped_local    = true;
                    bestNewLenLocal  = newLen;
                    bestTargetLocal  = Q;
                }
            }

            return { snapped_local, bestTargetLocal };
        };

        bool   snapped      = false;
        Vector3 bestTarget  = B;
        double bestNewLen   = std::numeric_limits<double>::infinity();

        // 按优先级 0 -> 1 -> 2 依次尝试（0: 多条棱交点, 1: 棱线/边, 2: 平面内/其他）
        for (int pr = 0; pr <= 2 && !snapped; ++pr) {
            std::vector<PCand> bucket;
            bucket.reserve(cands_all.size());
            for (const auto& pc : cands_all) if (pc.priority == pr) bucket.push_back(pc);
            LogPathDebug(std::string("[AttachCorners] try priority=") + std::to_string(pr) + 
                         " bucketCount=" + std::to_string(bucket.size()));
            if (bucket.empty()) continue;
            auto res = trySnapWithCandList(bucket, /*logPlanePrefer=*/(pr==0));
            if (res.first) {
                snapped    = true;
                LogPathDebug("[AttachCorners] snap success at priority=" + std::to_string(pr));
                bestTarget = res.second;
                break;
            }
        }

        if (snapped) {
            ++snapCount;
            LogPathDebug("[AttachCorners] snap i=" + std::to_string(i) +
                        " angleDeg=" + std::to_string(thetaDeg) +
                        " oldLen=" + std::to_string(oldLen));
            out[i] = bestTarget;
            isAttached[i] = true;

            if (int(i) < firstSnapIndex)
                firstSnapIndex = i;
            else if (int(i) > lastSnapIndex)
                lastSnapIndex = i;
        }
    }

    std::cout << "All points after reverse snapping:" << std::endl;
    for (size_t i = 0; i < out.size(); ++i) {
        const Vector3& p = out[i];
        std::cout << "  i=" << i << " (" << p.x() << "," << p.y() << "," << p.z() << ")"
                  << (isAttached[i] ? " [snapped]" : "")
                  << std::endl;
    }

    std::cout << "[AttachCorners] snapCount=" << snapCount 
         << " firstSnapIndex=" << firstSnapIndex
         << " lastSnapIndex=" << lastSnapIndex
         << std::endl;

    // =====================================================================
    // NEW: 如果整条路径几乎直线，导致没有任何折角吸附（first/last 都为 -1），
    //      则触发“端点吸附到障碍特征点”，使端点也能沿障碍滑动/贴边。
    // 约束：起点只检查 Q->out[1]；终点只检查 out[n-2]->Q。
    // =====================================================================
    bool   snappedStart      = false;
    bool   snappedEnd        = false;

    if (firstSnapIndex < 0 && lastSnapIndex < 0) {
        const size_t nPts = out.size();
        std::vector<Vector3> path; 
        path.reserve(nPts + 2);
        std::cout << "[AttachCorners][EndpointSnap] no corners snapped, try endpoint snapping" << std::endl;
        std::cout << "[AttachCorners][EndpointSnap] nPts=" << nPts << " features.size=" << features.size() << std::endl;
        if (nPts >= 2 && !features.empty()) {
            const double maxSnapDist     = voxel_size * 3.0;  // 与上面保持一致
            const double allowedMove     = maxSnapDist;       // 端点也用同一套位移上限
            const double searchRadius    = voxel_size * 4.0;
            const int    maxCandidates  = 8;                // 端点可稍微多一点

            // 收集 searchRadius 内最近的若干个 feature
            std::vector<Cand> candsForStart;
            std::vector<Cand> candsForEnd;
            candsForStart.reserve(32);
            candsForEnd.reserve(32);
            const double sr = searchRadius * searchRadius;

            for (int k = 0; k < (int)features.size(); ++k) {
                const Vector3& Q = features[k];
                double dsx = double(Q.x() - out[0].x());
                double dex = double(Q.x() - out[nPts-1].x());
                double dsy = double(Q.y() - out[0].y());
                double dey = double(Q.y() - out[nPts-1].y());
                double dsz = double(Q.z() - out[0].z());
                double dez = double(Q.z() - out[nPts-1].z());
                double ds = dsx*dsx + dsy*dsy + dsz*dsz;
                double de = dex*dex + dey*dey + dez*dez;
                if (ds < sr) candsForStart.push_back({k, ds});
                if (de < sr) candsForEnd.push_back({k, de});
            }

            if (candsForStart.empty()) {
                LogPathDebug("[AttachCorners] no feature in radius for i=" +
                            std::to_string(0));
            } else {
                LogPathDebug("[AttachCorners] start point candidate count=" + std::to_string(candsForStart.size()));
                std::cout << "[AttachCorners][EndpointSnap] Candidates for start point:" << std::to_string(candsForStart.size()) << std::endl;  
            }

            if (candsForEnd.empty()) {
                LogPathDebug("[AttachCorners] no feature in radius for i=" +
                            std::to_string(nPts-1));
            } else {
                LogPathDebug("[AttachCorners] end point candidate count=" + std::to_string(candsForEnd.size()));
                std::cout << "[AttachCorners][EndpointSnap] Candidates for end point:" << std::to_string(candsForEnd.size()) << std::endl; 
            }

            std::sort(candsForStart.begin(), candsForStart.end(),
                    [](const Cand& a, const Cand& b){ return a.d2 < b.d2; });
            std::sort(candsForEnd.begin(), candsForEnd.end(),
                    [](const Cand& a, const Cand& b){ return a.d2 < b.d2; });
            if ((int)candsForStart.size() > maxCandidates)
                candsForStart.resize(maxCandidates);
            if ((int)candsForEnd.size() > maxCandidates)
                candsForEnd.resize(maxCandidates);


            // 把候选拆成：按几何特征优先级分类（0: 多条棱交点, 1: 棱线交点/边上点, 2: 平面内/其他）
            struct PCand { int idx; double d2; int priority; };
            std::vector<PCand> cands_start;
            std::vector<PCand> cands_end;
            cands_start.reserve(candsForStart.size());
            cands_end.reserve(candsForEnd.size());

            for (const auto& cd : candsForStart) {
                const Vector3& Q = features[cd.idx];

                int priority = ClassifyFeatureByEdge(
                    Q,
                    sceneMesh,
                    1e-4  
                );

                cands_start.push_back(PCand{ cd.idx, cd.d2, priority });
            }
            for (const auto& cd : candsForEnd) {
                const Vector3& Q = features[cd.idx];

                int priority = ClassifyFeatureByEdge(
                    Q,
                    sceneMesh,
                    1e-4  
                );

                cands_end.push_back(PCand{ cd.idx, cd.d2, priority });
            }

            LogPathDebug("[AttachCorners]   cands for start Count=" + std::to_string(cands_start.size()));
            std::cout << "[AttachCorners][EndpointSnap] Candidates for start point after classification:" 
            << std::to_string(cands_start.size()) << std::endl;
            LogPathDebug("[AttachCorners]   cands for end Count=" + std::to_string(cands_end.size()));
            std::cout << "[AttachCorners][EndpointSnap] Candidates for end point after classification:" << std::to_string(cands_end.size()) << std::endl;

                // 先尝试“同平面内候选”，如果全失败，再退回“所有候选”（反向遍历的副本）
            auto trySnapWithCandList = [&](const std::vector<PCand>& plist, const Vector3& point,
                                            bool logPlanePrefer) -> std::pair<bool, Vector3>
            {
                bool   snapped_local   = false;
                double bestNewLenLocal  = std::numeric_limits<double>::infinity();
                Vector3 bestTargetLocal = point;

                for (const auto& pc : plist) {
                    const Vector3& Q = features[pc.idx];
                    LogPathDebug(std::string("[AttachCorners][Rev]   try cand idx=") + std::to_string(pc.idx) +
                                " Q=(" + std::to_string(Q.x()) + "," + std::to_string(Q.y()) + "," + std::to_string(Q.z()) + ")" +
                                (" pr=" + std::to_string(pc.priority)));

                    if (IsPointOnOrInsideMesh(Q, meshA, /*eps=*/1e-3)) {
                        LogPathDebug("[AttachCorners]   cand on meshA, reject");
                        continue;
                    }
                    if (IsPointOnOrInsideMesh(Q, meshB, /*eps=*/1e-3)) {
                        LogPathDebug("[AttachCorners]   cand on meshB, reject");
                        continue;
                    }

                    double moveLen = dist3(point, Q);
                    if (moveLen < 1e-6 || moveLen > allowedMove) {
                        LogPathDebug("[AttachCorners]   cand move too far: move=" +
                                    std::to_string(moveLen) +
                                    " allowed=" + std::to_string(allowedMove));
                        continue;
                    }

                    if (!isSegmentFree(point, Q)) {
                        LogPathDebug("[AttachCorners]   cand fails point-Q isSegmentFree");
                        continue;
                    }

                    LogPathDebug(std::string("[AttachCorners]   cand OK newLen=") +
                                (" pr=" + std::to_string(pc.priority)));

                    if (!snapped_local || moveLen + 1e-6 < bestNewLenLocal) {
                        snapped_local    = true;
                        bestNewLenLocal  = moveLen;
                        bestTargetLocal  = Q;
                    }
                }

                return { snapped_local, bestTargetLocal };
            };

            Vector3 bestTargetStart  = out[0];
            Vector3 bestTargetEnd    = out[nPts-1];
            double bestNewLen   = std::numeric_limits<double>::infinity();

            // 按优先级 0 -> 1 -> 2 依次尝试（0: 多条棱交点, 1: 棱线/边, 2: 平面内/其他）
            for (int pr = 0; pr <= 2 && !snappedStart && !snappedEnd; ++pr) {
                std::vector<PCand> bucketForStart;
                std::vector<PCand> bucketForEnd;
                bucketForStart.reserve(cands_start.size());
                bucketForEnd.reserve(cands_end.size());
                for (const auto& pc : cands_start) if (pc.priority == pr) bucketForStart.push_back(pc);
                for (const auto& pc : cands_end) if (pc.priority == pr) bucketForEnd.push_back(pc);
                LogPathDebug(std::string("[AttachCorners][EndpointSnap] try priority=") + std::to_string(pr) + 
                            " bucketForStartCount=" + std::to_string(bucketForStart.size()));
                LogPathDebug(std::string("[AttachCorners][EndpointSnap] try priority=") + std::to_string(pr) + 
                            " bucketForEndCount=" + std::to_string(bucketForEnd.size()));
                if (!bucketForStart.empty() && !snappedStart) {
                    auto res = trySnapWithCandList(bucketForStart, out[0], /*logPlanePrefer=*/(pr==0));
                    if (res.first) {
                        snappedStart= true;
                        LogPathDebug("[AttachCorners][EndpointSnap] start snap success at priority=" + std::to_string(pr));
                        std::cout << "[AttachCorners][EndpointSnap] start point snapped to (" << res.second.x() << "," << res.second.y() << "," << res.second.z() << ")" << std::endl;
                        bestTargetStart = res.second;
                    }
                }

                if (!bucketForEnd.empty() && !snappedEnd) {
                    auto res = trySnapWithCandList(bucketForEnd, out[nPts-1], /*logPlanePrefer=*/(pr==0));
                    if (res.first) {
                        snappedEnd    = true;
                        LogPathDebug("[AttachCorners][EndpointSnap] end snap success at priority=" + std::to_string(pr));
                        std::cout << "[AttachCorners][EndpointSnap] end point snapped to (" << res.second.x() << "," << res.second.y() << "," << res.second.z() << ")" << std::endl;
                        bestTargetEnd = res.second;
                    }
                }
            }

            if(snappedStart) {
                path.push_back(bestTargetStart);
                isAttached[0] = true;
                firstSnapIndex = 0;
            }
            for (size_t i = 0; i < nPts; ++i) {
                path.push_back(out[i]);
            }
            if(snappedEnd) {
                path.push_back(bestTargetEnd);
                isAttached[nPts-1] = true;
                lastSnapIndex = (int)path.size() - 1;
            }

            std::cout << "out points after endpoint snapping attempts:" << std::endl;
            for (int i = 0; i < (int)out.size(); ++i) {
                std::cout << "  i=" << i << " (" << out[i].x() << "," << out[i].y() << "," << out[i].z() << ")" << std::endl;
            }

            std::cout << "final path points after endpoint snapping:" << std::endl;
            for (size_t i = 0; i < path.size(); ++i) {
                const Vector3& p = path[i];
                std::cout << "  i=" << i << " (" << p.x() << "," << p.y() << "," << p.z() << ")"
                          << std::endl;
            }

            out.clear();
            out.resize(nPts + 4); // 给起点和终点腾出位置
            out = path; // 更新输出路径
        } else {
            std::cout << "[AttachCorners][EndpointSnap] not enough points or features to try endpoint snapping" << std::endl;
        }
    }

    auto segFreeGeom = [&](const Vector3& A, const Vector3& B) -> bool
    {
        Vector3 AB = B - A;
        double AB_len = AB.norm();
        if (AB_len < 1e-6) return true; // 太短的段不判碰撞了

        // 稍微收缩两端，避免端点刚好在壳上导致 SegmentCollidesWithMesh 报“擦边”
        double shrink = voxel_size * 0.05;
        if (shrink * 2 >= AB_len * 0.9) shrink = 0.0; // 段太短就不收缩

        Vector3 dir = AB * float(1.0 / (AB_len > 1e-12 ? AB_len : 1.0));
        Vector3 A2 = (shrink > 0.0) ? (A + dir * float(shrink)) : A;
        Vector3 B2 = (shrink > 0.0) ? (B - dir * float(shrink)) : B;

        LogPathDebug("[AttachCorners][segFreeGeom] call SegmentCollidesWithMesh");

        // 1) 先用 SegmentCollidesWithMesh 严格判一次
        if (GeometryUtils::SegmentCollidesWithMesh(A2, B2, sceneMesh, /*safe_eps=*/0.0f)) {
            LogPathDebug("[AttachCorners][segFreeGeom] SegmentCollidesWithMesh = TRUE");
            return false;
        }

        // 2) 再做若干内部采样，防 inside（负距离）
        const int   samples    = 7;
        const float inside_tol = float(-0.01 * voxel_size);

        for (int i = 1; i < samples - 1; ++i) {
            double t = double(i) / samples;
            Vector3 P = A2 + (B2 - A2) * float(t);

            Vector3 closest;
            float sd = GeometryUtils::signedDistanceToMeshForEndpoint(P, sceneMesh, &closest, nullptr);
            if (!std::isfinite(sd)) continue;

            if (sd < inside_tol) {
                LogPathDebug("[AttachCorners][segFreeGeom] sample i=" + std::to_string(i) +
                             " sd=" + std::to_string(sd) +
                             " < inside_tol=" + std::to_string(inside_tol));
                return false;
            }
        }

        return true;
    };

    std::vector<Vector3> finalOut; 
    finalOut.reserve(out.size());
    int startUseSecond = 0;
    int endUseSecond = 0;  

        // 起点端：用第一个成功吸附的点 -> 投影到 A
    if (meshA &&
        firstSnapIndex >= 0 &&
        firstSnapIndex < (int)out.size()-1) {
        Vector3 snappedA = out[(size_t)firstSnapIndex];

        Vector3 projA;
        float   sdA = 0.0f;
        GeometryUtils::closestPointOnMesh(snappedA, *meshA, projA, sdA);

        LogPathDebug("[AttachCorners] endpoint A first projection from snapped i=" +
                     std::to_string(firstSnapIndex) + "(" + std::to_string(out[(size_t)firstSnapIndex].x()) +
                     "," + std::to_string(out[(size_t)firstSnapIndex].y()) +
                     "," + std::to_string(out[(size_t)firstSnapIndex].z()) + ")" +
                     " sd=" + std::to_string(sdA));

        // 检查：新起点 -> snappedA 不碰 sceneMesh
        if (segFreeGeom(projA, snappedA)) {
            LogPathDebug("[AttachCorners] endpoint A projected from first snapped i=" +
                         std::to_string(firstSnapIndex) + "(" + std::to_string(out[(size_t)firstSnapIndex].x()) + 
                         "," + std::to_string(out[(size_t)firstSnapIndex].y()) + 
                         "," + std::to_string(out[(size_t)firstSnapIndex].z()) + ")" +
                         "proj=(" + std::to_string(projA.x()) + "," + std::to_string(projA.y()) + "," + std::to_string(projA.z()) + ")" +
                         " sd=" + std::to_string(sdA));
            std::cout << "[AttachCorners] endpoint A projected from first snapped i=" +
                         std::to_string(firstSnapIndex) + "(" + std::to_string(out[(size_t)firstSnapIndex].x()) +
                         "," + std::to_string(out[(size_t)firstSnapIndex].y()) +
                         "," + std::to_string(out[(size_t)firstSnapIndex].z()) + ")" +
                         "proj=(" + std::to_string(projA.x()) + "," + std::to_string(projA.y()) + "," + std::to_string(projA.z()) + ")" +
                         " sd=" + std::to_string(sdA) << std::endl;
            
            if (snappedStart) {
                out.insert(out.begin(), projA);
            } else {
                out[0] = projA;
            }

            startUseSecond = 1;
        } else {
            LogPathDebug("[AttachCorners] endpoint A first projection collide, try second projection from out[1]");

            // 2）第二次投影：用 out[1] 再投一次到 meshA
            const Vector3 v0 = out[1];
            Vector3 closestA;
            float sdA2 = GeometryUtils::signedDistanceToMesh(
                v0,
                *meshA,
                &closestA,
                nullptr);

            if (std::isfinite(sdA2)) {
                // 二次投影也要检查段碰撞：closestA -> snappedA
                if (segFreeGeom(closestA, snappedA)) {
                    startUseSecond = 2;
                } else {
                    LogPathDebug("[AttachCorners] endpoint A second projection also collides, keep original out[0]");
                }
            } else {
                LogPathDebug("[AttachCorners] endpoint A second projection failed (sd not finite), keep original out[0]");
            }

            if (startUseSecond == 2) {
                LogPathDebug("[AttachCorners] endpoint A use second projection from out[1], sd=" +
                             std::to_string(sdA2));
                out[0] = closestA;
            }
            // 否则：不改 out[0]，真正“退回原来的点”
        }
    }

    // 终点端：用最后一个成功吸附的点 -> 投影到 B
    if (meshB &&
        lastSnapIndex > 0 &&
        lastSnapIndex <= (int)out.size()-1) {
        Vector3 snappedB = out[(size_t)lastSnapIndex];

        Vector3 projB;
        float   sdB = 0.0f;
        GeometryUtils::closestPointOnMesh(snappedB, *meshB, projB, sdB);

        // 检查：snappedB -> 新终点 不碰 sceneMesh
        if (segFreeGeom(snappedB, projB)) {
            LogPathDebug("[AttachCorners] endpoint B projected from last snapped i=" +
                         std::to_string(lastSnapIndex) + "(" + std::to_string(out[(size_t)lastSnapIndex].x()) +
                         "," + std::to_string(out[(size_t)lastSnapIndex].y()) + 
                         "," + std::to_string(out[(size_t)lastSnapIndex].z()) + ")" +
                         "proj=(" + std::to_string(projB.x()) + "," + std::to_string(projB.y()) + "," + std::to_string(projB.z()) + ")" +
                         " sd=" + std::to_string(sdB));
            std::cout << "[AttachCorners] endpoint B projected from last snapped i=" +
                         std::to_string(lastSnapIndex) + "(" + std::to_string(out[(size_t)lastSnapIndex].x()) +
                         "," + std::to_string(out[(size_t)lastSnapIndex].y()) +
                         "," + std::to_string(out[(size_t)lastSnapIndex].z()) + ")" +
                         "proj=(" + std::to_string(projB.x()) + "," + std::to_string(projB.y()) + "," + std::to_string(projB.z()) + ")" +
                         " sd=" + std::to_string(sdB) << std::endl;
            
            if (snappedEnd) {
                out.push_back(projB);
            } else {
                out[out.size()-1] = projB;
            }
            endUseSecond = 1;

            std::cout << "out path after endpoint B first projection:" << std::endl;
            for (size_t i = 0; i < out.size(); ++i) {
                std::cout << "  i=" << i << " (" << out[i].x() << "," << out[i].y() << "," << out[i].z() << ")" << std::endl;
            }
        } else {
            LogPathDebug("[AttachCorners] endpoint B first projection collide, try second projection from out[n-2]");

            // 2）第二次投影：用 out[n-2] 再投一次到 meshB
            const Vector3 v_last = out[out.size() - 2];
            Vector3 closestB;
            float sdB2 = GeometryUtils::signedDistanceToMesh(
                v_last,
                *meshB,
                &closestB,
                nullptr);

            if (std::isfinite(sdB2)) {
                // 二次投影也要检查段碰撞：snappedB -> closestB
                if (segFreeGeom(snappedB, closestB)) {
                    endUseSecond = 2;
                } else {
                    LogPathDebug("[AttachCorners] endpoint B second projection also collides, keep original out[n-1]");
                }
            } else {
                LogPathDebug("[AttachCorners] endpoint B second projection failed (sd not finite), keep original out[n-1]");
            }

            if (endUseSecond == 2) {
                LogPathDebug("[AttachCorners] endpoint B use second projection from out[n-2], sd=" +
                             std::to_string(sdB2));
                out[out.size() - 1] = closestB;
            }
            // 否则：不改 out[n-1]
        }
    }

    int nn = out.size();
    // 3) 最后构造输出路径：只包含成功吸附的部分 + 起终点
    finalOut.push_back(out[0]);
    for (size_t i = 1; i < nn - 1; ++i) {
        if (startUseSecond == 1 && i < (size_t)firstSnapIndex && !snappedStart) {
            continue;   // 起点端：丢掉 firstSnapIndex 之前的点（包含 firstSnapIndex）
        }
        if (endUseSecond == 1 && i > (size_t)lastSnapIndex && !snappedEnd) {
            continue;   // 终点端：丢掉 lastSnapIndex 之后的点（包含 lastSnapIndex）
        }
        finalOut.push_back(out[i]);
    }
    finalOut.push_back(out[nn - 1]);

    std::cout << "final path points after endpoint projection adjustments:" << std::endl;
    for (size_t i = 0; i < finalOut.size(); ++i) {
        const Vector3& p = finalOut[i];
        std::cout << "  i=" << i << " (" << p.x() << "," << p.y() << "," << p.z() << ")" << std::endl;
    }

    return finalOut;
}

} // namespace VoxelDistance
