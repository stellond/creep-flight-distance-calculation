#include "geometry_utils.hpp"
#include <limits>
#include <cmath>
#include <algorithm>

#include <fstream>
#include <sstream>
#include <iostream>

static int parseIndexToken(const std::string& s) {
    // ���� "i" �� "i/j/k" ��ʽ��ֻȡ��һ������
    size_t pos = s.find('/');
    std::string t = (pos == std::string::npos) ? s : s.substr(0, pos);
    return std::stoi(t);
}

bool loadObjAsTriangleMesh(const IniInPutStruct* inputData, size_t inputCount, TriangleMesh& mesh)
{
    if (inputData == nullptr || inputCount == 0) {
        return false;
    }

    mesh.clear();
    mesh.reserve(inputCount);

    for (size_t i = 0; i < inputCount; ++i) {
        const IniInPutStruct& src = inputData[i];
        
        // 顶点 1
        Vector3 v1(
            static_cast<float>(src.vertex1.x),
            static_cast<float>(src.vertex1.y),
            static_cast<float>(src.vertex1.z)
        );

        // 顶点 2
        Vector3 v2(
            static_cast<float>(src.vertex2.x),
            static_cast<float>(src.vertex2.y),
            static_cast<float>(src.vertex2.z)
        );

        // 顶点 3
        Vector3 v3(
            static_cast<float>(src.vertex3.x),
            static_cast<float>(src.vertex3.y),
            static_cast<float>(src.vertex3.z)
        );

        // 组装三角形
        Triangle t;
        t.a = v1;
        t.b = v2;
        t.c = v3;

        // 压入 Mesh
        mesh.push_back(t);
    }

    // 4. 返回结果
    return !mesh.empty();
}

namespace GeometryUtils {

    // Ericson �㷨���㵽�����������
    void closestPointOnTriangle(
        const Vector3& p,
        const Triangle& tri,
        Vector3& closest,
        float& dist2)
    {
        const Vector3& a = tri.a;
        const Vector3& b = tri.b;
        const Vector3& c = tri.c;

        Vector3 ab = b - a;
        Vector3 ac = c - a;
        Vector3 ap = p - a;

        float d1 = ab.dot(ap);
        float d2 = ac.dot(ap);
        if (d1 <= 0.0f && d2 <= 0.0f) {
            closest = a;
            dist2 = (p - a).normSquared();
            return;
        }

        Vector3 bp = p - b;
        float d3 = ab.dot(bp);
        float d4 = ac.dot(bp);
        if (d3 >= 0.0f && d4 <= d3) {
            closest = b;
            dist2 = (p - b).normSquared();
            return;
        }

        float vc = d1 * d4 - d3 * d2;
        if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
            float v = d1 / (d1 - d3);
            closest = a + ab * v;
            dist2 = (p - closest).normSquared();
            return;
        }

        Vector3 cp = p - c;
        float d5 = ab.dot(cp);
        float d6 = ac.dot(cp);
        if (d6 >= 0.0f && d5 <= d6) {
            closest = c;
            dist2 = (p - c).normSquared();
            return;
        }

        float vb = d5 * d2 - d1 * d6;
        if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
            float w = d2 / (d2 - d6);
            closest = a + ac * w;
            dist2 = (p - closest).normSquared();
            return;
        }

        float va = d3 * d6 - d5 * d4;
        if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
            float w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            closest = b + (c - b) * w;
            dist2 = (p - closest).normSquared();
            return;
        }

        float denom = 1.0f / (va + vb + vc);
        float v = vb * denom;
        float w = vc * denom;
        closest = a + ab * v + ac * w;
        dist2 = (p - closest).normSquared();
    }

    void closestPointOnMesh(
        const Vector3& p,
        const TriangleMesh& mesh,
        Vector3& closest,
        float& dist)
    {
        float best_d2 = std::numeric_limits<float>::infinity();
        Vector3 best_p;

        for (const auto& tri : mesh) {
            Vector3 cp;
            float d2;
            closestPointOnTriangle(p, tri, cp, d2);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_p = cp;
            }
        }

        closest = best_p;
        dist = (best_d2 < std::numeric_limits<float>::infinity())
            ? std::sqrt(best_d2)
            : 0.0f;
    }

    float signedDistanceToMesh(
        const Vector3& p,
        const TriangleMesh& mesh,
        Vector3* outClosestPoint,
        Vector3* outNormal)
    {
        float   best_d2 = std::numeric_limits<float>::infinity();
        Vector3 best_p;
        int     best_index = -1;

        int idx = 0;
        for (const auto& tri : mesh) {
            Vector3 cp;
            float   d2;
            closestPointOnTriangle(p, tri, cp, d2);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_p = cp;
                best_index = idx;
            }
            ++idx;
        }

        if (best_index < 0 || best_d2 == std::numeric_limits<float>::infinity()) {
            // mesh Ϊ�ջ��쳣������ 0
            if (outClosestPoint) *outClosestPoint = p;
            if (outNormal)       *outNormal = Vector3(0.0f, 0.0f, 1.0f);
            return 0.0f;
        }

        // �����
        if (outClosestPoint) {
            *outClosestPoint = best_p;
        }

        // ���루�����޷��ţ�
        float d = std::sqrt(best_d2);

        // ������������εķ���N = normalize((b - a) �� (c - a))
        const Triangle& tri = mesh[best_index];
        Vector3 ab = tri.b - tri.a;
        Vector3 ac = tri.c - tri.a;
        Vector3 N = ab.cross(ac);
        float   nlen = N.norm();
        if (nlen > 1e-6f) {
            N = N / nlen;
        }
        else {
            // �˻������Σ�������������ֱ�ӷ����޷��ž���
            if (outNormal) *outNormal = Vector3(0.0f, 0.0f, 1.0f);
            return d;
        }

        if (outNormal) {
            *outNormal = N;
        }

        // // �� (P - Q)��N �ķ����ж�����
        // Vector3 diff = p - best_p;
        // float   dot  = diff.dot(N);

        // // Լ����N ָ�������ⲿ��
        // // dot > 0 �� P ���ⲿ �� ��������
        // // dot < 0 �� P ���ڲ� �� ȡ����
        // float signed_d = (dot >= 0.0f) ? d : -d;
        // return signed_d;
        return d;
    }

    float signedDistanceToMeshForEndpoint(
        const Vector3& p,
        const TriangleMesh& mesh,
        Vector3* outClosestPoint,
        Vector3* outNormal)
    {
        float   best_d2 = std::numeric_limits<float>::infinity();
        Vector3 best_p;
        int     best_index = -1;

        int idx = 0;
        for (const auto& tri : mesh) {
            Vector3 cp;
            float   d2;
            closestPointOnTriangle(p, tri, cp, d2);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_p = cp;
                best_index = idx;
            }
            ++idx;
        }

        if (best_index < 0 || best_d2 == std::numeric_limits<float>::infinity()) {
            // mesh Ϊ�ջ��쳣������ 0
            if (outClosestPoint) *outClosestPoint = p;
            if (outNormal)       *outNormal = Vector3(0.0f, 0.0f, 1.0f);
            return 0.0f;
        }

        // �����
        if (outClosestPoint) {
            *outClosestPoint = best_p;
        }

        // ���루�����޷��ţ�
        float d = std::sqrt(best_d2);

        // ������������εķ���N = normalize((b - a) �� (c - a))
        const Triangle& tri = mesh[best_index];
        Vector3 ab = tri.b - tri.a;
        Vector3 ac = tri.c - tri.a;
        Vector3 N = ab.cross(ac);
        float   nlen = N.norm();
        if (nlen > 1e-6f) {
            N = N / nlen;
        }
        else {
            // �˻������Σ�������������ֱ�ӷ����޷��ž���
            if (outNormal) *outNormal = Vector3(0.0f, 0.0f, 1.0f);
            return d;
        }

        if (outNormal) {
            *outNormal = N;
        }

        // �� (P - Q)��N �ķ����ж�����
        Vector3 diff = p - best_p;
        float   dot  = diff.dot(N);

        // Լ����N ָ�������ⲿ��
        // dot > 0 �� P ���ⲿ �� ��������
        // dot < 0 �� P ���ڲ� �� ȡ����
        float signed_d = (dot >= 0.0f) ? d : -d;
        return signed_d;
    }

    void getSurfaceCandidatesOnMesh(
        const Vector3& p,
        const TriangleMesh& mesh,
        int k,
        std::vector<Vector3>& outPoints)
    {
        outPoints.clear();
        if (k <= 0) return;

        // ����ȫ������� Q0���ڱ����ϣ�
        Vector3 Q0, N0;
        float d0 = signedDistanceToMesh(p, mesh, &Q0, &N0);
        (void)d0;

        struct Cand {
            float dist2;
            Vector3 pos;
        };
        std::vector<Cand> cands;
        cands.reserve(32);

        auto addCandidateFromPoint = [&](const Vector3& probe) {
            Vector3 q, n;
            float d = signedDistanceToMesh(probe, mesh, &q, &n);
            (void)d;
            Vector3 diff = q - p;
            float dist2 = diff.normSquared();
            cands.push_back({ dist2, q });
            };

        // ������ѡ��Q0 ����
        addCandidateFromPoint(p); // probe �� p����Ȼ�õ� Q0

        // ������߽ӽ� 0����ֻ�� Q0
        if (N0.normSquared() > 1e-8f) {
            Vector3 N = N0 / std::sqrt(N0.normSquared());
            const float eps = 0.5f; // ����Ժ� voxel_size ����������� 0.5*voxel_size

            // �ڷ������������ȡ���� probe����ͶӰ�ر���
            addCandidateFromPoint(p + N * eps);
            addCandidateFromPoint(p - N * eps);
            addCandidateFromPoint(p + N * (2.0f * eps));
            addCandidateFromPoint(p - N * (2.0f * eps));
        }

        // ����ȥ�أ����� p �ľ��룩
        std::sort(cands.begin(), cands.end(),
            [](const Cand& a, const Cand& b) { return a.dist2 < b.dist2; });

        const float merge_eps2 = 1e-6f;
        for (const auto& c : cands) {
            bool tooClose = false;
            for (const auto& exist : outPoints) {
                Vector3 diff = c.pos - exist;
                if (diff.normSquared() < merge_eps2) {
                    tooClose = true;
                    break;
                }
            }
            if (!tooClose) {
                outPoints.push_back(c.pos);
                if ((int)outPoints.size() >= k) break;
            }
        }

        if (outPoints.empty()) {
            // �����������ٷ��� Q0
            outPoints.push_back(Q0);
        }
    }

    void getSurfaceSlideCandidates(
        const Vector3& p,
        const TriangleMesh& mesh,
        int k,
        const Vector3* pathDir,
        float slideRadius,
        std::vector<Vector3>& outPoints)
    {
        outPoints.clear();
        if (k <= 0 || mesh.empty()) return;
        if (slideRadius <= 0.0f) slideRadius = 1.0f;

        // ����ȫ������� Q0 �ͷ��� N
        Vector3 Q0, N0;
        float d0 = signedDistanceToMesh(p, mesh, &Q0, &N0);
        (void)d0;

        // ������߳���̫С���˻�Ϊֻ�� Q0
        float n2 = N0.normSquared();
        if (n2 < 1e-8f) {
            outPoints.push_back(Q0);
            return;
        }
        Vector3 N = N0 / std::sqrt(n2);

        struct Cand {
            float dist2;
            Vector3 pos;
        };
        std::vector<Cand> cands;
        cands.reserve(8);

        auto projectAndAdd = [&](const Vector3& probe) {
            Vector3 q, n;
            float d = signedDistanceToMesh(probe, mesh, &q, &n);
            (void)d;
            Vector3 diff = q - p;
            float dist2 = diff.normSquared();
            cands.push_back({ dist2, q });
            };

        // ��ѡ 1��Q0 ����
        projectAndAdd(Q0);

        // ������ƽ���ϵ�������������T_tan��·����������ƽ���ϵ�ͶӰ����U ��֮����
        Vector3 T_tan(0.0f, 0.0f, 0.0f);
        if (pathDir) {
            Vector3 T = *pathDir;
            float t2 = T.normSquared();
            if (t2 > 1e-8f) {
                T = T / std::sqrt(t2);
                // ȥ���ط��ߵķ�����ͶӰ����ƽ��
                T_tan = T - N * T.dot(N);
            }
        }

        float t_tan2 = T_tan.normSquared();
        if (t_tan2 < 1e-8f) {
            // ����ṩ��·�������˻��������ȡһ����ƽ�淽��
            Vector3 tmp(1.0f, 0.0f, 0.0f);
            if (std::fabs(N.x()) > 0.9f) {
                tmp = Vector3(0.0f, 1.0f, 0.0f);
            }
            T_tan = N.cross(tmp);
            float l2 = T_tan.normSquared();
            if (l2 < 1e-8f) {
                outPoints.push_back(Q0);
                return;
            }
        }
        T_tan = T_tan / std::sqrt(T_tan.normSquared());

        // U Ϊ��ƽ���ڣ��� T_tan �����ķ���
        Vector3 U = N.cross(T_tan);
        float u2 = U.normSquared();
        if (u2 < 1e-8f) {
            // �����˻����򵥹���һ����������
            U = Vector3(-T_tan.y(), T_tan.x(), 0.0f);
            float u2b = U.normSquared();
            if (u2b < 1e-8f) {
                outPoints.push_back(Q0);
                return;
            }
        }
        U = U / std::sqrt(U.normSquared());

        const float r = slideRadius;

        // ����ƽ���ϵ� 4 �����򣺡�T_tan, ��U �ϸ�ȡһ�������㣬����ͶӰ�ر���
        projectAndAdd(Q0 + T_tan * r);
        projectAndAdd(Q0 - T_tan * r);
        projectAndAdd(Q0 + U * r);
        projectAndAdd(Q0 - U * r);

        // ���� + ȥ�� + ȡǰ k ��
        std::sort(cands.begin(), cands.end(),
            [](const Cand& a, const Cand& b) { return a.dist2 < b.dist2; });

        const float merge_eps2 = 1e-8f;
        for (const auto& c : cands) {
            bool tooClose = false;
            for (const auto& exist : outPoints) {
                Vector3 diff = c.pos - exist;
                if (diff.normSquared() < merge_eps2) {
                    tooClose = true;
                    break;
                }
            }
            if (!tooClose) {
                outPoints.push_back(c.pos);
                if ((int)outPoints.size() >= k) break;
            }
        }

        if (outPoints.empty()) {
            outPoints.push_back(Q0);
        }
    }

    bool findEndpointHitOnMesh(
        const Vector3& p0,
        const Vector3& p1,
        const TriangleMesh& mesh,
        float maxRayDist,
        Vector3& hitPoint)
    {
        const float EPS = 1e-7f;

        // ---------- 1) 尝试在线段 p0-p1 上找交点 ----------
        {
            Vector3 segDir = p1 - p0;
            float segLen = segDir.norm();
            if (segLen > EPS) {
                segDir = segDir * (1.0f / segLen); // 归一化

                bool   hit = false;
                float  min_t = std::numeric_limits<float>::infinity();
                Vector3 bestP(0.0f, 0.0f, 0.0f);

                const size_t triCount = mesh.size();
                for (size_t i = 0; i < triCount; ++i) {
                    const Triangle& tri = mesh[i];
                    const Vector3& v0 = tri.a;
                    const Vector3& v1 = tri.b;
                    const Vector3& v2 = tri.c;

                    Vector3 edge1 = v1 - v0;
                    Vector3 edge2 = v2 - v0;
                    Vector3 pvec = segDir.cross(edge2);
                    float det = edge1.dot(pvec);

                    if (std::fabs(det) < EPS) {
                        continue; // 平行
                    }

                    float invDet = 1.0f / det;
                    Vector3 tvec = p0 - v0;
                    float u = tvec.dot(pvec) * invDet;
                    if (u < 0.0f || u > 1.0f) {
                        continue;
                    }

                    Vector3 qvec = tvec.cross(edge1);
                    float v = segDir.dot(qvec) * invDet;
                    if (v < 0.0f || u + v > 1.0f) {
                        continue;
                    }

                    float t = edge2.dot(qvec) * invDet;
                    // 限制在线段内部：0 <= t <= segLen
                    if (t < 0.0f || t > segLen) {
                        continue;
                    }

                    if (t < min_t) {
                        min_t = t;
                        bestP = p0 + segDir * t;
                        hit = true;
                    }
                }

                if (hit) {
                    hitPoint = bestP;
                    return true; // 线段上已有交点，直接返回
                }
            }
        }

        // ---------- 2) 线段上没交点，沿 (p1 - p0) 做延长射线 ----------
        {
            Vector3 rayDir = p1 - p0;
            float dirLen = rayDir.norm();
            if (dirLen < EPS) {
                // p0≈p1，无法延长，直接失败
                return false;
            }
            rayDir = rayDir * (1.0f / dirLen);// 归一化
            Vector3 origin = p1; // 从 p1 出发往外延长

            bool   hit = false;
            float  min_t = std::numeric_limits<float>::infinity();
            Vector3 bestP(0.0f, 0.0f, 0.0f);

            const size_t triCount = mesh.size();
            for (size_t i = 0; i < triCount; ++i) {
                const Triangle& tri = mesh[i];
                const Vector3& v0 = tri.a;
                const Vector3& v1 = tri.b;
                const Vector3& v2 = tri.c;

                Vector3 edge1 = v1 - v0;
                Vector3 edge2 = v2 - v0;
                Vector3 pvec = rayDir.cross(edge2);
                float det = edge1.dot(pvec);

                if (std::fabs(det) < EPS) {
                    continue;
                }

                float invDet = 1.0f / det;
                Vector3 tvec = origin - v0;
                float u = tvec.dot(pvec) * invDet;
                if (u < 0.0f || u > 1.0f) {
                    continue;
                }

                Vector3 qvec = tvec.cross(edge1);
                float v = rayDir.dot(qvec) * invDet;
                if (v < 0.0f || u + v > 1.0f) {
                    continue;
                }

                float t = edge2.dot(qvec) * invDet;
                // 射线要求 t >= 0
                if (t < 0.0f) {
                    continue;
                }
                // 如给了 maxRayDist，则限制 t <= maxRayDist
                if (maxRayDist > 0.0f && t > maxRayDist) {
                    continue;
                }

                if (t < min_t) {
                    min_t = t;
                    bestP = origin + rayDir * t;
                    hit = true;
                }
            }

            if (hit) {
                hitPoint = bestP;
                return true;
            }
        }

        return false;
    }

    static void LogPathDebug(const std::string& msg)
{
    std::ofstream ofs("C:\\temp\\voxel_path_debug.txt", std::ios::app);
    ofs << msg << std::endl;
}

    // 线段 AB 是否与三角形 tri 相交（Möller–Trumbore）
    static bool SegmentIntersectsTriangle(
        const Vector3& A, const Vector3& B,
        const Triangle& tri)
    {
        const float EPS = 5e-3f;
        const float T_EPS = 1e-3f;

        const Vector3& V0 = tri.a;
        const Vector3& V1 = tri.b;
        const Vector3& V2 = tri.c;

        Vector3 dir  = B - A;
        Vector3 edge1 = V1 - V0;
        Vector3 edge2 = V2 - V0;

        Vector3 pvec = dir.cross(edge2);
        float det = edge1.dot(pvec);

        if (std::fabs(det) < EPS) {
            return false; // 平行或共面，简单起见先视为无交
        }

        float invDet = 1.0f / det;
        Vector3 tvec = A - V0;
        float u = tvec.dot(pvec) * invDet;
        if (u <= 0.0f || u >= 1.0f - EPS) {
            return false;
        }

        Vector3 qvec = tvec.cross(edge1);
        float v = dir.dot(qvec) * invDet;
        if (v <= 0.0f || u + v >= 1.0f - EPS) {
            return false;
        }

        float t = edge2.dot(qvec) * invDet;
        
        // 原来是 t < 0 || t > 1；这里过滤掉离端点太近的情形
        if (t <= T_EPS || t >= 1.0f - T_EPS) {
            // 交点在端点附近，认为是“接触”，不算“真正穿过”
            return false;
        }

        return true;
    }

    bool SegmentCollidesWithMesh(
        const Vector3& P0,
        const Vector3& P1,
        const TriangleMesh& mesh,
        double safe_epsilon)
    {
        static int s_callId = 0;
        int callId = ++s_callId;
        {
            std::ostringstream oss;
            oss << "[SegmentCollidesWithMesh][id=" << callId << "]"
            << " P0=(" << P0.x() << "," << P0.y() << "," << P0.z()
            << ") P1=(" << P1.x() << "," << P1.y() << "," << P1.z()
            << ") tris=" << mesh.size()
            << " safe_eps=" << safe_epsilon;
        LogPathDebug(oss.str());
        }

        // 1) 严格的几何相交（穿过三角面一定能检出）
        for (const auto& tri : mesh) {
            if (SegmentIntersectsTriangle(P0, P1, tri)) {
                LogPathDebug("[SegmentCollidesWithMesh][id=" + std::to_string(callId) + "] strict INTERSECT -> true");
                return true;
            }
        }
        LogPathDebug("[SegmentCollidesWithMesh][id=" + std::to_string(callId) + "] no strict intersection");

        // 2) 如需“安全距离”，再用你的 signedDistance 做采样检测
        if (safe_epsilon > 0.0) {
            Vector3 dir = P1 - P0;
            float len = dir.norm();
            if (len <= 0.0f) {
                LogPathDebug("[SegmentCollidesWithMesh] degenerate segment, len≈0 -> no collide");
                return false;
            }
            // 采样步长再保守一点：半个 safe_epsilon
            float maxStep = std::min<float>(float(safe_epsilon) * 0.5f, 0.5f);
            int samples = std::max(1, int(std::ceil(len / maxStep)));
            Vector3 step = dir / float(samples);

            {
                std::ostringstream oss;
                oss << "[SegmentCollidesWithMesh] sampling: len=" << len
                    << " maxStep=" << maxStep
                    << " samples=" << samples;
                LogPathDebug(oss.str());
            }

            Vector3 p = P0;
            for (int i = 0; i <= samples; ++i) {
                Vector3 closest;
                float   dist =  GeometryUtils::signedDistanceToMeshForEndpoint(p, mesh, &closest, nullptr);

                if (!std::isfinite(dist)) {
                    p = p + step;

                    std::ostringstream oss;
                    oss << "[SegmentCollidesWithMesh] sample i=" << i
                        << " p=(" << p.x() << "," << p.y() << "," << p.z() << ")"
                        << " dist=INF, skip this sample";
                    LogPathDebug(oss.str());
                    
                    continue;
                }

                if (dist < float(safe_epsilon)) {
                    std::ostringstream oss;
                    oss << "[SegmentCollidesWithMesh] collide at sample i=" << i
                        << " p=(" << p.x() << "," << p.y() << "," << p.z() << ")"
                        << " closest=(" << closest.x() << "," << closest.y() << "," << closest.z() << ")"
                        << " dist=" << dist;
                    LogPathDebug(oss.str());
                    return true;
                }

                p = p + step;
            }

            LogPathDebug("[SegmentCollidesWithMesh][id=" + std::to_string(callId) + "] sampling done, no collide within safe_epsilon");

        }

        LogPathDebug("[SegmentCollidesWithMesh][id=" + std::to_string(callId) + "] result: NO COLLIDE");
        return false;
    }

} // namespace GeometryUtils