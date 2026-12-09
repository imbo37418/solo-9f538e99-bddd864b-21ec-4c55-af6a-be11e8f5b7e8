/*
 * grid_solver.cpp - 二维稳恒导电求解库实现
 *
 * 数值方法：
 *   - 导电格为节点，相邻导电格间 1 Ω，构成图拉普拉斯 L（单位 S 电导）。
 *   - 理想铜夹短接：并查集合并节点自由度（超节点）。
 *   - 恒流源 b：进端 +I、回端 -I；接地一个自由度消除零空间，
 *     接地支路仍计入其余自由度的对角元（Schur 补等价）。
 *   - Jacobi 预处理共轭梯度（PCG）求解，双精度。
 * 内存：全部工作数组来自 32 MiB 静态内存池，峰值可查询。
 */
#include "grid_solver.h"

#include <cmath>
#include <cstring>
#include <mutex>

namespace {

/* 工作内存池上限，默认 32 MiB；可用 -DGS_ARENA_BYTES=<n> 覆盖（测试用）。 */
#ifndef GS_ARENA_BYTES
#define GS_ARENA_BYTES GS_MEM_LIMIT
#endif
constexpr size_t MEM_LIMIT = GS_ARENA_BYTES;

unsigned char g_pool[MEM_LIMIT];
size_t g_used = 0;
size_t g_peak = 0;
std::mutex g_mutex;

void arena_reset() {
    g_used = 0;
    g_peak = 0;
}

template <typename T>
T *arena_alloc(size_t count) {
    size_t need = count * sizeof(T);
    size_t aligned = (g_used + 15u) & ~static_cast<size_t>(15u);
    if (aligned > MEM_LIMIT || need > MEM_LIMIT - aligned) {
        return nullptr;
    }
    g_used = aligned;
    T *p = reinterpret_cast<T *>(g_pool + g_used);
    g_used += need;
    if (g_used > g_peak) g_peak = g_used;
    return p;
}

struct DSU {
    int *parent;
    int n;

    void init(int n_) {
        n = n_;
        for (int i = 0; i < n; ++i) parent[i] = i;
    }
    int find(int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    void unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a != b) parent[b] = a;
    }
};

inline bool conductive(const int *grid, int cell) { return grid[cell] != 0; }

}  // namespace

extern "C" const char *gs_status_name(int status) {
    switch (status) {
        case GS_OK: return "OK";
        case GS_OPEN_CIRCUIT: return "OPEN_CIRCUIT";
        case GS_FLOATING: return "FLOATING";
        case GS_FLOATING_SAME: return "FLOATING_SAME";
        case GS_INVALID: return "INVALID";
        case GS_NOMEM: return "NOMEM";
        case GS_DID_NOT_CONVERGE: return "DID_NOT_CONVERGE";
        default: return "UNKNOWN";
    }
}

extern "C" size_t gs_peak_bytes() {
    std::lock_guard<std::mutex> lock(g_mutex);
    return g_peak;
}

extern "C" int gs_solve(const gs_problem *problem, gs_result *out) {
    std::lock_guard<std::mutex> lock(g_mutex);
    arena_reset();
    if (out) {
        out->status = GS_INVALID;
        out->voltage = 0.0;
        out->iterations = 0;
        out->peak_bytes = 0;
    }
    if (!problem || !out) return GS_INVALID;

    const gs_problem &P = *problem;
    const int R = P.rows, C = P.cols;
    const int N = R * C;

    auto fail = [&](int code) -> int {
        out->status = code;
        out->peak_bytes = g_peak;
        return code;
    };

    /* ---------- 入参校验 ---------- */
    if (R < 1 || R > GS_MAX_DIM || C < 1 || C > GS_MAX_DIM || !P.grid)
        return fail(GS_INVALID);
    if (P.num_clamps < 0 || P.num_clamps > GS_MAX_CLAMPS ||
        (P.num_clamps % 2) != 0)
        return fail(GS_INVALID);
    if (!(P.current > 0.0)) return fail(GS_INVALID);

    const int pins[4] = {P.source, P.sink, P.probe_plus, P.probe_minus};
    for (int k = 0; k < 4; ++k) {
        if (pins[k] < 0 || pins[k] >= N || !conductive(P.grid, pins[k]))
            return fail(GS_INVALID);
    }
    if (P.source == P.sink) return fail(GS_INVALID);
    if (P.clamp_cells == nullptr && P.num_clamps > 0)
        return fail(GS_INVALID);
    for (int k = 0; k < P.num_clamps; ++k) {
        int cell = P.clamp_cells[k];
        if (cell < 0 || cell >= N || !conductive(P.grid, cell))
            return fail(GS_INVALID);
    }
    for (int k = 0; k < P.num_clamps; k += 2) {
        if (P.clamp_cells[k] == P.clamp_cells[k + 1])
            return fail(GS_INVALID);
    }

    /* ---------- 并查集 ---------- */
    int *grid_parent = arena_alloc<int>(N);
    int *both_parent = arena_alloc<int>(N);
    int *clamp_parent = arena_alloc<int>(N);
    int *node_map = arena_alloc<int>(N);   /* 夹点超节点根 -> 自由度 id */
    if (!grid_parent || !both_parent || !clamp_parent || !node_map)
        return fail(GS_NOMEM);

    DSU grid_dsu{grid_parent, N};
    grid_dsu.init(N);
    DSU clamp_dsu{clamp_parent, N};
    clamp_dsu.init(N);

    for (int r = 0; r < R; ++r) {
        for (int c = 0; c < C; ++c) {
            int u = r * C + c;
            if (!conductive(P.grid, u)) continue;
            if (c + 1 < C && conductive(P.grid, u + 1))
                grid_dsu.unite(u, u + 1);
            if (r + 1 < R && conductive(P.grid, u + C))
                grid_dsu.unite(u, u + C);
        }
    }
    std::memcpy(both_parent, grid_parent, sizeof(int) * N);
    DSU both_dsu{both_parent, N};
    for (int k = 0; k < P.num_clamps; k += 2) {
        int u = P.clamp_cells[k], v = P.clamp_cells[k + 1];
        clamp_dsu.unite(u, v);
        both_dsu.unite(u, v);
    }

    /* ---------- 通流与测针状态判定 ---------- */
    const int region_source = both_dsu.find(P.source);
    if (both_dsu.find(P.sink) != region_source)
        return fail(GS_OPEN_CIRCUIT);

    const int rp = both_dsu.find(P.probe_plus);
    const int rm = both_dsu.find(P.probe_minus);
    if (rp != rm) return fail(GS_FLOATING);
    if (rp != region_source) {
        out->status = GS_FLOATING_SAME;
        out->voltage = 0.0;
        out->peak_bytes = g_peak;
        return GS_FLOATING_SAME;
    }

    /* ---------- 自由度编号（仅通电膜区，夹点合并后的超节点） ---------- */
    for (int i = 0; i < N; ++i) node_map[i] = -1;
    int num_dofs = 0;
    for (int u = 0; u < N; ++u) {
        if (!conductive(P.grid, u)) continue;
        if (both_dsu.find(u) != region_source) continue;
        int root = clamp_dsu.find(u);
        if (node_map[root] < 0) node_map[root] = num_dofs++;
    }
    int *dof_of = arena_alloc<int>(N);
    if (!dof_of) return fail(GS_NOMEM);
    for (int u = 0; u < N; ++u) {
        if (!conductive(P.grid, u)) {
            dof_of[u] = -1;
        } else {
            int root = clamp_dsu.find(u);
            dof_of[u] = node_map[root];  /* 通电区外的 root 未编号 => -1 */
        }
    }

    if (num_dofs == 1) {
        /* 整个通电膜区被夹成同一个超节点：等势，压差为 0 */
        out->status = GS_OK;
        out->voltage = 0.0;
        out->iterations = 0;
        out->peak_bytes = g_peak;
        return GS_OK;
    }

    /* ---------- 接地自由度 0，构建约化系统（M=num_dofs-1）的 CSR ---------- */
    const int ground = 0;
    const int M = num_dofs - 1;

    /* 先收集通电区内相邻导电格的电阻边（超节点之间可能有多条并联边）。
       水平 + 垂直边数上限：R*(C-1)+(R-1)*C < 2*N。 */
    const size_t max_edges =
        static_cast<size_t>(R) * (C - 1) + static_cast<size_t>(R - 1) * C;
    int *edge_u = arena_alloc<int>(max_edges);
    int *edge_v = arena_alloc<int>(max_edges);
    int *offdeg = arena_alloc<int>(num_dofs);  /* 对非接地自由度的外部边数 */
    int *totdeg = arena_alloc<int>(num_dofs);  /* 含接地支路的外部边数 */
    if (!edge_u || !edge_v || !offdeg || !totdeg) return fail(GS_NOMEM);
    for (int i = 0; i < num_dofs; ++i) { offdeg[i] = 0; totdeg[i] = 0; }

    size_t num_edges = 0;
    for (int r = 0; r < R; ++r) {
        for (int c = 0; c < C; ++c) {
            int u = r * C + c;
            if (!conductive(P.grid, u)) continue;
            int du = dof_of[u];
            if (du < 0) continue;
            int v = -1;
            if (c + 1 < C && conductive(P.grid, u + 1)) v = u + 1;
            if (v >= 0 && dof_of[v] >= 0 && du != dof_of[v]) {
                int dv = dof_of[v];
                edge_u[num_edges] = du;
                edge_v[num_edges] = dv;
                ++num_edges;
                ++totdeg[du]; ++totdeg[dv];
                if (du != ground && dv != ground) {
                    ++offdeg[du]; ++offdeg[dv];
                }
            }
            v = -1;
            if (r + 1 < R && conductive(P.grid, u + C)) v = u + C;
            if (v >= 0 && dof_of[v] >= 0 && du != dof_of[v]) {
                int dv = dof_of[v];
                edge_u[num_edges] = du;
                edge_v[num_edges] = dv;
                ++num_edges;
                ++totdeg[du]; ++totdeg[dv];
                if (du != ground && dv != ground) {
                    ++offdeg[du]; ++offdeg[dv];
                }
            }
        }
    }

    /* 约化矩阵每行：offdeg 个非对角 -1（并联边各占一项）+ 1 个对角元。
       对角元 = 外部总支路数 totdeg（与接地自由度的支路保留在对角元中）。 */
    size_t nnz = 0;
    for (int dof = 0; dof < num_dofs; ++dof) {
        if (dof == ground) continue;
        nnz += static_cast<size_t>(offdeg[dof]) + 1u;
    }
    size_t *ptr = arena_alloc<size_t>(M + 1);
    int *cols = arena_alloc<int>(nnz);
    double *vals = arena_alloc<double>(nnz);
    size_t *cursor = arena_alloc<size_t>(M);
    if (!ptr || !cols || !vals || !cursor) return fail(GS_NOMEM);

    ptr[0] = 0;
    int row = 0;
    for (int dof = 0; dof < num_dofs; ++dof) {
        if (dof == ground) continue;
        ptr[row + 1] = ptr[row] + static_cast<size_t>(offdeg[dof]) + 1u;
        cursor[row] = ptr[row];
        ++row;
    }
    auto ridx = [&](int dof) -> int {  /* 全自由度 -> 约化行/列下标 */
        return dof < ground ? dof : dof - 1;
    };

    for (size_t e = 0; e < num_edges; ++e) {
        int du = edge_u[e], dv = edge_v[e];
        if (du == ground || dv == ground) continue;  /* 接地支路只进对角元 */
        int i = ridx(du), j = ridx(dv);
        cols[cursor[i]] = j; vals[cursor[i]] = -1.0; cursor[i]++;
        cols[cursor[j]] = i; vals[cursor[j]] = -1.0; cursor[j]++;
    }
    /* 对角元：含接地支路的总外部度数 */
    row = 0;
    for (int dof = 0; dof < num_dofs; ++dof) {
        if (dof == ground) continue;
        cols[cursor[row]] = row;
        vals[cursor[row]] = static_cast<double>(totdeg[dof]);
        ++row;
    }

    /* ---------- 右端电流向量（接地行丢弃；b 仍在 L 的值域内） ---------- */
    const double tol = (P.tol > 0.0) ? P.tol : 1e-12;
    const int max_iters = (P.max_iters > 0) ? P.max_iters
                                            : (num_dofs * 10 + 100);

    double *b = arena_alloc<double>(M);
    double *x = arena_alloc<double>(M);
    double *rv = arena_alloc<double>(M);
    double *zv = arena_alloc<double>(M);
    double *pv = arena_alloc<double>(M);
    double *Ap = arena_alloc<double>(M);
    double *Minv = arena_alloc<double>(M);
    if (!b || !x || !rv || !zv || !pv || !Ap || !Minv)
        return fail(GS_NOMEM);
    std::memset(b, 0, sizeof(double) * M);
    std::memset(x, 0, sizeof(double) * M);

    auto add_b = [&](int cell, double value) {
        int d = dof_of[cell];
        if (d != ground) b[ridx(d)] += value;
    };
    add_b(P.source, P.current);
    add_b(P.sink, -P.current);

    /* Jacobi 预处理：取每行对角元 */
    for (int i = 0; i < M; ++i) {
        double diag = 1.0;
        for (size_t k = ptr[i]; k < ptr[i + 1]; ++k) {
            if (cols[k] == i) { diag = vals[k]; break; }
        }
        Minv[i] = (diag > 0.0) ? 1.0 / diag : 0.0;
    }

    auto matvec = [&](const double *vin, double *vout) {
        for (int i = 0; i < M; ++i) {
            double s = 0.0;
            for (size_t k = ptr[i]; k < ptr[i + 1]; ++k)
                s += vals[k] * vin[cols[k]];
            vout[i] = s;
        }
    };

    /* r0 = b (x0 = 0)；z = Minv r；p = z */
    double bnorm2 = 0.0;
    for (int i = 0; i < M; ++i) {
        rv[i] = b[i];
        zv[i] = Minv[i] * rv[i];
        pv[i] = zv[i];
        bnorm2 += b[i] * b[i];
    }
    double rz = 0.0;
    for (int i = 0; i < M; ++i) rz += rv[i] * zv[i];
    const double bnorm = std::sqrt(bnorm2);

    int iters = 0;
    int converged = (bnorm == 0.0);  /* 进/回被夹成同节点 => 零解 */
    while (!converged && iters < max_iters) {
        matvec(pv, Ap);
        double pAp = 0.0;
        for (int i = 0; i < M; ++i) pAp += pv[i] * Ap[i];
        if (!(pAp > 0.0)) return fail(GS_DID_NOT_CONVERGE);
        double alpha = rz / pAp;
        double rnorm2 = 0.0;
        for (int i = 0; i < M; ++i) {
            x[i] += alpha * pv[i];
            rv[i] -= alpha * Ap[i];
            rnorm2 += rv[i] * rv[i];
        }
        ++iters;
        if (std::sqrt(rnorm2) <= tol * bnorm) {
            converged = 1;
            break;
        }
        for (int i = 0; i < M; ++i) zv[i] = Minv[i] * rv[i];
        double rz_new = 0.0;
        for (int i = 0; i < M; ++i) rz_new += rv[i] * zv[i];
        double beta = rz_new / rz;
        for (int i = 0; i < M; ++i) pv[i] = zv[i] + beta * pv[i];
        rz = rz_new;
    }
    if (!converged) return fail(GS_DID_NOT_CONVERGE);

    auto potential = [&](int cell) -> double {
        int d = dof_of[cell];
        if (d == ground) return 0.0;
        return x[ridx(d)];
    };
    double voltage = potential(P.probe_plus) - potential(P.probe_minus);

    out->status = GS_OK;
    out->voltage = voltage;
    out->iterations = iters;
    out->peak_bytes = g_peak;
    return GS_OK;
}
