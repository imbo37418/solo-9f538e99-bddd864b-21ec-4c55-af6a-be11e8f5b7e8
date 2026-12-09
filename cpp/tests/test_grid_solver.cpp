/*
 * test_grid_solver.cpp - 求解库自测程序
 * 用法: test_grid_solver
 * 退出码 0 表示全部通过。
 */
#include "grid_solver.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;

static void check(bool cond, const char *name) {
    std::printf("[%s] %s\n", cond ? "PASS" : "FAIL", name);
    if (!cond) ++failures;
}

static gs_result run(int R, int C, const std::vector<int> &grid,
                     int src, int snk, int pp, int pm,
                     const std::vector<int> &clamps = {},
                     double current = 1.0) {
    gs_problem P{};
    P.rows = R;
    P.cols = C;
    P.grid = grid.data();
    P.source = src;
    P.sink = snk;
    P.probe_plus = pp;
    P.probe_minus = pm;
    P.num_clamps = static_cast<int>(clamps.size());
    P.clamp_cells = clamps.empty() ? nullptr : clamps.data();
    P.current = current;
    P.max_iters = 0;
    P.tol = 0.0;
    gs_result out{};
    gs_solve(&P, &out);
    return out;
}

static std::vector<int> full_grid(int n) {
    return std::vector<int>(n * n, 1);
}

int main() {
    /* ---- 参考值：完整方膜，左上进、右上回，左下(+)对右下(-) ---- */
    const double tol_v = 20e-6;
    for (int n : {8, 32}) {
        double expect = (n == 8) ? 0.22662 : 0.22102;
        auto g = full_grid(n);
        gs_result o = run(n, n, g, 0, n - 1, (n - 1) * n, (n - 1) * n + n - 1);
        char label[128];
        std::snprintf(label, sizeof(label),
                      "full %dx%d ref=%.5f got=%.5f (|err|=%.2f uV)",
                      n, n, expect, o.voltage, std::fabs(o.voltage - expect) * 1e6);
        check(o.status == GS_OK && std::fabs(o.voltage - expect) <= tol_v,
              label);
    }

    /* ---- 64x64 满膜可解且内存远低于 32 MiB ---- */
    {
        int n = 64;
        auto g = full_grid(n);
        gs_result o = run(n, n, g, 0, n - 1, (n - 1) * n, n * n - 1);
        check(o.status == GS_OK && o.peak_bytes <= GS_MEM_LIMIT &&
                  o.peak_bytes > 0,
              "64x64 solves within 32 MiB arena");
        std::printf("       64x64 V=%.6f iters=%d peak=%.1f KiB\n",
                    o.voltage, o.iterations, o.peak_bytes / 1024.0);
    }

    /* ---- 开路：回端放在刻空隔离的孤岛上 ---- */
    {
        int n = 4;
        auto g = full_grid(n);
        g[3 * n + 3] = 0;                 /* 右下角刻空 */
        g[2 * n + 3] = 0;
        g[3 * n + 2] = 0;
        int island = 15;                  /* 原右下格 */
        g[3 * n + 3] = 1;                /* 重新导电，但四周刻空 => 孤岛 */
        gs_result o = run(n, n, g, 0, island, (n - 1) * n, (n - 1) * n + 1);
        check(o.status == GS_OPEN_CIRCUIT, "sink on isolated cell => OPEN");
    }

    /* ---- 浮空：正针位于与通流区断开的孤岛 ---- */
    {
        int n = 5;
        auto g = full_grid(n);
        /* 中间挖出一个孤岛格 (2,2)：刻掉其四邻 */
        g[1 * n + 2] = 0;
        g[3 * n + 2] = 0;
        g[2 * n + 1] = 0;
        g[2 * n + 3] = 0;
        int island = 2 * n + 2;
        gs_result o = run(n, n, g, 0, n - 1, island, n * n - 1);
        check(o.status == GS_FLOATING, "probe across regions => FLOATING");
    }

    /* ---- 同块悬空膜区 => 0 V ---- */
    {
        int n = 5;
        auto g = full_grid(n);
        g[1 * n + 2] = 0;
        g[3 * n + 2] = 0;
        g[2 * n + 1] = 0;
        g[2 * n + 3] = 0;
        int island = 2 * n + 2;
        /* 孤岛扩成两格：把 (2,3) 恢复并与孤岛相邻不行（已刻）。
           改为另造一块 2x2 悬空区在角落，用刻线隔离。 */
        auto g2 = full_grid(n);
        for (int c = 0; c < n; ++c) g2[2 * n + c] = 0;  /* 横向刻线 */
        /* 底部 2 行成为悬空膜区 */
        int p1 = 3 * n + 1, p2 = 4 * n + 3;
        gs_result o = run(n, n, g2, 0, n - 1, p1, p2);
        check(o.status == GS_FLOATING_SAME && o.voltage == 0.0,
              "both probes on same floating region => 0 V");
        (void)island;
    }

    /* ---- 铜夹短接相邻两针，压差应为 0 ---- */
    {
        int n = 8;
        auto g = full_grid(n);
        int a = (n - 1) * n;          /* 左下 */
        int b = (n - 1) * n + 1;      /* 其右邻 */
        gs_result o = run(n, n, g, 0, n - 1, a, b, {a, b});
        check(o.status == GS_OK && std::fabs(o.voltage) < 1e-12,
              "ideal clamp across probes => 0 V");
    }

    /* ---- 铜夹跨膜短接会改变读数（与无夹不同） ---- */
    {
        int n = 8;
        auto g = full_grid(n);
        int pp = (n - 1) * n, pm = (n - 1) * n + n - 1;
        gs_result base = run(n, n, g, 0, n - 1, pp, pm);
        gs_result clamped =
            run(n, n, g, 0, n - 1, pp, pm, {0, pp});  /* 进端与正针短接 */
        check(clamped.status == GS_OK &&
                  std::fabs(clamped.voltage - base.voltage) > 1e-6,
              "cross-membrane clamp changes reading");
    }

    /* ---- 铜夹把断开的两区接通，OPEN -> OK ---- */
    {
        int n = 4;
        auto g = full_grid(n);
        for (int c = 0; c < n; ++c) g[2 * n + c] = 0;  /* 刻线 */
        int src = 0, snk = 3 * n + 3;
        gs_result o0 = run(n, n, g, src, snk, 3 * n, 3 * n + 1);
        check(o0.status == GS_OPEN_CIRCUIT, "cut film without clamp => OPEN");
        gs_result o1 = run(n, n, g, src, snk, 3 * n, 3 * n + 1,
                           {n - 1, 3 * n});  /* 铜夹跨过刻线 */
        check(o1.status == GS_OK, "clamp bridges cut film => OK");
    }

    /* ---- 线性性：电流翻倍，压差翻倍 ---- */
    {
        int n = 8;
        auto g = full_grid(n);
        int pp = (n - 1) * n, pm = (n - 1) * n + n - 1;
        gs_result o1 = run(n, n, g, 0, n - 1, pp, pm, {}, 1.0);
        gs_result o2 = run(n, n, g, 0, n - 1, pp, pm, {}, 2.0);
        check(std::fabs(o2.voltage - 2.0 * o1.voltage) < 1e-10,
              "ohmic linearity V(2A)=2V(1A)");
    }

    /* ---- 入参非法 ---- */
    {
        auto g = full_grid(4);
        gs_result o = run(4, 4, g, 0, 0, 1, 2);  /* source == sink */
        check(o.status == GS_INVALID, "source==sink => INVALID");
    }

    std::printf("\n%s: %d failure(s)\n", failures ? "FAILED" : "ALL PASSED",
                failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
