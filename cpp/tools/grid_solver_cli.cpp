/*
 * grid_solver_cli.cpp - 试验台命令行驱动
 *
 * 标准输入令牌流（空白分隔，换行随意）：
 *   R C
 *   R*C 个 0/1（行主序）
 *   source sink probe_plus probe_minus
 *   num_clamps [clamp_cells...]
 *   current
 *
 * 标准输出单行 JSON：
 *   {"status":0,"status_name":"OK","voltage":0.22662,
 *    "iterations":24,"peak_bytes":12345}
 *
 * 退出码：求解被接受（含开路/浮空等物理状态）为 0；入参或内存错误为 1。
 */
#include "grid_solver.h"

#include <cstdio>
#include <vector>

int main() {
    int R, C;
    if (std::scanf("%d %d", &R, &C) != 2) {
        std::fprintf(stderr, "无法读取 R C\n");
        return 1;
    }
    if (R < 1 || R > GS_MAX_DIM || C < 1 || C > GS_MAX_DIM) {
        std::fprintf(stderr, "维度超出 1..%d\n", GS_MAX_DIM);
        return 1;
    }
    std::vector<int> grid(R * C);
    for (int i = 0; i < R * C; ++i) {
        if (std::scanf("%d", &grid[i]) != 1) {
            std::fprintf(stderr, "膜图数据不足\n");
            return 1;
        }
    }
    int source, sink, pp, pm;
    if (std::scanf("%d %d %d %d", &source, &sink, &pp, &pm) != 4) {
        std::fprintf(stderr, "无法读取四个测点\n");
        return 1;
    }
    int num_clamps;
    if (std::scanf("%d", &num_clamps) != 1) {
        std::fprintf(stderr, "无法读取夹点数量\n");
        return 1;
    }
    std::vector<int> clamps(num_clamps);
    for (int i = 0; i < num_clamps; ++i) {
        if (std::scanf("%d", &clamps[i]) != 1) {
            std::fprintf(stderr, "夹点数据不足\n");
            return 1;
        }
    }
    double current;
    if (std::scanf("%lf", &current) != 1) {
        std::fprintf(stderr, "无法读取电流\n");
        return 1;
    }

    gs_problem P{};
    P.rows = R;
    P.cols = C;
    P.grid = grid.data();
    P.source = source;
    P.sink = sink;
    P.probe_plus = pp;
    P.probe_minus = pm;
    P.num_clamps = num_clamps;
    P.clamp_cells = clamps.empty() ? nullptr : clamps.data();
    P.current = current;

    gs_result out{};
    gs_solve(&P, &out);
    std::printf(
        "{\"status\":%d,\"status_name\":\"%s\",\"voltage\":%.10g,"
        "\"iterations\":%d,\"peak_bytes\":%zu}\n",
        out.status, gs_status_name(out.status), out.voltage, out.iterations,
        out.peak_bytes);
    return (out.status == GS_INVALID || out.status == GS_NOMEM ||
            out.status == GS_DID_NOT_CONVERGE)
               ? 1
               : 0;
}
