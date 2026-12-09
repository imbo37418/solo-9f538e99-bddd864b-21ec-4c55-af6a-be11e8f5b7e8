/*
 * test_nomem.cpp - 验证工作内存上限强制生效。
 * 须以 -DGS_ARENA_BYTES=<小值> 编译库，使 64x64 求解触发 GS_NOMEM。
 */
#include "grid_solver.h"

#include <cstdio>
#include <cstdlib>
#include <vector>

int main() {
    const int n = 64;
    std::vector<int> grid(n * n, 1);
    gs_problem P{};
    P.rows = n;
    P.cols = n;
    P.grid = grid.data();
    P.source = 0;
    P.sink = n - 1;
    P.probe_plus = (n - 1) * n;
    P.probe_minus = n * n - 1;
    P.current = 1.0;
    gs_result out{};
    int rc = gs_solve(&P, &out);
    std::printf("rc=%d status=%d peak=%zu (arena limit %u)\n", rc, out.status,
                out.peak_bytes, GS_MEM_LIMIT);
    if (out.status == GS_NOMEM) {
        std::puts("PASS: arena limit enforced (GS_NOMEM)");
        return EXIT_SUCCESS;
    }
    std::puts("FAIL: expected GS_NOMEM");
    return EXIT_FAILURE;
}
