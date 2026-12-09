#!/usr/bin/env python3
"""Independent cross-validation: C++ PCG library vs dense Gaussian elimination."""
import ctypes
import random
import sys

sys.path.insert(0, "/workspace/cpp")
LIB = ctypes.CDLL("/workspace/cpp/libgrid_solver.so")

LIB.gs_solve.restype = ctypes.c_int
LIB.gs_peak_bytes.restype = ctypes.c_size_t


class Problem(ctypes.Structure):
    _fields_ = [
        ("rows", ctypes.c_int), ("cols", ctypes.c_int),
        ("grid", ctypes.POINTER(ctypes.c_int)),
        ("source", ctypes.c_int), ("sink", ctypes.c_int),
        ("probe_plus", ctypes.c_int), ("probe_minus", ctypes.c_int),
        ("num_clamps", ctypes.c_int),
        ("clamp_cells", ctypes.POINTER(ctypes.c_int)),
        ("current", ctypes.c_double),
        ("max_iters", ctypes.c_int), ("tol", ctypes.c_double),
    ]


class Result(ctypes.Structure):
    _fields_ = [
        ("status", ctypes.c_int), ("voltage", ctypes.c_double),
        ("iterations", ctypes.c_int), ("peak_bytes", ctypes.c_size_t),
    ]


def cpp_solve(R, C, grid, src, snk, pp, pm, clamps, cur=1.0):
    g = (ctypes.c_int * len(grid))(*grid)
    cl = (ctypes.c_int * len(clamps))(*clamps) if clamps else None
    p = Problem(R, C, g, src, snk, pp, pm, len(clamps), cl, cur, 0, 0.0)
    o = Result()
    rc = LIB.gs_solve(ctypes.byref(p), ctypes.byref(o))
    assert rc == o.status or rc == 0
    return o.status, o.voltage


# ---------- 独立 Python 参考实现 ----------
def reference(R, C, grid, src, snk, pp, pm, clamps, cur=1.0):
    N = R * C

    def make_dsu():
        return list(range(N))

    def find(parent, x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(parent, a, b):
        a, b = find(parent, a), find(parent, b)
        if a != b:
            parent[b] = a

    grid_parent = make_dsu()
    for u in range(N):
        if not grid[u]:
            continue
        r, c = divmod(u, C)
        if c + 1 < C and grid[u + 1]:
            union(grid_parent, u, u + 1)
        if r + 1 < R and grid[u + C]:
            union(grid_parent, u, u + C)

    both_parent = grid_parent[:]  # 网格连通 + 铜夹的并查集（区域判定）
    clamp_parent = make_dsu()      # 仅铜夹边（超节点编号）
    for k in range(0, len(clamps), 2):
        union(both_parent, clamps[k], clamps[k + 1])
        union(clamp_parent, clamps[k], clamps[k + 1])

    if find(both_parent, src) != find(both_parent, snk):
        return 1, 0.0  # OPEN
    if find(both_parent, pp) != find(both_parent, pm):
        return 2, 0.0  # FLOATING
    if find(both_parent, pp) != find(both_parent, src):
        return 3, 0.0  # FLOATING_SAME

    # 通电区超节点：键为仅铜夹 DSU 的根
    region = find(both_parent, src)
    roots = {}
    for u in range(N):
        if grid[u] and find(both_parent, u) == region:
            roots.setdefault(find(clamp_parent, u), len(roots))
    m = len(roots)
    if m == 1:
        return 0, 0.0
    L = [[0.0] * m for _ in range(m)]
    for u in range(N):
        if not grid[u]:
            continue
        r, c = divmod(u, C)
        nbrs = []
        if c + 1 < C and grid[u + 1]:
            nbrs.append(u + 1)
        if r + 1 < R and grid[u + C]:
            nbrs.append(u + C)
        for v in nbrs:
            i, j = roots.get(find(clamp_parent, u)), roots.get(find(clamp_parent, v))
            if i is None or j is None or i == j:
                continue
            L[i][i] += 1.0; L[j][j] += 1.0
            L[i][j] -= 1.0; L[j][i] -= 1.0
    b = [0.0] * m
    b[roots[find(clamp_parent, src)]] += cur
    b[roots[find(clamp_parent, snk)]] -= cur
    # 接地 0 号自由度
    A = [row[1:] for row in L[1:]]
    rhs = b[1:]
    n = m - 1
    # 高斯消元（部分主元）
    M = [A[i][:] + [rhs[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        piv = M[k][k]
        for i in range(k + 1, n):
            f = M[i][k] / piv
            for j in range(k, n + 1):
                M[i][j] -= f * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    pot = [0.0] + x

    def v(cell):
        return pot[roots[find(clamp_parent, cell)]]

    return 0, v(pp) - v(pm)


def random_case(rng):
    R = rng.randint(1, 7)
    C = rng.randint(1, 7)
    p = rng.uniform(0.2, 0.9)
    grid = [1 if rng.random() < p else 0 for _ in range(R * C)]
    cells = [i for i, x in enumerate(grid) if x]
    if len(cells) < 2:
        return None
    src, snk = rng.sample(cells, 2)
    probes = rng.sample(cells, 2)
    pp, pm = probes
    nc = rng.randrange(0, 5) * 2
    clamps = []
    for _ in range(nc // 2):
        a, b = rng.sample(cells, 2)
        clamps += [a, b]
    cur = rng.choice([0.5, 1.0, 3.0])
    return R, C, grid, src, snk, pp, pm, clamps, cur


def main():
    rng = random.Random(20261209)
    n_ok = 0
    for t in range(3000):
        case = random_case(rng)
        if case is None:
            continue
        R, C, grid, src, snk, pp, pm, clamps, cur = case
        s_cpp, v_cpp = cpp_solve(R, C, grid, src, snk, pp, pm, clamps, cur)
        s_ref, v_ref = reference(R, C, grid, src, snk, pp, pm, clamps, cur)
        if s_cpp != s_ref:
            print(f"STATUS MISMATCH t={t}: cpp={s_cpp} ref={s_ref}")
            print(case)
            sys.exit(1)
        if s_cpp == 0 and abs(v_cpp - v_ref) > 1e-9:
            print(f"VOLTAGE MISMATCH t={t}: cpp={v_cpp:.10g} ref={v_ref:.10g}")
            print(case)
            sys.exit(1)
        n_ok += 1

    # 固定边界用例
    edge = [
        (1, 1, [1], 0, 0, 0, 0, [], 1.0),       # 单格：src==sink => INVALID(4)
        (1, 4, [1, 1, 1, 1], 0, 3, 1, 2, [], 1.0),
        (4, 1, [1, 1, 1, 1], 0, 3, 1, 2, [0, 3], 1.0),
        (2, 2, [1, 1, 1, 1], 0, 3, 1, 2, [0, 3], 1.0),
    ]
    for R, C, grid, src, snk, pp, pm, clamps, cur in edge:
        s_cpp, v_cpp = cpp_solve(R, C, grid, src, snk, pp, pm, clamps, cur)
        if R * C == 1:
            assert s_cpp == 4, f"1x1 expected INVALID got {s_cpp}"
            continue
        s_ref, v_ref = reference(R, C, grid, src, snk, pp, pm, clamps, cur)
        assert s_cpp == s_ref and abs(v_cpp - v_ref) <= 1e-10, (s_cpp, s_ref)
        n_ok += 1

    print(f"CROSS-VALIDATION PASSED: {n_ok} cases")
    print(f"peak arena usage reported: {LIB.gs_peak_bytes()} bytes")


if __name__ == "__main__":
    main()
