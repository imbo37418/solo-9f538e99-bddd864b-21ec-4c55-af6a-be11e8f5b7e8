# 刻槽电阻膜 · 铜夹试夹台

在网页上粘贴最多 **64×64** 格的电阻膜图（`1` 导电 / `0` 刻空），指定 1 A 恒流的
进端、回端与正、负测针，再选最多 **8 个**候选夹点。系统列出：

- **无夹读数**；
- 候选夹点中**每一对单独**用理想铜夹短接后，四线台读到的测针压差。

物理模型：横竖相邻导电格的格心间电阻为 **1 Ω**，膜边绝缘；理想铜夹把两个格点
强制等势。压差定义为 `V(正测针) − V(负测针)`。

## 状态语义

| 状态 | 含义 |
| --- | --- |
| 正常 (OK) | 通流且两测针均在通电膜区，输出压差（V） |
| 开路 (OPEN_CIRCUIT) | 进端与回端不连通，电流无回路 |
| 浮空 (FLOATING) | 两测针分属不连通的膜区（至少一针悬空） |
| 悬空同区 (FLOATING_SAME) | 两测针同在一块悬空膜区，读 **0 V** |

## 参考校验值

完整方膜、左上进 / 右上回、正针左下 / 负针右下（1 A）：

| 膜图 | 期望压差 | 本求解器 |
| --- | --- | --- |
| 8×8 | 0.22662 V | 0.22662073 V（偏差 0.73 µV） |
| 32×32 | 0.22102 V | 0.22102439 V（偏差 4.39 µV） |

均在 20 µV 容差内。网页上点「校验参考值」按钮可随时复核。

## 快速启动（Docker Compose）

```bash
docker compose up --build
# 浏览器打开 http://localhost:8000
```

容器内同时提供命令行工具 `/app/cpp/grid_solver_cli`。

## 本地运行（无需任何第三方 Python 包）

```bash
make -C cpp all                 # 编译共享库、自测程序、CLI
make -C cpp test                # C++ 单元测试
python3 -I tests/cross_validate.py   # 3000 随机用例对拍稠密高斯消元
PORT=8000 python3 -I web/app/server.py
python3 -I tests/test_web_api.py     # Web API 端到端测试（服务已启动时）
```

## 项目结构

```
cpp/
  include/grid_solver.h     # C ABI 求解库头文件（供试验台直接链接）
  src/grid_solver.cpp       # 内存池 + 并查集 + CSR + Jacobi-PCG 实现
  tools/grid_solver_cli.cpp # 试验台命令行驱动（stdin 令牌 -> stdout JSON）
  tests/                    # C++ 单元测试、内存上限测试
web/app/
  server.py                 # 标准库 http.server + ctypes，零第三方依赖
  static/index.html         # 单页前端（无外部资源，可离线）
tests/
  cross_validate.py         # 独立稠密高斯消元对拍（2618 个随机用例）
  test_web_api.py           # 全状态分支的 HTTP 端到端测试
Dockerfile / docker-compose.yml
```

## C++ 求解库（试验台调用）

### 数值方法

1. 导电格为节点、相邻格间 1 Ω（单位电导），构成图拉普拉斯矩阵；
2. 理想铜夹用并查集合并节点自由度（超节点，并联边自动计入）；
3. 进端注入 `+I`、回端注入 `−I`，接地一个自由度消除零空间
   （接地支路保留在其余自由度的对角元中，等价于 Schur 补）；
4. 双精度 **Jacobi 预处理共轭梯度 (PCG)** 求解，默认相对残差容差 1e-12。

### 工作内存

所有工作数组来自库内 **32 MiB 静态内存池**（`GS_MEM_LIMIT`），
不调用 `new`/`malloc` 申请求解内存；峰值通过 `gs_result.peak_bytes` 与
`gs_peak_bytes()` 查询，超限返回 `GS_NOMEM`。64×64 满膜实测峰值约
0.7 MiB。库内有互斥锁，可多线程调用（每次求解独立使用内存池）。
可用 `-DGS_ARENA_BYTES=<字节>` 编译更小的内存池做上限测试。

### API 摘要

```c
typedef struct {
    int rows, cols;            /* 1..64 */
    const int *grid;           /* rows*cols，1 导电 / 0 刻空 */
    int source, sink;          /* 进端、回端格点下标 r*cols+c */
    int probe_plus, probe_minus;
    int num_clamps;            /* 0..8，偶数，(0,1)(2,3)... 为短接对 */
    const int *clamp_cells;
    double current;            /* A，> 0 */
    int max_iters;             /* 0 = 库默认 */
    double tol;                /* 0 = 1e-12 */
} gs_problem;

int gs_solve(const gs_problem *problem, gs_result *out);
/* out->status: GS_OK / GS_OPEN_CIRCUIT / GS_FLOATING /
   GS_FLOATING_SAME / GS_INVALID / GS_NOMEM / GS_DID_NOT_CONVERGE */
```

### 命令行协议

```bash
printf '8 8\n<64 个 0/1>\n0 7 56 63\n2 56 57\n1\n' | ./grid_solver_cli
# {"status":0,"status_name":"OK","voltage":...,"iterations":...,"peak_bytes":...}
```

令牌顺序：`R C` → `R*C 个膜格` → `source sink probe+ probe-` →
`num_clamps [夹点...]` → `current`。

## Web API

`POST /api/solve`，JSON 请求体：

```json
{
  "rows": 8, "cols": 8,
  "grid": [1, 1, 0, "...共 rows*cols 个"],
  "source": 0, "sink": 7,
  "probe_plus": 56, "probe_minus": 63,
  "candidates": [56, 57, 0, 7],
  "current": 1.0
}
```

响应含 `no_clamp` 与 `pairs`（候选夹点的全部两两组合，每对单独短接，
互不叠加），每项带 `status / status_name / voltage / iterations`。
入参错误返回 HTTP 400。
