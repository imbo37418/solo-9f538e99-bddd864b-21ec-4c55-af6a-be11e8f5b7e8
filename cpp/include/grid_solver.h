/*
 * grid_solver.h - 二维稳恒导电求解库（刻槽电阻膜 / 四线台试夹）
 *
 * 模型：导电格为节点，横竖相邻导电格之间为 1 Ω 电阻，膜边绝缘。
 *       理想铜夹将两个格点强制短接（并查集合并自由度）。
 *       给定恒流源进端/回端，求两测针格点间的稳态电势差。
 *
 * 工作内存上限 32 MiB（GS_MEM_LIMIT），由库内静态内存池分配，
 * 超出时返回 GS_NOMEM。线程安全（库内互斥）。
 */
#ifndef GRID_SOLVER_H
#define GRID_SOLVER_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define GS_MAX_DIM 64                  /* 每维最大格数 */
#define GS_MAX_CELLS (GS_MAX_DIM * GS_MAX_DIM)
#define GS_MAX_CLAMPS 8                /* 候选夹点最多 8 个 */
#define GS_MEM_LIMIT (32u * 1024u * 1024u)

typedef enum {
    GS_OK = 0,              /* 正常求解，voltage 有效 */
    GS_OPEN_CIRCUIT = 1,    /* 进端与回端不连通，电流无回路 */
    GS_FLOATING = 2,        /* 两测针分属不连通的膜区（至少一针悬空） */
    GS_FLOATING_SAME = 3,   /* 两测针同在一块悬空膜区，读数 0 V */
    GS_INVALID = 4,         /* 入参非法 */
    GS_NOMEM = 5,           /* 超出 32 MiB 工作内存上限 */
    GS_DID_NOT_CONVERGE = 6 /* 迭代未收敛 */
} gs_status;

typedef struct {
    int rows;               /* 行数，1..64 */
    int cols;               /* 列数，1..64 */
    const int *grid;        /* rows*cols 行主序，1 导电 / 0 刻空 */
    int source;             /* 电流进端格点下标 r*cols+c */
    int sink;               /* 电流回端格点下标 */
    int probe_plus;         /* 正测针格点下标 */
    int probe_minus;        /* 负测针格点下标 */
    int num_clamps;         /* 铜夹数量（成对），0..8，必须为偶数 */
    const int *clamp_cells; /* 长度 num_clamps，(0,1)(2,3)... 为短接对 */
    double current;         /* 恒流电流（A），须 > 0，典型 1.0 */
    int max_iters;          /* PCG 最大迭代，0 表示用库默认值 */
    double tol;             /* 相对残差容差，0 表示用库默认值 1e-12 */
} gs_problem;

typedef struct {
    int status;             /* gs_status */
    double voltage;         /* V(probe_plus)-V(probe_minus)，单位 V */
    int iterations;         /* PCG 迭代次数 */
    size_t peak_bytes;      /* 本次求解的内存池峰值占用 */
} gs_result;

/* 执行一次求解，成功返回 0，入参错误返回 GS_INVALID（见 out->status）。 */
int gs_solve(const gs_problem *problem, gs_result *out);

/* 状态码的可读名称。 */
const char *gs_status_name(int status);

/* 最近一次求解的内存池峰值字节数。 */
size_t gs_peak_bytes(void);

#ifdef __cplusplus
}
#endif

#endif /* GRID_SOLVER_H */
