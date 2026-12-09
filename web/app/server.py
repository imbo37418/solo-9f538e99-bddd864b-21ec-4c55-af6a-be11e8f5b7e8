#!/usr/bin/env python3
"""
试夹页后端：零第三方依赖（http.server + ctypes 调用 libgrid_solver.so）。

路由：
  GET  /                 静态页面
  GET  /healthz          健康检查
  POST /api/solve        提交膜图与测点，返回无夹读数及每对候选夹点单独短接的结果
"""
import ctypes
import json
import os
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

MAX_DIM = 64
MAX_CLAMP_POINTS = 8


class Problem(ctypes.Structure):
    _fields_ = [
        ("rows", ctypes.c_int),
        ("cols", ctypes.c_int),
        ("grid", ctypes.POINTER(ctypes.c_int)),
        ("source", ctypes.c_int),
        ("sink", ctypes.c_int),
        ("probe_plus", ctypes.c_int),
        ("probe_minus", ctypes.c_int),
        ("num_clamps", ctypes.c_int),
        ("clamp_cells", ctypes.POINTER(ctypes.c_int)),
        ("current", ctypes.c_double),
        ("max_iters", ctypes.c_int),
        ("tol", ctypes.c_double),
    ]


class Result(ctypes.Structure):
    _fields_ = [
        ("status", ctypes.c_int),
        ("voltage", ctypes.c_double),
        ("iterations", ctypes.c_int),
        ("peak_bytes", ctypes.c_size_t),
    ]


def load_library():
    candidates = [
        os.environ.get("GRID_SOLVER_LIB"),
        os.path.join(os.path.dirname(__file__), "..", "..", "cpp",
                     "libgrid_solver.so"),
        "/app/cpp/libgrid_solver.so",
        os.path.join(os.path.dirname(__file__), "libgrid_solver.so"),
    ]
    last_err = None
    for path in candidates:
        if not path:
            continue
        try:
            lib = ctypes.CDLL(os.path.abspath(path))
            lib.gs_solve.restype = ctypes.c_int
            lib.gs_peak_bytes.restype = ctypes.c_size_t
            lib.gs_status_name.restype = ctypes.c_char_p
            return lib
        except OSError as exc:
            last_err = exc
    raise RuntimeError(f"无法加载 libgrid_solver.so: {last_err}")


LIB = load_library()


def call_solver(grid, rows, cols, source, sink, probe_plus, probe_minus,
                clamps, current):
    arr = (ctypes.c_int * len(grid))(*grid)
    if clamps:
        clamp_arr = (ctypes.c_int * len(clamps))(*clamps)
    else:
        clamp_arr = None
    problem = Problem(rows, cols, arr, source, sink, probe_plus, probe_minus,
                      len(clamps), clamp_arr, current, 0, 0.0)
    out = Result()
    rc = LIB.gs_solve(ctypes.byref(problem), ctypes.byref(out))
    if rc not in (0, 1, 2, 3) and out.status not in (0, 1, 2, 3):
        # GS_INVALID / GS_NOMEM / GS_DID_NOT_CONVERGE
        name = LIB.gs_status_name(out.status).decode()
        raise RuntimeError(f"求解器错误: {name}")
    return {
        "status": out.status,
        "status_name": LIB.gs_status_name(out.status).decode(),
        "voltage": out.voltage,
        "iterations": out.iterations,
        "peak_bytes": out.peak_bytes,
    }


def validate(payload):
    if not isinstance(payload, dict):
        raise ValueError("请求体必须是 JSON 对象")
    rows = payload.get("rows")
    cols = payload.get("cols")
    grid = payload.get("grid")
    if not isinstance(rows, int) or not isinstance(cols, int):
        raise ValueError("rows/cols 必须为整数")
    if not (1 <= rows <= MAX_DIM and 1 <= cols <= MAX_DIM):
        raise ValueError(f"膜图每维格数须在 1..{MAX_DIM} 之间")
    if not isinstance(grid, list) or len(grid) != rows * cols:
        raise ValueError("grid 长度必须等于 rows*cols")
    if any(x not in (0, 1) for x in grid):
        raise ValueError("grid 只允许 0（刻空）或 1（导电）")

    def cell(name):
        v = payload.get(name)
        if not isinstance(v, int) or not (0 <= v < rows * cols):
            raise ValueError(f"{name} 格点下标越界")
        if grid[v] != 1:
            r, c = divmod(v, cols)
            raise ValueError(f"{name} 指向刻空格 ({r + 1},{c + 1})，须为导电格")
        return v

    source = cell("source")
    sink = cell("sink")
    probe_plus = cell("probe_plus")
    probe_minus = cell("probe_minus")
    if source == sink:
        raise ValueError("进端与回端不能是同一格")

    candidates = payload.get("candidates", [])
    if not isinstance(candidates, list) or len(candidates) > MAX_CLAMP_POINTS:
        raise ValueError(f"候选夹点最多 {MAX_CLAMP_POINTS} 个")
    if len(set(candidates)) != len(candidates):
        raise ValueError("候选夹点存在重复格点")
    for v in candidates:
        if not isinstance(v, int) or not (0 <= v < rows * cols):
            raise ValueError("候选夹点下标越界")
        if grid[v] != 1:
            r, c = divmod(v, cols)
            raise ValueError(f"候选夹点 ({r + 1},{c + 1}) 是刻空格")

    current = payload.get("current", 1.0)
    if not isinstance(current, (int, float)) or current <= 0:
        raise ValueError("电流必须为正数 (A)")
    return (rows, cols, grid, source, sink, probe_plus, probe_minus,
            candidates, float(current))


def handle_solve(payload):
    (rows, cols, grid, source, sink, probe_plus, probe_minus,
     candidates, current) = validate(payload)

    no_clamp = call_solver(grid, rows, cols, source, sink, probe_plus,
                           probe_minus, [], current)
    pair_results = []
    for i in range(len(candidates)):
        for j in range(i + 1, len(candidates)):
            a, b = candidates[i], candidates[j]
            res = call_solver(grid, rows, cols, source, sink, probe_plus,
                              probe_minus, [a, b], current)
            pair_results.append({
                "a": a,
                "b": b,
                "a_coord": [divmod(a, cols)[0] + 1, divmod(a, cols)[1] + 1],
                "b_coord": [divmod(b, cols)[0] + 1, divmod(b, cols)[1] + 1],
                **res,
            })
    return {
        "rows": rows,
        "cols": cols,
        "no_clamp": no_clamp,
        "pairs": pair_results,
        "peak_bytes": LIB.gs_peak_bytes(),
    }


STATIC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "static")


class Handler(BaseHTTPRequestHandler):
    server_version = "GridClamp/1.0"

    def _send_json(self, code, obj):
        body = json.dumps(obj, ensure_ascii=False).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path in ("/healthz", "/health"):
            self._send_json(200, {"ok": True})
            return
        path = "/" if self.path == "" else self.path
        if path in ("/", "/index.html"):
            try:
                with open(os.path.join(STATIC_DIR, "index.html"), "rb") as f:
                    body = f.read()
            except OSError:
                self._send_json(500, {"error": "页面缺失"})
                return
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        self._send_json(404, {"error": "not found"})

    def do_POST(self):
        if self.path != "/api/solve":
            self._send_json(404, {"error": "not found"})
            return
        try:
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length)
            payload = json.loads(raw.decode("utf-8"))
            result = handle_solve(payload)
            self._send_json(200, result)
        except ValueError as exc:
            self._send_json(400, {"error": str(exc)})
        except (json.JSONDecodeError, UnicodeDecodeError):
            self._send_json(400, {"error": "请求不是合法 JSON"})
        except Exception as exc:  # noqa: BLE001 - 统一兜底为 500
            self._send_json(500, {"error": str(exc)})

    def log_message(self, fmt, *args):
        sys.stderr.write("[web] " + fmt % args + "\n")


def main():
    port = int(os.environ.get("PORT", "8000"))
    server = ThreadingHTTPServer(("0.0.0.0", port), Handler)
    print(f"试夹页监听 http://0.0.0.0:{port}", flush=True)
    server.serve_forever()


if __name__ == "__main__":
    main()
