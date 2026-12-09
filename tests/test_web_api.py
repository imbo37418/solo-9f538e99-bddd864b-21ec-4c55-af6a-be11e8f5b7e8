#!/usr/bin/env python3
"""Web API 端到端测试（标准库 urllib，不依赖第三方包）。"""
import json
import urllib.request

BASE = "http://127.0.0.1:8000"
failures = []


def post(payload):
    req = urllib.request.Request(
        BASE + "/api/solve", data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"}, method="POST")
    try:
        with urllib.request.urlopen(req) as resp:
            return resp.status, json.loads(resp.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def check(cond, name):
    print(f"[{'PASS' if cond else 'FAIL'}] {name}")
    if not cond:
        failures.append(name)


# 1) 8x8 参考值 + 夹点对
n = 8
code, d = post({
    "rows": n, "cols": n, "grid": [1] * n * n,
    "source": 0, "sink": n - 1,
    "probe_plus": (n - 1) * n, "probe_minus": n * n - 1,
    "candidates": [(n - 1) * n, n * n - 1, 0, n - 1],
    "current": 1.0,
})
check(code == 200, "8x8 full film accepted")
nc = d["no_clamp"]
check(nc["status"] == 0 and abs(nc["voltage"] - 0.22662) <= 20e-6,
      f"8x8 no-clamp ref {nc['voltage']:.5f} V")
check(len(d["pairs"]) == 6, "4 candidates => 6 pairs")
# 夹住正、负两测针 => 压差 0
pair01 = next(p for p in d["pairs"]
              if {p["a"], p["b"]} == {(n - 1) * n, n * n - 1})
check(pair01["status"] == 0 and abs(pair01["voltage"]) < 1e-12,
      "clamp across both probes => 0 V")

# 2) 32x32 参考值
n = 32
code, d = post({
    "rows": n, "cols": n, "grid": [1] * n * n,
    "source": 0, "sink": n - 1,
    "probe_plus": (n - 1) * n, "probe_minus": n * n - 1,
    "candidates": [], "current": 1.0,
})
check(code == 200 and abs(d["no_clamp"]["voltage"] - 0.22102) <= 20e-6,
      f"32x32 no-clamp ref {d['no_clamp']['voltage']:.5f} V")

# 3) 开路
n = 4
g = [1] * n * n
for c in range(n):
    g[2 * n + c] = 0
code, d = post({
    "rows": n, "cols": n, "grid": g, "source": 0, "sink": 3 * n + 3,
    "probe_plus": 3 * n, "probe_minus": 3 * n + 1,
    "candidates": [], "current": 1.0,
})
check(code == 200 and d["no_clamp"]["status"] == 1, "open circuit flagged")

# 铜夹跨过刻线 => 恢复通路
code, d = post({
    "rows": n, "cols": n, "grid": g, "source": 0, "sink": 3 * n + 3,
    "probe_plus": 3 * n, "probe_minus": 3 * n + 1,
    "candidates": [n - 1, 3 * n], "current": 1.0,
})
check(code == 200 and d["pairs"][0]["status"] == 0,
      "clamp bridging cut => solved")

# 4) 浮空（两针分属不同膜区）
n = 5
g = [1] * n * n
for c in range(n):
    g[2 * n + c] = 0
code, d = post({
    "rows": n, "cols": n, "grid": g, "source": 0, "sink": n - 1,
    "probe_plus": 1, "probe_minus": 4 * n,
    "candidates": [], "current": 1.0,
})
check(code == 200 and d["no_clamp"]["status"] == 2, "floating probes flagged")

# 5) 同块悬空膜区 => 0
code, d = post({
    "rows": n, "cols": n, "grid": g, "source": 0, "sink": n - 1,
    "probe_plus": 3 * n + 1, "probe_minus": 4 * n + 3,
    "candidates": [], "current": 1.0,
})
check(code == 200 and d["no_clamp"]["status"] == 3
      and d["no_clamp"]["voltage"] == 0.0, "same floating region => 0 V")

# 6) 参数校验
code, d = post({"rows": 65, "cols": 1, "grid": [1],
                "source": 0, "sink": 0, "probe_plus": 0, "probe_minus": 0})
check(code == 400, "65 rows rejected")
code, d = post({"rows": 2, "cols": 2, "grid": [1, 1, 1, 1],
                "source": 0, "sink": 0, "probe_plus": 1, "probe_minus": 2})
check(code == 400 and "进端" in d["error"], "source==sink rejected")
code, d = post({"rows": 2, "cols": 2, "grid": [0, 1, 1, 1],
                "source": 0, "sink": 1, "probe_plus": 2, "probe_minus": 3})
check(code == 400 and "刻空" in d["error"], "pin on empty cell rejected")
code, d = post({"rows": 2, "cols": 2, "grid": [1] * 4, "source": 0, "sink": 1,
                "probe_plus": 2, "probe_minus": 3, "candidates": list(range(9))})
check(code == 400, ">8 candidates rejected")

# 7) 64x64 全量请求
n = 64
code, d = post({
    "rows": n, "cols": n, "grid": [1] * n * n,
    "source": 0, "sink": n - 1,
    "probe_plus": (n - 1) * n, "probe_minus": n * n - 1,
    "candidates": [1, 2, 3, 4, 5, 6, 7, 8], "current": 1.0,
})
check(code == 200 and len(d["pairs"]) == 28 and d["peak_bytes"] <= 32 * 1024 * 1024,
      f"64x64 28 pairs ok, peak={d['peak_bytes']} B")

print()
print("ALL E2E PASSED" if not failures else f"{len(failures)} FAILURE(S): {failures}")
raise SystemExit(1 if failures else 0)
