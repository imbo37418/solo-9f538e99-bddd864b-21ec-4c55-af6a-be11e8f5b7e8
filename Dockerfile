# 第一阶段：编译 C++ 二维稳恒导电求解库与试验台命令行工具
FROM gcc:13-bookworm AS builder
WORKDIR /build
COPY cpp/ ./cpp/
RUN make -C cpp all

# 第二阶段：仅含标准库依赖的 Python 运行时
FROM python:3.12-slim-bookworm
WORKDIR /app
COPY --from=builder /build/cpp/libgrid_solver.so /app/cpp/libgrid_solver.so
COPY --from=builder /build/cpp/grid_solver_cli /app/cpp/grid_solver_cli
COPY --from=builder /build/cpp/include/grid_solver.h /app/cpp/include/grid_solver.h
COPY web/ /app/web/
ENV GRID_SOLVER_LIB=/app/cpp/libgrid_solver.so \
    PORT=8000
EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=3s \
  CMD python3 -c "import urllib.request,json; urllib.request.urlopen('http://127.0.0.1:8000/healthz')" || exit 1
CMD ["python3", "/app/web/app/server.py"]
