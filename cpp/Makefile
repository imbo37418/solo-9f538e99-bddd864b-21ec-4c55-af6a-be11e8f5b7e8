# 二维稳恒导电求解库构建脚本
CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -fPIC
INCLUDE := -Iinclude

.PHONY: all clean test

all: libgrid_solver.so test_grid_solver grid_solver_cli

libgrid_solver.so: src/grid_solver.cpp include/grid_solver.h
	$(CXX) $(CXXFLAGS) $(INCLUDE) -shared -o $@ src/grid_solver.cpp

test_grid_solver: tests/test_grid_solver.cpp libgrid_solver.so
	$(CXX) $(CXXFLAGS) $(INCLUDE) -o $@ tests/test_grid_solver.cpp \
		-L. -lgrid_solver -Wl,-rpath,$(shell pwd)

grid_solver_cli: tools/grid_solver_cli.cpp libgrid_solver.so
	$(CXX) $(CXXFLAGS) $(INCLUDE) -o $@ tools/grid_solver_cli.cpp \
		-L. -lgrid_solver -Wl,-rpath,$(shell pwd)

test: test_grid_solver
	./test_grid_solver

clean:
	rm -f libgrid_solver.so test_grid_solver grid_solver_cli
