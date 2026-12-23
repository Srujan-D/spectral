# Spectral

Spectral plans vehicle trajectories through space and time. It represents longitudinal position *s* and lateral position *l* with piecewise Bézier curves and solves a quadratic program with OSQP. The two implementations compare cuboidal corridors with trapezoidal prisms whose boundaries can move during each time interval.

**American Control Conference 2023** · [Spatio-temporal Motion Planning for Autonomous Vehicles with Trapezoidal Prism Corridors and Bézier Curves](https://arxiv.org/abs/2209.15150) · [PDF](https://arxiv.org/pdf/2209.15150)

| [Scenario 1](results/scenario_1) | [Scenario 2](results/scenario_2) |
| --- | --- |
| ![Archived trajectory in the first space-time corridor](results/scenario_1/s1.png) | ![Archived trajectory in the second space-time corridor](results/scenario_2/s2.png) |

## Build and check the bindings

Use a C++17 compiler, Git, CMake 3.21 or newer, Eigen 3 and Python 3.9 or newer. From the repository root on macOS or Linux, run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

CMake downloads OSQP 0.5.0 and its QDLDL submodule at pinned revisions. For an offline build, add `-DFETCHCONTENT_SOURCE_DIR_OSQP=/path/to/osqp` with that checkout and submodule present.

The build produces separate `trp` and `cub` shared libraries. The tests load both libraries, check the Python parameter mapping with a mock call, and verify that the working files are separate from the archive. They do not execute the optimizer or establish numerical correctness.

## Explore the implementation

| Corridor | C++ optimizer | Python binding | Default input |
| --- | --- | --- | --- |
| Trapezoidal prism | [solve_3d.cc](src/solve_3d.cc) | [trp_wrapper.py](src/trp_wrapper.py) | [c_road_s1_2.txt](examples/c_road_s1_2.txt) |
| Cuboid | [cuboid_3d.cc](src/cuboid_3d.cc) | [cub_wrapper.py](src/cub_wrapper.py) | [c_road_s1_3.txt](examples/c_road_s1_3.txt) |

The historical bindings expose `find_traj()` and `run_btrapz(trial)`. The latter expects an Optuna-style trial. Both bindings read the shared libraries from `build/` by default. Set `SPECTRAL_BUILD_DIR` to the build directory for a custom build.

CMake seeds `build/runs/` with writable copies of the default scenarios and replay traces. Existing copies survive reconfiguration. The C++ wrappers read and write there, and the Python bindings read [weights.txt](examples/weights.txt). The two default scenarios and iteration numbers differ. Use matching inputs for comparisons and check output timestamps before treating a file as a new result.

## Repository guide

- [examples](examples) contains the original scenario inputs and weights.
- [results](results) contains the scenario plots. [The archive](results/archive) preserves saved trajectories, [weight trials](results/archive/all_weights.txt) and [CommonRoad recordings](results/archive/commonroad). Trajectory columns are `t s l ds dl dds ddl`, in SI units.
- [include/btrapz](include/btrapz) contains the solver headers.
- [legacy](legacy) preserves the original standalone drivers, ROS integration, CommonRoad experiments and plotting scripts. They have separate dependencies and are outside the CMake build. The old makefile and standalone drivers target an earlier interface.

This repository preserves the historical research implementation. The saved experiments do not include a complete mapping from every figure to its generating configuration. For the original directory layout and archived binaries, see [the pre-cleanup revision](https://github.com/Srujan-D/spectral/tree/789853ff0d6bd5e43935bfa850ac6e0036c6db5c).
