# nonlinear_controls

[![CI](https://github.com/vkotaru/nonlinear_controls/actions/workflows/ci.yml/badge.svg)](https://github.com/vkotaru/nonlinear_controls/actions/workflows/ci.yml)
[![Docs Deploy](https://github.com/vkotaru/nonlinear_controls/actions/workflows/pages.yml/badge.svg)](https://vkotaru.github.io/nonlinear_controls/)
[![API Docs](https://img.shields.io/badge/docs-GitHub%20Pages-blue.svg)](https://vkotaru.github.io/nonlinear_controls/)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)](CMakeLists.txt)
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE)

A modern C++17 library for nonlinear control systems on Euclidean spaces and Lie groups ($SO(3)$, $SE(3)$, $S^2$), featuring Model Predictive Control (MPC), Control Lyapunov Function Quadratic Programming (CLF-QP), geometric tracking controllers, and quadrotor differential flatness. Browse the online Doxygen reference at **[vkotaru.github.io/nonlinear_controls](https://vkotaru.github.io/nonlinear_controls/)**.

## Modules & Capabilities

| Area | Key Symbols | Description |
|------|-------------|-------------|
| **Manifolds & Lie-Group Utils** | `SO3`, `SE3`, `TSO3`, `TSE3`, `S2`, `TS2`, `log_so3`, `exp_so3`, `tangent_basis`, `matrix_exp` | Configuration-error & tangent-bundle types, Lie-group RKMK4 helpers, and ZOH/RK4/Euler discretization |
| **Differential Flatness** | `flat2state`, `unit_vector_derivatives`, `FlatOutput`, `FlatState` | `+Z`-up quadrotor flatness map (`yaw`, `yaw_rate`, `yaw_acceleration`) with singularity checks |
| **Geometric & CLF-QP Control** | `SO3Controller`, `SE3Controller`, `SO3Clf` | Intrinsic tracking controllers and CLF-QP attitude stabilization via qpOASES |
| **Linear & Variation MPC** | `MPCQPOases`, `DoubleIntMPC<Dim>`, `SO3VblMPC`, `SE3VblMPC` | Condensed LTI/LTV QP MPC with state & input box bounds |
| **Arbitrary-Manifold Geometric MPC** | `GeometricMPC`, `GeometricDynamicsModel` | Variation-based LTI/LTV MPC over tangent-plane error coordinates for any `geomech` model |
| **Offline `geomech` Codegen** | [`tools/geomech_to_cpp.py`](tools/geomech_to_cpp.py) | Standalone C++17/Eigen headers under [`include/models/`](include/models) with zero Python runtime dependency |
| **Simulation Dynamics** | `PointMass3D`, `GeometricDynamicsModel` | Point-mass and geometric plant propagators with trajectory logging and CSV export |

## Built-in `geomech` Models

Pre-generated C++17 headers in [`include/models/`](include/models) pair directly with `GeometricMPC` and RKMK4 simulation:

| Model Class | Manifold | State Dim | Reduced Dim | Input Dim | Header |
|-------------|----------|-----------|-------------|-----------|--------|
| `FreeRigidBodyModel` | $SO(3)$ | 12 | 6 | 3 | [`include/models/free_rigid_body_model.hpp`](include/models/free_rigid_body_model.hpp) |
| `RigidPendulumModel` | $SO(3)$ | 12 | 6 | 3 | [`include/models/rigid_pendulum_model.hpp`](include/models/rigid_pendulum_model.hpp) |
| `SphericalPendulumModel` | $S^2$ | 6 | 4 | 3 | [`include/models/spherical_pendulum_model.hpp`](include/models/spherical_pendulum_model.hpp) |
| `QuadrotorModel` | $\mathbb{R}^3 \times SO(3)$ | 18 | 12 | 4 | [`include/models/quadrotor_model.hpp`](include/models/quadrotor_model.hpp) |
| `QuadrotorSuspendedLoadModel` | $\mathbb{R}^3 \times SO(3) \times S^2$ | 24 | 16 | 4 | [`include/models/quadrotor_suspended_load_model.hpp`](include/models/quadrotor_suspended_load_model.hpp) |

To regenerate or export custom symbolic models from Python (`vkotaru/geomech`), see [`tools/README.md`](tools/README.md):

```bash
python3 tools/geomech_to_cpp.py --all-builtin --format
```

## Requirements

- C++17 compiler (GCC 12+, Clang 14+)
- CMake 3.20+ (Ninja recommended; see [`vcpkg.json`](vcpkg.json) if using vcpkg)
- Eigen3 (>= 3.3, automatically fetched via CMake `FetchContent` if not installed)
- qpOASES (>= 3.2, automatically fetched via CMake `FetchContent` if not installed)
- GoogleTest (>= 1.14, automatically fetched when `NLC_BUILD_TESTS=ON` if not installed)

## Installation

### From Source

```bash
git clone https://github.com/vkotaru/nonlinear_controls.git
cd nonlinear_controls
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
ctest --test-dir build --output-on-failure
sudo cmake --install build
```

Or using [`CMakePresets.json`](CMakePresets.json):

```bash
cmake --preset release
cmake --build --preset release
ctest --preset release
```

| Preset | Build Type | Warnings as Errors | Sanitizers |
|--------|------------|--------------------|------------|
| `debug` | `Debug` | `OFF` | `OFF` |
| `release` | `Release` | `OFF` | `OFF` |
| `sanitizers` | `Debug` | `ON` | ASan + UBSan |
| `ci` | `Release` | `ON` | `OFF` |

### CMake Options

| Option | Default | Description |
|--------|---------|-------------|
| `NLC_BUILD_TESTS` | `ON` (top-level) | Build unit tests |
| `NLC_BUILD_EXAMPLES` | `ON` (top-level) | Build example applications |
| `NLC_WARNINGS_AS_ERRORS` | `OFF` | Treat compiler warnings as errors |
| `NLC_ENABLE_SANITIZERS` | `OFF` | Enable AddressSanitizer and UndefinedBehaviorSanitizer |
| `NLC_ENABLE_COVERAGE` | `OFF` | Enable code coverage instrumentation |
| `NLC_ALLOW_FETCHCONTENT` | `ON` | Allow `FetchContent` fallback for missing dependencies |

### Using in Your Project

After installation, use `find_package`:

```cmake
find_package(nonlinear_controls REQUIRED)
target_link_libraries(your_target PRIVATE nonlinear_controls::nonlinear_controls)
```

Or embed directly via `add_subdirectory` / `FetchContent`:

```cmake
add_subdirectory(external/nonlinear_controls)
target_link_libraries(your_target PRIVATE nonlinear_controls::nonlinear_controls)
```

## Quick Start

### Linear MPC Example

```cpp
#include <nonlinear_controls.h>

namespace nlc = nonlinear_controls;

int main() {
  const int N = 10, nx = 6, nu = 3;
  nlc::MPCQPOases mpc(N, nx, nu);

  // Setup discrete dynamics: x_{k+1} = A * x_k + B * u_k
  nlc::PointMass3D dynamics(0.01);
  mpc.init_dynamics(dynamics.a(), dynamics.b());

  const Eigen::MatrixXd Q = Eigen::MatrixXd::Identity(nx, nx);
  const Eigen::MatrixXd P = 10.0 * Eigen::MatrixXd::Identity(nx, nx);
  const Eigen::MatrixXd R = Eigen::MatrixXd::Identity(nu, nu);
  mpc.set_gains(Q, P, R);

  const Eigen::VectorXd state_lb = Eigen::VectorXd::Constant(nx, -10.0);
  const Eigen::VectorXd state_ub = Eigen::VectorXd::Constant(nx, 10.0);
  const Eigen::VectorXd input_lb = Eigen::VectorXd::Constant(nu, -nlc::constants::kGravity);
  const Eigen::VectorXd input_ub = Eigen::VectorXd::Constant(nu, nlc::constants::kGravity);
  mpc.set_state_bounds(state_lb, state_ub);
  mpc.set_input_bounds(input_lb, input_ub);
  mpc.construct();

  Eigen::VectorXd current_state = Eigen::VectorXd::Zero(nx);
  current_state(0) = 1.0;
  const Eigen::VectorXd goal_state = Eigen::VectorXd::Zero(nx);

  if (const auto result = mpc.run(current_state, goal_state)) {
    const Eigen::Vector3d u_optimal = result->topRows(nu);
    // Apply u_optimal
    (void)u_optimal;
  }
}
```

### Quadrotor Differential Flatness (`flat2state`)

```cpp
#include <nonlinear_controls.h>

namespace nlc = nonlinear_controls;

int main() {
  nlc::FlatOutput flat;
  flat.position = Eigen::Vector3d(0.5, 0.0, 1.0);
  flat.acceleration = Eigen::Vector3d(0.4, 0.0, 0.0);
  flat.yaw = 0.25;
  flat.yaw_rate = 0.1;

  nlc::FlatQuadrotorParams params;
  params.mass = 2.0;

  const nlc::FlatState ref = nlc::flat2state(flat, params);
  const Eigen::VectorXd x_ref = ref.to_quadrotor_state();  // [x(3), R_row_major(9), v(3), omega(3)]
  const Eigen::Vector4d u_ref = ref.to_quadrotor_input();  // [total_thrust, M_x, M_y, M_z]
  (void)x_ref;
  (void)u_ref;
}
```

### Geometric MPC (with `geomech`-Generated Jacobians)

```cpp
#include <models/quadrotor_model.hpp>
#include <nonlinear_controls.h>

namespace nlc = nonlinear_controls;

int main() {
  nlc::models::QuadrotorModel quadrotor;
  nlc::GeometricMPCConfig config;
  config.horizon = 10;
  config.dt = 0.02;

  nlc::GeometricMPC mpc(quadrotor, config);
  const Eigen::VectorXd x_eq = nlc::models::QuadrotorModel::pack_state(
      Eigen::Vector3d(0.0, 0.0, 1.0), Eigen::Matrix3d::Identity());
  Eigen::VectorXd u_eq = Eigen::VectorXd::Zero(4);
  u_eq(0) = quadrotor.params().m * quadrotor.params().g;
  mpc.linearize_at(x_eq, u_eq);

  const Eigen::VectorXd x0 = nlc::models::QuadrotorModel::pack_state(
      Eigen::Vector3d(0.2, -0.1, 0.8), nlc::utils::rotm_z(0.1));
  if (const auto res = mpc.solve(x0)) {
    const Eigen::VectorXd next_state = quadrotor.step_rkmk4(x0, res->u0, config.dt);
    (void)next_state;
  }
}
```

### Geometric Attitude Error Example

```cpp
#include <nonlinear_controls.h>

namespace nlc = nonlinear_controls;

int main() {
  const nlc::SO3 r_current = nlc::SO3::identity();
  const nlc::SO3 r_desired(nlc::utils::rotm_z(0.5));
  const Eigen::Vector3d rotation_error = r_current.error(r_desired);
  (void)rotation_error;
}
```

## Running Built-in Examples

After building with `NLC_BUILD_EXAMPLES=ON` (default for top-level builds):

```bash
# Point-mass LTI MPC demo (optionally export trial 0 trajectory to CSV)
./build/release/example_point_mass --horizon 10 --csv /tmp/point_mass.csv

# Quadrotor LTI hover + LTV flat figure-8 tracking via GeometricMPC
./build/release/example_geometric_mpc_quadrotor --horizon 10 --steps 80
```

## Running Tests & Linters

The GoogleTest suite contains 76 tests across 11 test executables:

```bash
# Run unit tests with AddressSanitizer + UndefinedBehaviorSanitizer
cmake --preset sanitizers
cmake --build --preset sanitizers
ctest --preset sanitizers

# Check formatting across all C++ sources and headers
find include src tests examples \( -name '*.cpp' -o -name '*.hpp' -o -name '*.h' \) -print0 | \
  xargs -0 clang-format --dry-run --Werror

# Run clang-tidy static analysis
find src examples tests -name '*.cpp' -print0 | \
  xargs -0 -n1 clang-tidy -p build/sanitizers --warnings-as-errors='*'
```

## Documentation & GitHub Pages

API reference documentation is published automatically from `master` via [`.github/workflows/pages.yml`](.github/workflows/pages.yml) to **[vkotaru.github.io/nonlinear_controls](https://vkotaru.github.io/nonlinear_controls/)**.

To build the HTML documentation locally with Doxygen and Graphviz:

```bash
doxygen Doxyfile
# Output entry point: docs/html/index.html
```

## Project Structure

```text
nonlinear_controls/
├── .github/workflows/  # CI matrix & GitHub Pages deployment workflows
├── cmake/              # CMake dependency management & package config
├── doc/                # Custom Doxygen CSS theme
├── include/
│   ├── common/         # Constants, discretization, differential flatness, logging, math utils, qpOASES wrapper
│   ├── controls/       # Geometric, CLF-QP, Linear/LTV & Geometric MPC controllers
│   ├── data_types/     # SO3, SE3, S2, manifolds, Gains, Wrench
│   ├── dynamics/       # PointMass3D and GeometricDynamicsModel interfaces
│   └── models/         # Offline geomech-generated C++/Eigen dynamics & Jacobians
├── src/                # Library implementations
├── tests/              # GoogleTest unit tests (11 suites / 76 tests)
├── examples/           # Example applications
├── tools/              # Offline geomech -> C++/Eigen codegen tool
└── scripts/            # Reference MATLAB scripts
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup, style guidelines, and pull request requirements.

## License

This project is licensed under the BSD 3-Clause License — see [LICENSE](LICENSE) for details.
