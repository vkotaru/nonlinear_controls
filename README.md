# nonlinear_controls

[![CI](https://github.com/vkotaru/nonlinear_controls/actions/workflows/ci.yml/badge.svg)](https://github.com/vkotaru/nonlinear_controls/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE)

A modern C++17 library for nonlinear control systems, including Model Predictive Control (MPC), Control Lyapunov Function Quadratic Programming (CLF-QP), and geometric controllers for robotics applications.

## Features

- **Linear & Variation-Based MPC**: Condensed `MPCQPOases` (LTI & LTV), `DoubleIntMPC<Dim>`, `SO3VblMPC`, `SE3VblMPC`, and `GeometricMPC` for arbitrary [`vkotaru/geomech`](https://github.com/vkotaru/geomech) models
- **Offline `geomech` C++/Eigen Codegen**: Standalone headers under `include/models/` generated via [`tools/geomech_to_cpp.py`](tools/geomech_to_cpp.py) (`FreeRigidBodyModel`, `RigidPendulumModel`, `SphericalPendulumModel`, `QuadrotorModel`, `QuadrotorSuspendedLoadModel`) with zero Python runtime dependency
- **Geometric Controllers**: `SO3Controller`, `SE3Controller`, and `SO3Clf` CLF-QP attitude controller
- **Manifold Data Types & Integrators**: `SO3`, `TSO3`, `TSE3`, `S2`, `TS2`, Lie-group RKMK4, `log_so3`, `tangent_basis`, Padé [13/13] `matrix_exp`, and quadrotor differential flatness (`flat2state`)
- **Simulation Dynamics**: `PointMass3D` and `GeometricDynamicsModel` with logging and CSV export

## Requirements

- C++17 compiler (GCC 12+, Clang 14+)
- CMake 3.20+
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

Or using `CMakePresets.json`:

```bash
cmake --preset release
cmake --build --preset release
ctest --preset release
```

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

Or include via `add_subdirectory` / `FetchContent`:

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

  const nlc::MatrixXd Q = nlc::MatrixXd::Identity(nx, nx);
  const nlc::MatrixXd P = 10.0 * nlc::MatrixXd::Identity(nx, nx);
  const nlc::MatrixXd R = nlc::MatrixXd::Identity(nu, nu);
  mpc.set_gains(Q, P, R);

  const nlc::VectorXd state_lb = nlc::VectorXd::Constant(nx, -10.0);
  const nlc::VectorXd state_ub = nlc::VectorXd::Constant(nx, 10.0);
  const nlc::VectorXd input_lb = nlc::VectorXd::Constant(nu, -nlc::constants::kGravity);
  const nlc::VectorXd input_ub = nlc::VectorXd::Constant(nu, nlc::constants::kGravity);
  mpc.set_state_bounds(state_lb, state_ub);
  mpc.set_input_bounds(input_lb, input_ub);
  mpc.construct();

  nlc::VectorXd current_state = nlc::VectorXd::Zero(nx);
  current_state(0) = 1.0;
  const nlc::VectorXd goal_state = nlc::VectorXd::Zero(nx);

  if (const auto result = mpc.run(current_state, goal_state)) {
    const Eigen::Vector3d u_optimal = result->topRows(nu);
    // Apply u_optimal
    (void)u_optimal;
  }
}
```

### Geometric Error Example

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
  const Eigen::VectorXd x_eq =
      nlc::models::QuadrotorModel::pack_state(Eigen::Vector3d(0.0, 0.0, 1.0),
                                              Eigen::Matrix3d::Identity());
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

To regenerate built-in C++ model headers from Python (`vkotaru/geomech`), see [`tools/README.md`](tools/README.md):

```bash
python3 tools/geomech_to_cpp.py --all-builtin --format
```

## Running Tests & Linters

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

## Documentation

Generate API documentation with Doxygen:

```bash
doxygen Doxyfile
```

## Project Structure

```text
nonlinear_controls/
├── cmake/              # CMake dependency management & package config
├── include/
│   ├── common/         # Constants, discretization, logging, math utils, qpOASES Eigen wrapper
│   ├── controls/       # Geometric, CLF-QP, Linear/LTV & Geometric MPC controllers
│   ├── data_types/     # SO3, SE3, S2, manifolds, Gains, Wrench
│   ├── dynamics/       # Point-mass and GeometricDynamicsModel interfaces
│   └── models/         # Offline geomech-generated C++/Eigen dynamics & Jacobians
├── src/                # Library implementations
├── tests/              # GoogleTest unit tests
├── examples/           # Example applications
├── tools/              # Offline geomech -> C++/Eigen codegen tool
└── scripts/            # Reference MATLAB scripts
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup, style guidelines, and pull request requirements.

## License

This project is licensed under the BSD 3-Clause License — see [LICENSE](LICENSE) for details.
