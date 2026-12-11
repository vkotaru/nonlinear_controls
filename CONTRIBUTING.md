# Contributing to nonlinear_controls

Thank you for your interest in contributing! This document provides guidelines for developing and submitting changes.

## Development Setup

1. Clone the repository:
   ```bash
   git clone https://github.com/vkotaru/nonlinear_controls.git
   cd nonlinear_controls
   ```

2. Install system prerequisites (Ubuntu/Debian):
   ```bash
   sudo apt-get install libeigen3-dev cmake ninja-build clang-format clang-tidy
   ```
   Missing dependencies (`qpOASES`, `googletest`, or `Eigen3`) are fetched automatically by CMake `FetchContent` unless `-DNLC_ALLOW_FETCHCONTENT=OFF` is set.

3. Build and run unit tests with sanitizers and strict warnings:
   ```bash
   cmake --preset sanitizers
   cmake --build --preset sanitizers
   ctest --preset sanitizers
   ```

## Code Style

This project follows the Google C++ Style Guide as enforced by `.clang-format` and `.clang-tidy`:

- **Classes, structs, enums**: `CamelCase`
- **Functions, methods, namespaces, local variables**: `snake_case`
- **Private and protected member variables**: `snake_case_` (trailing underscore)
- **Global / static / enum constants**: `kCamelCase`
- **Include guards**: `NONLINEAR_CONTROLS_<DIR>_<FILE>_<EXT>_`
- **Headers**: Use `<Eigen/...>` (not `<eigen3/Eigen/...>`), avoid `using namespace` in headers, and document public APIs with Doxygen comments.

### Formatting and Static Analysis Checks

Before committing or pushing:

```bash
# Format all headers, library sources, tests, and examples
find include src tests examples \( -name '*.cpp' -o -name '*.hpp' -o -name '*.h' \) -print0 | \
  xargs -0 clang-format -i

# Verify formatting (enforced in CI)
find include src tests examples \( -name '*.cpp' -o -name '*.hpp' -o -name '*.h' \) -print0 | \
  xargs -0 clang-format --dry-run --Werror

# Run clang-tidy (enforced in CI)
find src examples tests -name '*.cpp' -print0 | \
  xargs -0 -n1 clang-tidy -p build/sanitizers --warnings-as-errors='*'
```

## Testing

- Add or update GoogleTest unit tests in `tests/` and register new test executables in `tests/CMakeLists.txt`.
- Verify both Release (`-DNLC_WARNINGS_AS_ERRORS=ON`) and Debug+Sanitizer builds pass before opening a pull request.

## Pull Request Process

1. Create a feature branch from `master`:
   ```bash
   git checkout -b feature/your-feature-name
   ```
2. Ensure formatting, `clang-tidy`, unit tests, and Doxygen checks pass cleanly.
3. Push your branch and open a Pull Request against `master`. All CI checks (`CI Gate`) must pass before merging.
