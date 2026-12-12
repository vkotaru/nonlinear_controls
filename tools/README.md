# Offline `geomech` -> C++/Eigen Codegen Tools

This directory provides offline Python tooling to convert symbolic geometric mechanics models derived with [`vkotaru/geomech`](https://github.com/vkotaru/geomech) into standalone C++17 / Eigen headers under [`include/models/`](../include/models/) for `GeometricMPC`.

The C++ library itself (`nonlinear_controls`) has **zero Python runtime dependency** — Python and `geomech` are only required when regenerating the checked-in headers or exporting new symbolic models.

## Setup

Use a temporary Python environment outside the repository (Python >= 3.10):

```bash
python3 -m venv /tmp/geomech-venv
/tmp/geomech-venv/bin/pip install -r tools/requirements.txt
```

## Regenerating Built-in Models

```bash
/tmp/geomech-venv/bin/python tools/geomech_to_cpp.py --all-builtin --format
```

This generates:

- `include/models/free_rigid_body_model.hpp` (`SO(3)`)
- `include/models/rigid_pendulum_model.hpp` (`SO(3)` under gravity)
- `include/models/spherical_pendulum_model.hpp` (`S^2`)
- `include/models/quadrotor_model.hpp` (`R^3 x SO(3)`)
- `include/models/quadrotor_suspended_load_model.hpp` (`R^3 x SO(3) x S^2`)

## Exporting a Single System

```bash
/tmp/geomech-venv/bin/python tools/geomech_to_cpp.py \
  --system quadrotor \
  --output include/models/quadrotor_model.hpp \
  --format
```
