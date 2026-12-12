#!/usr/bin/env python3
"""Offline C++/Eigen code generator converting `geomech` symbolic models into
standalone C++17 `GeometricDynamicsModel` headers for `nonlinear_controls`.

Usage examples:
  python tools/geomech_to_cpp.py --all-builtin --format
  python tools/geomech_to_cpp.py --system quadrotor --output include/models/quadrotor_model.hpp
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Iterable, Sequence

import numpy as np

from geomech.codegen.layout import Slot, StateLayout, base_symbol, collect_params, is_literal_leaf
from geomech.codegen.module import _linearization_data
from geomech.core.base.expressions import S1, S2, SO3, TANGENT_LEAVES, Matrix, Scalar, Vector
from geomech.core.base.types import ExprType
from geomech.core.operations.addition import Add, MAdd, VAdd
from geomech.core.operations.calculus import TimeDerivative, TimeIntegral, Variation
from geomech.core.operations.geometry import Cross, Dot, Hat, Transpose, Vee, is_row_vector
from geomech.core.operations.multiplication import MMMul, Mul, MVMul, SMMul, SVMul, VVMul
from geomech.dynamics.standard_form import StandardFormEquation, to_standard_form
from geomech.dynamics.vbl import LinearizedSystem, linearize
from geomech.numeric import check_eom
import geomech.systems as geomech_systems

BUILTIN_SYSTEMS = (
    "free_rigid_body",
    "rigid_pendulum",
    "spherical_pendulum",
    "quadrotor",
    "quadrotor_suspended_load",
)

MAX_INLINE = 72
MAX_OPERAND = 35
ADD, MUL, ATOM = 1, 2, 3

CPP_KEYWORDS = frozenset({
    "alignas", "alignof", "and", "and_eq", "asm", "auto", "bitand", "bitor",
    "bool", "break", "case", "catch", "char", "char16_t", "char32_t", "class",
    "compl", "const", "constexpr", "const_cast", "continue", "decltype",
    "default", "delete", "do", "double", "dynamic_cast", "else", "enum",
    "explicit", "export", "extern", "false", "float", "for", "friend", "goto",
    "if", "inline", "int", "long", "mutable", "namespace", "new", "noexcept",
    "not", "not_eq", "nullptr", "operator", "or", "or_eq", "private",
    "protected", "public", "register", "reinterpret_cast", "return", "short",
    "signed", "sizeof", "static", "static_assert", "static_cast", "struct",
    "switch", "template", "this", "thread_local", "throw", "true", "try",
    "typedef", "typeid", "typename", "union", "unsigned", "using", "virtual",
    "void", "volatile", "wchar_t", "while", "xor", "xor_eq",
})

RESERVED_LOCALS = CPP_KEYWORDS | frozenset({
    "state", "accel", "u", "out", "params", "m_lin", "a_lin", "b_lin", "res",
    "result", "basis", "t",
})

MANIFOLD_ENUM = {
    "R": "ManifoldType::kR",
    "R3": "ManifoldType::kR3",
    "S1": "ManifoldType::kS1",
    "S2": "ManifoldType::kS2",
    "SO3": "ManifoldType::kSO3",
}


def cpp_lower_ident(raw: str, suffix_on_reserved: str = "_val") -> str:
    """Convert any geomech symbol key into a valid lower_case C++ identifier."""
    name = raw.replace("\\", "")
    name = re.sub(r"[^0-9A-Za-z_]+", "_", name)
    name = re.sub(r"_+", "_", name).strip("_").lower()
    if not name or name[0].isdigit():
        name = "v_" + name
    if re.fullmatch(r"t\d+", name):
        name = "var_" + name
    if name in RESERVED_LOCALS:
        name = f"{name}{suffix_on_reserved}"
    return name


def to_pascal_case(name: str) -> str:
    return "".join(part.capitalize() for part in re.split(r"[^0-9A-Za-z]+", name) if part)


def cpp_type_for_expr_type(expr_type: ExprType) -> str:
    if expr_type == ExprType.SCALAR:
        return "double"
    if expr_type == ExprType.VECTOR:
        return "Eigen::Vector3d"
    if expr_type == ExprType.MATRIX:
        return "Eigen::Matrix3d"
    raise TypeError(f"Unsupported ExprType: {expr_type}")


def format_double(value: float) -> str:
    val = float(value)
    if math.isnan(val):
        return "std::numeric_limits<double>::quiet_NaN()"
    if math.isinf(val):
        sign = "-" if val < 0 else ""
        return f"{sign}std::numeric_limits<double>::infinity()"
    if val == 0.0:
        return "0.0"
    text = f"{val:.16g}"
    if "." not in text and "e" not in text and "E" not in text:
        text += ".0"
    if text.startswith("-"):
        return f"({text})"
    return text


def _children(node):
    if isinstance(node, (Add, VAdd, MAdd)):
        return tuple(node.nodes)
    if isinstance(node, (Mul, SVMul, SMMul, MVMul, MMMul, VVMul, Dot, Cross)):
        return (node.left, node.right)
    if isinstance(node, (Hat, Vee, Transpose)):
        return (node.expr,)
    return ()


@dataclass(frozen=True)
class CppCode:
    text: str
    expr_type: ExprType
    atomic: bool = False
    prec: int = ADD

    def __post_init__(self):
        if self.atomic:
            object.__setattr__(self, "prec", ATOM)

    def wrap(self, minimum: int) -> str:
        return self.text if self.prec >= minimum else f"({self.text})"

    def operand(self) -> str:
        return self.wrap(ATOM)


class CppEigenEmitter:
    """Walk geomech expression DAGs with structural CSE and emit C++17 Eigen code."""

    def __init__(
        self,
        layout: StateLayout,
        slot_cpp_names: dict[str, str],
        param_fields: dict[str, str],
        allowed_kinds: frozenset[str],
        what: str,
    ):
        self.layout = layout
        self.slot_cpp_names = slot_cpp_names
        self.param_fields = param_fields
        self.allowed_kinds = allowed_kinds
        self.what = what
        self.lines: list[str] = []
        self.used_slots: dict[str, Slot] = {}
        self.uses_nan_or_inf = False
        self._counts: Counter[int] = Counter()
        self._keys: dict[int, tuple[int, object]] = {}
        self._intern: dict[tuple, int] = {}
        self._cache: dict[int, CppCode] = {}
        self._n_temps = 0

    def prepare(self, exprs: Iterable[object]) -> None:
        for expr in exprs:
            self._count(expr)

    def emit(self, node) -> CppCode:
        key = self._key(node)
        if key in self._cache:
            return self._cache[key]
        code = self._dispatch(node)
        if _children(node) and (self._counts[key] > 1 or len(code.text) > MAX_INLINE):
            code = self.assign(code)
        self._cache[key] = code
        return code

    def assign(self, code: CppCode) -> CppCode:
        if code.atomic and re.fullmatch(r"[a-z_][a-z0-9_]*", code.text):
            return code
        name = f"t{self._n_temps}"
        self._n_temps += 1
        cpp_t = cpp_type_for_expr_type(code.expr_type)
        self.lines.append(f"const {cpp_t} {name} = {code.text};")
        return CppCode(name, code.expr_type, atomic=True)

    def preamble(self) -> list[str]:
        order = {s.key: i for i, s in enumerate(self.layout.configuration + self.layout.velocity + self.layout.acceleration + self.layout.input_slots + self.layout.param_slots)}
        used_non_param = [
            s for s in self.used_slots.values() if s.array != "p"
        ]
        used_non_param.sort(key=lambda s: order[s.key])

        lines: list[str] = []
        array_var = {"state": "state", "a": "accel", "u": "u"}
        for slot in used_non_param:
            cname = self.slot_cpp_names[slot.key]
            arr = array_var[slot.array]
            if slot.shape == ():
                lines.append(f"const double {cname} = {arr}({slot.start});")
            elif slot.shape == (3,):
                lines.append(
                    f"const Eigen::Vector3d {cname} = {arr}.segment<3>({slot.start});"
                )
            elif slot.shape == (3, 3):
                # geomech stores SO(3) entries row-major in the flat state vector.
                lines.append(
                    f"const Eigen::Matrix3d {cname} = "
                    f"Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>("
                    f"{arr}.data() + {slot.start});"
                )
            else:
                raise ValueError(f"Unsupported slot shape {slot.shape} for {slot.key}")
        return lines

    def _key(self, node) -> int:
        hit = self._keys.get(id(node))
        if hit is not None:
            return hit[0]
        children = _children(node)
        if children:
            sig: tuple = (type(node), tuple(self._key(c) for c in children))
        else:
            sig = (type(node), str(node))
        key = self._intern.setdefault(sig, len(self._intern))
        self._keys[id(node)] = (key, node)
        return key

    def _count(self, node) -> None:
        key = self._key(node)
        self._counts[key] += 1
        if self._counts[key] == 1:
            for child in _children(node):
                self._count(child)

    def _op(self, node) -> CppCode:
        code = self.emit(node)
        if not code.atomic and len(code.text) > MAX_OPERAND:
            code = self.assign(code)
        return code

    def _sum(self, node) -> CppCode:
        codes = [self._op(n) for n in node.nodes]
        parts = [codes[0].wrap(ADD)] + [c.wrap(MUL) for c in codes[1:]]
        text = parts[0]
        for part in parts[1:]:
            if len(text) + 3 + len(part) > MAX_INLINE:
                text = self.assign(CppCode(text, node.type, prec=ADD)).text
            text = f"{text} + {part}"
        return CppCode(text, node.type, prec=ADD)

    def _dispatch(self, node) -> CppCode:
        if isinstance(node, (Add, VAdd, MAdd)):
            return self._sum(node)
        if isinstance(node, (Mul, SVMul, SMMul)):
            left = self._op(node.left)
            right = self._op(node.right)
            return CppCode(f"{left.wrap(MUL)} * {right.operand()}", node.type, prec=MUL)
        if isinstance(node, MVMul) and is_row_vector(node.left):
            left = self._op(node.left)
            right = self._op(node.right)
            return CppCode(
                f"{right.operand()}.transpose() * {left.operand()}",
                node.type,
                prec=MUL,
            )
        if isinstance(node, (MVMul, MMMul)):
            left = self._op(node.left)
            right = self._op(node.right)
            return CppCode(f"{left.wrap(MUL)} * {right.operand()}", node.type, prec=MUL)
        if isinstance(node, VVMul):
            left = self._op(node.left)
            right = self._op(node.right)
            if node.type == ExprType.SCALAR:
                return CppCode(
                    f"{left.operand()}.dot({right.text})", ExprType.SCALAR, atomic=True
                )
            return CppCode(
                f"{left.wrap(MUL)} * {right.operand()}.transpose()",
                ExprType.MATRIX,
                prec=MUL,
            )
        if isinstance(node, Dot):
            left = self._op(node.left)
            right = self._op(node.right)
            return CppCode(
                f"{left.operand()}.dot({right.text})", ExprType.SCALAR, atomic=True
            )
        if isinstance(node, Cross):
            left = self._op(node.left)
            right = self._op(node.right)
            return CppCode(
                f"{left.operand()}.cross({right.text})", ExprType.VECTOR, atomic=True
            )
        if isinstance(node, Hat):
            inner = self._op(node.expr)
            return CppCode(f"utils::hat({inner.text})", ExprType.MATRIX, atomic=True)
        if isinstance(node, Vee):
            inner = self._op(node.expr)
            return CppCode(f"utils::vee({inner.text})", ExprType.VECTOR, atomic=True)
        if isinstance(node, Transpose):
            inner = self._op(node.expr)
            if node.expr.type == ExprType.MATRIX:
                return CppCode(
                    f"{inner.operand()}.transpose()", ExprType.MATRIX, atomic=True
                )
            return inner
        if isinstance(node, TimeDerivative):
            base = base_symbol(node)
            if base is not None and self.layout.slot(node) is not None:
                return self._slot(node)
            raise ValueError(
                f"codegen: unsupported TimeDerivative '{node}' in {self.what}"
            )
        if isinstance(node, (Variation, TimeIntegral)):
            raise ValueError(f"codegen: unsupported {type(node).__name__} '{node}'")
        if isinstance(node, (Scalar, Vector, Matrix)):
            if is_literal_leaf(node):
                return self._literal(node)
            if self.layout.slot(node) is None and isinstance(node, TANGENT_LEAVES):
                raise ValueError(f"codegen: stray tangent vector '{node}' in {self.what}")
            if self.layout.slot(node) is None:
                raise ValueError(f"codegen: unknown symbol '{node}' in {self.what}")
            return self._slot(node)
        raise TypeError(f"codegen: unsupported node type {type(node).__name__}")

    def _literal(self, node) -> CppCode:
        if isinstance(node, Matrix):
            txt = "Eigen::Matrix3d::Zero()" if node.is_zero else "Eigen::Matrix3d::Identity()"
            return CppCode(txt, ExprType.MATRIX, atomic=True)
        if isinstance(node, Vector):
            return CppCode("Eigen::Vector3d::Zero()", ExprType.VECTOR, atomic=True)
        if node.is_zero:
            return CppCode("0.0", ExprType.SCALAR, atomic=True)
        val = float(node.value)
        if math.isnan(val) or math.isinf(val):
            self.uses_nan_or_inf = True
        return CppCode(format_double(val), ExprType.SCALAR, atomic=True)

    def _slot(self, node) -> CppCode:
        slot = self.layout.slot(node)
        assert slot is not None
        if slot.kind not in self.allowed_kinds:
            raise ValueError(
                f"codegen: {self.what} uses {slot.kind} '{slot.key}', allowed={sorted(self.allowed_kinds)}"
            )
        self.used_slots[slot.key] = slot
        if slot.array == "p":
            return CppCode(f"params_.{self.param_fields[slot.key]}", slot.symbol.type, atomic=True)
        return CppCode(self.slot_cpp_names[slot.key], slot.symbol.type, atomic=True)


def _spans(sizes: Iterable[int]) -> list[tuple[int, int]]:
    out, pos = [], 0
    for n in sizes:
        out.append((pos, n))
        pos += n
    return out


def _variation_key(var) -> str:
    if isinstance(var, (S1, S2, SO3)):
        return str(var.get_variation_vector())
    return str(var.delta())


def _variation_size(var) -> int:
    if isinstance(var, Scalar) or isinstance(var, S1):
        return 1
    return 3


def _build_unique_names(layout: StateLayout) -> tuple[dict[str, str], dict[str, str]]:
    """Assign collision-free lower_case C++ identifiers for non-param slots and Params fields."""
    param_fields: dict[str, str] = {}
    used_param: set[str] = set()
    for slot in layout.param_slots:
        base = cpp_lower_ident(slot.name)
        name = base
        idx = 2
        while name in used_param:
            name = f"{base}_{idx}"
            idx += 1
        used_param.add(name)
        param_fields[slot.key] = name

    slot_cpp_names: dict[str, str] = {}
    used_local: set[str] = set()
    for slot in (
        layout.configuration + layout.velocity + layout.acceleration + layout.input_slots
    ):
        base = cpp_lower_ident(slot.name)
        name = base
        idx = 2
        while name in used_local:
            name = f"{base}_{idx}"
            idx += 1
        used_local.add(name)
        slot_cpp_names[slot.key] = name

    return slot_cpp_names, param_fields


def _emit_block_assignments(
    var_name: str,
    row_spans: list[tuple[int, int]],
    col_spans: list[tuple[int, int]],
    grid: dict[tuple[int, int], object],
    em: CppEigenEmitter,
) -> list[str]:
    keys = sorted(grid)
    codes = [em.emit(grid[k]) for k in keys]
    lines: list[str] = []
    for (i, j), code in zip(keys, codes):
        r0, nr = row_spans[i]
        c0, nc = col_spans[j]
        if nr == 1 and nc == 1:
            lines.append(f"{var_name}({r0}, {c0}) = {code.text};")
        elif nr == 1 and nc == 3:
            lines.append(f"{var_name}.block<1, 3>({r0}, {c0}) = {code.operand()}.transpose();")
        elif nr == 3 and nc == 1:
            lines.append(f"{var_name}.block<3, 1>({r0}, {c0}) = {code.text};")
        elif nr == 3 and nc == 3:
            lines.append(f"{var_name}.block<3, 3>({r0}, {c0}) = {code.text};")
        else:
            raise ValueError(f"Unexpected block shape ({nr}, {nc})")
    return lines


def generate_cpp_header(
    system_name: str,
    *,
    class_name: str | None = None,
    cpp_namespace: str = "nonlinear_controls::models",
    skip_check_eom: bool = False,
) -> str:
    if not hasattr(geomech_systems, system_name):
        raise ValueError(f"Unknown geomech built-in system '{system_name}'")

    sys_obj = getattr(geomech_systems, system_name)()
    eom = sys_obj.derive()
    if not skip_check_eom:
        max_res = check_eom(
            sys_obj.L,
            sys_obj.dW,
            sys_obj.variables,
            eom,
            inputs=sys_obj.inputs,
        )
        if max_res > 1.0e-5:
            raise RuntimeError(
                f"{system_name}: check_eom failed with residual {max_res:.3e}"
            )

    sf = to_standard_form(eom, sys_obj.variables, sys_obj.inputs)
    lin = linearize(eom, sys_obj.variables, sys_obj.inputs)
    params = collect_params([sf, lin], sys_obj.variables, sys_obj.inputs)
    layout = StateLayout(sys_obj.variables, sys_obj.inputs, params)

    slot_cpp_names, param_fields = _build_unique_names(layout)
    if class_name is None:
        class_name = to_pascal_case(system_name) + "Model"

    guard_suffix = re.sub(r"[^0-9A-Za-z]+", "_", system_name).upper()
    header_guard = f"NONLINEAR_CONTROLS_MODELS_{guard_suffix}_MODEL_HPP_"

    state_kinds = frozenset({"configuration", "velocity", "param"})
    all_kinds = frozenset({"configuration", "velocity", "acceleration", "input", "param"})

    cfg_vars = list(layout.config_variables)
    var_keys = [_variation_key(v) for v in cfg_vars]
    row_spans = _spans(_variation_size(v) for v in cfg_vars)
    acc_map = {s.key: j for j, s in enumerate(layout.acceleration)}
    in_map = {s.key: j for j, s in enumerate(layout.input_slots)}
    acc_spans = [(s.start, s.size) for s in layout.acceleration]
    in_spans = [(s.start, s.size) for s in layout.input_slots]

    mass_grid: dict[tuple[int, int], object] = {}
    input_grid: dict[tuple[int, int], object] = {}
    bias_parts: list[tuple[int, int, object]] = []
    for i, key in enumerate(var_keys):
        eq: StandardFormEquation = sf[key]
        for acc_key, blk in eq.M.items():
            if not blk.is_zero:
                mass_grid[(i, acc_map[acc_key])] = blk
        for in_key, blk in eq.G.items():
            if not blk.is_zero:
                input_grid[(i, in_map[in_key])] = blk
        if eq.f is not None and not eq.f.is_zero:
            bias_parts.append((row_spans[i][0], row_spans[i][1], eq.f))

    # Build linearization grids.
    lin_row_spans = _spans(3 if lin.row_types[r] != ExprType.SCALAR else 1 for r in lin.rows)
    lin_dstate_spans = _spans(3 if lin.col_types[str(c)] != ExprType.SCALAR else 1 for c in lin.dstates)
    lin_state_spans = _spans(3 if lin.col_types[str(c)] != ExprType.SCALAR else 1 for c in lin.states)
    lin_in_spans = _spans(3 if lin.col_types[str(c)] != ExprType.SCALAR else 1 for c in lin.inputs)

    dstate_map = {str(c): j for j, c in enumerate(lin.dstates)}
    state_col_map = {str(c): j for j, c in enumerate(lin.states)}
    lin_in_map = {str(c): j for j, c in enumerate(lin.inputs)}

    m_lin_grid, a_lin_grid, b_lin_grid = {}, {}, {}
    for i, row in enumerate(lin.rows):
        for col_key, blk in lin.M[row].items():
            if not blk.is_zero:
                m_lin_grid[(i, dstate_map[col_key])] = blk
        for col_key, blk in lin.A[row].items():
            if not blk.is_zero:
                a_lin_grid[(i, state_col_map[col_key])] = blk
        for col_key, blk in lin.B[row].items():
            if not blk.is_zero:
                b_lin_grid[(i, lin_in_map[col_key])] = blk

    # Emit method bodies.
    mass_em = CppEigenEmitter(layout, slot_cpp_names, param_fields, state_kinds, "mass_matrix")
    mass_em.prepare(mass_grid[k] for k in sorted(mass_grid))
    mass_assign = _emit_block_assignments("out", row_spans, acc_spans, mass_grid, mass_em)
    mass_body = mass_em.preamble() + mass_em.lines + mass_assign

    bias_em = CppEigenEmitter(layout, slot_cpp_names, param_fields, state_kinds, "bias_vector")
    bias_em.prepare(expr for _, _, expr in bias_parts)
    bias_assign = []
    for start, size, expr in bias_parts:
        code = bias_em.emit(expr)
        if size == 1:
            bias_assign.append(f"out({start}) = {code.text};")
        else:
            bias_assign.append(f"out.segment<3>({start}) = {code.text};")
    bias_body = bias_em.preamble() + bias_em.lines + bias_assign

    input_em = CppEigenEmitter(layout, slot_cpp_names, param_fields, state_kinds, "input_matrix")
    input_em.prepare(input_grid[k] for k in sorted(input_grid))
    input_assign = _emit_block_assignments("out", row_spans, in_spans, input_grid, input_em)
    input_body = input_em.preamble() + input_em.lines + input_assign

    lin_em = CppEigenEmitter(layout, slot_cpp_names, param_fields, all_kinds, "linearize_raw")
    lin_em.prepare(
        [m_lin_grid[k] for k in sorted(m_lin_grid)]
        + [a_lin_grid[k] for k in sorted(a_lin_grid)]
        + [b_lin_grid[k] for k in sorted(b_lin_grid)]
    )
    m_assign = _emit_block_assignments("res.m_lin", lin_row_spans, lin_dstate_spans, m_lin_grid, lin_em)
    a_assign = _emit_block_assignments("res.a_lin", lin_row_spans, lin_state_spans, a_lin_grid, lin_em)
    b_assign = _emit_block_assignments("res.b_lin", lin_row_spans, lin_in_spans, b_lin_grid, lin_em)
    lin_body = lin_em.preamble() + lin_em.lines + m_assign + a_assign + b_assign

    uses_limits = any(
        em.uses_nan_or_inf for em in (mass_em, bias_em, input_em, lin_em)
    )

    # Dimension summary and ManifoldVariable descriptors.
    ld = _linearization_data(lin)
    nv = len(cfg_vars)
    n_state = layout.n_state
    n_config = layout.n_config
    n_accel = layout.n_accel
    n_inputs = layout.n_inputs
    n_full_pert = ld["states"][-1]["slice"][1]

    var_descriptors = []
    red_cfg_pos = 0
    red_half = sum(
        2 if s.manifold == "S2" else (1 if s.manifold in ("R", "S1") else 3)
        for s in layout.configuration
    )
    for i in range(nv):
        cfg_s = layout.configuration[i]
        vel_s = layout.velocity[i]
        acc_s = layout.acceleration[i]
        pert_cfg_slice = ld["states"][i]["slice"]
        pert_vel_slice = ld["states"][nv + i]["slice"]
        pert_dim = pert_cfg_slice[1] - pert_cfg_slice[0]
        red_dim = 2 if cfg_s.manifold == "S2" else pert_dim
        s1_axis_expr = (
            f"params_.{param_fields[cfg_s.axis]}" if cfg_s.manifold == "S1" else None
        )
        var_descriptors.append({
            "name": cpp_lower_ident(cfg_s.name),
            "manifold_enum": MANIFOLD_ENUM[cfg_s.manifold],
            "manifold": cfg_s.manifold,
            "cfg_offset": cfg_s.start,
            "cfg_dim": cfg_s.size,
            "vel_offset": vel_s.start,
            "vel_dim": vel_s.size,
            "acc_offset": acc_s.start,
            "acc_dim": acc_s.size,
            "pert_cfg_offset": pert_cfg_slice[0],
            "pert_vel_offset": pert_vel_slice[0],
            "pert_dim": pert_dim,
            "reduced_cfg_offset": red_cfg_pos,
            "reduced_vel_offset": red_half + red_cfg_pos,
            "reduced_dim": red_dim,
            "s1_axis_expr": s1_axis_expr,
        })
        red_cfg_pos += red_dim
    n_reduced = 2 * red_half

    # Assemble header text.
    lines: list[str] = [
        f"#ifndef {header_guard}",
        f"#define {header_guard}",
        "",
        "// Generated offline by tools/geomech_to_cpp.py from vkotaru/geomech.",
        f"// System: {system_name} | Manifold: {sys_obj.configuration}",
        "",
        "#include <Eigen/Dense>",
        "",
    ]
    if uses_limits:
        lines.append("#include <limits>")
    lines.extend([
        "#include <string>",
        "#include <utility>",
        "#include <vector>",
        "",
        '#include "common/utils.hpp"',
        '#include "dynamics/geometric_model.hpp"',
        "",
        f"namespace {cpp_namespace} {{",
        "",
        "/**",
        f" * @brief Auto-generated `geomech` geometric dynamics model for `{system_name}`",
        f" * ({sys_obj.configuration}).",
        " *",
        f" * State slots ({n_state}): configuration {[(s.name, s.size) for s in layout.configuration]}",
        f" * followed by velocity {[(s.name, s.size) for s in layout.velocity]}.",
        f" * Input slots ({n_inputs}): {[(s.name, s.size) for s in layout.input_slots]}.",
        " */",
        f"class {class_name} final : public GeometricDynamicsModel {{",
        "public:",
        f'  static constexpr const char* kName = "{system_name}";',
        f"  static constexpr long kStateDim = {n_state};",
        f"  static constexpr long kConfigDim = {n_config};",
        f"  static constexpr long kAccelDim = {n_accel};",
        f"  static constexpr long kInputDim = {n_inputs};",
        f"  static constexpr long kFullPertDim = {n_full_pert};",
        f"  static constexpr long kReducedStateDim = {n_reduced};",
        "",
        f"  /// @brief Physical parameters for `{system_name}`.",
        "  struct Params {",
    ])

    for pslot in layout.param_slots:
        pf = param_fields[pslot.key]
        if pslot.shape == ():
            val = format_double(sys_obj.params.get(pslot.key, 1.0))
            if val.startswith("(") and val.endswith(")"):
                val = val[1:-1]
            lines.append(f"    double {pf}{{{val}}};")
        elif pslot.shape == (3,):
            lines.append(f"    Eigen::Vector3d {pf}{{Eigen::Vector3d::UnitZ()}};")
        elif pslot.shape == (3, 3):
            lines.append(f"    Eigen::Matrix3d {pf}{{Eigen::Matrix3d::Identity()}};")

    lines.extend([
        "  };",
        "",
        f"  /// @brief Return default parameters matching `geomech.systems.{system_name}()`.",
        "  [[nodiscard]] static Params default_params() {",
        "    Params p;",
    ])
    for pslot in layout.param_slots:
        pf = param_fields[pslot.key]
        val = np.asarray(sys_obj.params[pslot.key], dtype=float)
        if pslot.shape == ():
            fv = format_double(float(val.reshape(())))
            if fv.startswith("(") and fv.endswith(")"):
                fv = fv[1:-1]
            lines.append(f"    p.{pf} = {fv};")
        elif pslot.shape == (3,):
            entries = ", ".join(format_double(float(x)).strip("()") if x < 0 else format_double(float(x)) for x in val.reshape(3))
            lines.append(f"    p.{pf} << {entries};")
        elif pslot.shape == (3, 3):
            entries = ", ".join(format_double(float(x)).strip("()") if x < 0 else format_double(float(x)) for x in val.reshape(9))
            lines.append(f"    p.{pf} << {entries};")

    lines.extend([
        "    return p;",
        "  }",
        "",
        f"  /// @brief Construct `{system_name}` with default physical parameters.",
        f"  {class_name}() : {class_name}(default_params()) {{}}",
        "",
        f"  /// @brief Construct `{system_name}` with custom physical parameters.",
        f"  explicit {class_name}(Params params) : params_(std::move(params)) {{ init_variables(); }}",
        "",
        "  /// @brief Access configured physical parameters.",
        "  [[nodiscard]] const Params& params() const { return params_; }",
        "",
    ])

    # Default initial state helper
    if sys_obj.x0 is not None and len(sys_obj.x0) == n_state:
        x0_vals = np.asarray(sys_obj.x0, dtype=float).reshape(-1)
        x0_entries = ", ".join(
            format_double(float(v)).strip("()") if v < 0 else format_double(float(v))
            for v in x0_vals
        )
        lines.extend([
            "  /// @brief Default non-trivial state `x0` provided by `geomech`.",
            "  [[nodiscard]] static Eigen::VectorXd default_state() {",
            "    Eigen::VectorXd x(kStateDim);",
            f"    x << {x0_entries};",
            "    return x;",
            "  }",
            "",
        ])

    # Typed pack_state helper
    pack_args: list[str] = []
    pack_body: list[str] = ["    Eigen::VectorXd out = Eigen::VectorXd::Zero(kStateDim);"]
    for cfg_s in layout.configuration:
        arg_name = slot_cpp_names[cfg_s.key]
        if cfg_s.manifold == "R":
            pack_args.append(f"double {arg_name}")
            pack_body.append(f"    out({cfg_s.start}) = {arg_name};")
        elif cfg_s.manifold == "SO3":
            pack_args.append(f"const Eigen::Matrix3d& {arg_name}")
            pack_body.append(
                f"    Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(out.data() + {cfg_s.start}) = {arg_name};"
            )
        else:
            pack_args.append(f"const Eigen::Vector3d& {arg_name}")
            pack_body.append(f"    out.segment<3>({cfg_s.start}) = {arg_name};")

    for vel_s in layout.velocity:
        arg_name = slot_cpp_names[vel_s.key]
        if vel_s.size == 1:
            pack_args.append(f"double {arg_name} = 0.0")
            pack_body.append(f"    out({vel_s.start}) = {arg_name};")
        else:
            pack_args.append(f"const Eigen::Vector3d& {arg_name} = Eigen::Vector3d::Zero()")
            pack_body.append(f"    out.segment<3>({vel_s.start}) = {arg_name};")

    lines.extend([
        "  /// @brief Pack typed configuration and velocity slots into a flat `geomech` state vector.",
        f"  [[nodiscard]] static Eigen::VectorXd pack_state({', '.join(pack_args)}) {{",
        *pack_body,
        "    return out;",
        "  }",
        "",
        "  [[nodiscard]] std::string name() const override { return kName; }",
        "  [[nodiscard]] long state_dim() const override { return kStateDim; }",
        "  [[nodiscard]] long config_dim() const override { return kConfigDim; }",
        "  [[nodiscard]] long accel_dim() const override { return kAccelDim; }",
        "  [[nodiscard]] long input_dim() const override { return kInputDim; }",
        "  [[nodiscard]] long full_pert_dim() const override { return kFullPertDim; }",
        "  [[nodiscard]] long reduced_state_dim() const override { return kReducedStateDim; }",
        "  [[nodiscard]] const std::vector<ManifoldVariable>& variables() const override {",
        "    return variables_;",
        "  }",
        "",
        "  [[nodiscard]] Eigen::MatrixXd mass_matrix(const Eigen::VectorXd& state) const override {",
        f'    validate_state_size(state, "{class_name}::mass_matrix");',
        "    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kAccelDim);",
        *[f"    {line}" for line in mass_body],
        "    return out;",
        "  }",
        "",
        "  [[nodiscard]] Eigen::VectorXd bias_vector(const Eigen::VectorXd& state) const override {",
        f'    validate_state_size(state, "{class_name}::bias_vector");',
        "    Eigen::VectorXd out = Eigen::VectorXd::Zero(kAccelDim);",
        *[f"    {line}" for line in bias_body],
        "    return out;",
        "  }",
        "",
        "  [[nodiscard]] Eigen::MatrixXd input_matrix(const Eigen::VectorXd& state) const override {",
        f'    validate_state_size(state, "{class_name}::input_matrix");',
        "    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kInputDim);",
        *[f"    {line}" for line in input_body],
        "    return out;",
        "  }",
        "",
        "  [[nodiscard]] LinearizationResult linearize_raw(const Eigen::VectorXd& state,",
        "                                                  const Eigen::VectorXd& accel,",
        "                                                  const Eigen::VectorXd& u) const override {",
        f'    validate_state_size(state, "{class_name}::linearize_raw");',
        f'    validate_accel_size(accel, "{class_name}::linearize_raw");',
        f'    validate_input_size(u, "{class_name}::linearize_raw");',
        "",
        "    LinearizationResult res;",
        "    res.m_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);",
        "    res.a_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);",
        "    res.b_lin = Eigen::MatrixXd::Zero(kFullPertDim, kInputDim);",
        *[f"    {line}" for line in lin_body],
        "    return res;",
        "  }",
        "",
        "private:",
        "  void init_variables() {",
        f"    variables_.clear();",
        f"    variables_.reserve({nv});",
    ])

    for vd in var_descriptors:
        lines.extend([
            "    {",
            "      ManifoldVariable var;",
            f'      var.name = "{vd["name"]}";',
            f'      var.manifold = {vd["manifold_enum"]};',
            f'      var.cfg_offset = {vd["cfg_offset"]};',
            f'      var.cfg_dim = {vd["cfg_dim"]};',
            f'      var.vel_offset = {vd["vel_offset"]};',
            f'      var.vel_dim = {vd["vel_dim"]};',
            f'      var.acc_offset = {vd["acc_offset"]};',
            f'      var.acc_dim = {vd["acc_dim"]};',
            f'      var.pert_cfg_offset = {vd["pert_cfg_offset"]};',
            f'      var.pert_vel_offset = {vd["pert_vel_offset"]};',
            f'      var.pert_dim = {vd["pert_dim"]};',
            f'      var.reduced_cfg_offset = {vd["reduced_cfg_offset"]};',
            f'      var.reduced_vel_offset = {vd["reduced_vel_offset"]};',
            f'      var.reduced_dim = {vd["reduced_dim"]};',
        ])
        if vd["s1_axis_expr"] is not None:
            lines.append(f'      var.s1_axis = {vd["s1_axis_expr"]}.normalized();')
        lines.extend([
            "      variables_.push_back(var);",
            "    }",
        ])

    lines.extend([
        "  }",
        "",
        "  Params params_;",
        "  std::vector<ManifoldVariable> variables_;",
        "};",
        "",
        f"}}  // namespace {cpp_namespace}",
        "",
        f"#endif  // {header_guard}",
        "",
    ])
    return "\n".join(lines)


def _format_file(path: Path) -> None:
    clang_fmt = shutil.which("clang-format-18") or shutil.which("clang-format")
    if clang_fmt is None:
        return
    subprocess.run([clang_fmt, "-i", str(path)], check=True)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--system",
        help=f"Built-in geomech system name (e.g. {', '.join(BUILTIN_SYSTEMS)})",
    )
    parser.add_argument(
        "--all-builtin",
        action="store_true",
        help="Generate C++ headers for all 5 default built-in target systems",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Output header file path (only valid with --system)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("include/models"),
        help="Output directory when generating default filenames (default: include/models)",
    )
    parser.add_argument(
        "--class-name",
        help="Override generated C++ class name (only valid with --system)",
    )
    parser.add_argument(
        "--namespace",
        default="nonlinear_controls::models",
        help="C++ namespace (default: nonlinear_controls::models)",
    )
    parser.add_argument(
        "--skip-check-eom",
        action="store_true",
        help="Skip numerical check_eom verification before code generation",
    )
    parser.add_argument(
        "--format",
        action="store_true",
        help="Run clang-format on generated headers",
    )
    args = parser.parse_args(argv)

    if args.all_builtin and args.system:
        parser.error("Use either --all-builtin or --system, not both")
    if not args.all_builtin and not args.system:
        parser.error("Specify either --system <name> or --all-builtin")
    if args.all_builtin and (args.output is not None or args.class_name is not None):
        parser.error("--output and --class-name cannot be used with --all-builtin")

    targets = list(BUILTIN_SYSTEMS) if args.all_builtin else [args.system]
    for sys_name in targets:
        src = generate_cpp_header(
            sys_name,
            class_name=args.class_name,
            cpp_namespace=args.namespace,
            skip_check_eom=args.skip_check_eom,
        )
        out_path = (
            args.output
            if args.output is not None
            else args.output_dir / f"{sys_name}_model.hpp"
        )
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(src)
        if args.format:
            _format_file(out_path)
        print(f"Generated {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
