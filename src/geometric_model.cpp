#include "dynamics/geometric_model.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "common/utils.hpp"

namespace nonlinear_controls {

namespace {

struct LieAlgebraIncrement {
  Eigen::VectorXd euclidean_and_vel;
  std::vector<double> s1_angles;
  std::vector<Eigen::Vector3d> s2_rotations;
  std::vector<Eigen::Vector3d> so3_rotations;
};

LieAlgebraIncrement scale_increment(const LieAlgebraIncrement& inc, double factor) {
  LieAlgebraIncrement out;
  out.euclidean_and_vel = factor * inc.euclidean_and_vel;
  out.s1_angles.resize(inc.s1_angles.size());
  for (std::size_t i = 0; i < inc.s1_angles.size(); ++i) {
    out.s1_angles[i] = factor * inc.s1_angles[i];
  }
  out.s2_rotations.resize(inc.s2_rotations.size());
  for (std::size_t i = 0; i < inc.s2_rotations.size(); ++i) {
    out.s2_rotations[i] = factor * inc.s2_rotations[i];
  }
  out.so3_rotations.resize(inc.so3_rotations.size());
  for (std::size_t i = 0; i < inc.so3_rotations.size(); ++i) {
    out.so3_rotations[i] = factor * inc.so3_rotations[i];
  }
  return out;
}

LieAlgebraIncrement combine_rk4_increments(const LieAlgebraIncrement& k1,
                                           const LieAlgebraIncrement& k2,
                                           const LieAlgebraIncrement& k3,
                                           const LieAlgebraIncrement& k4) {
  LieAlgebraIncrement out;
  out.euclidean_and_vel = (k1.euclidean_and_vel + 2.0 * k2.euclidean_and_vel +
                           2.0 * k3.euclidean_and_vel + k4.euclidean_and_vel) /
                          6.0;
  out.s1_angles.resize(k1.s1_angles.size());
  for (std::size_t i = 0; i < k1.s1_angles.size(); ++i) {
    out.s1_angles[i] =
        (k1.s1_angles[i] + 2.0 * k2.s1_angles[i] + 2.0 * k3.s1_angles[i] + k4.s1_angles[i]) / 6.0;
  }
  out.s2_rotations.resize(k1.s2_rotations.size());
  for (std::size_t i = 0; i < k1.s2_rotations.size(); ++i) {
    out.s2_rotations[i] = (k1.s2_rotations[i] + 2.0 * k2.s2_rotations[i] +
                           2.0 * k3.s2_rotations[i] + k4.s2_rotations[i]) /
                          6.0;
  }
  out.so3_rotations.resize(k1.so3_rotations.size());
  for (std::size_t i = 0; i < k1.so3_rotations.size(); ++i) {
    out.so3_rotations[i] = (k1.so3_rotations[i] + 2.0 * k2.so3_rotations[i] +
                            2.0 * k3.so3_rotations[i] + k4.so3_rotations[i]) /
                           6.0;
  }
  return out;
}

LieAlgebraIncrement compute_generator(const GeometricDynamicsModel& model,
                                      const Eigen::VectorXd& state, const Eigen::VectorXd& u) {
  const Eigen::VectorXd accel = model.accelerations(state, u);
  LieAlgebraIncrement gen;
  std::vector<double> euc_entries;
  euc_entries.reserve(static_cast<std::size_t>(state.size()));

  for (const auto& var : model.variables()) {
    switch (var.manifold) {
      case ManifoldType::kR:
      case ManifoldType::kR3:
        for (long i = 0; i < var.vel_dim; ++i) {
          euc_entries.push_back(state(var.vel_offset + i));
        }
        break;
      case ManifoldType::kS1:
        gen.s1_angles.push_back(state(var.vel_offset));
        break;
      case ManifoldType::kS2:
        gen.s2_rotations.emplace_back(state.segment<3>(var.vel_offset));
        break;
      case ManifoldType::kSO3:
        gen.so3_rotations.emplace_back(state.segment<3>(var.vel_offset));
        break;
    }
  }
  for (long i = 0; i < accel.size(); ++i) {
    euc_entries.push_back(accel(i));
  }

  gen.euclidean_and_vel =
      Eigen::VectorXd::Map(euc_entries.data(), static_cast<long>(euc_entries.size()));
  return gen;
}

LieAlgebraIncrement apply_dexpinv(const LieAlgebraIncrement& u_inc, const LieAlgebraIncrement& gen,
                                  double dt) {
  LieAlgebraIncrement out;
  out.euclidean_and_vel = dt * gen.euclidean_and_vel;

  out.s1_angles.resize(gen.s1_angles.size());
  for (std::size_t i = 0; i < gen.s1_angles.size(); ++i) {
    out.s1_angles[i] = dt * gen.s1_angles[i];
  }

  out.s2_rotations.resize(gen.s2_rotations.size());
  for (std::size_t i = 0; i < gen.s2_rotations.size(); ++i) {
    const Eigen::Vector3d& s = u_inc.s2_rotations[i];
    const Eigen::Vector3d& g = gen.s2_rotations[i];
    const Eigen::Vector3d bracket = s.cross(g);
    out.s2_rotations[i] = dt * (g - 0.5 * bracket + s.cross(bracket) / 12.0);
  }

  out.so3_rotations.resize(gen.so3_rotations.size());
  for (std::size_t i = 0; i < gen.so3_rotations.size(); ++i) {
    const Eigen::Vector3d& r = u_inc.so3_rotations[i];
    const Eigen::Vector3d& g = gen.so3_rotations[i];
    const Eigen::Vector3d bracket = r.cross(g);
    out.so3_rotations[i] = dt * (g + 0.5 * bracket + r.cross(bracket) / 12.0);
  }
  return out;
}

Eigen::VectorXd act_on_state(const GeometricDynamicsModel& model, const LieAlgebraIncrement& u_inc,
                             const Eigen::VectorXd& state) {
  Eigen::VectorXd out = state;
  long euc_idx = 0;
  std::size_t s1_idx = 0;
  std::size_t s2_idx = 0;
  std::size_t so3_idx = 0;

  for (const auto& var : model.variables()) {
    switch (var.manifold) {
      case ManifoldType::kR:
      case ManifoldType::kR3:
        for (long i = 0; i < var.cfg_dim; ++i) {
          out(var.cfg_offset + i) += u_inc.euclidean_and_vel(euc_idx++);
        }
        break;
      case ManifoldType::kS1: {
        const Eigen::Matrix3d rot = utils::exp_so3(u_inc.s1_angles[s1_idx++] * var.s1_axis);
        out.segment<3>(var.cfg_offset) = rot * state.segment<3>(var.cfg_offset);
        break;
      }
      case ManifoldType::kS2: {
        const Eigen::Matrix3d rot = utils::exp_so3(u_inc.s2_rotations[s2_idx++]);
        out.segment<3>(var.cfg_offset) = rot * state.segment<3>(var.cfg_offset);
        break;
      }
      case ManifoldType::kSO3: {
        const Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r_mat(state.data() +
                                                                                   var.cfg_offset);
        Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r_out(out.data() + var.cfg_offset);
        r_out = r_mat * utils::exp_so3(u_inc.so3_rotations[so3_idx++]);
        break;
      }
    }
  }

  const long vel_count = state.size() - model.config_dim();
  out.tail(vel_count) += u_inc.euclidean_and_vel.segment(euc_idx, vel_count);
  return out;
}

// Compute the analytical time derivative d/dt tangent_basis(q) along q_dot = omega x q.
// Uses the same deterministic coordinate-axis selection as utils::tangent_basis(q).
Eigen::Matrix<double, 3, 2> tangent_basis_derivative(const Eigen::Vector3d& q,
                                                     const Eigen::Vector3d& omega) {
  const Eigen::Vector3d q_unit = q.normalized();
  int min_idx = 0;
  if (std::abs(q_unit(1)) < std::abs(q_unit(min_idx))) {
    min_idx = 1;
  }
  if (std::abs(q_unit(2)) < std::abs(q_unit(min_idx))) {
    min_idx = 2;
  }
  const Eigen::Vector3d e = Eigen::Vector3d::Unit(min_idx);
  const Eigen::Vector3d u = e - e.dot(q_unit) * q_unit;
  const double u_norm = u.norm();
  if (u_norm <= 1.0e-12) {
    return Eigen::Matrix<double, 3, 2>::Zero();
  }
  const Eigen::Vector3d b1 = u / u_norm;
  const Eigen::Vector3d q_dot = omega.cross(q_unit);
  const Eigen::Vector3d u_dot = -(e.dot(q_dot)) * q_unit - (e.dot(q_unit)) * q_dot;
  const Eigen::Vector3d b1_dot = (u_dot - b1 * b1.dot(u_dot)) / u_norm;
  const Eigen::Vector3d b2_dot = q_dot.cross(b1) + q_unit.cross(b1_dot);

  Eigen::Matrix<double, 3, 2> basis_dot;
  basis_dot.col(0) = b1_dot;
  basis_dot.col(1) = b2_dot;
  return basis_dot;
}

}  // namespace

void GeometricDynamicsModel::validate_state_size(const Eigen::VectorXd& state,
                                                 const char* caller) const {
  if (state.size() != state_dim()) {
    throw std::invalid_argument(std::string(caller) + ": expected state size " +
                                std::to_string(state_dim()) + ", got " +
                                std::to_string(state.size()));
  }
}

void GeometricDynamicsModel::validate_input_size(const Eigen::VectorXd& u,
                                                 const char* caller) const {
  if (u.size() != input_dim()) {
    throw std::invalid_argument(std::string(caller) + ": expected input size " +
                                std::to_string(input_dim()) + ", got " + std::to_string(u.size()));
  }
}

void GeometricDynamicsModel::validate_accel_size(const Eigen::VectorXd& accel,
                                                 const char* caller) const {
  if (accel.size() != accel_dim()) {
    throw std::invalid_argument(std::string(caller) + ": expected accel size " +
                                std::to_string(accel_dim()) + ", got " +
                                std::to_string(accel.size()));
  }
}

Eigen::VectorXd GeometricDynamicsModel::accelerations(const Eigen::VectorXd& state,
                                                      const Eigen::VectorXd& u) const {
  validate_state_size(state, "GeometricDynamicsModel::accelerations");
  validate_input_size(u, "GeometricDynamicsModel::accelerations");

  Eigen::MatrixXd a_mat = mass_matrix(state);
  Eigen::VectorXd rhs = -(bias_vector(state) + input_matrix(state) * u);

  for (const auto& var : variables()) {
    if (var.manifold != ManifoldType::kS2) {
      continue;
    }
    const Eigen::Vector3d q = state.segment<3>(var.cfg_offset).normalized();
    const Eigen::Matrix3d qq = q * q.transpose();
    const Eigen::Matrix3d proj = Eigen::Matrix3d::Identity() - qq;

    a_mat.middleRows(var.acc_offset, 3) = (proj * a_mat.middleRows(var.acc_offset, 3)).eval();
    const double stab =
        std::sqrt(a_mat.block<3, 3>(var.acc_offset, var.acc_offset).squaredNorm() / 2.0);
    a_mat.block<3, 3>(var.acc_offset, var.acc_offset) += stab * qq;
    rhs.segment<3>(var.acc_offset) = (proj * rhs.segment<3>(var.acc_offset)).eval();
  }

  for (long row = 0; row < a_mat.rows(); ++row) {
    const double scale = a_mat.row(row).cwiseAbs().maxCoeff();
    if (scale > 0.0) {
      a_mat.row(row) /= scale;
      rhs(row) /= scale;
    }
  }

  if (!a_mat.allFinite() || !rhs.allFinite()) {
    throw std::runtime_error("GeometricDynamicsModel::accelerations: non-finite mass system");
  }

  const Eigen::PartialPivLU<Eigen::MatrixXd> lu(a_mat);
  const Eigen::VectorXd accel = lu.solve(rhs);
  const double residual_norm = (a_mat * accel - rhs).norm();
  if (!accel.allFinite() || residual_norm > 1.0e-7 * std::max(1.0, rhs.norm())) {
    throw std::runtime_error(
        "GeometricDynamicsModel::accelerations: mass system is singular or ill-conditioned");
  }
  return accel;
}

Eigen::VectorXd GeometricDynamicsModel::step_rkmk4(const Eigen::VectorXd& state,
                                                   const Eigen::VectorXd& u, double dt) const {
  validate_state_size(state, "GeometricDynamicsModel::step_rkmk4");
  validate_input_size(u, "GeometricDynamicsModel::step_rkmk4");
  if (dt <= 0.0) {
    throw std::invalid_argument("GeometricDynamicsModel::step_rkmk4: dt must be positive");
  }

  const LieAlgebraIncrement gen1 = compute_generator(*this, state, u);
  LieAlgebraIncrement zero_inc;
  zero_inc.euclidean_and_vel = Eigen::VectorXd::Zero(gen1.euclidean_and_vel.size());
  zero_inc.s1_angles.assign(gen1.s1_angles.size(), 0.0);
  zero_inc.s2_rotations.assign(gen1.s2_rotations.size(), Eigen::Vector3d::Zero());
  zero_inc.so3_rotations.assign(gen1.so3_rotations.size(), Eigen::Vector3d::Zero());

  const LieAlgebraIncrement k1 = apply_dexpinv(zero_inc, gen1, dt);
  const LieAlgebraIncrement u2 = scale_increment(k1, 0.5);
  const LieAlgebraIncrement k2 =
      apply_dexpinv(u2, compute_generator(*this, act_on_state(*this, u2, state), u), dt);
  const LieAlgebraIncrement u3 = scale_increment(k2, 0.5);
  const LieAlgebraIncrement k3 =
      apply_dexpinv(u3, compute_generator(*this, act_on_state(*this, u3, state), u), dt);
  const LieAlgebraIncrement k4 =
      apply_dexpinv(k3, compute_generator(*this, act_on_state(*this, k3, state), u), dt);

  const LieAlgebraIncrement u_step = combine_rk4_increments(k1, k2, k3, k4);
  Eigen::VectorXd next_state = act_on_state(*this, u_step, state);

  for (const auto& var : variables()) {
    if (var.manifold == ManifoldType::kS2) {
      const Eigen::Vector3d q = next_state.segment<3>(var.cfg_offset).normalized();
      next_state.segment<3>(var.cfg_offset) = q;
      next_state.segment<3>(var.vel_offset) -= q.dot(next_state.segment<3>(var.vel_offset)) * q;
    } else if (var.manifold == ManifoldType::kS1) {
      Eigen::Vector3d q = next_state.segment<3>(var.cfg_offset);
      q -= q.dot(var.s1_axis) * var.s1_axis;
      next_state.segment<3>(var.cfg_offset) = q.normalized();
    }
  }
  return next_state;
}

Eigen::MatrixXd GeometricDynamicsModel::tangent_projection(
    const Eigen::VectorXd& state, std::vector<Eigen::Matrix<double, 3, 2>>* bases) const {
  validate_state_size(state, "GeometricDynamicsModel::tangent_projection");
  if (bases != nullptr) {
    bases->clear();
  }

  Eigen::MatrixXd t = Eigen::MatrixXd::Zero(full_pert_dim(), reduced_state_dim());
  for (const auto& var : variables()) {
    if (var.manifold == ManifoldType::kS2) {
      const Eigen::Matrix<double, 3, 2> basis =
          utils::tangent_basis(state.segment<3>(var.cfg_offset));
      if (bases != nullptr) {
        bases->push_back(basis);
      }
      t.block<3, 2>(var.pert_cfg_offset, var.reduced_cfg_offset) = basis;
      t.block<3, 2>(var.pert_vel_offset, var.reduced_vel_offset) = basis;
    } else {
      t.block(var.pert_cfg_offset, var.reduced_cfg_offset, var.pert_dim, var.reduced_dim)
          .setIdentity();
      t.block(var.pert_vel_offset, var.reduced_vel_offset, var.pert_dim, var.reduced_dim)
          .setIdentity();
    }
  }
  return t;
}

ReducedLinearization GeometricDynamicsModel::linearize_reduced(const Eigen::VectorXd& state,
                                                               const Eigen::VectorXd& accel,
                                                               const Eigen::VectorXd& u,
                                                               bool include_moving_s2_terms) const {
  validate_state_size(state, "GeometricDynamicsModel::linearize_reduced");
  validate_accel_size(accel, "GeometricDynamicsModel::linearize_reduced");
  validate_input_size(u, "GeometricDynamicsModel::linearize_reduced");

  const LinearizationResult raw = linearize_raw(state, accel, u);
  std::vector<Eigen::Matrix<double, 3, 2>> s2_bases;
  const Eigen::MatrixXd t = tangent_projection(state, &s2_bases);

  const long n_full = full_pert_dim();
  const long n_red = reduced_state_dim();
  Eigen::MatrixXd t_c = t;
  Eigen::MatrixXd t_dot = Eigen::MatrixXd::Zero(n_full, n_red);
  Eigen::MatrixXd curv = Eigen::MatrixXd::Zero(n_red, n_red);

  if (include_moving_s2_terms && !s2_bases.empty()) {
    const Eigen::VectorXd residual =
        mass_matrix(state) * accel + bias_vector(state) + input_matrix(state) * u;
    std::size_t s2_idx = 0;
    for (const auto& var : variables()) {
      if (var.manifold != ManifoldType::kS2) {
        continue;
      }
      const Eigen::Vector3d q = state.segment<3>(var.cfg_offset).normalized();
      const Eigen::Vector3d omega = state.segment<3>(var.vel_offset);
      const Eigen::Vector3d omega_dot = accel.segment<3>(var.acc_offset);
      const Eigen::Matrix<double, 3, 2>& b_q = s2_bases[s2_idx++];

      const Eigen::Vector3d c_vec = q.cross(omega);
      t_c.block<3, 2>(var.pert_vel_offset, var.reduced_cfg_offset) +=
          -q * (c_vec.transpose() * b_q);

      const Eigen::Matrix<double, 3, 2> b_dot = tangent_basis_derivative(q, omega);
      t_dot.block<3, 2>(var.pert_cfg_offset, var.reduced_cfg_offset) += b_dot;
      t_dot.block<3, 2>(var.pert_vel_offset, var.reduced_vel_offset) += b_dot;

      const Eigen::Vector3d q_dot = omega.cross(q);
      const Eigen::Vector3d c_dot = q_dot.cross(omega) + q.cross(omega_dot);
      t_dot.block<3, 2>(var.pert_vel_offset, var.reduced_cfg_offset) +=
          -(q_dot * (c_vec.transpose() * b_q) + q * (c_dot.transpose() * b_q) +
            q * (c_vec.transpose() * b_dot));

      const double normal_res = q.dot(residual.segment<3>(var.acc_offset));
      curv.block<2, 2>(var.reduced_vel_offset, var.reduced_cfg_offset) +=
          normal_res * (b_q.transpose() * utils::hat(q) * b_q);
    }
  }

  const Eigen::MatrixXd m_r = t.transpose() * raw.m_lin * t_c;
  const Eigen::MatrixXd rhs_a =
      t.transpose() * raw.a_lin * t_c - t.transpose() * raw.m_lin * t_dot + curv;
  const Eigen::MatrixXd rhs_b = t.transpose() * raw.b_lin;

  const Eigen::PartialPivLU<Eigen::MatrixXd> lu(m_r);
  ReducedLinearization out;
  out.a = lu.solve(rhs_a);
  out.b = lu.solve(rhs_b);
  out.t = t;
  out.s2_bases = std::move(s2_bases);

  if (!out.a.allFinite() || !out.b.allFinite()) {
    throw std::runtime_error(
        "GeometricDynamicsModel::linearize_reduced: reduced M_lin is singular");
  }
  return out;
}

ReducedLinearization GeometricDynamicsModel::linearize_reduced(const Eigen::VectorXd& state,
                                                               const Eigen::VectorXd& u,
                                                               bool include_moving_s2_terms) const {
  const Eigen::VectorXd accel = accelerations(state, u);
  return linearize_reduced(state, accel, u, include_moving_s2_terms);
}

Eigen::VectorXd GeometricDynamicsModel::state_error(
    const Eigen::VectorXd& state, const Eigen::VectorXd& state_ref,
    const std::vector<Eigen::Matrix<double, 3, 2>>& s2_bases) const {
  validate_state_size(state, "GeometricDynamicsModel::state_error");
  validate_state_size(state_ref, "GeometricDynamicsModel::state_error");

  Eigen::VectorXd err(reduced_state_dim());
  std::size_t s2_idx = 0;

  for (const auto& var : variables()) {
    switch (var.manifold) {
      case ManifoldType::kR:
      case ManifoldType::kR3:
        err.segment(var.reduced_cfg_offset, var.reduced_dim) =
            state.segment(var.cfg_offset, var.cfg_dim) -
            state_ref.segment(var.cfg_offset, var.cfg_dim);
        err.segment(var.reduced_vel_offset, var.reduced_dim) =
            state.segment(var.vel_offset, var.vel_dim) -
            state_ref.segment(var.vel_offset, var.vel_dim);
        break;
      case ManifoldType::kS1: {
        const Eigen::Vector3d q = state.segment<3>(var.cfg_offset);
        const Eigen::Vector3d q_ref = state_ref.segment<3>(var.cfg_offset);
        err(var.reduced_cfg_offset) = std::atan2(var.s1_axis.dot(q_ref.cross(q)), q_ref.dot(q));
        err(var.reduced_vel_offset) = state(var.vel_offset) - state_ref(var.vel_offset);
        break;
      }
      case ManifoldType::kS2: {
        if (s2_idx >= s2_bases.size()) {
          throw std::invalid_argument(
              "GeometricDynamicsModel::state_error: insufficient S2 tangent bases supplied");
        }
        const Eigen::Matrix<double, 3, 2>& b_q = s2_bases[s2_idx++];
        const Eigen::Vector3d q = state.segment<3>(var.cfg_offset);
        const Eigen::Vector3d q_ref = state_ref.segment<3>(var.cfg_offset);
        err.segment<2>(var.reduced_cfg_offset) = b_q.transpose() * q_ref.cross(q);
        err.segment<2>(var.reduced_vel_offset) =
            b_q.transpose() *
            (state.segment<3>(var.vel_offset) - state_ref.segment<3>(var.vel_offset));
        break;
      }
      case ManifoldType::kSO3: {
        const Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r(state.data() +
                                                                               var.cfg_offset);
        const Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r_ref(
            state_ref.data() + var.cfg_offset);
        err.segment<3>(var.reduced_cfg_offset) = utils::log_so3(r_ref.transpose() * r);
        err.segment<3>(var.reduced_vel_offset) =
            state.segment<3>(var.vel_offset) - state_ref.segment<3>(var.vel_offset);
        break;
      }
    }
  }
  return err;
}

Eigen::VectorXd GeometricDynamicsModel::state_error(const Eigen::VectorXd& state,
                                                    const Eigen::VectorXd& state_ref) const {
  validate_state_size(state_ref, "GeometricDynamicsModel::state_error");
  std::vector<Eigen::Matrix<double, 3, 2>> bases;
  for (const auto& var : variables()) {
    if (var.manifold == ManifoldType::kS2) {
      bases.push_back(utils::tangent_basis(state_ref.segment<3>(var.cfg_offset)));
    }
  }
  return state_error(state, state_ref, bases);
}

bool GeometricDynamicsModel::is_valid_state(const Eigen::VectorXd& state, double tol) const {
  if (state.size() != state_dim() || !state.allFinite()) {
    return false;
  }
  for (const auto& var : variables()) {
    switch (var.manifold) {
      case ManifoldType::kR:
      case ManifoldType::kR3:
        break;
      case ManifoldType::kS1: {
        const Eigen::Vector3d q = state.segment<3>(var.cfg_offset);
        if (std::abs(q.norm() - 1.0) > tol || std::abs(q.dot(var.s1_axis)) > tol) {
          return false;
        }
        break;
      }
      case ManifoldType::kS2: {
        const Eigen::Vector3d q = state.segment<3>(var.cfg_offset);
        const Eigen::Vector3d w = state.segment<3>(var.vel_offset);
        if (std::abs(q.norm() - 1.0) > tol || std::abs(q.dot(w)) > tol) {
          return false;
        }
        break;
      }
      case ManifoldType::kSO3: {
        const Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r(state.data() +
                                                                               var.cfg_offset);
        const double ortho_err = (r.transpose() * r - Eigen::Matrix3d::Identity()).norm();
        if (ortho_err > tol || std::abs(r.determinant() - 1.0) > tol) {
          return false;
        }
        break;
      }
    }
  }
  return true;
}

}  // namespace nonlinear_controls
