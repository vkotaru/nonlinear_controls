#ifndef NONLINEAR_CONTROLS_COMMON_FLATNESS_H_
#define NONLINEAR_CONTROLS_COMMON_FLATNESS_H_

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "common/constants.h"
#include "common/utils.hpp"
#include "data_types/SE3.hpp"

namespace nonlinear_controls {

/// @brief Differentially flat quadrotor output and its required time derivatives.
///
/// Uses the repository +Z-up world convention (`e3 = [0, 0, 1]^T`), where hover thrust aligns
/// with `+R * e3` to oppose gravity `-g * e3`.
struct FlatOutput {
  Eigen::Vector3d position = Eigen::Vector3d::Zero();
  Eigen::Vector3d velocity = Eigen::Vector3d::Zero();
  Eigen::Vector3d acceleration = Eigen::Vector3d::Zero();
  Eigen::Vector3d jerk = Eigen::Vector3d::Zero();
  Eigen::Vector3d snap = Eigen::Vector3d::Zero();
  double yaw = 0.0;
  double yaw_rate = 0.0;
  double yaw_acceleration = 0.0;
};

/// @brief Physical quadrotor parameters for differential flatness conversion.
struct FlatQuadrotorParams {
  double mass = 1.0;
  double gravity = constants::kGravity;
  Eigen::Matrix3d inertia = Eigen::Matrix3d::Identity();
  Eigen::Vector3d e3 = constants::kE3;
};

/// @brief Unit vector and its first two time derivatives `u`, `u_dot`, `u_ddot`.
struct UnitVectorDerivatives {
  Eigen::Vector3d unit = Eigen::Vector3d::UnitZ();
  Eigen::Vector3d dot = Eigen::Vector3d::Zero();
  Eigen::Vector3d ddot = Eigen::Vector3d::Zero();
};

/// @brief Quadrotor trajectory state and control input recovered via differential flatness.
struct FlatState {
  static constexpr int kQuadrotorStateDim = 18;

  TSE3 se3;
  Eigen::Vector3d jerk = Eigen::Vector3d::Zero();
  Eigen::Vector3d snap = Eigen::Vector3d::Zero();
  Eigen::Vector3d force = Eigen::Vector3d::Zero();
  Eigen::Vector3d moment = Eigen::Vector3d::Zero();
  double total_thrust = 0.0;
  double yaw = 0.0;
  double yaw_rate = 0.0;
  double yaw_acceleration = 0.0;

  /// @brief Pack `[x(3), R_row_major(9), v(3), omega(3)]` matching `QuadrotorModel::pack_state`.
  [[nodiscard]] Eigen::VectorXd to_quadrotor_state() const {
    Eigen::VectorXd state(kQuadrotorStateDim);
    state.segment<3>(0) = se3.position;
    for (int row = 0; row < 3; ++row) {
      for (int col = 0; col < 3; ++col) {
        state(3 + (row * 3) + col) = se3.rotation(row, col);
      }
    }
    state.segment<3>(12) = se3.velocity;
    state.segment<3>(15) = se3.omega;
    return state;
  }

  /// @brief Pack `[total_thrust, moment_x, moment_y, moment_z]` matching `QuadrotorModel`.
  [[nodiscard]] Eigen::Vector4d to_quadrotor_input() const {
    Eigen::Vector4d input;
    input(0) = total_thrust;
    input.segment<3>(1) = moment;
    return input;
  }
};

/// @brief Compute a normalized direction vector and its first two analytical time derivatives.
/// @param vec Non-zero vector `v(t)`.
/// @param vec_dot First time derivative `v_dot(t)`.
/// @param vec_ddot Second time derivative `v_ddot(t)`.
/// @param min_norm Minimum allowed vector norm before raising a singularity error.
/// @return Unit direction `u = v / ||v||` together with `u_dot` and `u_ddot`.
/// @throws std::invalid_argument if inputs are non-finite or `min_norm <= 0`.
/// @throws std::domain_error if `vec.norm() <= min_norm`.
inline UnitVectorDerivatives unit_vector_derivatives(const Eigen::Vector3d& vec,
                                                     const Eigen::Vector3d& vec_dot,
                                                     const Eigen::Vector3d& vec_ddot,
                                                     double min_norm = 1e-9) {
  if (!vec.allFinite() || !vec_dot.allFinite() || !vec_ddot.allFinite()) {
    throw std::invalid_argument(
        "unit_vector_derivatives: input vectors must contain finite values");
  }
  if (!std::isfinite(min_norm) || min_norm <= 0.0) {
    throw std::invalid_argument("unit_vector_derivatives: min_norm must be finite and positive");
  }

  const double norm = vec.norm();
  if (norm <= min_norm) {
    throw std::domain_error("unit_vector_derivatives: vector norm is singular (near zero)");
  }

  const Eigen::Vector3d unit = vec / norm;
  const Eigen::Matrix3d proj = Eigen::Matrix3d::Identity() - (unit * unit.transpose());
  const Eigen::Vector3d dot = (proj * vec_dot) / norm;
  const double norm_dot = unit.dot(vec_dot);
  const Eigen::Vector3d ddot =
      ((proj * vec_ddot) / norm) - (((2.0 * norm_dot) / norm) * dot) - (dot.squaredNorm() * unit);

  return UnitVectorDerivatives{unit, dot, ddot};
}

/// @brief Convert differentially flat quadrotor outputs into full `TSE3` state and wrench inputs.
/// @param flat Flat output position..snap and yaw..yaw_acceleration.
/// @param params Quadrotor mass, gravity, positive-definite symmetric inertia, and `+Z` axis.
/// @return Full state (`TSE3` pose, body rates, angular acceleration) and `[f, M]` wrench inputs.
/// @throws std::invalid_argument if physical parameters or flat outputs are invalid/non-finite.
/// @throws std::domain_error at zero-thrust (`||f_vec|| == 0`) or collinear-heading (`b3 x b1c ==
/// 0`) singularities.
inline FlatState flat2state(const FlatOutput& flat, const FlatQuadrotorParams& params) {
  static constexpr double kMinNorm = 1e-9;
  static constexpr double kSymmetryTol = 1e-9;

  if (!std::isfinite(params.mass) || params.mass <= 0.0) {
    throw std::invalid_argument("flat2state: mass must be finite and strictly positive");
  }
  if (!std::isfinite(params.gravity) || params.gravity < 0.0) {
    throw std::invalid_argument("flat2state: gravity must be finite and non-negative");
  }
  if (!params.e3.allFinite() || params.e3.norm() <= kMinNorm) {
    throw std::invalid_argument("flat2state: e3 must be finite and non-zero");
  }
  if (!params.inertia.allFinite()) {
    throw std::invalid_argument("flat2state: inertia matrix must be finite");
  }
  const double sym_err = (params.inertia - params.inertia.transpose()).cwiseAbs().maxCoeff();
  const double sym_scale = std::max(1.0, params.inertia.norm());
  if (sym_err > kSymmetryTol * sym_scale) {
    throw std::invalid_argument("flat2state: inertia matrix must be symmetric");
  }
  const Eigen::Matrix3d sym_inertia = 0.5 * (params.inertia + params.inertia.transpose());
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(sym_inertia);
  if (eig.info() != Eigen::Success || eig.eigenvalues().minCoeff() <= 0.0) {
    throw std::invalid_argument("flat2state: inertia matrix must be positive definite");
  }

  if (!flat.position.allFinite() || !flat.velocity.allFinite() || !flat.acceleration.allFinite() ||
      !flat.jerk.allFinite() || !flat.snap.allFinite() || !std::isfinite(flat.yaw) ||
      !std::isfinite(flat.yaw_rate) || !std::isfinite(flat.yaw_acceleration)) {
    throw std::invalid_argument("flat2state: flat output fields must all be finite");
  }

  const Eigen::Vector3d e3_unit = params.e3.normalized();
  const Eigen::Vector3d force = params.mass * (flat.acceleration + (params.gravity * e3_unit));
  const Eigen::Vector3d force_dot = params.mass * flat.jerk;
  const Eigen::Vector3d force_ddot = params.mass * flat.snap;

  const UnitVectorDerivatives b3 = unit_vector_derivatives(force, force_dot, force_ddot, kMinNorm);

  const double c_psi = std::cos(flat.yaw);
  const double s_psi = std::sin(flat.yaw);
  const Eigen::Vector3d b1c(c_psi, s_psi, 0.0);
  const Eigen::Vector3d b1c_dot(-flat.yaw_rate * s_psi, flat.yaw_rate * c_psi, 0.0);
  const Eigen::Vector3d b1c_ddot(
      -(flat.yaw_rate * flat.yaw_rate * c_psi) - (flat.yaw_acceleration * s_psi),
      -(flat.yaw_rate * flat.yaw_rate * s_psi) + (flat.yaw_acceleration * c_psi), 0.0);

  const Eigen::Vector3d c_vec = b3.unit.cross(b1c);
  const Eigen::Vector3d c_dot = b3.dot.cross(b1c) + b3.unit.cross(b1c_dot);
  const Eigen::Vector3d c_ddot =
      b3.ddot.cross(b1c) + (2.0 * b3.dot.cross(b1c_dot)) + b3.unit.cross(b1c_ddot);

  const UnitVectorDerivatives b2 = unit_vector_derivatives(c_vec, c_dot, c_ddot, kMinNorm);

  const Eigen::Vector3d b1 = b2.unit.cross(b3.unit);
  const Eigen::Vector3d b1_dot = b2.dot.cross(b3.unit) + b2.unit.cross(b3.dot);
  const Eigen::Vector3d b1_ddot =
      b2.ddot.cross(b3.unit) + (2.0 * b2.dot.cross(b3.dot)) + b2.unit.cross(b3.ddot);

  Eigen::Matrix3d rot;
  rot.col(0) = b1;
  rot.col(1) = b2.unit;
  rot.col(2) = b3.unit;

  Eigen::Matrix3d rot_dot;
  rot_dot.col(0) = b1_dot;
  rot_dot.col(1) = b2.dot;
  rot_dot.col(2) = b3.dot;

  Eigen::Matrix3d rot_ddot;
  rot_ddot.col(0) = b1_ddot;
  rot_ddot.col(1) = b2.ddot;
  rot_ddot.col(2) = b3.ddot;

  const Eigen::Matrix3d omega_hat_raw = rot.transpose() * rot_dot;
  const Eigen::Vector3d omega = utils::vee(0.5 * (omega_hat_raw - omega_hat_raw.transpose()));
  const Eigen::Matrix3d rot_t_ddot = rot.transpose() * rot_ddot;
  const Eigen::Vector3d omega_dot = utils::vee(0.5 * (rot_t_ddot - rot_t_ddot.transpose()));

  const double thrust = force.dot(b3.unit);
  const Eigen::Vector3d moment = (sym_inertia * omega_dot) + omega.cross(sym_inertia * omega);

  FlatState result;
  result.se3.position = flat.position;
  result.se3.velocity = flat.velocity;
  result.se3.acceleration = flat.acceleration;
  result.se3.rotation = SO3(rot);
  result.se3.omega = omega;
  result.se3.d_omega = omega_dot;
  result.jerk = flat.jerk;
  result.snap = flat.snap;
  result.force = force;
  result.moment = moment;
  result.total_thrust = thrust;
  result.yaw = flat.yaw;
  result.yaw_rate = flat.yaw_rate;
  result.yaw_acceleration = flat.yaw_acceleration;
  return result;
}

/// @brief Overload of `flat2state` using default `FlatQuadrotorParams`.
inline FlatState flat2state(const FlatOutput& flat) {
  return flat2state(flat, FlatQuadrotorParams{});
}

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_COMMON_FLATNESS_H_
