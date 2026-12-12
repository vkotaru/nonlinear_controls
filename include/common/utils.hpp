#ifndef NONLINEAR_CONTROLS_COMMON_UTILS_HPP_
#define NONLINEAR_CONTROLS_COMMON_UTILS_HPP_

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>

#include "common/constants.h"

namespace nonlinear_controls::utils {

/**
 * @brief Return elapsed monotonic time in microseconds since first call.
 * @return Elapsed microseconds.
 */
inline std::uint64_t get_current_time() {
  static const auto kStartTime = std::chrono::steady_clock::now();
  const auto micros = std::chrono::duration_cast<std::chrono::microseconds>(
      std::chrono::steady_clock::now() - kStartTime);
  return static_cast<std::uint64_t>(std::max<std::int64_t>(0, micros.count()));
}

/**
 * @brief Compute the skew-symmetric hat map \f$\hat{v} \in \mathfrak{so}(3)\f$ of a 3D vector.
 * @param vec Input 3D vector.
 * @return 3x3 skew-symmetric matrix satisfying \f$\hat{v} w = v \times w\f$.
 */
inline Eigen::Matrix3d hat(const Eigen::Vector3d& vec) {
  Eigen::Matrix3d mat;
  mat << 0.0, -vec(2), vec(1), vec(2), 0.0, -vec(0), -vec(1), vec(0), 0.0;
  return mat;
}

/**
 * @brief Compute the inverse hat (vee) map from a skew-symmetric 3x3 matrix to \f$\mathbb{R}^3\f$.
 * @param mat 3x3 skew-symmetric matrix.
 * @return Extracted 3D vector.
 */
inline Eigen::Vector3d vee(const Eigen::Matrix3d& mat) {
  return {mat(2, 1), mat(0, 2), mat(1, 0)};
}

/**
 * @brief Elementary rotation matrix around the X axis.
 * @param roll Roll angle [rad].
 * @return 3x3 rotation matrix \f$R_x(\text{roll})\f$.
 */
inline Eigen::Matrix3d rotm_x(double roll) {
  const double c = std::cos(roll);
  const double s = std::sin(roll);
  Eigen::Matrix3d r;
  r << 1.0, 0.0, 0.0, 0.0, c, -s, 0.0, s, c;
  return r;
}

/**
 * @brief Elementary rotation matrix around the Y axis.
 * @param pitch Pitch angle [rad].
 * @return 3x3 rotation matrix \f$R_y(\text{pitch})\f$.
 */
inline Eigen::Matrix3d rotm_y(double pitch) {
  const double c = std::cos(pitch);
  const double s = std::sin(pitch);
  Eigen::Matrix3d r;
  r << c, 0.0, s, 0.0, 1.0, 0.0, -s, 0.0, c;
  return r;
}

/**
 * @brief Elementary rotation matrix around the Z axis.
 * @param yaw Yaw angle [rad].
 * @return 3x3 rotation matrix \f$R_z(\text{yaw})\f$.
 */
inline Eigen::Matrix3d rotm_z(double yaw) {
  const double c = std::cos(yaw);
  const double s = std::sin(yaw);
  Eigen::Matrix3d r;
  r << c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0;
  return r;
}

/**
 * @brief Construct a rotation matrix from intrinsic Z-Y-X (yaw, pitch, roll) Euler angles.
 * @param euler_zyx Vector [yaw, pitch, roll] in radians.
 * @return 3x3 rotation matrix \f$R_z(\psi) R_y(\theta) R_x(\phi)\f$.
 */
inline Eigen::Matrix3d rotm_zyx(const Eigen::Vector3d& euler_zyx) {
  return rotm_z(euler_zyx(0)) * rotm_y(euler_zyx(1)) * rotm_x(euler_zyx(2));
}

/**
 * @brief Construct a rotation matrix from intrinsic X-Y-Z (roll, pitch, yaw) Euler angles.
 * @param euler_xyz Vector [roll, pitch, yaw] in radians.
 * @return 3x3 rotation matrix \f$R_x(\phi) R_y(\theta) R_z(\psi)\f$.
 */
inline Eigen::Matrix3d rotm_xyz(const Eigen::Vector3d& euler_xyz) {
  return rotm_x(euler_xyz(0)) * rotm_y(euler_xyz(1)) * rotm_z(euler_xyz(2));
}

/**
 * @brief Extract Z-Y-X Euler angles [yaw, pitch, roll] from a rotation matrix.
 *
 * Clamps \f$-R_{2,0}\f$ to \f$[-1, 1]\f$ and handles gimbal lock (\f$|\theta| \approx \pi/2\f$)
 * by setting roll = 0 and solving for yaw.
 *
 * @param r 3x3 rotation matrix.
 * @return Vector [yaw, pitch, roll] in radians.
 */
inline Eigen::Vector3d rotm_to_zyx_euler_angles(const Eigen::Matrix3d& r) {
  const double sin_pitch = std::clamp(-r(2, 0), -1.0, 1.0);
  const double pitch = std::asin(sin_pitch);

  double yaw = 0.0;
  double roll = 0.0;
  if (std::abs(sin_pitch) >= 1.0 - 1.0e-10) {
    yaw = std::atan2(-r(0, 1), r(1, 1));
    roll = 0.0;
  } else {
    yaw = std::atan2(r(1, 0), r(0, 0));
    roll = std::atan2(r(2, 1), r(2, 2));
  }
  return {yaw, pitch, roll};
}

/**
 * @brief Construct a 4x4 homogeneous transformation matrix from rotation and position.
 * @param r 3x3 rotation matrix.
 * @param pos 3D translation vector.
 * @return 4x4 SE(3) homogeneous matrix.
 */
inline Eigen::Matrix4d get_transform_matrix(const Eigen::Matrix3d& r, const Eigen::Vector3d& pos) {
  Eigen::Matrix4d t = Eigen::Matrix4d::Identity();
  t.block<3, 3>(0, 0) = r;
  t.block<3, 1>(0, 3) = pos;
  return t;
}

/**
 * @brief Convert intrinsic X-Y-Z Euler angles to intrinsic Z-Y-X Euler angles.
 * @param rpy Vector [roll, pitch, yaw] in X-Y-Z convention.
 * @return Vector [yaw, pitch, roll] in Z-Y-X convention.
 */
inline Eigen::Vector3d euler_angle_xyz_to_zyx(const Eigen::Vector3d& rpy) {
  return rotm_to_zyx_euler_angles(rotm_xyz(rpy));
}

/**
 * @brief Exponential map \f$\exp(\hat{\omega}) \in SO(3)\f$ via Rodrigues' formula.
 * @param omega Axis-angle rotation vector [rad].
 * @return 3x3 rotation matrix.
 */
inline Eigen::Matrix3d exp_so3(const Eigen::Vector3d& omega) {
  const double theta = omega.norm();
  const Eigen::Matrix3d k = hat(omega);
  if (theta < 1.0e-8) {
    return Eigen::Matrix3d::Identity() + k + 0.5 * (k * k);
  }
  const double sin_over_theta = std::sin(theta) / theta;
  const double one_minus_cos_over_theta_sq = (1.0 - std::cos(theta)) / (theta * theta);
  return Eigen::Matrix3d::Identity() + sin_over_theta * k + one_minus_cos_over_theta_sq * (k * k);
}

/**
 * @brief Logarithm map \f$\log(R)^\vee \in \mathbb{R}^3\f$ from \f$SO(3)\f$ to axis-angle.
 *
 * Numerically stable at identity (\f$\theta \to 0\f$) and \f$\theta \to \pi\f$.
 *
 * @param r 3x3 rotation matrix in \f$SO(3)\f$.
 * @return Axis-angle rotation vector \f$\theta \in \mathbb{R}^3\f$ such that
 * \f$\exp(\hat{\theta}) = R\f$.
 */
[[nodiscard]] inline Eigen::Vector3d log_so3(const Eigen::Matrix3d& r) {
  static constexpr double kPi = 3.14159265358979323846;
  const Eigen::Vector3d skew_vec = vee(r - r.transpose());
  const double skew_norm = skew_vec.norm();
  const double theta = std::atan2(skew_norm, r.trace() - 1.0);

  if (theta < 1.0e-7) {
    return 0.5 * (1.0 + (theta * theta) / 6.0) * skew_vec;
  }

  if (kPi - theta < 1.0e-5) {
    const Eigen::Matrix3d sym = 0.25 * (r + r.transpose()) + 0.5 * Eigen::Matrix3d::Identity();
    int max_idx = 0;
    if (sym(1, 1) > sym(max_idx, max_idx)) {
      max_idx = 1;
    }
    if (sym(2, 2) > sym(max_idx, max_idx)) {
      max_idx = 2;
    }
    Eigen::Vector3d axis = sym.col(max_idx);
    const double axis_norm = axis.norm();
    axis = (axis_norm > 1.0e-12) ? Eigen::Vector3d(axis / axis_norm) : Eigen::Vector3d::UnitX();
    if (skew_norm > 1.0e-12 && skew_vec.dot(axis) < 0.0) {
      axis = -axis;
    }
    return theta * axis;
  }

  return (theta / skew_norm) * skew_vec;
}

/**
 * @brief Construct a deterministic right-handed orthonormal basis for \f$T_q S^2\f$.
 *
 * Returns \f$B_q = [b_1, b_2] \in \mathbb{R}^{3 \times 2}\f$ orthogonal to \f$q\f$ with
 * \f$b_1 \times b_2 = q / \|q\|\f$, matching `geomech.simulation.control.tangent_basis`.
 *
 * @param q Non-zero 3D vector whose normalized direction defines the point on \f$S^2\f$.
 * @return Orthonormal 3x2 tangent basis matrix.
 * @throws std::invalid_argument if @p q has near-zero norm.
 */
[[nodiscard]] inline Eigen::Matrix<double, 3, 2> tangent_basis(const Eigen::Vector3d& q) {
  const double norm = q.norm();
  if (norm <= 1.0e-12) {
    throw std::invalid_argument("tangent_basis: vector q must be non-zero");
  }
  const Eigen::Vector3d q_unit = q / norm;
  int min_idx = 0;
  if (std::abs(q_unit(1)) < std::abs(q_unit(min_idx))) {
    min_idx = 1;
  }
  if (std::abs(q_unit(2)) < std::abs(q_unit(min_idx))) {
    min_idx = 2;
  }
  const Eigen::Vector3d e = Eigen::Vector3d::Unit(min_idx);
  const Eigen::Vector3d b1 = (e - e.dot(q_unit) * q_unit).normalized();
  const Eigen::Vector3d b2 = q_unit.cross(b1);

  Eigen::Matrix<double, 3, 2> basis;
  basis.col(0) = b1;
  basis.col(1) = b2;
  return basis;
}

}  // namespace nonlinear_controls::utils

#endif  // NONLINEAR_CONTROLS_COMMON_UTILS_HPP_
