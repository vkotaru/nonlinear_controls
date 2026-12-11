#ifndef NONLINEAR_CONTROLS_DATA_TYPES_DATA_TYPES_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_DATA_TYPES_HPP_

#include <Eigen/Dense>

#include <utility>

#include "data_types/S2.hpp"
#include "data_types/SE3.hpp"
#include "data_types/SO3.hpp"
#include "data_types/manifolds.hpp"

namespace nonlinear_controls {

/**
 * @brief PID controller gains container.
 *
 * Stores proportional (kp), derivative (kd), and integral (ki) gains
 * as 3D vectors for use in geometric controllers.
 */
class Gains {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  Gains() = default;

  /// @brief Construct gains with explicit proportional, derivative, and optional integral terms.
  Gains(Eigen::Vector3d kp, Eigen::Vector3d kd, Eigen::Vector3d ki = Eigen::Vector3d::Zero())
      : kp_(std::move(kp)), kd_(std::move(kd)), ki_(std::move(ki)) {}

  ~Gains() = default;

  /// @brief Get proportional gains.
  [[nodiscard]] const Eigen::Vector3d& kp() const { return kp_; }
  /// @brief Get integral gains.
  [[nodiscard]] const Eigen::Vector3d& ki() const { return ki_; }
  /// @brief Get derivative gains.
  [[nodiscard]] const Eigen::Vector3d& kd() const { return kd_; }

  /// @brief Set proportional gains.
  void set_kp(const Eigen::Vector3d& kp) { kp_ = kp; }
  /// @brief Set integral gains.
  void set_ki(const Eigen::Vector3d& ki) { ki_ = ki; }
  /// @brief Set derivative gains.
  void set_kd(const Eigen::Vector3d& kd) { kd_ = kd; }

private:
  Eigen::Vector3d kp_{Eigen::Vector3d::Zero()};  ///< Proportional gains
  Eigen::Vector3d kd_{Eigen::Vector3d::Zero()};  ///< Derivative gains
  Eigen::Vector3d ki_{Eigen::Vector3d::Zero()};  ///< Integral gains
};

/**
 * @brief 6-DOF wrench (force + torque) container.
 *
 * Represents a spatial force consisting of a 3D force vector
 * and a 3D torque vector, commonly used in rigid body dynamics.
 */
class Wrench {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  Wrench() = default;
  ~Wrench() = default;

  Eigen::Vector3d force{Eigen::Vector3d::Zero()};   ///< Linear force vector [N]
  Eigen::Vector3d torque{Eigen::Vector3d::Zero()};  ///< Torque/moment vector [N*m]

  /// @brief Reset force and torque to zero.
  void reset() {
    force.setZero();
    torque.setZero();
  }

  /// @brief Get wrench as 6x1 vector [force; torque].
  [[nodiscard]] Eigen::Matrix<double, 6, 1> to_vector() const {
    Eigen::Matrix<double, 6, 1> vec;
    vec << force, torque;
    return vec;
  }

  /// @brief Get wrench as 6x1 vector [force; torque].
  Eigen::Matrix<double, 6, 1> operator()() const { return to_vector(); }
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_DATA_TYPES_HPP_
