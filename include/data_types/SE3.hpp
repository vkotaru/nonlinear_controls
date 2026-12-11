#ifndef NONLINEAR_CONTROLS_DATA_TYPES_SE3_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_SE3_HPP_

#include <Eigen/Dense>

#include <sstream>

#include "data_types/SO3.hpp"

namespace nonlinear_controls {

/**
 * @brief State on the tangent bundle \f$TSE(3)\f$ (position, velocity, acceleration, attitude).
 */
class TSE3 : public TSO3 {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  TSE3() = default;
  TSE3(const TSE3&) = default;
  TSE3(TSE3&&) noexcept = default;
  TSE3& operator=(const TSE3&) = default;
  TSE3& operator=(TSE3&&) noexcept = default;
  ~TSE3() override = default;

  Eigen::Vector3d position{Eigen::Vector3d::Zero()};      ///< Inertial position [m]
  Eigen::Vector3d velocity{Eigen::Vector3d::Zero()};      ///< Inertial velocity [m/s]
  Eigen::Vector3d acceleration{Eigen::Vector3d::Zero()};  ///< Feed-forward acceleration [m/s^2]

  /// @brief Log translational and rotational state via Logger::info.
  void print() const override {
    std::ostringstream oss;
    oss << "position: " << position.transpose() << "\nvelocity: " << velocity.transpose();
    Logger::info(oss.str());
    TSO3::print();
  }

  /**
   * @brief Compute stacked 12D error \f$[e_x; e_v; e_R; e_\Omega]\f$.
   * @param other Desired \f$TSE(3)\f$ state.
   * @return 12D error vector.
   */
  [[nodiscard]] Eigen::Matrix<double, 12, 1> error(const TSE3& other) const {
    const Eigen::Vector3d pos_err = position - other.position;
    const Eigen::Vector3d vel_err = velocity - other.velocity;
    const Eigen::Vector3d rot_err = rotation.error(other.rotation);
    const Eigen::Vector3d ang_vel_err = omega - rotation.transpose() * other.rotation * other.omega;

    Eigen::Matrix<double, 12, 1> err;
    err << pos_err, vel_err, rot_err, ang_vel_err;
    return err;
  }

  /// @brief Shorthand for @ref error.
  Eigen::Matrix<double, 12, 1> operator-(const TSE3& other) const { return error(other); }

  /// @brief Extract the rotational \f$TSO(3)\f$ component including @ref d_omega.
  [[nodiscard]] TSO3 extract_tso3() const {
    TSO3 att;
    att.rotation = rotation;
    att.omega = omega;
    att.d_omega = d_omega;
    return att;
  }
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_SE3_HPP_