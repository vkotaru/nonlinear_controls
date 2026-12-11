#ifndef NONLINEAR_CONTROLS_CONTROLS_SE3_VBLMPC_H_
#define NONLINEAR_CONTROLS_CONTROLS_SE3_VBLMPC_H_

#include <Eigen/Dense>

#include "controls/SO3_vblmpc.h"
#include "controls/double_int_mpc.hpp"
#include "controls/geometric_control.h"
#include "data_types/data_types.hpp"

namespace nonlinear_controls {

/**
 * @brief Decoupled 6-DOF VBL-MPC controller on \f$TSE(3)\f$.
 *
 * Combines a 3D translational @ref DoubleIntMPC<3> with an attitude @ref SO3VblMPC.
 */
class SE3VblMPC : public GeometricController {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  /**
   * @brief Construct 6-DOF MPC controller.
   * @param is_lti Use time-invariant attitude linearization if true; LTV if false.
   * @param horizon Prediction horizon \f$N > 0\f$.
   * @param dt Discretization time step \f$\Delta t > 0\f$ [s].
   * @param mass Rigid-body mass [kg] (must be > 0).
   * @param inertia 3x3 symmetric positive-definite inertia matrix.
   * @throws std::invalid_argument on invalid parameters.
   */
  SE3VblMPC(bool is_lti, int horizon, double dt, double mass, const Eigen::Matrix3d& inertia);

  ~SE3VblMPC() override;

  using GeometricController::init;
  using GeometricController::run;

  /// @brief Initialize translational and attitude MPC components.
  void init() override;

  /// @brief Reset QP solvers for both translational and attitude MPCs.
  void reset();

  /**
   * @brief Compute 6-DOF wrench command from current state @p x to desired state @p xd.
   * @param dt Time step [s].
   * @param x Current \f$TSE(3)\f$ state.
   * @param xd Desired \f$TSE(3)\f$ state.
   * @param[out] u Computed wrench (force in N, torque in N*m).
   * @return True if both translational and attitude QPs solved successfully.
   */
  bool run(double dt, const TSE3& x, const TSE3& xd, Wrench& u);

  /// @brief Mutable access to translational position MPC.
  DoubleIntMPC<3>& position_mpc() { return pos_mpc_; }
  /// @brief Const access to translational position MPC.
  [[nodiscard]] const DoubleIntMPC<3>& position_mpc() const { return pos_mpc_; }

  /// @brief Mutable access to rotational attitude MPC.
  SO3VblMPC& attitude_mpc() { return att_mpc_; }
  /// @brief Const access to rotational attitude MPC.
  [[nodiscard]] const SO3VblMPC& attitude_mpc() const { return att_mpc_; }

  /// @brief Get rigid-body mass [kg].
  [[nodiscard]] double mass() const { return mass_; }
  /// @brief Get rigid-body inertia matrix.
  [[nodiscard]] const Eigen::Matrix3d& inertia() const { return inertia_; }

protected:
  bool is_lti_{true};
  int horizon_{5};
  double mass_{1.0};
  Eigen::Matrix3d inertia_{Eigen::Matrix3d::Identity()};
  DoubleIntMPC<3> pos_mpc_;
  SO3VblMPC att_mpc_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_SE3_VBLMPC_H_
