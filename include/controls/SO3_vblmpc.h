#ifndef NONLINEAR_CONTROLS_CONTROLS_SO3_VBLMPC_H_
#define NONLINEAR_CONTROLS_CONTROLS_SO3_VBLMPC_H_

#include <Eigen/Dense>

#include <memory>
#include <optional>

#include "controls/SO3_control.h"
#include "controls/mpc_qpoases.hpp"
#include "data_types/data_types.hpp"

namespace nonlinear_controls {

/**
 * @brief Variation-based linearized Model Predictive Control (VBL-MPC) on \f$TSO(3)\f$.
 *
 * Supports both linear time-invariant (`is_lti = true`, linearized around a fixed desired
 * angular velocity) and linear time-varying (`is_lti = false`, re-linearized at each step
 * around `xd.omega`) attitude error dynamics.
 */
class SO3VblMPC : public SO3Controller {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  /**
   * @brief Construct with default small-quadrotor inertia matrix.
   * @param is_lti Use time-invariant dynamics if true; re-linearize each step if false.
   * @param horizon Prediction horizon \f$N > 0\f$.
   * @param dt Discretization time step \f$\Delta t > 0\f$ [s].
   */
  SO3VblMPC(bool is_lti, int horizon, double dt);

  /**
   * @brief Construct with explicit symmetric positive-definite inertia matrix.
   * @param is_lti Use time-invariant dynamics if true; re-linearize each step if false.
   * @param horizon Prediction horizon \f$N > 0\f$.
   * @param dt Discretization time step \f$\Delta t > 0\f$ [s].
   * @param inertia 3x3 rigid-body inertia matrix.
   * @throws std::invalid_argument on invalid horizon, dt, or non-PD inertia.
   */
  SO3VblMPC(bool is_lti, int horizon, double dt, const Eigen::Matrix3d& inertia);

  ~SO3VblMPC() override;

  using SO3Controller::init;
  using SO3Controller::run;

  /// @brief Compute discretized linearized attitude error state matrix @p a around @p omega_d.
  void generate_dynamics(const Eigen::Vector3d& omega_d, MatrixXd& a) const;

  /// @brief Linearize dynamics around desired angular velocity @p omega_d and update MPC.
  void init_dynamics(const Eigen::Vector3d& omega_d);

  /// @brief Linearize dynamics around @p att_d.omega and update MPC.
  void init_dynamics(const TSO3& att_d);

  /// @brief Assemble condensed QP matrices from current dynamics, gains, and bounds.
  void construct();

  /// @brief Reset internal QP solver state.
  void reset();

  void init() override {}
  void run(double dt) override;

  /**
   * @brief Solve MPC directly for a 6D attitude error vector \f$[e_R; e_\Omega]\f$.
   * @return Optimal 3D feedback torque correction or `std::nullopt`.
   */
  std::optional<Eigen::Vector3d> run(const VectorXd& err_state);

  /**
   * @brief Solve MPC driving @p state toward @ref desired_state().
   * @return Optimal 3D control torque with Coriolis feedforward, or `std::nullopt`.
   */
  std::optional<Eigen::Vector3d> run(const TSO3& state);

  /**
   * @brief Compute attitude control torque from @p x to @p xd.
   * @param dt Time step [s].
   * @param x Current \f$TSO(3)\f$ state.
   * @param xd Desired \f$TSO(3)\f$ state.
   * @param[out] u Computed 3D control torque [N*m].
   * @return True if QP solved successfully, false otherwise.
   */
  bool run(double dt, const TSO3& x, const TSO3& xd, Eigen::Vector3d& u) override;

  /// @brief Set MPC stage, terminal, and input cost matrices (call construct() afterwards).
  void set_gains(const MatrixXd& q, const MatrixXd& p, const MatrixXd& r);
  /// @brief Set input box bounds (call construct() afterwards).
  void set_input_bounds(const VectorXd& lb, const VectorXd& ub);
  /// @brief Set state box bounds (call construct() afterwards).
  void set_state_bounds(const VectorXd& lb, const VectorXd& ub);

  /// @brief Set desired reference state used by single-argument @ref run(const TSO3&).
  void set_desired_state(const TSO3& state_des) { state_des_ = state_des; }
  /// @brief Get desired reference state.
  [[nodiscard]] const TSO3& desired_state() const { return state_des_; }

  /// @brief Enable or disable verbose solver logging.
  void set_verbose(bool verbose);

  /// @brief Integrate nonlinear rigid-body attitude dynamics forward by @ref dt_ using @p input.
  void update_state(TSO3& state, const Eigen::Vector3d& input) const;

protected:
  static Eigen::Matrix3d default_inertia();

  bool is_lti_{true};
  int horizon_{5};
  long nx_{6};
  long nu_{3};
  double dt_{0.005};
  bool verbose_{false};

  Eigen::Matrix3d inertia_inv_{Eigen::Matrix3d::Identity()};
  std::unique_ptr<MPCQPOases> mpc_solver_;
  TSO3 state_des_;

  MatrixXd a_;
  MatrixXd b_;
  MatrixXd q_;
  MatrixXd p_;
  MatrixXd r_;
  VectorXd state_lb_;
  VectorXd state_ub_;
  VectorXd input_lb_;
  VectorXd input_ub_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_SO3_VBLMPC_H_
