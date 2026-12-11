#ifndef NONLINEAR_CONTROLS_CONTROLS_SO3_CONTROL_H_
#define NONLINEAR_CONTROLS_CONTROLS_SO3_CONTROL_H_

#include <Eigen/Dense>

#include "controls/geometric_control.h"
#include "data_types/data_types.hpp"

namespace nonlinear_controls {

/**
 * @brief Geometric PD attitude tracking controller on \f$TSO(3)\f$.
 */
class SO3Controller : public GeometricController {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  /// @brief Construct with unit inertia matrix and default gains.
  SO3Controller();

  /// @brief Construct with explicit inertia matrix @p inertia and default gains.
  explicit SO3Controller(const Eigen::Matrix3d& inertia);

  ~SO3Controller() override;

  using GeometricController::init;
  using GeometricController::run;

  /// @brief Initialize controller state.
  void init() override;

  /// @brief Set the rigid-body inertia matrix.
  void init(const Eigen::Matrix3d& inertia);

  /// @brief Execute a control step using internal state (no-op unless overridden).
  virtual void run(double dt);

  /// @brief Compute attitude control torque using internal state @ref state() and desired @p xd.
  bool run(double dt, const TSO3& xd, Eigen::Vector3d& u);

  /// @brief Compute attitude control torque from current state @p x to desired state @p xd.
  virtual bool run(double dt, const TSO3& x, const TSO3& xd, Eigen::Vector3d& u);

  /// @brief Get current stored attitude state.
  [[nodiscard]] const TSO3& state() const { return state_; }
  /// @brief Set stored attitude state.
  void set_state(const TSO3& state) { state_ = state; }

  /// @brief Get rigid-body inertia matrix.
  [[nodiscard]] const Eigen::Matrix3d& inertia() const { return inertia_; }

  /// @brief Mutable access to attitude PD gains.
  Gains& gains() { return gains_; }
  /// @brief Const access to attitude PD gains.
  [[nodiscard]] const Gains& gains() const { return gains_; }
  /// @brief Set attitude PD gains.
  void set_gains(const Gains& gains) { gains_ = gains; }

protected:
  TSO3 state_;
  Eigen::Matrix3d inertia_{Eigen::Matrix3d::Identity()};
  Gains gains_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_SO3_CONTROL_H_
