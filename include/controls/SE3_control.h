#ifndef NONLINEAR_CONTROLS_CONTROLS_SE3_CONTROL_H_
#define NONLINEAR_CONTROLS_CONTROLS_SE3_CONTROL_H_

#include <Eigen/Dense>

#include "controls/SO3_control.h"
#include "data_types/data_types.hpp"

namespace nonlinear_controls {

/**
 * @brief Geometric 6-DOF pose tracking controller on \f$TSE(3)\f$.
 *
 * Computes translational force (PD + gravity compensation + feedforward acceleration)
 * and delegates rotational torque computation to @ref SO3Controller.
 */
class SE3Controller : public SO3Controller {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  /// @brief Construct with unit mass, unit inertia, and default gains.
  SE3Controller();

  /**
   * @brief Construct with explicit inertia matrix and mass.
   * @param inertia 3x3 rigid-body inertia matrix.
   * @param mass Rigid-body mass [kg] (must be > 0).
   * @throws std::invalid_argument if @p mass <= 0.
   */
  SE3Controller(const Eigen::Matrix3d& inertia, double mass);

  ~SE3Controller() override;

  using SO3Controller::init;
  using SO3Controller::run;

  /**
   * @brief Configure inertia matrix and mass.
   * @param inertia 3x3 rigid-body inertia matrix.
   * @param mass Rigid-body mass [kg] (must be > 0).
   * @throws std::invalid_argument if @p mass <= 0.
   */
  void init(const Eigen::Matrix3d& inertia, double mass);

  /**
   * @brief Compute 6-DOF wrench command from current state @p x to desired state @p xd.
   * @param dt Time step [s].
   * @param x Current \f$TSE(3)\f$ state.
   * @param xd Desired \f$TSE(3)\f$ state.
   * @param[out] u Computed force and torque wrench.
   */
  void run(double dt, const TSE3& x, const TSE3& xd, Wrench& u);

  /// @brief Get rigid-body mass [kg].
  [[nodiscard]] double mass() const { return mass_; }

  /// @brief Mutable access to translational position/velocity PD gains.
  Gains& position_gains() { return position_gains_; }
  /// @brief Const access to translational position/velocity PD gains.
  [[nodiscard]] const Gains& position_gains() const { return position_gains_; }
  /// @brief Set translational position/velocity PD gains.
  void set_position_gains(const Gains& gains) { position_gains_ = gains; }

protected:
  double mass_{1.0};
  Gains position_gains_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_SE3_CONTROL_H_
