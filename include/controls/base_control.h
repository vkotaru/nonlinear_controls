#ifndef NONLINEAR_CONTROLS_CONTROLS_BASE_CONTROL_H_
#define NONLINEAR_CONTROLS_CONTROLS_BASE_CONTROL_H_

#include <Eigen/Dense>

namespace nonlinear_controls {

/**
 * @brief Abstract base class for all controllers.
 *
 * Provides a common interface for controller initialization and execution.
 * Derived classes should override init() and run() to implement specific
 * control algorithms.
 */
class BaseController {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  BaseController() = default;
  BaseController(const BaseController&) = default;
  BaseController(BaseController&&) noexcept = default;
  BaseController& operator=(const BaseController&) = default;
  BaseController& operator=(BaseController&&) noexcept = default;
  virtual ~BaseController() = default;

  /// @brief Initialize controller state and parameters.
  virtual void init() {}

  /// @brief Execute one control step.
  virtual void run() {}
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_BASE_CONTROL_H_
