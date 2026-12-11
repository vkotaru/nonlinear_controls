#ifndef NONLINEAR_CONTROLS_CONTROLS_SO3_CLF_H_
#define NONLINEAR_CONTROLS_CONTROLS_SO3_CLF_H_

#include <Eigen/Dense>

#include <array>
#include <memory>
#include <qpOASES.hpp>

#include "controls/SO3_control.h"
#include "data_types/data_types.hpp"

namespace nonlinear_controls {

/**
 * @brief Control Lyapunov Function Quadratic Program (CLF-QP) attitude controller on \f$TSO(3)\f$.
 *
 * Solves a 4-variable QP over body angular acceleration \f$\mu \in \mathbb{R}^3\f$ and
 * CLF relaxation slack \f$\delta \in \mathbb{R}\f$:
 * \f[
 *   \min_{\mu, \delta} \frac{1}{2}\left(\|\mu\|^2 + p_\delta \delta^2\right)
 *   \quad \text{s.t.} \quad L_f V_2 + L_g V_2 \mu \le -\eta_2 V_2 + \delta.
 * \f]
 */
class SO3Clf : public SO3Controller {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  /**
   * @brief Construct CLF-QP controller with symmetric positive-definite inertia matrix @p inertia.
   * @throws std::invalid_argument if @p inertia is not symmetric positive definite.
   */
  explicit SO3Clf(const Eigen::Matrix3d& inertia);

  ~SO3Clf() override;

  using SO3Controller::init;
  using SO3Controller::run;

  /// @brief Initialize the underlying `qpOASES::SQProblem` solver.
  void init() override;

  /// @brief Log an error when called without state/desired state arguments.
  void run(double dt) override;

  /**
   * @brief Compute CLF-QP attitude control torque from @p x to @p xd.
   *
   * Automatically initializes the QP solver if @ref init() was not called previously,
   * and falls back to a clean cold init if a hotstart fails.
   *
   * @param dt Time step [s].
   * @param x Current \f$TSO(3)\f$ state.
   * @param xd Desired \f$TSO(3)\f$ state.
   * @param[out] u Computed 3D control torque [N*m].
   * @return True if the QP solved successfully, false otherwise.
   */
  bool run(double dt, const TSO3& x, const TSO3& xd, Eigen::Vector3d& u) override;

  /// @brief Return whether the most recent QP solve succeeded.
  [[nodiscard]] bool last_solve_succeeded() const { return last_solve_succeeded_; }

  /// @brief Return the Lyapunov function value \f$V_2\f$ from the most recent @ref run call.
  [[nodiscard]] double lyapunov_value() const { return v2_; }

  /// @brief Enable or disable verbose QP logging.
  void set_verbose(bool verbose) { verbose_ = verbose; }

  /// @brief Set maximum QP CPU time limit in seconds (0 disables time limit).
  void set_cpu_time_limit(double seconds);

  /**
   * @brief Configure CLF tuning parameters.
   * @param eta2 Exponential decay rate \f$\eta_2 > 0\f$.
   * @param epsilon2 Cross-term weight \f$\epsilon_2 > 0\f$.
   * @param c2 Attitude error weight \f$c_2 > 0\f$.
   * @throws std::invalid_argument if any parameter is non-positive.
   */
  void set_clf_gains(double eta2, double epsilon2, double c2);

protected:
  void create_solver();
  void print_qp_setup() const;

  Eigen::Matrix3d inertia_scaled_{Eigen::Matrix3d::Identity()};
  double min_eigval_inertia_{1.0};

  // CLF parameters and cached scalar state
  double eta2_{100.0};
  double epsilon2_{4.0};
  double c2_{20.0};
  double v2_{0.0};
  double lf_v2_{0.0};
  Eigen::Matrix<double, 1, 3> lg_v2_{Eigen::Matrix<double, 1, 3>::Zero()};

  // QP problem arrays (4 decision variables: [mu_x, mu_y, mu_z, delta], 1 CLF constraint)
  std::array<qpOASES::real_t, 16> h_{};
  std::array<qpOASES::real_t, 4> g_{};
  std::array<qpOASES::real_t, 4> a_{};
  std::array<qpOASES::real_t, 4> lb_{};
  std::array<qpOASES::real_t, 4> ub_{};
  std::array<qpOASES::real_t, 1> lba_{};
  std::array<qpOASES::real_t, 1> uba_{};
  std::array<qpOASES::real_t, 4> x_opt_{};

  std::unique_ptr<qpOASES::SQProblem> solver_;
  qpOASES::Options options_;
  qpOASES::int_t max_wsr_{1000};
  double cpu_time_limit_{0.0};
  bool solver_initialized_{false};
  bool last_solve_succeeded_{false};
  bool verbose_{false};
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_SO3_CLF_H_
