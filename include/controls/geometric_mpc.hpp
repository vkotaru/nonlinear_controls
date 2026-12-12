#ifndef NONLINEAR_CONTROLS_CONTROLS_GEOMETRIC_MPC_HPP_
#define NONLINEAR_CONTROLS_CONTROLS_GEOMETRIC_MPC_HPP_

#include <Eigen/Dense>

#include <optional>
#include <vector>

#include "common/discretization.hpp"
#include "controls/mpc_qpoases.hpp"
#include "dynamics/geometric_model.hpp"

namespace nonlinear_controls {

/// @brief Configuration parameters for @ref GeometricMPC.
struct GeometricMPCConfig {
  long horizon{10};
  double dt{0.02};
  DiscretizationMethod discretization{DiscretizationMethod::kZOH};
  int max_iter{10000};
  double cpu_time_limit{0.0};
  bool verbose{false};
};

/// @brief Solution returned by @ref GeometricMPC solve methods.
struct GeometricMPCResult {
  Eigen::VectorXd u0;                          ///< Optimal total physical control input [nu]
  Eigen::VectorXd delta_u_sequence;            ///< Stacked optimal input perturbations [N * nu]
  Eigen::VectorXd error_state;                 ///< Initial reduced manifold error [n_red]
  Eigen::MatrixXd predicted_error_trajectory;  ///< Predicted reduced error states [n_red x N]
};

/**
 * @brief Variation-based Model Predictive Controller for arbitrary @ref GeometricDynamicsModel
 * systems generated via `geomech`.
 *
 * Operates in minimal tangent-space error coordinates of dimension
 * `model.reduced_state_dim()`, automatically reducing \f$S^2\f$ states/velocities onto their
 * 2D orthonormal tangent planes, discretizing the continuous-time Jacobian via ZOH/RK4/Euler,
 * shifting physical input box bounds around reference inputs, and solving the condensed QP
 * with `MPCQPOases`. Supports LTI equilibrium regulation, single-point adaptive
 * re-linearization, and full LTV-horizon trajectory tracking.
 */
class GeometricMPC {
public:
  /**
   * @brief Construct controller with default @ref GeometricMPCConfig.
   * @param model Reference to dynamics model (must outlive the controller).
   */
  explicit GeometricMPC(const GeometricDynamicsModel& model);

  /**
   * @brief Construct controller with explicit @ref GeometricMPCConfig.
   * @param model Reference to dynamics model (must outlive the controller).
   * @param config Horizon, discretization, and solver options.
   * @throws std::invalid_argument on non-positive horizon/dt/max_iter or negative time limit.
   */
  GeometricMPC(const GeometricDynamicsModel& model, const GeometricMPCConfig& config);

  ~GeometricMPC() = default;

  /**
   * @brief Set MPC quadratic cost weights on reduced error states and input perturbations.
   * @param q Stage state error weight (\f$n_{\text{red}} \times n_{\text{red}}\f$).
   * @param p Terminal state error weight (\f$n_{\text{red}} \times n_{\text{red}}\f$).
   * @param r Stage input perturbation weight (\f$n_u \times n_u\f$).
   */
  void set_gains(const Eigen::MatrixXd& q, const Eigen::MatrixXd& p, const Eigen::MatrixXd& r);

  /**
   * @brief Set physical total input box constraints (\f$u_{\min} \le u \le u_{\max}\f$).
   *
   * Internally shifted around reference/equilibrium inputs during LTI and LTV QP solves.
   *
   * @throws std::invalid_argument on dimension mismatch or if any \f$u_{\min,i} > u_{\max,i}\f$.
   */
  void set_input_bounds(const Eigen::VectorXd& u_min, const Eigen::VectorXd& u_max);

  /**
   * @brief Set box constraints on the reduced manifold error state \f$\delta x\f$.
   */
  void set_error_state_bounds(const Eigen::VectorXd& err_min, const Eigen::VectorXd& err_max);

  /**
   * @brief Linearize dynamics around operating point \f$(x_{\text{eq}}, u_{\text{eq}})\f$,
   * discretize via @ref GeometricMPCConfig::discretization, and construct the LTI QP matrices.
   *
   * @throws std::invalid_argument on dimension mismatch.
   * @throws std::runtime_error if the reduced linearization is singular.
   */
  void linearize_at(const Eigen::VectorXd& x_eq, const Eigen::VectorXd& u_eq);

  /**
   * @brief Solve LTI MPC about the operating point cached by @ref linearize_at().
   * @throws std::logic_error if @ref linearize_at() has not been called yet.
   * @throws std::invalid_argument if @p state has wrong size.
   */
  [[nodiscard]] std::optional<GeometricMPCResult> solve(const Eigen::VectorXd& state);

  /**
   * @brief Adaptive single-point MPC: linearize about @p (x_ref, u_ref), construct LTI QP, and
   * solve for current @p state.
   */
  [[nodiscard]] std::optional<GeometricMPCResult> solve(const Eigen::VectorXd& state,
                                                        const Eigen::VectorXd& x_ref,
                                                        const Eigen::VectorXd& u_ref);

  /**
   * @brief True LTV-horizon trajectory-tracking MPC along reference states and inputs.
   *
   * Linearizes and discretizes at each horizon step \f$k = 0 \dots N-1\f$ (including moving
   * \f$S^2\f$ tangent-basis corrections and coordinate-axis crease alignment), shifts input
   * constraints to \f$[u_{\min} - u_{\text{ref},k}, u_{\max} - u_{\text{ref},k}]\f$, and solves
   * the resulting time-varying condensed QP.
   *
   * @param state Current full manifold state vector.
   * @param x_ref_traj Reference state sequence of length \f$N\f$ or \f$N + 1\f$.
   * @param u_ref_traj Reference input sequence of length \f$N\f$.
   * @throws std::invalid_argument on sequence length or vector dimension mismatch.
   */
  [[nodiscard]] std::optional<GeometricMPCResult> solve_trajectory(
      const Eigen::VectorXd& state, const std::vector<Eigen::VectorXd>& x_ref_traj,
      const std::vector<Eigen::VectorXd>& u_ref_traj);

  /// @brief Reset the underlying active-set QP solver state.
  void reset();

  /// @brief Access associated dynamics model.
  [[nodiscard]] const GeometricDynamicsModel& model() const { return model_; }
  /// @brief Access controller configuration.
  [[nodiscard]] const GeometricMPCConfig& config() const { return config_; }
  /// @brief Return last discretized state transition matrix \f$A_d\f$ (step 0 in LTV mode).
  [[nodiscard]] const Eigen::MatrixXd& last_a_d() const { return last_a_d_; }
  /// @brief Return last discretized input matrix \f$B_d\f$ (step 0 in LTV mode).
  [[nodiscard]] const Eigen::MatrixXd& last_b_d() const { return last_b_d_; }
  /// @brief Return whether @ref linearize_at() has initialized an LTI operating point.
  [[nodiscard]] bool is_linearized() const { return lti_linearized_; }

private:
  static GeometricMPCConfig validate_config(const GeometricMPCConfig& config);

  const GeometricDynamicsModel& model_;
  GeometricMPCConfig config_;
  MPCQPOases solver_;

  Eigen::VectorXd u_min_;
  Eigen::VectorXd u_max_;

  bool lti_linearized_{false};
  Eigen::VectorXd x_eq_;
  Eigen::VectorXd u_eq_;
  std::vector<Eigen::Matrix<double, 3, 2>> s2_bases_;
  Eigen::MatrixXd last_a_d_;
  Eigen::MatrixXd last_b_d_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_GEOMETRIC_MPC_HPP_
