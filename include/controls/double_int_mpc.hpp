#ifndef NONLINEAR_CONTROLS_CONTROLS_DOUBLE_INT_MPC_HPP_
#define NONLINEAR_CONTROLS_CONTROLS_DOUBLE_INT_MPC_HPP_

#include <Eigen/Dense>

#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "common/constants.h"
#include "common/log.hpp"
#include "controls/mpc_qpoases.hpp"

namespace nonlinear_controls {

/**
 * @brief Discrete-time double-integrator translational MPC in \f$\mathbb{R}^{\text{Dim}}\f$.
 *
 * State is \f$x = [p; v] \in \mathbb{R}^{2 \cdot \text{Dim}}\f$ and input is
 * \f$u = a \in \mathbb{R}^{\text{Dim}}\f$, with dynamics
 * \f$p_{k+1} = p_k + \Delta t v_k + \frac{1}{2}\Delta t^2 a_k\f$,
 * \f$v_{k+1} = v_k + \Delta t a_k\f$.
 *
 * @tparam Dim Spatial dimension (> 0), e.g., 1, 2, or 3.
 */
template <unsigned int Dim>
class DoubleIntMPC {
  static_assert(Dim > 0, "DoubleIntMPC spatial dimension Dim must be positive");

public:
  static constexpr int kDim = static_cast<int>(Dim);

  /**
   * @brief Construct a double-integrator MPC controller.
   * @param horizon Prediction horizon \f$N > 0\f$.
   * @param dt Discretization time step \f$\Delta t > 0\f$ [s].
   * @throws std::invalid_argument if @p horizon <= 0 or @p dt <= 0.
   */
  DoubleIntMPC(int horizon, double dt)
      : horizon_(validate_horizon(horizon)),
        nx_(2 * static_cast<long>(Dim)),
        nu_(static_cast<long>(Dim)),
        dt_(validate_dt(dt)) {
    mpc_solver_ = std::make_unique<MPCQPOases>(horizon_, nx_, nu_);

    // Discrete-time double integrator dynamics: x_{k+1} = A x_k + B u_k
    a_ = MatrixXd::Identity(nx_, nx_);
    a_.topRightCorner(kDim, kDim) += dt_ * Eigen::Matrix<double, kDim, kDim>::Identity();
    b_ = MatrixXd::Zero(nx_, nu_);
    b_.topRows(kDim) = 0.5 * dt_ * dt_ * Eigen::Matrix<double, kDim, kDim>::Identity();
    b_.bottomRows(kDim) = dt_ * Eigen::Matrix<double, kDim, kDim>::Identity();
    mpc_solver_->init_dynamics(a_, b_);

    // Default stage, terminal, and input cost weights
    q_ = MatrixXd::Zero(nx_, nx_);
    q_.topLeftCorner(kDim, kDim) = 1000.0 * Eigen::Matrix<double, kDim, kDim>::Identity();
    q_.bottomRightCorner(kDim, kDim) = 100.0 * Eigen::Matrix<double, kDim, kDim>::Identity();

    p_ = MatrixXd::Zero(nx_, nx_);
    p_.topLeftCorner(kDim, kDim) = 8.1314e4 * Eigen::Matrix<double, kDim, kDim>::Identity();
    p_.topRightCorner(kDim, kDim) = 0.6327e4 * Eigen::Matrix<double, kDim, kDim>::Identity();
    p_.bottomLeftCorner(kDim, kDim) = 0.6327e4 * Eigen::Matrix<double, kDim, kDim>::Identity();
    p_.bottomRightCorner(kDim, kDim) = 0.2606e4 * Eigen::Matrix<double, kDim, kDim>::Identity();

    r_ = Eigen::Matrix<double, kDim, kDim>::Identity();
    mpc_solver_->set_gains(q_, p_, r_);

    // Default state and acceleration bounds
    input_lb_ = VectorXd::Constant(nu_, -constants::kGravity);
    input_ub_ = VectorXd::Constant(nu_, constants::kGravity);
    state_lb_ = VectorXd::Constant(nx_, -100.0);
    state_ub_ = VectorXd::Constant(nx_, 100.0);
    mpc_solver_->set_input_bounds(input_lb_, input_ub_);
    mpc_solver_->set_state_bounds(state_lb_, state_ub_);

    mpc_solver_->construct();
  }

  ~DoubleIntMPC() = default;

  /// @brief Set MPC quadratic cost weights (call construct() afterwards).
  void set_gains(const MatrixXd& q, const MatrixXd& p, const MatrixXd& r) {
    mpc_solver_->set_gains(q, p, r);
    q_ = q;
    p_ = p;
    r_ = r;
    if (verbose_) {
      std::ostringstream oss;
      oss << "DoubleIntMPC: setting gains\nQ:\n" << q << "\nP:\n" << p << "\nR:\n" << r;
      Logger::info(oss.str());
    }
  }

  /// @brief Set acceleration input box bounds (call construct() afterwards).
  void set_input_bounds(const VectorXd& lb, const VectorXd& ub) {
    mpc_solver_->set_input_bounds(lb, ub);
    input_lb_ = lb;
    input_ub_ = ub;
  }

  /// @brief Set state box bounds (call construct() afterwards).
  void set_state_bounds(const VectorXd& lb, const VectorXd& ub) {
    mpc_solver_->set_state_bounds(lb, ub);
    state_lb_ = lb;
    state_ub_ = ub;
  }

  /// @brief Recompute condensed QP matrices after modifying gains or bounds.
  void construct() { mpc_solver_->construct(); }

  /// @brief Reset the underlying QP solver state.
  void reset() { mpc_solver_->reset(); }

  /// @brief Enable or disable verbose logging.
  void set_verbose(bool verbose) {
    verbose_ = verbose;
    mpc_solver_->set_verbose(verbose);
  }

  /**
   * @brief Compute optimal control input regulating @p err_state to zero.
   * @param err_state Error state vector of size @ref state_dim().
   * @return First control input \f$u_0^* \in \mathbb{R}^{\text{Dim}}\f$ or `std::nullopt`.
   */
  std::optional<VectorXd> run(const VectorXd& err_state) {
    const auto solution = mpc_solver_->run(err_state);
    if (!solution.has_value()) {
      return std::nullopt;
    }
    return VectorXd(solution->topRows(nu_));
  }

  /**
   * @brief Compute optimal control input driving @p state toward @p goal_state.
   * @param state Current state vector of size @ref state_dim().
   * @param goal_state Target state vector of size @ref state_dim().
   * @return First control input \f$u_0^* \in \mathbb{R}^{\text{Dim}}\f$ or `std::nullopt`.
   */
  std::optional<VectorXd> run(const VectorXd& state, const VectorXd& goal_state) {
    const auto solution = mpc_solver_->run(state, goal_state);
    if (!solution.has_value()) {
      return std::nullopt;
    }
    return VectorXd(solution->topRows(nu_));
  }

  /// @brief Propagate one discrete step \f$x_{k+1} = A x_k + B u_k\f$.
  [[nodiscard]] VectorXd update_state(const VectorXd& state, const VectorXd& input) const {
    if (state.size() != nx_ || input.size() != nu_) {
      throw std::invalid_argument("DoubleIntMPC::update_state: state or input size mismatch");
    }
    return a_ * state + b_ * input;
  }

  /// @brief Get discrete state transition matrix \f$A\f$.
  [[nodiscard]] const MatrixXd& a() const { return a_; }
  /// @brief Get discrete input matrix \f$B\f$.
  [[nodiscard]] const MatrixXd& b() const { return b_; }
  /// @brief Get prediction horizon.
  [[nodiscard]] int horizon() const { return horizon_; }
  /// @brief Get state dimension (\f$2 \cdot \text{Dim}\f$).
  [[nodiscard]] long state_dim() const { return nx_; }
  /// @brief Get input dimension (\f$\text{Dim}\f$).
  [[nodiscard]] long input_dim() const { return nu_; }
  /// @brief Get discretization time step [s].
  [[nodiscard]] double dt() const { return dt_; }

private:
  static int validate_horizon(int horizon) {
    if (horizon <= 0) {
      throw std::invalid_argument("DoubleIntMPC: horizon must be positive");
    }
    return horizon;
  }

  static double validate_dt(double dt) {
    if (dt <= 0.0) {
      throw std::invalid_argument("DoubleIntMPC: dt must be positive");
    }
    return dt;
  }

  int horizon_;
  long nx_;
  long nu_;
  double dt_;
  bool verbose_{false};

  std::unique_ptr<MPCQPOases> mpc_solver_;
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

#endif  // NONLINEAR_CONTROLS_CONTROLS_DOUBLE_INT_MPC_HPP_
