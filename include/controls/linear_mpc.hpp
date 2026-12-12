#ifndef NONLINEAR_CONTROLS_CONTROLS_LINEAR_MPC_HPP_
#define NONLINEAR_CONTROLS_CONTROLS_LINEAR_MPC_HPP_

#include <Eigen/Dense>

#include <optional>
#include <stdexcept>
#include <vector>

#include "common/constants.h"
#include "common/qpoases_eigen.hpp"

namespace nonlinear_controls {

using MatrixXd = Eigen::MatrixXd;
using VectorXd = Eigen::VectorXd;

/**
 * @brief Base class for discrete-time linear Model Predictive Control (MPC).
 *
 * Manages state/input dimensions, dynamics matrices \f$(A, B)\f$, stage/terminal costs
 * \f$(Q, P, R)\f$, and box bounds on state and control inputs.
 */
class LinearMPCBase {
public:
  /// @brief Container for elementwise lower/upper box bounds.
  struct Bounds {
    explicit Bounds(long dim) {
      if (dim <= 0) {
        throw std::invalid_argument("LinearMPCBase::Bounds: dimension must be positive");
      }
      lb = VectorXd::Constant(dim, -constants::kInfinity);
      ub = VectorXd::Constant(dim, constants::kInfinity);
    }

    VectorXd lb;
    VectorXd ub;
  };

  /**
   * @brief Construct MPC base with horizon and system dimensions.
   * @param horizon Prediction horizon \f$N > 0\f$.
   * @param nx State dimension \f$n_x > 0\f$.
   * @param nu Input dimension \f$n_u > 0\f$.
   * @throws std::invalid_argument if any dimension is non-positive.
   */
  LinearMPCBase(long horizon, long nx, long nu)
      : horizon_(validate_positive(horizon, "horizon")),
        nx_(validate_positive(nx, "nx")),
        nu_(validate_positive(nu, "nu")),
        q_(MatrixXd::Identity(nx_, nx_)),
        p_(MatrixXd::Identity(nx_, nx_)),
        r_(MatrixXd::Identity(nu_, nu_)),
        a_(MatrixXd::Identity(nx_, nx_)),
        b_(MatrixXd::Zero(nx_, nu_)),
        state_bounds_(nx_),
        input_bounds_(nu_),
        x0_(VectorXd::Zero(nx_)),
        x_ref_(VectorXd::Zero(nx_)) {}

  LinearMPCBase(const LinearMPCBase&) = default;
  LinearMPCBase(LinearMPCBase&&) noexcept = default;
  LinearMPCBase& operator=(const LinearMPCBase&) = default;
  LinearMPCBase& operator=(LinearMPCBase&&) noexcept = default;
  virtual ~LinearMPCBase() = default;

  /**
   * @brief Set MPC quadratic cost matrices.
   * @param q Stage state cost (\f$n_x \times n_x\f$).
   * @param p Terminal state cost (\f$n_x \times n_x\f$).
   * @param r Stage input cost (\f$n_u \times n_u\f$).
   * @throws std::invalid_argument on dimension mismatch.
   */
  virtual void set_gains(const MatrixXd& q, const MatrixXd& p, const MatrixXd& r) {
    if (q.rows() != nx_ || q.cols() != nx_) {
      throw std::invalid_argument("LinearMPCBase::set_gains: Q dimension mismatch");
    }
    if (p.rows() != nx_ || p.cols() != nx_) {
      throw std::invalid_argument("LinearMPCBase::set_gains: P dimension mismatch");
    }
    if (r.rows() != nu_ || r.cols() != nu_) {
      throw std::invalid_argument("LinearMPCBase::set_gains: R dimension mismatch");
    }
    q_ = q;
    p_ = p;
    r_ = r;
  }

  /**
   * @brief Set box constraints on control inputs (\f$\text{lb} \le u \le \text{ub}\f$).
   * @throws std::invalid_argument on dimension mismatch or if any \f$\text{lb}_i > \text{ub}_i\f$.
   */
  virtual void set_input_bounds(const VectorXd& lb, const VectorXd& ub) {
    if (lb.size() != nu_ || ub.size() != nu_) {
      throw std::invalid_argument("LinearMPCBase::set_input_bounds: dimension mismatch");
    }
    if ((lb.array() > ub.array()).any()) {
      throw std::invalid_argument("LinearMPCBase::set_input_bounds: lb must not exceed ub");
    }
    input_bounds_.lb = lb;
    input_bounds_.ub = ub;
  }

  /**
   * @brief Set box constraints on states (\f$\text{lb} \le x \le \text{ub}\f$).
   * @throws std::invalid_argument on dimension mismatch or if any \f$\text{lb}_i > \text{ub}_i\f$.
   */
  virtual void set_state_bounds(const VectorXd& lb, const VectorXd& ub) {
    if (lb.size() != nx_ || ub.size() != nx_) {
      throw std::invalid_argument("LinearMPCBase::set_state_bounds: dimension mismatch");
    }
    if ((lb.array() > ub.array()).any()) {
      throw std::invalid_argument("LinearMPCBase::set_state_bounds: lb must not exceed ub");
    }
    state_bounds_.lb = lb;
    state_bounds_.ub = ub;
  }

  /// @brief Initialize discrete-time dynamics matrices \f$x_{k+1} = A x_k + B u_k\f$.
  virtual void init_dynamics(const MatrixXd& a, const MatrixXd& b) { update_dynamics(a, b); }

  /**
   * @brief Update discrete-time dynamics matrices \f$x_{k+1} = A x_k + B u_k\f$.
   * @throws std::invalid_argument on dimension mismatch.
   */
  virtual void update_dynamics(const MatrixXd& a, const MatrixXd& b) {
    if (a.rows() != nx_ || a.cols() != nx_) {
      throw std::invalid_argument("LinearMPCBase::update_dynamics: A dimension mismatch");
    }
    if (b.rows() != nx_ || b.cols() != nu_) {
      throw std::invalid_argument("LinearMPCBase::update_dynamics: B dimension mismatch");
    }
    a_ = a;
    b_ = b;
    is_ltv_ = false;
    a_seq_.clear();
    b_seq_.clear();
    d_seq_.clear();
  }

  /**
   * @brief Set discrete-time linear time-varying (LTV) affine dynamics sequence
   * \f$x_{k+1} = A_k x_k + B_k u_k + d_k\f$ over the prediction horizon.
   *
   * @param a_seq Sequence of @ref horizon() state matrices (\f$n_x \times n_x\f$).
   * @param b_seq Sequence of @ref horizon() input matrices (\f$n_x \times n_u\f$).
   * @param d_seq Sequence of @ref horizon() affine drift vectors (\f$n_x\f$).
   * @throws std::invalid_argument on sequence length or matrix/vector dimension mismatch.
   */
  virtual void set_ltv_dynamics(const std::vector<MatrixXd>& a_seq,
                                const std::vector<MatrixXd>& b_seq,
                                const std::vector<VectorXd>& d_seq) {
    const auto expected_len = static_cast<std::size_t>(horizon_);
    if (a_seq.size() != expected_len || b_seq.size() != expected_len ||
        d_seq.size() != expected_len) {
      throw std::invalid_argument(
          "LinearMPCBase::set_ltv_dynamics: sequence lengths must match horizon");
    }
    for (std::size_t k = 0; k < expected_len; ++k) {
      if (a_seq[k].rows() != nx_ || a_seq[k].cols() != nx_) {
        throw std::invalid_argument("LinearMPCBase::set_ltv_dynamics: A_k dimension mismatch");
      }
      if (b_seq[k].rows() != nx_ || b_seq[k].cols() != nu_) {
        throw std::invalid_argument("LinearMPCBase::set_ltv_dynamics: B_k dimension mismatch");
      }
      if (d_seq[k].size() != nx_) {
        throw std::invalid_argument("LinearMPCBase::set_ltv_dynamics: d_k dimension mismatch");
      }
    }
    a_seq_ = a_seq;
    b_seq_ = b_seq;
    d_seq_ = d_seq;
    is_ltv_ = true;
  }

  /**
   * @brief Set discrete-time LTV dynamics sequence \f$x_{k+1} = A_k x_k + B_k u_k\f$ (zero drift).
   * @param a_seq Sequence of @ref horizon() state matrices (\f$n_x \times n_x\f$).
   * @param b_seq Sequence of @ref horizon() input matrices (\f$n_x \times n_u\f$).
   */
  virtual void set_ltv_dynamics(const std::vector<MatrixXd>& a_seq,
                                const std::vector<MatrixXd>& b_seq) {
    const std::vector<VectorXd> zero_d(static_cast<std::size_t>(horizon_), VectorXd::Zero(nx_));
    set_ltv_dynamics(a_seq, b_seq, zero_d);
  }

  /// @brief Assemble condensed QP matrices from current dynamics, gains, and bounds.
  virtual void construct() { throw std::logic_error("LinearMPCBase::construct not implemented"); }

  /// @brief Optional initialization from initial state @p x0.
  virtual void init(const VectorXd& x0) {
    (void)x0;
    throw std::logic_error("LinearMPCBase::init not implemented");
  }

  /// @brief Solve MPC regulating state @p x0 to zero.
  virtual std::optional<MatrixXd> run(const VectorXd& x0) {
    (void)x0;
    throw std::logic_error("LinearMPCBase::run not implemented");
  }

  /// @brief Solve MPC tracking reference state @p x_ref from current state @p x0.
  virtual std::optional<MatrixXd> run(const VectorXd& x0, const VectorXd& x_ref) {
    (void)x0;
    (void)x_ref;
    throw std::logic_error("LinearMPCBase::run not implemented");
  }

  /// @brief Update dynamics \f$(A, B)\f$ and solve MPC regulating state @p x0 to zero.
  virtual std::optional<MatrixXd> run(const VectorXd& x0, const MatrixXd& a, const MatrixXd& b) {
    (void)x0;
    (void)a;
    (void)b;
    throw std::logic_error("LinearMPCBase::run not implemented");
  }

  /// @brief Update state-dependent QP vectors for initial error state @p x0.
  virtual void update_qp_arrays(const VectorXd& x0) {
    (void)x0;
    throw std::logic_error("LinearMPCBase::update_qp_arrays not implemented");
  }

  /// @brief Print QP problem setup.
  virtual void print() const { throw std::logic_error("LinearMPCBase::print not implemented"); }

  /// @brief Compute predicted state trajectory \f$[x_1, \dots, x_N]\f$ from last solve.
  [[nodiscard]] virtual Eigen::MatrixXd state_trajectory() const {
    throw std::logic_error("LinearMPCBase::state_trajectory not implemented");
  }

  /// @brief Reset internal QP solver state.
  virtual void reset() { throw std::logic_error("LinearMPCBase::reset not implemented"); }

  /// @brief Set maximum QP working-set recalculation iterations (must be > 0).
  void set_max_iter(int max_iter) {
    if (max_iter <= 0) {
      throw std::invalid_argument("LinearMPCBase::set_max_iter: max_iter must be positive");
    }
    max_iter_ = max_iter;
  }

  /// @brief Set QP solver CPU time limit in seconds (0 disables time limit).
  void set_cpu_time_limit(double seconds) {
    if (seconds < 0.0) {
      throw std::invalid_argument(
          "LinearMPCBase::set_cpu_time_limit: seconds must be non-negative");
    }
    cpu_time_limit_ = seconds;
  }

  /// @brief Enable or disable verbose solver logging.
  void set_verbose(bool verbose) { verbose_ = verbose; }

  /// @brief Get prediction horizon \f$N\f$.
  [[nodiscard]] long horizon() const { return horizon_; }
  /// @brief Get state dimension \f$n_x\f$.
  [[nodiscard]] long state_dim() const { return nx_; }
  /// @brief Get input dimension \f$n_u\f$.
  [[nodiscard]] long input_dim() const { return nu_; }
  /// @brief Return whether time-varying horizon dynamics are active.
  [[nodiscard]] bool is_ltv() const { return is_ltv_; }

  /**
   * @brief Check whether @p x lies within configured state bounds (inclusive, within @p tol).
   */
  [[nodiscard]] bool valid_state(const VectorXd& x, double tol = 0.0) const {
    if (x.size() != nx_) {
      return false;
    }
    return (x.array() >= state_bounds_.lb.array() - tol).all() &&
           (x.array() <= state_bounds_.ub.array() + tol).all();
  }

  /**
   * @brief Check whether @p u lies within configured input bounds (inclusive, within @p tol).
   */
  [[nodiscard]] bool valid_input(const VectorXd& u, double tol = 0.0) const {
    if (u.size() != nu_) {
      return false;
    }
    return (u.array() >= input_bounds_.lb.array() - tol).all() &&
           (u.array() <= input_bounds_.ub.array() + tol).all();
  }

protected:
  static long validate_positive(long value, const char* name) {
    if (value <= 0) {
      throw std::invalid_argument(std::string("LinearMPCBase: ") + name + " must be positive");
    }
    return value;
  }

  long horizon_;
  long nx_;
  long nu_;
  long n_vars_{0};
  long n_cons_{0};

  bool qp_initialized_{false};
  bool solver_initialized_{false};
  double cpu_time_limit_{0.0};
  int max_iter_{10000};

  MatrixXd q_;
  MatrixXd p_;
  MatrixXd r_;
  MatrixXd a_;
  MatrixXd b_;

  bool is_ltv_{false};
  std::vector<MatrixXd> a_seq_;
  std::vector<MatrixXd> b_seq_;
  std::vector<VectorXd> d_seq_;

  Bounds state_bounds_;
  Bounds input_bounds_;

  bool verbose_{false};

  VectorXd x0_;
  VectorXd x_ref_;
};

/**
 * @brief Dense condensed linear MPC formulation using state substitution.
 *
 * Eliminates state variables via \f$X = S_x x_0 + S_u U + S_d\f$, yielding quadratic cost
 * \f$J(U) = U^T H U + 2 (F^T x_0 + S_u^T \bar{Q} S_d)^T U + \text{const}\f$ with
 * \f$H = S_u^T \bar{Q} S_u + \bar{R}\f$ and \f$F = S_x^T \bar{Q} S_u\f$.
 */
class LinearMPC : public LinearMPCBase {
public:
  LinearMPC(long horizon, long nx, long nu) : LinearMPCBase(horizon, nx, nu) {
    n_vars_ = horizon_ * nu_;
    n_cons_ = (horizon_ + 1) * nx_;

    sx_ = MatrixXd::Zero(n_cons_, nx_);
    su_ = MatrixXd::Zero(n_cons_, n_vars_);
    sd_ = VectorXd::Zero(n_cons_);

    q_bar_ = MatrixXd::Zero(n_cons_, n_cons_);
    r_bar_ = MatrixXd::Zero(n_vars_, n_vars_);
    refresh_block_costs();

    h_ = MatrixXd::Identity(n_vars_, n_vars_);
    f_ = MatrixXd::Zero(nx_, n_vars_);
    g_offset_ = VectorXd::Zero(n_vars_);

    u_lb_ = VectorXd::Constant(n_vars_, -constants::kInfinity);
    u_ub_ = VectorXd::Constant(n_vars_, constants::kInfinity);
    x_lb_ = VectorXd::Constant(n_cons_, -constants::kInfinity);
    x_ub_ = VectorXd::Constant(n_cons_, constants::kInfinity);
    u_array_ = VectorXd::Zero(n_vars_);
  }

  void set_input_bounds(const VectorXd& lb, const VectorXd& ub) override {
    LinearMPCBase::set_input_bounds(lb, ub);
    u_lb_ = lb.replicate(horizon_, 1);
    u_ub_ = ub.replicate(horizon_, 1);
  }

  void set_state_bounds(const VectorXd& lb, const VectorXd& ub) override {
    LinearMPCBase::set_state_bounds(lb, ub);
    x_lb_ = lb.replicate(horizon_ + 1, 1);
    x_ub_ = ub.replicate(horizon_ + 1, 1);
    has_horizon_state_bounds_ = false;
  }

  /**
   * @brief Set time-varying input box constraints stacked across the horizon
   * (\f$\text{lb} \le U \le \text{ub}\f$, size \f$N n_u\f$).
   * @throws std::invalid_argument on dimension mismatch or if any \f$\text{lb}_i > \text{ub}_i\f$.
   */
  virtual void set_horizon_input_bounds(const VectorXd& lb_stacked, const VectorXd& ub_stacked) {
    if (lb_stacked.size() != n_vars_ || ub_stacked.size() != n_vars_) {
      throw std::invalid_argument("LinearMPC::set_horizon_input_bounds: dimension mismatch");
    }
    if ((lb_stacked.array() > ub_stacked.array()).any()) {
      throw std::invalid_argument("LinearMPC::set_horizon_input_bounds: lb must not exceed ub");
    }
    u_lb_ = lb_stacked;
    u_ub_ = ub_stacked;
  }

  /**
   * @brief Set time-varying state error box constraints stacked across steps \f$0 \dots N\f$
   * (size \f$(N + 1) n_x\f$).
   * @throws std::invalid_argument on dimension mismatch or if any \f$\text{lb}_i > \text{ub}_i\f$.
   */
  virtual void set_horizon_state_bounds(const VectorXd& lb_stacked, const VectorXd& ub_stacked) {
    if (lb_stacked.size() != n_cons_ || ub_stacked.size() != n_cons_) {
      throw std::invalid_argument("LinearMPC::set_horizon_state_bounds: dimension mismatch");
    }
    if ((lb_stacked.array() > ub_stacked.array()).any()) {
      throw std::invalid_argument("LinearMPC::set_horizon_state_bounds: lb must not exceed ub");
    }
    x_lb_ = lb_stacked;
    x_ub_ = ub_stacked;
    has_horizon_state_bounds_ = true;
  }

  void set_gains(const MatrixXd& q, const MatrixXd& p, const MatrixXd& r) override {
    LinearMPCBase::set_gains(q, p, r);
    refresh_block_costs();
  }

  /// @brief Build prediction matrices \f$(S_x, S_u, S_d)\f$ and condensed cost matrices.
  void construct() override {
    sx_.setZero();
    su_.setZero();
    sd_.setZero();
    sx_.topRows(nx_).setIdentity();

    if (!is_ltv_) {
      for (long i = 0; i < horizon_; ++i) {
        sx_.block(nx_ * (i + 1), 0, nx_, nx_) = a_ * sx_.block(nx_ * i, 0, nx_, nx_);
        if (i == 0) {
          su_.block(nx_ * (i + 1), 0, nx_, nu_) = b_;
        } else {
          su_.block(nx_ * (i + 1), 0, nx_, nu_) = a_ * su_.block(nx_ * i, 0, nx_, nu_);
          su_.block(nx_ * (i + 1), nu_, nx_, nu_ * (horizon_ - 1)) =
              su_.block(nx_ * i, 0, nx_, nu_ * (horizon_ - 1));
        }
      }
    } else {
      for (long i = 0; i < horizon_; ++i) {
        const auto idx = static_cast<std::size_t>(i);
        const long row_prev = nx_ * i;
        const long row_curr = nx_ * (i + 1);
        sx_.block(row_curr, 0, nx_, nx_) = a_seq_[idx] * sx_.block(row_prev, 0, nx_, nx_);
        if (i > 0) {
          su_.block(row_curr, 0, nx_, nu_ * i) = a_seq_[idx] * su_.block(row_prev, 0, nx_, nu_ * i);
        }
        su_.block(row_curr, nu_ * i, nx_, nu_) = b_seq_[idx];
        sd_.segment(row_curr, nx_) = a_seq_[idx] * sd_.segment(row_prev, nx_) + d_seq_[idx];
      }
    }

    h_ = su_.transpose() * q_bar_ * su_ + r_bar_;
    h_ = 0.5 * (h_ + h_.transpose());
    f_ = sx_.transpose() * q_bar_ * su_;
    g_offset_ = su_.transpose() * q_bar_ * sd_;
    qp_initialized_ = true;
  }

  void print() const override {}

  /// @brief Compute predicted state trajectory \f$[x_1, \dots, x_N]\f$ from stored @ref x0_ and
  /// @ref u_array_.
  [[nodiscard]] Eigen::MatrixXd state_trajectory() const override {
    Eigen::MatrixXd x_traj = Eigen::MatrixXd::Zero(nx_, horizon_);
    Eigen::VectorXd x = x0_;
    for (long i = 0; i < horizon_; ++i) {
      const Eigen::VectorXd u_k = u_array_.segment(nu_ * i, nu_);
      if (is_ltv_) {
        const auto idx = static_cast<std::size_t>(i);
        x = a_seq_[idx] * x + b_seq_[idx] * u_k + d_seq_[idx];
      } else {
        x = a_ * x + b_ * u_k;
      }
      x_traj.col(i) = x;
    }
    return x_traj;
  }

  /// @brief Access condensed cost matrix \f$H = S_u^T \bar{Q} S_u + \bar{R}\f$.
  [[nodiscard]] const MatrixXd& hessian() const { return h_; }
  /// @brief Access condensed cross-term \f$F = S_x^T \bar{Q} S_u\f$.
  [[nodiscard]] const MatrixXd& gradient_map() const { return f_; }
  /// @brief Access autonomous state prediction matrix \f$S_x\f$.
  [[nodiscard]] const MatrixXd& state_prediction_matrix() const { return sx_; }
  /// @brief Access input-to-state prediction matrix \f$S_u\f$.
  [[nodiscard]] const MatrixXd& input_prediction_matrix() const { return su_; }
  /// @brief Access affine drift prediction vector \f$S_d\f$.
  [[nodiscard]] const VectorXd& drift_prediction_vector() const { return sd_; }

protected:
  void refresh_block_costs() {
    for (long i = 0; i < horizon_; ++i) {
      q_bar_.block(nx_ * i, nx_ * i, nx_, nx_) = q_;
      r_bar_.block(nu_ * i, nu_ * i, nu_, nu_) = r_;
    }
    q_bar_.block(nx_ * horizon_, nx_ * horizon_, nx_, nx_) = p_;
  }

  MatrixXd sx_;
  MatrixXd su_;
  VectorXd sd_;
  MatrixXd q_bar_;
  MatrixXd r_bar_;
  MatrixXd h_;
  MatrixXd f_;
  VectorXd g_offset_;
  VectorXd x_lb_;
  VectorXd x_ub_;
  VectorXd u_lb_;
  VectorXd u_ub_;
  VectorXd u_array_;
  bool has_horizon_state_bounds_{false};
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_LINEAR_MPC_HPP_
