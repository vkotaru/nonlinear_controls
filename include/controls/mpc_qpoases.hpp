#ifndef NONLINEAR_CONTROLS_CONTROLS_MPC_QPOASES_HPP_
#define NONLINEAR_CONTROLS_CONTROLS_MPC_QPOASES_HPP_

#include <Eigen/Dense>

#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "common/log.hpp"
#include "common/qpoases_eigen.hpp"
#include "controls/linear_mpc.hpp"

namespace nonlinear_controls {

/**
 * @brief Linear MPC solver backed by `qpOASES::SQProblem`.
 *
 * Minimizes \f$J(U) = U^T H U + 2 \tilde{x}_0^T F U = \frac{1}{2} U^T (2H) U + (2 F^T
 * \tilde{x}_0)^T U\f$ where \f$\tilde{x}_0 = x_0 - x_{\text{ref}}\f$, using row-major Hessian and
 * constraint matrices.
 */
class MPCQPOases : public LinearMPC {
public:
  /**
   * @brief Construct a qpOASES-backed MPC solver.
   * @param horizon Prediction horizon \f$N > 0\f$.
   * @param nx State dimension \f$n_x > 0\f$.
   * @param nu Input dimension \f$n_u > 0\f$.
   */
  MPCQPOases(long horizon, long nx, long nu) : LinearMPC(horizon, nx, nu) { create_solver(); }

  void set_input_bounds(const VectorXd& lb, const VectorXd& ub) override {
    LinearMPC::set_input_bounds(lb, ub);
    data_.lb = u_lb_;
    data_.ub = u_ub_;
  }

  void set_horizon_input_bounds(const VectorXd& lb_stacked, const VectorXd& ub_stacked) override {
    LinearMPC::set_horizon_input_bounds(lb_stacked, ub_stacked);
    data_.lb = u_lb_;
    data_.ub = u_ub_;
  }

  /// @brief Assemble condensed QP matrices and reset solver initialization flag.
  void construct() override {
    LinearMPC::construct();

    // qpOASES solves min 0.5 * U^T * H_qp * U + g_qp^T * U, while MPC cost is U^T * H * U + 2 *
    // (F^T * x0 + S_u^T * Q_bar * S_d)^T * U.
    data_.h = 2.0 * h_;
    data_.lb = u_lb_;
    data_.ub = u_ub_;
    data_.a = su_;
    solver_initialized_ = false;
  }

  void print() const override {
    std::ostringstream oss;
    oss << "--------------------------------------------------\n"
        << "*           QP setup       *\n"
        << "--------------------------------------------------\n"
        << "H:\n"
        << data_.h << "\ng:\n"
        << data_.g.transpose() << "\n\nlbA:\n"
        << data_.lb_a.transpose() << "\nA:\n"
        << data_.a << "\nubA:\n"
        << data_.ub_a.transpose() << "\n\nlb: " << data_.lb.transpose()
        << "\nub: " << data_.ub.transpose()
        << "\n-------------------*****---------------------------";
    Logger::info(oss.str());
  }

  /// @brief Update linear gradient and state constraint bounds for error state @p err_x0.
  void update_qp_arrays(const VectorXd& err_x0) override {
    data_.lb_a = x_lb_ - sx_ * err_x0 - sd_;
    data_.ub_a = x_ub_ - sx_ * err_x0 - sd_;
    data_.g = 2.0 * (f_.transpose() * err_x0 + g_offset_);
  }

  /// @brief Solve MPC regulating state @p x0 to zero.
  std::optional<MatrixXd> run(const VectorXd& x0) override { return run(x0, VectorXd::Zero(nx_)); }

  /**
   * @brief Solve MPC driving state @p x0 toward reference @p x_ref.
   * @param x0 Current state vector (size @ref state_dim()).
   * @param x_ref Target reference state vector (size @ref state_dim()).
   * @return Stacked optimal control sequence \f$U^* \in \mathbb{R}^{N n_u}\f$ or `std::nullopt`.
   * @throws std::invalid_argument on vector dimension mismatch.
   */
  std::optional<MatrixXd> run(const VectorXd& x0, const VectorXd& x_ref) override {
    if (x0.size() != nx_ || x_ref.size() != nx_) {
      throw std::invalid_argument("MPCQPOases::run: x0 or x_ref size mismatch");
    }
    const VectorXd err_x0 = x0 - x_ref;
    if (has_horizon_state_bounds_) {
      const bool valid_x0 = (err_x0.array() >= x_lb_.head(nx_).array() - 1.0e-9).all() &&
                            (err_x0.array() <= x_ub_.head(nx_).array() + 1.0e-9).all();
      if (!valid_x0) {
        if (verbose_) {
          Logger::error("MPCQPOases: infeasible initial state against horizon bounds");
        }
        return std::nullopt;
      }
    } else {
      if (!valid_state(x0, 1.0e-9)) {
        if (verbose_) {
          Logger::error("MPCQPOases: infeasible initial state");
        }
        return std::nullopt;
      }
      x_lb_ = (state_bounds_.lb - x_ref).replicate(horizon_ + 1, 1);
      x_ub_ = (state_bounds_.ub - x_ref).replicate(horizon_ + 1, 1);
    }

    x0_ = x0;
    x_ref_ = x_ref;
    return solve_qp(err_x0);
  }

  /// @brief Update dynamics \f$(A, B)\f$, reconstruct QP matrices, and regulate @p x0 to zero.
  std::optional<MatrixXd> run(const VectorXd& x0, const MatrixXd& a, const MatrixXd& b) override {
    update_dynamics(a, b);
    construct();
    return run(x0);
  }

  /// @brief Reset the active-set QP solver so the next call cold-starts cleanly.
  void reset() override {
    solver_initialized_ = false;
    create_solver();
  }

  /// @brief Compute predicted state trajectory \f$[x_1, \dots, x_N]\f$ in original coordinates.
  [[nodiscard]] Eigen::MatrixXd state_trajectory() const override {
    Eigen::MatrixXd x_traj = Eigen::MatrixXd::Zero(nx_, horizon_);
    Eigen::VectorXd x = x0_ - x_ref_;
    for (long i = 0; i < horizon_; ++i) {
      const Eigen::VectorXd u_k = u_array_.segment(nu_ * i, nu_);
      if (is_ltv_) {
        const auto idx = static_cast<std::size_t>(i);
        x = a_seq_[idx] * x + b_seq_[idx] * u_k + d_seq_[idx];
      } else {
        x = a_ * x + b_ * u_k;
      }
      x_traj.col(i) = x + x_ref_;
    }
    return x_traj;
  }

protected:
  void create_solver() {
    solver_ =
        std::make_unique<qpOASES::SQProblem>(static_cast<int>(n_vars_), static_cast<int>(n_cons_));
    options_.setToMPC();
    options_.printLevel = qpOASES::PL_NONE;
    solver_->setOptions(options_);
  }

  std::optional<MatrixXd> solve_qp(const VectorXd& err_x0) {
    if (!qp_initialized_) {
      construct();
    }
    update_qp_arrays(err_x0);

    auto n_wsr = static_cast<qpOASES::int_t>(max_iter_);
    qpOASES::real_t cpu_time = cpu_time_limit_;
    qpOASES::real_t* cpu_time_ptr = (cpu_time_limit_ > 0.0) ? &cpu_time : nullptr;

    qpOASES::returnValue sol = qpOASES::RET_INIT_FAILED;
    if (!solver_initialized_) {
      sol =
          solver_->init(data_.h.data(), data_.g.data(), data_.a.data(), data_.lb.data(),
                        data_.ub.data(), data_.lb_a.data(), data_.ub_a.data(), n_wsr, cpu_time_ptr);
      if (sol == qpOASES::SUCCESSFUL_RETURN) {
        solver_initialized_ = true;
      }
    } else {
      sol = solver_->hotstart(data_.h.data(), data_.g.data(), data_.a.data(), data_.lb.data(),
                              data_.ub.data(), data_.lb_a.data(), data_.ub_a.data(), n_wsr,
                              cpu_time_ptr);
      if (sol != qpOASES::SUCCESSFUL_RETURN) {
        // Recover from hotstart failure with a clean cold initialization.
        solver_initialized_ = false;
        create_solver();
        n_wsr = static_cast<qpOASES::int_t>(max_iter_);
        cpu_time = cpu_time_limit_;
        sol = solver_->init(data_.h.data(), data_.g.data(), data_.a.data(), data_.lb.data(),
                            data_.ub.data(), data_.lb_a.data(), data_.ub_a.data(), n_wsr,
                            cpu_time_ptr);
        if (sol == qpOASES::SUCCESSFUL_RETURN) {
          solver_initialized_ = true;
        }
      }
    }

    if (verbose_) {
      if (sol == qpOASES::SUCCESSFUL_RETURN) {
        Logger::success("QP solved: SUCCESSFUL_RETURN");
      } else if (sol == qpOASES::RET_MAX_NWSR_REACHED) {
        Logger::warn("QP solver: RET_MAX_NWSR_REACHED");
      } else if (sol == qpOASES::RET_INIT_FAILED) {
        Logger::error("QP solver: RET_INIT_FAILED");
      } else {
        Logger::error("QP solver: solve failed with return code " +
                      std::to_string(static_cast<int>(sol)));
      }
    }

    if (sol != qpOASES::SUCCESSFUL_RETURN) {
      return std::nullopt;
    }

    VectorXd x_opt(n_vars_);
    solver_->getPrimalSolution(x_opt.data());
    u_array_ = x_opt;
    return std::optional<MatrixXd>{x_opt};
  }

  std::unique_ptr<qpOASES::SQProblem> solver_;
  qpOASES::Options options_;
  QPOasesData data_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_CONTROLS_MPC_QPOASES_HPP_
