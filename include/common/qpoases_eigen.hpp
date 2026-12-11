#ifndef NONLINEAR_CONTROLS_COMMON_QPOASES_EIGEN_HPP_
#define NONLINEAR_CONTROLS_COMMON_QPOASES_EIGEN_HPP_

#include <Eigen/Dense>

#include <qpOASES.hpp>
#include <sstream>
#include <stdexcept>

#include "common/log.hpp"

namespace nonlinear_controls {

/// @brief Row-major dense matrix storage matching qpOASES C-array memory layout.
using RowMajorMatrix =
    Eigen::Matrix<qpOASES::real_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

/**
 * @brief Eigen-backed storage for a dense qpOASES problem:
 * \f$\min_x \frac{1}{2} x^T H x + g^T x\f$ s.t. \f$\text{lb} \le x \le \text{ub}\f$,
 * \f$\text{lb}_A \le A x \le \text{ub}_A\f$.
 *
 * Matrix fields @ref h and @ref a use row-major storage so `.data()` passes directly
 * to qpOASES without transposition bugs.
 */
struct QPOasesData {
  RowMajorMatrix h;                                        ///< Symmetric Hessian matrix (n x n)
  RowMajorMatrix a;                                        ///< Linear constraint matrix (m x n)
  Eigen::Matrix<qpOASES::real_t, Eigen::Dynamic, 1> g;     ///< Linear cost vector (n)
  Eigen::Matrix<qpOASES::real_t, Eigen::Dynamic, 1> lb;    ///< Variable lower bounds (n)
  Eigen::Matrix<qpOASES::real_t, Eigen::Dynamic, 1> ub;    ///< Variable upper bounds (n)
  Eigen::Matrix<qpOASES::real_t, Eigen::Dynamic, 1> lb_a;  ///< Constraint lower bounds (m)
  Eigen::Matrix<qpOASES::real_t, Eigen::Dynamic, 1> ub_a;  ///< Constraint upper bounds (m)
  qpOASES::int_t n_wsr{1000};                              ///< Maximum working-set recalculations
};

/**
 * @brief RAII Eigen wrapper around `qpOASES::QProblem`.
 */
class QPOasesEigen {
public:
  /**
   * @brief Construct a QP solver instance for @p num_vars variables and @p num_cons constraints.
   * @param num_vars Number of decision variables (must be > 0).
   * @param num_cons Number of general linear constraints (must be >= 0).
   * @throws std::invalid_argument if dimensions are invalid.
   */
  QPOasesEigen(int num_vars, int num_cons)
      : problem_(validate_vars(num_vars), validate_cons(num_cons)),
        n_vars_(num_vars),
        n_cons_(num_cons) {
    data_.h.resize(n_vars_, n_vars_);
    data_.g.resize(n_vars_);
    data_.lb.resize(n_vars_);
    data_.ub.resize(n_vars_);

    data_.a.resize(n_cons_, n_vars_);
    data_.lb_a.resize(n_cons_);
    data_.ub_a.resize(n_cons_);

    data_.n_wsr = 1000;
    reset_data();

    options_.setToFast();
    options_.printLevel = qpOASES::PL_NONE;
    problem_.setOptions(options_);
  }

  ~QPOasesEigen() = default;

  /// @brief Apply current @ref options() to the underlying qpOASES solver.
  void setup() { problem_.setOptions(options_); }

  /**
   * @brief Solve the QP from scratch using `qpOASES::QProblem::init`.
   * @return qpOASES return code (`qpOASES::SUCCESSFUL_RETURN` on success).
   * @throws std::invalid_argument if any matrix or vector dimension does not match.
   */
  qpOASES::returnValue solve() {
    validate_data();
    qpOASES::int_t n_wsr = data_.n_wsr;
    const qpOASES::real_t* a_ptr = n_cons_ > 0 ? data_.a.data() : nullptr;
    const qpOASES::real_t* lba_ptr = n_cons_ > 0 ? data_.lb_a.data() : nullptr;
    const qpOASES::real_t* uba_ptr = n_cons_ > 0 ? data_.ub_a.data() : nullptr;

    const qpOASES::returnValue status =
        problem_.init(data_.h.data(), data_.g.data(), a_ptr, data_.lb.data(), data_.ub.data(),
                      lba_ptr, uba_ptr, n_wsr);

    solved_ = (status == qpOASES::SUCCESSFUL_RETURN);
    log_status(status);
    return status;
  }

  /**
   * @brief Re-solve the QP with updated gradient/bounds via active-set hotstart.
   * @return qpOASES return code (`qpOASES::SUCCESSFUL_RETURN` on success).
   * @throws std::invalid_argument if vector dimensions do not match.
   */
  qpOASES::returnValue hotstart() {
    validate_data();
    qpOASES::int_t n_wsr = data_.n_wsr;
    const qpOASES::real_t* lba_ptr = n_cons_ > 0 ? data_.lb_a.data() : nullptr;
    const qpOASES::real_t* uba_ptr = n_cons_ > 0 ? data_.ub_a.data() : nullptr;

    const qpOASES::returnValue status = problem_.hotstart(data_.g.data(), data_.lb.data(),
                                                          data_.ub.data(), lba_ptr, uba_ptr, n_wsr);

    solved_ = (status == qpOASES::SUCCESSFUL_RETURN);
    log_status(status);
    return status;
  }

  /// @brief Retrieve the primal solution vector from the last solve/hotstart.
  [[nodiscard]] Eigen::VectorXd get_optimizer() const {
    Eigen::VectorXd x_opt(n_vars_);
    problem_.getPrimalSolution(x_opt.data());
    return x_opt;
  }

  /// @brief Retrieve the optimal objective function value from the last solve.
  [[nodiscard]] double get_objective_value() const { return problem_.getObjVal(); }

  /// @brief Return whether the last solve/hotstart succeeded.
  [[nodiscard]] bool is_solved() const { return solved_; }

  /// @brief Mutable access to problem matrices and bounds.
  QPOasesData& data() { return data_; }
  /// @brief Const access to problem matrices and bounds.
  [[nodiscard]] const QPOasesData& data() const { return data_; }

  /// @brief Mutable access to qpOASES options (call setup() after modifying).
  qpOASES::Options& options() { return options_; }
  /// @brief Const access to qpOASES options.
  [[nodiscard]] const qpOASES::Options& options() const { return options_; }

  /// @brief Enable or disable Logger output on solve status.
  void set_verbose(bool verbose) { verbose_ = verbose; }
  /// @brief Check whether solve status logging is enabled.
  [[nodiscard]] bool verbose() const { return verbose_; }

  /// @brief Return number of decision variables.
  [[nodiscard]] int num_variables() const { return n_vars_; }
  /// @brief Return number of linear constraints.
  [[nodiscard]] int num_constraints() const { return n_cons_; }

  /// @brief Reset problem data to identity Hessian and zero vectors/matrices.
  void reset_data() {
    data_.h.setIdentity();
    data_.a.setZero();
    data_.g.setZero();
    data_.lb.setZero();
    data_.ub.setZero();
    data_.lb_a.setZero();
    data_.ub_a.setZero();
    solved_ = false;
  }

  /// @brief Log the current QP problem matrices and bounds via Logger::info.
  void print() const {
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

private:
  static int validate_vars(int num_vars) {
    if (num_vars <= 0) {
      throw std::invalid_argument("QPOasesEigen: num_vars must be positive");
    }
    return num_vars;
  }

  static int validate_cons(int num_cons) {
    if (num_cons < 0) {
      throw std::invalid_argument("QPOasesEigen: num_cons must be non-negative");
    }
    return num_cons;
  }

  void validate_data() const {
    if (data_.h.rows() != n_vars_ || data_.h.cols() != n_vars_) {
      throw std::invalid_argument("QPOasesEigen: Hessian matrix H has wrong dimensions");
    }
    if (data_.g.size() != n_vars_ || data_.lb.size() != n_vars_ || data_.ub.size() != n_vars_) {
      throw std::invalid_argument("QPOasesEigen: gradient or variable bound vector has wrong size");
    }
    if (n_cons_ > 0) {
      if (data_.a.rows() != n_cons_ || data_.a.cols() != n_vars_) {
        throw std::invalid_argument("QPOasesEigen: constraint matrix A has wrong dimensions");
      }
      if (data_.lb_a.size() != n_cons_ || data_.ub_a.size() != n_cons_) {
        throw std::invalid_argument("QPOasesEigen: constraint bound vector has wrong size");
      }
    }
    if (data_.n_wsr <= 0) {
      throw std::invalid_argument("QPOasesEigen: n_wsr must be positive");
    }
  }

  void log_status(qpOASES::returnValue status) const {
    if (!verbose_) {
      return;
    }
    if (status == qpOASES::SUCCESSFUL_RETURN) {
      Logger::success("QP solved: SUCCESSFUL_RETURN");
    } else if (status == qpOASES::RET_MAX_NWSR_REACHED) {
      Logger::warn("QP solver: RET_MAX_NWSR_REACHED");
    } else if (status == qpOASES::RET_INIT_FAILED) {
      Logger::error("QP solver: RET_INIT_FAILED");
    } else {
      Logger::error("QP solver: solve failed with return code " +
                    std::to_string(static_cast<int>(status)));
    }
  }

  qpOASES::QProblem problem_;
  int n_vars_;
  int n_cons_;
  QPOasesData data_;
  qpOASES::Options options_;
  bool verbose_{false};
  bool solved_{false};
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_COMMON_QPOASES_EIGEN_HPP_
