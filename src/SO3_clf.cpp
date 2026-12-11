#include "controls/SO3_clf.h"

#include <sstream>
#include <stdexcept>

#include "common/log.hpp"
#include "common/utils.hpp"

namespace nonlinear_controls {

SO3Clf::SO3Clf(const Eigen::Matrix3d& inertia) : SO3Controller(inertia) {
  if (!inertia_.isApprox(inertia_.transpose(), 1.0e-9)) {
    throw std::invalid_argument("SO3Clf: inertia matrix must be symmetric");
  }
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig_solver(inertia_);
  if (eig_solver.info() != Eigen::Success) {
    throw std::invalid_argument("SO3Clf: failed to compute eigenvalues of inertia matrix");
  }
  min_eigval_inertia_ = eig_solver.eigenvalues().minCoeff();
  if (min_eigval_inertia_ <= 0.0) {
    throw std::invalid_argument("SO3Clf: inertia matrix must be positive definite");
  }
  inertia_scaled_ = inertia_ / min_eigval_inertia_;

  h_.fill(0.0);
  g_.fill(0.0);
  a_.fill(0.0);
  lb_.fill(-1000.0);
  ub_.fill(1000.0);
  x_opt_.fill(0.0);

  h_[0] = 1.0;
  h_[5] = 1.0;
  h_[10] = 1.0;
  h_[15] = 400.0;
  a_[3] = -1.0;
  lba_[0] = -qpOASES::INFTY;
  uba_[0] = qpOASES::INFTY;

  options_.setToMPC();
  options_.printLevel = qpOASES::PL_NONE;
  create_solver();
}

SO3Clf::~SO3Clf() = default;

void SO3Clf::create_solver() {
  solver_ = std::make_unique<qpOASES::SQProblem>(4, 1);
  solver_->setOptions(options_);
}

void SO3Clf::set_cpu_time_limit(double seconds) {
  if (seconds < 0.0) {
    throw std::invalid_argument("SO3Clf::set_cpu_time_limit: seconds must be non-negative");
  }
  cpu_time_limit_ = seconds;
}

void SO3Clf::set_clf_gains(double eta2, double epsilon2, double c2) {
  if (eta2 <= 0.0 || epsilon2 <= 0.0 || c2 <= 0.0) {
    throw std::invalid_argument("SO3Clf::set_clf_gains: all gains must be positive");
  }
  eta2_ = eta2;
  epsilon2_ = epsilon2;
  c2_ = c2;
}

void SO3Clf::print_qp_setup() const {
  std::ostringstream oss;
  oss << "--------------------------------------------------\n"
      << "*           QP setup       *\n"
      << "--------------------------------------------------\n"
      << "Cost function:\n";
  for (std::size_t i = 0; i < 4; ++i) {
    oss << '[';
    for (std::size_t j = 0; j < 4; ++j) {
      oss << h_[4 * i + j] << '\t';
    }
    oss << "]\t[" << g_[i] << "]\n";
  }
  oss << "Bounds:\n";
  for (std::size_t i = 0; i < 4; ++i) {
    oss << '[' << lb_[i] << "]\t<x" << (i + 1) << "<\t[" << ub_[i] << "]\n";
  }
  oss << "Constraints:\n[" << lba_[0] << "]<[";
  for (std::size_t i = 0; i < 4; ++i) {
    oss << '\t' << a_[i];
  }
  oss << "]x<[" << uba_[0] << "]\n"
      << "-------------------*****---------------------------";
  Logger::info(oss.str());
}

void SO3Clf::init() {
  create_solver();
  a_[0] = 0.0;
  a_[1] = 0.0;
  a_[2] = 0.0;
  a_[3] = -1.0;
  lba_[0] = -qpOASES::INFTY;
  uba_[0] = qpOASES::INFTY;

  qpOASES::int_t n_wsr = max_wsr_;
  const qpOASES::returnValue status = solver_->init(h_.data(), g_.data(), a_.data(), lb_.data(),
                                                    ub_.data(), lba_.data(), uba_.data(), n_wsr);
  solver_initialized_ = (status == qpOASES::SUCCESSFUL_RETURN);

  if (verbose_) {
    std::ostringstream oss;
    oss << "SO3Clf::init inertia:\n" << inertia_;
    Logger::info(oss.str());
    print_qp_setup();
  }
}

void SO3Clf::run(double /*dt*/) {
  Logger::error("SO3Clf::run(dt) requires current and desired TSO3 states");
}

bool SO3Clf::run(double /*dt*/, const TSO3& x, const TSO3& xd, Eigen::Vector3d& u) {
  if (!solver_initialized_) {
    init();
  }

  const Eigen::Matrix<double, 6, 1> error = x - xd;
  const Eigen::Vector3d e_r = error.head<3>();
  const Eigen::Vector3d e_omega = error.tail<3>();

  const Eigen::Matrix3d d_r = x.rotation * utils::hat(x.omega);
  const Eigen::Matrix3d d_rc = xd.rotation * utils::hat(xd.omega);
  const Eigen::Matrix3d m1 = d_rc.transpose() * x.rotation - x.rotation.transpose() * d_rc;
  const Eigen::Matrix3d m2 = xd.rotation.transpose() * d_r - d_r.transpose() * xd.rotation;
  const Eigen::Vector3d de_r = 0.5 * (utils::vee(m1) + utils::vee(m2));

  v2_ = (0.5 * e_omega.transpose() * inertia_scaled_ * e_omega +
         epsilon2_ * e_r.transpose() * e_omega + 0.5 * c2_ * e_r.transpose() * e_r)
            .value();
  lg_v2_ = e_omega.transpose() * inertia_scaled_ + epsilon2_ * e_r.transpose();
  lf_v2_ = ((epsilon2_ * e_omega.transpose() + c2_ * e_r.transpose()) * de_r -
            lg_v2_ * (d_r.transpose() * xd.rotation * xd.omega +
                      x.rotation.transpose() * xd.rotation * xd.d_omega))
               .value();

  a_[0] = lg_v2_(0, 0);
  a_[1] = lg_v2_(0, 1);
  a_[2] = lg_v2_(0, 2);
  a_[3] = -1.0;
  uba_[0] = -lf_v2_ - eta2_ * v2_;

  if (verbose_) {
    print_qp_setup();
  }

  qpOASES::int_t n_wsr = max_wsr_;
  qpOASES::real_t cpu_time = cpu_time_limit_;
  qpOASES::real_t* cpu_time_ptr = (cpu_time_limit_ > 0.0) ? &cpu_time : nullptr;

  qpOASES::returnValue sol_info =
      solver_->hotstart(h_.data(), g_.data(), a_.data(), lb_.data(), ub_.data(), lba_.data(),
                        uba_.data(), n_wsr, cpu_time_ptr);

  if (sol_info != qpOASES::SUCCESSFUL_RETURN) {
    create_solver();
    n_wsr = max_wsr_;
    cpu_time = cpu_time_limit_;
    sol_info = solver_->init(h_.data(), g_.data(), a_.data(), lb_.data(), ub_.data(), lba_.data(),
                             uba_.data(), n_wsr, cpu_time_ptr);
    solver_initialized_ = (sol_info == qpOASES::SUCCESSFUL_RETURN);
  }

  if (sol_info != qpOASES::SUCCESSFUL_RETURN) {
    last_solve_succeeded_ = false;
    if (verbose_) {
      Logger::error("SO3Clf: optimal solution NOT found");
    }
    return false;
  }

  last_solve_succeeded_ = true;
  solver_->getPrimalSolution(x_opt_.data());

  const Eigen::Vector3d d_omega(x_opt_[0], x_opt_[1], x_opt_[2]);
  if (verbose_) {
    Logger::success("SO3Clf: optimal solution found");
    std::ostringstream oss;
    oss << "x_opt = [" << x_opt_[0] << ", " << x_opt_[1] << ", " << x_opt_[2]
        << "]; objVal = " << solver_->getObjVal();
    Logger::info(oss.str());
  }

  u = inertia_ * d_omega + x.omega.cross(inertia_ * x.omega);
  return true;
}

}  // namespace nonlinear_controls
