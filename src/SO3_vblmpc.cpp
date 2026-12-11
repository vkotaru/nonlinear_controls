#include "controls/SO3_vblmpc.h"

#include <sstream>
#include <stdexcept>

#include "common/log.hpp"
#include "common/utils.hpp"

namespace nonlinear_controls {

Eigen::Matrix3d SO3VblMPC::default_inertia() {
  return Eigen::Vector3d(0.112533, 0.036203, 0.042673).asDiagonal();
}

SO3VblMPC::SO3VblMPC(bool is_lti, int horizon, double dt)
    : SO3VblMPC(is_lti, horizon, dt, default_inertia()) {}

SO3VblMPC::SO3VblMPC(bool is_lti, int horizon, double dt, const Eigen::Matrix3d& inertia)
    : SO3Controller(inertia), is_lti_(is_lti), horizon_(horizon), dt_(dt) {
  if (horizon_ <= 0) {
    throw std::invalid_argument("SO3VblMPC: horizon must be positive");
  }
  if (dt_ <= 0.0) {
    throw std::invalid_argument("SO3VblMPC: dt must be positive");
  }
  if (!inertia_.isApprox(inertia_.transpose(), 1.0e-9)) {
    throw std::invalid_argument("SO3VblMPC: inertia matrix must be symmetric");
  }
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig_solver(inertia_);
  if (eig_solver.info() != Eigen::Success || eig_solver.eigenvalues().minCoeff() <= 0.0) {
    throw std::invalid_argument("SO3VblMPC: inertia matrix must be positive definite");
  }

  inertia_inv_ = inertia_.inverse();
  mpc_solver_ = std::make_unique<MPCQPOases>(horizon_, nx_, nu_);

  // Initialize linearized attitude error dynamics around zero desired angular velocity
  const Eigen::Vector3d omega_d = Eigen::Vector3d::Zero();
  a_ = MatrixXd::Identity(nx_, nx_);
  b_ = MatrixXd::Zero(nx_, nu_);
  generate_dynamics(omega_d, a_);
  b_.bottomRows<3>() = inertia_inv_ * dt_;
  mpc_solver_->init_dynamics(a_, b_);

  // Default stage, terminal, and input costs
  q_ = MatrixXd::Zero(nx_, nx_);
  q_.topLeftCorner<3, 3>() = 1000.0 * Eigen::Matrix3d::Identity();
  q_.bottomRightCorner<3, 3>() = 100.0 * Eigen::Matrix3d::Identity();

  p_ = MatrixXd::Zero(nx_, nx_);
  p_ << 6.6514, 0.0, 0.0, 0.0894, 0.0, 0.0, 0.0, 6.5123, 0.0, 0.0, 0.0440, 0.0, 0.0, 0.0, 6.5231,
      0.0, 0.0, 0.0475, 0.0894, 0.0, 0.0, 0.0293, 0.0, 0.0, 0.0, 0.0440, 0.0, 0.0, 0.0141, 0.0, 0.0,
      0.0, 0.0475, 0.0, 0.0, 0.0152;
  p_ *= 1.0e4;

  r_ = Eigen::Matrix3d::Identity();
  mpc_solver_->set_gains(q_, p_, r_);

  // Default bounds
  input_lb_ = VectorXd::Constant(nu_, -10.0);
  input_ub_ = VectorXd::Constant(nu_, 10.0);
  state_lb_ = VectorXd::Constant(nx_, -100.0);
  state_ub_ = VectorXd::Constant(nx_, 100.0);
  mpc_solver_->set_input_bounds(input_lb_, input_ub_);
  mpc_solver_->set_state_bounds(state_lb_, state_ub_);

  mpc_solver_->construct();
}

SO3VblMPC::~SO3VblMPC() = default;

void SO3VblMPC::generate_dynamics(const Eigen::Vector3d& omega_d, MatrixXd& a) const {
  Eigen::Matrix<double, 6, 6> a_cont = Eigen::Matrix<double, 6, 6>::Zero();
  a_cont.topLeftCorner<3, 3>() = -utils::hat(omega_d);
  a_cont.topRightCorner<3, 3>() = Eigen::Matrix3d::Identity();
  a_cont.bottomRightCorner<3, 3>() =
      inertia_inv_ * (utils::hat(inertia_ * omega_d) - utils::hat(omega_d) * inertia_);
  a = Eigen::Matrix<double, 6, 6>::Identity() + a_cont * dt_;
}

void SO3VblMPC::init_dynamics(const Eigen::Vector3d& omega_d) {
  generate_dynamics(omega_d, a_);
  mpc_solver_->init_dynamics(a_, b_);
  mpc_solver_->construct();
  if (verbose_) {
    std::ostringstream oss;
    oss << "SO3VblMPC::init_dynamics Omega_d=" << omega_d.transpose() << "\nA:\n"
        << a_ << "\nB:\n"
        << b_;
    Logger::info(oss.str());
  }
}

void SO3VblMPC::init_dynamics(const TSO3& att_d) {
  init_dynamics(att_d.omega);
}

void SO3VblMPC::construct() {
  mpc_solver_->construct();
}

void SO3VblMPC::reset() {
  mpc_solver_->reset();
}

void SO3VblMPC::run(double /*dt*/) {
  Logger::error("SO3VblMPC::run(dt) requires state arguments");
}

std::optional<Eigen::Vector3d> SO3VblMPC::run(const VectorXd& err_state) {
  const auto solution = mpc_solver_->run(err_state);
  if (!solution.has_value()) {
    return std::nullopt;
  }
  return Eigen::Vector3d(solution->topRows(nu_));
}

std::optional<Eigen::Vector3d> SO3VblMPC::run(const TSO3& state) {
  Eigen::Vector3d u = Eigen::Vector3d::Zero();
  if (!run(dt_, state, state_des_, u)) {
    return std::nullopt;
  }
  return u;
}

bool SO3VblMPC::run(double /*dt*/, const TSO3& x, const TSO3& xd, Eigen::Vector3d& u) {
  const Eigen::Matrix<double, 6, 1> x0 = x - xd;
  if (verbose_) {
    Logger::info("x:");
    x.print();
    Logger::info("xd:");
    xd.print();
    std::ostringstream oss;
    oss << "x0: " << x0.transpose();
    Logger::info(oss.str());
  }

  if (!is_lti_) {
    generate_dynamics(xd.omega, a_);
    mpc_solver_->update_dynamics(a_, b_);
    mpc_solver_->construct();
  }

  const auto solution = mpc_solver_->run(x0);
  if (!solution.has_value()) {
    return false;
  }

  const Eigen::Vector3d u_fb = solution->topRows(nu_);
  if (verbose_) {
    std::ostringstream oss;
    oss << "u_fb: " << u_fb.transpose();
    Logger::info(oss.str());
  }

  u = u_fb;
  u += x.omega.cross(inertia_ * x.omega);
  u += -inertia_ * (x.omega.cross(x.rotation.transpose() * xd.rotation * xd.omega) -
                    x.rotation.transpose() * xd.rotation * xd.d_omega);
  return true;
}

void SO3VblMPC::set_gains(const MatrixXd& q, const MatrixXd& p, const MatrixXd& r) {
  mpc_solver_->set_gains(q, p, r);
  q_ = q;
  p_ = p;
  r_ = r;
  if (verbose_) {
    std::ostringstream oss;
    oss << "SO3VblMPC: setting gains\nQ:\n" << q << "\nP:\n" << p << "\nR:\n" << r;
    Logger::info(oss.str());
  }
}

void SO3VblMPC::set_input_bounds(const VectorXd& lb, const VectorXd& ub) {
  mpc_solver_->set_input_bounds(lb, ub);
  input_lb_ = lb;
  input_ub_ = ub;
}

void SO3VblMPC::set_state_bounds(const VectorXd& lb, const VectorXd& ub) {
  mpc_solver_->set_state_bounds(lb, ub);
  state_lb_ = lb;
  state_ub_ = ub;
}

void SO3VblMPC::set_verbose(bool verbose) {
  verbose_ = verbose;
  mpc_solver_->set_verbose(verbose);
}

void SO3VblMPC::update_state(TSO3& state, const Eigen::Vector3d& input) const {
  state.rotation = SO3(state.rotation * utils::exp_so3(state.omega * dt_));
  const Eigen::Vector3d d_omega =
      inertia_inv_ * (input - state.omega.cross(inertia_ * state.omega));
  state.omega += d_omega * dt_;
}

}  // namespace nonlinear_controls
