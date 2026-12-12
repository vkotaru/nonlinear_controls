#include "controls/geometric_mpc.hpp"

#include <cmath>
#include <stdexcept>

#include "common/constants.h"
#include "common/utils.hpp"

namespace nonlinear_controls {

namespace {

int select_tangent_axis_index(const Eigen::Vector3d& q) {
  const Eigen::Vector3d q_unit = q.normalized();
  int min_idx = 0;
  if (std::abs(q_unit(1)) < std::abs(q_unit(min_idx))) {
    min_idx = 1;
  }
  if (std::abs(q_unit(2)) < std::abs(q_unit(min_idx))) {
    min_idx = 2;
  }
  return min_idx;
}

Eigen::Matrix<double, 3, 2> tangent_basis_with_axis(const Eigen::Vector3d& q, int axis_idx) {
  const Eigen::Vector3d q_unit = q.normalized();
  const Eigen::Vector3d e = Eigen::Vector3d::Unit(axis_idx);
  const Eigen::Vector3d b1 = (e - e.dot(q_unit) * q_unit).normalized();
  const Eigen::Vector3d b2 = q_unit.cross(b1);

  Eigen::Matrix<double, 3, 2> basis;
  basis.col(0) = b1;
  basis.col(1) = b2;
  return basis;
}

void align_s2_axis_switch(const GeometricDynamicsModel& model, const Eigen::VectorXd& x_next,
                          const std::vector<int>& prev_axes, const std::vector<int>& next_axes,
                          const std::vector<Eigen::Matrix<double, 3, 2>>& next_bases,
                          DiscreteLinearSystem& disc) {
  bool switched = false;
  for (std::size_t idx = 0; idx < prev_axes.size(); ++idx) {
    if (prev_axes[idx] != next_axes[idx]) {
      switched = true;
      break;
    }
  }
  if (!switched) {
    return;
  }

  Eigen::MatrixXd p_align =
      Eigen::MatrixXd::Identity(model.reduced_state_dim(), model.reduced_state_dim());
  std::size_t s2_idx = 0;
  for (const auto& var : model.variables()) {
    if (var.manifold != ManifoldType::kS2) {
      continue;
    }
    if (prev_axes[s2_idx] != next_axes[s2_idx]) {
      const Eigen::Vector3d q_next = x_next.segment<3>(var.cfg_offset);
      const Eigen::Matrix<double, 3, 2> b_old = tangent_basis_with_axis(q_next, prev_axes[s2_idx]);
      const Eigen::Matrix2d rot2 = next_bases[s2_idx].transpose() * b_old;
      p_align.block<2, 2>(var.reduced_cfg_offset, var.reduced_cfg_offset) = rot2;
      p_align.block<2, 2>(var.reduced_vel_offset, var.reduced_vel_offset) = rot2;
    }
    ++s2_idx;
  }
  disc.a_d = (p_align * disc.a_d).eval();
  disc.b_d = (p_align * disc.b_d).eval();
}

}  // namespace

GeometricMPCConfig GeometricMPC::validate_config(const GeometricMPCConfig& config) {
  if (config.horizon <= 0) {
    throw std::invalid_argument("GeometricMPC: horizon must be positive");
  }
  if (config.dt <= 0.0) {
    throw std::invalid_argument("GeometricMPC: dt must be positive");
  }
  if (config.max_iter <= 0) {
    throw std::invalid_argument("GeometricMPC: max_iter must be positive");
  }
  if (config.cpu_time_limit < 0.0) {
    throw std::invalid_argument("GeometricMPC: cpu_time_limit must be non-negative");
  }
  return config;
}

GeometricMPC::GeometricMPC(const GeometricDynamicsModel& model)
    : GeometricMPC(model, GeometricMPCConfig{}) {}

GeometricMPC::GeometricMPC(const GeometricDynamicsModel& model, const GeometricMPCConfig& config)
    : model_(model),
      config_(validate_config(config)),
      solver_(config_.horizon, model_.reduced_state_dim(), model_.input_dim()),
      u_min_(Eigen::VectorXd::Constant(model_.input_dim(), -constants::kInfinity)),
      u_max_(Eigen::VectorXd::Constant(model_.input_dim(), constants::kInfinity)),
      x_eq_(Eigen::VectorXd::Zero(model_.state_dim())),
      u_eq_(Eigen::VectorXd::Zero(model_.input_dim())),
      last_a_d_(Eigen::MatrixXd::Identity(model_.reduced_state_dim(), model_.reduced_state_dim())),
      last_b_d_(Eigen::MatrixXd::Zero(model_.reduced_state_dim(), model_.input_dim())) {
  solver_.set_max_iter(config_.max_iter);
  solver_.set_cpu_time_limit(config_.cpu_time_limit);
  solver_.set_verbose(config_.verbose);
  const long nx = model_.reduced_state_dim();
  const long nu = model_.input_dim();
  solver_.set_gains(Eigen::MatrixXd::Identity(nx, nx), Eigen::MatrixXd::Identity(nx, nx),
                    Eigen::MatrixXd::Identity(nu, nu));
}

void GeometricMPC::set_gains(const Eigen::MatrixXd& q, const Eigen::MatrixXd& p,
                             const Eigen::MatrixXd& r) {
  solver_.set_gains(q, p, r);
  if (lti_linearized_ && !solver_.is_ltv()) {
    solver_.construct();
  }
}

void GeometricMPC::set_input_bounds(const Eigen::VectorXd& u_min, const Eigen::VectorXd& u_max) {
  const long nu = model_.input_dim();
  if (u_min.size() != nu || u_max.size() != nu) {
    throw std::invalid_argument("GeometricMPC::set_input_bounds: input dimension mismatch");
  }
  if ((u_min.array() > u_max.array()).any()) {
    throw std::invalid_argument("GeometricMPC::set_input_bounds: u_min must not exceed u_max");
  }
  u_min_ = u_min;
  u_max_ = u_max;

  if (lti_linearized_ && !solver_.is_ltv()) {
    solver_.set_input_bounds(u_min_ - u_eq_, u_max_ - u_eq_);
  }
}

void GeometricMPC::set_error_state_bounds(const Eigen::VectorXd& err_min,
                                          const Eigen::VectorXd& err_max) {
  solver_.set_state_bounds(err_min, err_max);
}

void GeometricMPC::linearize_at(const Eigen::VectorXd& x_eq, const Eigen::VectorXd& u_eq) {
  if (x_eq.size() != model_.state_dim()) {
    throw std::invalid_argument("GeometricMPC::linearize_at: state size mismatch");
  }
  if (u_eq.size() != model_.input_dim()) {
    throw std::invalid_argument("GeometricMPC::linearize_at: input size mismatch");
  }

  const ReducedLinearization red = model_.linearize_reduced(x_eq, u_eq, true);
  const DiscreteLinearSystem disc =
      discretize_linear_system(red.a, red.b, config_.dt, config_.discretization);

  x_eq_ = x_eq;
  u_eq_ = u_eq;
  s2_bases_ = red.s2_bases;
  last_a_d_ = disc.a_d;
  last_b_d_ = disc.b_d;
  lti_linearized_ = true;

  solver_.init_dynamics(last_a_d_, last_b_d_);
  solver_.set_input_bounds(u_min_ - u_eq_, u_max_ - u_eq_);
  solver_.construct();
}

std::optional<GeometricMPCResult> GeometricMPC::solve(const Eigen::VectorXd& state) {
  if (!lti_linearized_) {
    throw std::logic_error("GeometricMPC::solve: linearize_at() must be called first");
  }
  if (state.size() != model_.state_dim()) {
    throw std::invalid_argument("GeometricMPC::solve: state size mismatch");
  }

  if (solver_.is_ltv()) {
    solver_.init_dynamics(last_a_d_, last_b_d_);
    solver_.set_input_bounds(u_min_ - u_eq_, u_max_ - u_eq_);
    solver_.construct();
  }

  const Eigen::VectorXd err_x0 = model_.state_error(state, x_eq_, s2_bases_);
  const auto solution = solver_.run(err_x0);
  if (!solution.has_value()) {
    return std::nullopt;
  }

  const long nu = model_.input_dim();
  GeometricMPCResult result;
  result.delta_u_sequence = Eigen::VectorXd(solution->col(0));
  result.u0 = u_eq_ + result.delta_u_sequence.head(nu);
  result.error_state = err_x0;
  result.predicted_error_trajectory = solver_.state_trajectory();
  return result;
}

std::optional<GeometricMPCResult> GeometricMPC::solve(const Eigen::VectorXd& state,
                                                      const Eigen::VectorXd& x_ref,
                                                      const Eigen::VectorXd& u_ref) {
  linearize_at(x_ref, u_ref);
  return solve(state);
}

std::optional<GeometricMPCResult> GeometricMPC::solve_trajectory(
    const Eigen::VectorXd& state, const std::vector<Eigen::VectorXd>& x_ref_traj,
    const std::vector<Eigen::VectorXd>& u_ref_traj) {
  if (state.size() != model_.state_dim()) {
    throw std::invalid_argument("GeometricMPC::solve_trajectory: state size mismatch");
  }
  const auto horizon_sz = static_cast<std::size_t>(config_.horizon);
  if (u_ref_traj.size() != horizon_sz) {
    throw std::invalid_argument(
        "GeometricMPC::solve_trajectory: u_ref_traj length must equal horizon");
  }
  if (x_ref_traj.size() != horizon_sz && x_ref_traj.size() != horizon_sz + 1) {
    throw std::invalid_argument(
        "GeometricMPC::solve_trajectory: x_ref_traj length must equal horizon or horizon + 1");
  }
  for (const auto& x_ref : x_ref_traj) {
    if (x_ref.size() != model_.state_dim()) {
      throw std::invalid_argument("GeometricMPC::solve_trajectory: x_ref_traj state size mismatch");
    }
  }
  for (const auto& u_ref : u_ref_traj) {
    if (u_ref.size() != model_.input_dim()) {
      throw std::invalid_argument("GeometricMPC::solve_trajectory: u_ref_traj input size mismatch");
    }
  }

  std::vector<std::vector<Eigen::Matrix<double, 3, 2>>> bases_traj(x_ref_traj.size());
  std::vector<std::vector<int>> axis_idx_traj(x_ref_traj.size());
  for (std::size_t k = 0; k < x_ref_traj.size(); ++k) {
    for (const auto& var : model_.variables()) {
      if (var.manifold == ManifoldType::kS2) {
        const Eigen::Vector3d q = x_ref_traj[k].segment<3>(var.cfg_offset);
        bases_traj[k].push_back(utils::tangent_basis(q));
        axis_idx_traj[k].push_back(select_tangent_axis_index(q));
      }
    }
  }

  const long nu = model_.input_dim();
  std::vector<Eigen::MatrixXd> a_seq;
  std::vector<Eigen::MatrixXd> b_seq;
  a_seq.reserve(horizon_sz);
  b_seq.reserve(horizon_sz);

  Eigen::VectorXd delta_u_lb(config_.horizon * nu);
  Eigen::VectorXd delta_u_ub(config_.horizon * nu);

  for (std::size_t k = 0; k < horizon_sz; ++k) {
    const ReducedLinearization red_k = model_.linearize_reduced(x_ref_traj[k], u_ref_traj[k], true);
    DiscreteLinearSystem disc_k =
        discretize_linear_system(red_k.a, red_k.b, config_.dt, config_.discretization);

    if (k + 1 < x_ref_traj.size() && !bases_traj[k].empty()) {
      align_s2_axis_switch(model_, x_ref_traj[k + 1], axis_idx_traj[k], axis_idx_traj[k + 1],
                           bases_traj[k + 1], disc_k);
    }

    a_seq.push_back(std::move(disc_k.a_d));
    b_seq.push_back(std::move(disc_k.b_d));

    const long u_off = static_cast<long>(k) * nu;
    delta_u_lb.segment(u_off, nu) = u_min_ - u_ref_traj[k];
    delta_u_ub.segment(u_off, nu) = u_max_ - u_ref_traj[k];
  }

  last_a_d_ = a_seq.front();
  last_b_d_ = b_seq.front();

  solver_.set_ltv_dynamics(a_seq, b_seq);
  solver_.set_horizon_input_bounds(delta_u_lb, delta_u_ub);
  solver_.construct();

  const Eigen::VectorXd err_x0 = model_.state_error(state, x_ref_traj[0], bases_traj[0]);
  const auto solution = solver_.run(err_x0);
  if (!solution.has_value()) {
    return std::nullopt;
  }

  GeometricMPCResult result;
  result.delta_u_sequence = Eigen::VectorXd(solution->col(0));
  result.u0 = u_ref_traj[0] + result.delta_u_sequence.head(nu);
  result.error_state = err_x0;
  result.predicted_error_trajectory = solver_.state_trajectory();
  return result;
}

void GeometricMPC::reset() {
  solver_.reset();
}

}  // namespace nonlinear_controls
