#include <Eigen/Dense>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "models/quadrotor_model.hpp"
#include "nonlinear_controls.h"

namespace nlc = nonlinear_controls;

namespace {

// Evaluate a differentially flat figure-eight reference (state, input) for QuadrotorModel at time
// t.
std::pair<Eigen::VectorXd, Eigen::VectorXd> figure_eight_reference(
    double t, const nlc::models::QuadrotorModel::Params& params) {
  static constexpr double kPi = 3.14159265358979323846;
  static constexpr double kOmega = (2.0 * kPi) / 8.0;

  const double w = kOmega;
  const double w2 = w * w;
  const double w3 = w2 * w;
  const double w4 = w2 * w2;

  const double s1 = std::sin(w * t);
  const double c1 = std::cos(w * t);
  const double s2 = std::sin(2.0 * w * t);
  const double c2 = std::cos(2.0 * w * t);

  const Eigen::Vector3d pos(0.8 * s1, 0.4 * s2, 0.15 * (1.0 - c2));
  const Eigen::Vector3d vel(0.8 * w * c1, 0.8 * w * c2, 0.3 * w * s2);
  const Eigen::Vector3d acc(-0.8 * w2 * s1, -1.6 * w2 * s2, 0.6 * w2 * c2);
  const Eigen::Vector3d jerk(-0.8 * w3 * c1, -3.2 * w3 * c2, -1.2 * w3 * s2);
  const Eigen::Vector3d snap(0.8 * w4 * s1, 6.4 * w4 * s2, -2.4 * w4 * c2);

  auto unit_derivs = [](const Eigen::Vector3d& v, const Eigen::Vector3d& vd,
                        const Eigen::Vector3d& vdd) {
    const double n = v.norm();
    const Eigen::Vector3d u = v / n;
    const Eigen::Matrix3d proj = Eigen::Matrix3d::Identity() - u * u.transpose();
    const Eigen::Vector3d ud = (proj * vd) / n;
    const double nd = u.dot(vd);
    const Eigen::Vector3d udd =
        (proj * vdd) / n - ((ud * u.transpose() + u * ud.transpose()) * vd) / n - ud * (nd / n);
    struct Result {
      Eigen::Vector3d u;
      Eigen::Vector3d ud;
      Eigen::Vector3d udd;
    };
    return Result{u, ud, udd};
  };

  const Eigen::Vector3d force = params.m * (acc + params.g * params.e3);
  const Eigen::Vector3d force_d = params.m * jerk;
  const Eigen::Vector3d force_dd = params.m * snap;

  const auto b3 = unit_derivs(force, force_d, force_dd);
  const Eigen::Vector3d e1 = Eigen::Vector3d::UnitX();
  const Eigen::Vector3d c = b3.u.cross(e1);
  const Eigen::Vector3d cd = b3.ud.cross(e1);
  const Eigen::Vector3d cdd = b3.udd.cross(e1);
  const auto b2 = unit_derivs(c, cd, cdd);

  const Eigen::Vector3d b1 = b2.u.cross(b3.u);
  const Eigen::Vector3d b1d = b2.ud.cross(b3.u) + b2.u.cross(b3.ud);
  const Eigen::Vector3d b1dd = b2.udd.cross(b3.u) + 2.0 * b2.ud.cross(b3.ud) + b2.u.cross(b3.udd);

  Eigen::Matrix3d r;
  r.col(0) = b1;
  r.col(1) = b2.u;
  r.col(2) = b3.u;

  Eigen::Matrix3d rd;
  rd.col(0) = b1d;
  rd.col(1) = b2.ud;
  rd.col(2) = b3.ud;

  Eigen::Matrix3d rdd;
  rdd.col(0) = b1dd;
  rdd.col(1) = b2.udd;
  rdd.col(2) = b3.udd;

  const Eigen::Vector3d omega = nlc::utils::vee(r.transpose() * rd);
  const Eigen::Matrix3d x_mat = r.transpose() * rdd;
  const Eigen::Vector3d omega_dot = nlc::utils::vee(0.5 * (x_mat - x_mat.transpose()));

  Eigen::VectorXd x_ref = nlc::models::QuadrotorModel::pack_state(pos, r, vel, omega);
  Eigen::VectorXd u_ref(4);
  u_ref(0) = force.dot(b3.u);
  u_ref.segment<3>(1) = params.j * omega_dot + omega.cross(params.j * omega);
  return {x_ref, u_ref};
}

int run_demo(long horizon, int ltv_steps) {
  nlc::models::QuadrotorModel quadrotor;
  const auto& params = quadrotor.params();

  nlc::GeometricMPCConfig config;
  config.horizon = horizon;
  config.dt = 0.02;
  config.discretization = nlc::DiscretizationMethod::kZOH;

  nlc::GeometricMPC mpc(quadrotor, config);

  Eigen::VectorXd q_diag(12);
  q_diag << 40.0, 40.0, 60.0, 20.0, 20.0, 15.0, 10.0, 10.0, 12.0, 4.0, 4.0, 2.0;
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  Eigen::Vector4d r_diag(0.2, 2.0, 2.0, 2.0);
  const Eigen::MatrixXd r = r_diag.asDiagonal();

  Eigen::Vector4d u_min(0.0, -2.5, -2.5, -1.5);
  Eigen::Vector4d u_max(40.0, 2.5, 2.5, 1.5);
  mpc.set_input_bounds(u_min, u_max);

  // 1) LTI Hover Stabilization
  const Eigen::VectorXd x_eq = nlc::models::QuadrotorModel::pack_state(
      Eigen::Vector3d(0.0, 0.0, 1.0), Eigen::Matrix3d::Identity());
  Eigen::VectorXd u_eq = Eigen::VectorXd::Zero(4);
  u_eq(0) = params.m * params.g;
  mpc.linearize_at(x_eq, u_eq);

  Eigen::MatrixXd p_dare = q;
  for (int iter = 0; iter < 1500; ++iter) {
    const Eigen::MatrixXd bt_p = mpc.last_b_d().transpose() * p_dare;
    const Eigen::MatrixXd k = (r + bt_p * mpc.last_b_d()).ldlt().solve(bt_p * mpc.last_a_d());
    const Eigen::MatrixXd a_cl = mpc.last_a_d() - mpc.last_b_d() * k;
    Eigen::MatrixXd p_next = q + a_cl.transpose() * p_dare * a_cl + k.transpose() * r * k;
    p_next = 0.5 * (p_next + p_next.transpose());
    if ((p_next - p_dare).cwiseAbs().maxCoeff() < 1.0e-8) {
      p_dare = p_next;
      break;
    }
    p_dare = p_next;
  }
  mpc.set_gains(q, p_dare, r);

  Eigen::VectorXd state = nlc::models::QuadrotorModel::pack_state(
      Eigen::Vector3d(0.3, -0.25, 0.8), nlc::utils::rotm_zyx(Eigen::Vector3d(0.15, -0.1, 0.1)));
  for (int k = 0; k < 180; ++k) {
    const auto res = mpc.solve(state);
    if (!res.has_value()) {
      nlc::Logger::error("LTI hover GeometricMPC solve failed at step " + std::to_string(k));
      return 1;
    }
    state = quadrotor.step_rkmk4(state, res->u0, config.dt);
  }
  const double lti_err = quadrotor.state_error(state, x_eq).norm();

  // 2) LTV Horizon Figure-Eight Tracking
  const auto [x0_ref, u0_ref] = figure_eight_reference(0.0, params);
  state = nlc::models::QuadrotorModel::pack_state(
      x0_ref.segment<3>(0) + Eigen::Vector3d(0.15, -0.15, 0.1),
      nlc::utils::rotm_z(0.1) *
          Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(x0_ref.data() + 3),
      x0_ref.segment<3>(12), x0_ref.segment<3>(15));

  double final_pos_err = 0.0;
  for (int step = 0; step < ltv_steps; ++step) {
    std::vector<Eigen::VectorXd> x_traj;
    std::vector<Eigen::VectorXd> u_traj;
    x_traj.reserve(static_cast<std::size_t>(horizon) + 1);
    u_traj.reserve(static_cast<std::size_t>(horizon));
    for (long k = 0; k <= horizon; ++k) {
      const double t_k = (static_cast<double>(step) + static_cast<double>(k)) * config.dt;
      const auto [xk, uk] = figure_eight_reference(t_k, params);
      x_traj.push_back(xk);
      if (k < horizon) {
        u_traj.push_back(uk);
      }
    }

    const auto res = mpc.solve_trajectory(state, x_traj, u_traj);
    if (!res.has_value()) {
      nlc::Logger::error("LTV GeometricMPC solve_trajectory failed at step " +
                         std::to_string(step));
      return 1;
    }
    state = quadrotor.step_rkmk4(state, res->u0, config.dt);
    final_pos_err = (state.head<3>() - x_traj[1].head<3>()).norm();
  }

  std::cout << std::fixed << std::setprecision(5) << "Quadrotor GeometricMPC Demo\n"
            << "  LTI hover final state error norm : " << lti_err << '\n'
            << "  LTV figure-8 final pos error [m] : " << final_pos_err << '\n';
  return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
  try {
    long horizon = 10;
    int ltv_steps = 80;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      if ((arg == "--horizon" || arg == "-N") && i + 1 < argc) {
        horizon = std::stol(argv[++i]);
      } else if (arg == "--steps" && i + 1 < argc) {
        ltv_steps = std::stoi(argv[++i]);
      }
    }
    return run_demo(horizon, ltv_steps);
  } catch (const std::exception& e) {
    nlc::Logger::error(e.what());
    return 1;
  }
}
