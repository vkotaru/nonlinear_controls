/**
 * @file test_geometric_mpc.cpp
 * @brief End-to-end closed-loop LTI and LTV GeometricMPC verification on all 5
 * geomech-generated systems (free_rigid_body, rigid_pendulum, spherical_pendulum,
 * quadrotor, quadrotor_suspended_load).
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <cmath>
#include <stdexcept>
#include <vector>

#include "common/utils.hpp"
#include "controls/geometric_mpc.hpp"
#include "models/free_rigid_body_model.hpp"
#include "models/quadrotor_model.hpp"
#include "models/quadrotor_suspended_load_model.hpp"
#include "models/rigid_pendulum_model.hpp"
#include "models/spherical_pendulum_model.hpp"

namespace nlc = nonlinear_controls;

namespace {

Eigen::MatrixXd solve_discrete_are(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b,
                                   const Eigen::MatrixXd& q, const Eigen::MatrixXd& r) {
  Eigen::MatrixXd p = q;
  for (int iter = 0; iter < 1500; ++iter) {
    const Eigen::MatrixXd bt_p = b.transpose() * p;
    const Eigen::MatrixXd k = (r + bt_p * b).ldlt().solve(bt_p * a);
    const Eigen::MatrixXd a_cl = a - b * k;
    Eigen::MatrixXd p_next = q + a_cl.transpose() * p * a_cl + k.transpose() * r * k;
    p_next = 0.5 * (p_next + p_next.transpose());
    if ((p_next - p).cwiseAbs().maxCoeff() < 1.0e-8) {
      return p_next;
    }
    p = p_next;
  }
  return p;
}

}  // namespace

TEST(GeometricMPCTest, FreeRigidBodyLtiStabilizationAndLtvTracking) {
  const nlc::models::FreeRigidBodyModel model;
  nlc::GeometricMPCConfig config;
  config.horizon = 10;
  config.dt = 0.02;
  config.discretization = nlc::DiscretizationMethod::kZOH;

  nlc::GeometricMPC mpc(model, config);
  Eigen::VectorXd q_diag(6);
  q_diag << 80.0, 80.0, 80.0, 8.0, 8.0, 8.0;
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  const Eigen::MatrixXd p = 5.0 * q;
  const Eigen::MatrixXd r = 0.2 * Eigen::Matrix3d::Identity();
  mpc.set_gains(q, p, r);

  const Eigen::Vector3d u_bound = Eigen::Vector3d::Constant(3.0);
  mpc.set_input_bounds(-u_bound, u_bound);

  // 1) LTI stabilization toward non-identity desired orientation
  const Eigen::Matrix3d r_des = nlc::utils::rotm_zyx(Eigen::Vector3d(0.3, -0.2, 0.4));
  const Eigen::VectorXd x_eq = nlc::models::FreeRigidBodyModel::pack_state(r_des);
  const Eigen::VectorXd u_eq = Eigen::Vector3d::Zero();
  mpc.linearize_at(x_eq, u_eq);
  EXPECT_TRUE(mpc.is_linearized());

  Eigen::VectorXd state = nlc::models::FreeRigidBodyModel::pack_state(
      r_des * nlc::utils::rotm_xyz(Eigen::Vector3d(0.35, -0.25, 0.2)),
      Eigen::Vector3d(0.3, -0.4, 0.2));

  for (int step = 0; step < 120; ++step) {
    const auto res = mpc.solve(state);
    if (!res.has_value()) {
      ADD_FAILURE() << "FreeRigidBody LTI solve failed at step " << step;
      return;
    }
    EXPECT_TRUE((res->u0.array() >= -3.0 - 1.0e-6).all());
    EXPECT_TRUE((res->u0.array() <= 3.0 + 1.0e-6).all());
    state = model.step_rkmk4(state, res->u0, config.dt);
  }
  EXPECT_LT(model.state_error(state, x_eq).norm(), 0.02);

  // 2) LTV horizon tracking along time-varying angular velocity spin reference
  const Eigen::Vector3d omega_ref(0.0, 0.0, 0.8);
  const auto ref_at = [&](double t) {
    const Eigen::Matrix3d rot = nlc::utils::exp_so3(t * omega_ref);
    const Eigen::VectorXd x_r = nlc::models::FreeRigidBodyModel::pack_state(rot, omega_ref);
    const Eigen::VectorXd u_r = omega_ref.cross(model.params().j * omega_ref);
    return std::pair<Eigen::VectorXd, Eigen::VectorXd>(x_r, u_r);
  };

  const auto [x0_ref, u0_ref] = ref_at(0.0);
  (void)u0_ref;
  state = nlc::models::FreeRigidBodyModel::pack_state(
      nlc::utils::rotm_xyz(Eigen::Vector3d(0.25, -0.2, 0.15)),
      omega_ref + Eigen::Vector3d(0.2, -0.2, 0.0));

  for (int step = 0; step < 100; ++step) {
    std::vector<Eigen::VectorXd> x_traj;
    std::vector<Eigen::VectorXd> u_traj;
    for (long k = 0; k <= config.horizon; ++k) {
      const double t_k = (static_cast<double>(step) + static_cast<double>(k)) * config.dt;
      const auto [xk, uk] = ref_at(t_k);
      x_traj.push_back(xk);
      if (k < config.horizon) {
        u_traj.push_back(uk);
      }
    }
    const auto res = mpc.solve_trajectory(state, x_traj, u_traj);
    if (!res.has_value()) {
      ADD_FAILURE() << "FreeRigidBody LTV solve_trajectory failed at step " << step;
      return;
    }
    state = model.step_rkmk4(state, res->u0, config.dt);
  }
  const auto [x_end_ref, u_end_ref] = ref_at(100.0 * config.dt);
  (void)u_end_ref;
  EXPECT_LT(model.state_error(state, x_end_ref).norm(), 0.05);
}

TEST(GeometricMPCTest, RigidPendulumStabilizesInvertedUnstableEquilibrium) {
  const nlc::models::RigidPendulumModel model;
  nlc::GeometricMPCConfig config;
  config.horizon = 12;
  config.dt = 0.02;

  nlc::GeometricMPC mpc(model, config);
  Eigen::VectorXd q_diag(6);
  q_diag << 120.0, 120.0, 40.0, 12.0, 12.0, 5.0;
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  const Eigen::MatrixXd p = 5.0 * q;
  const Eigen::MatrixXd r = 0.2 * Eigen::Matrix3d::Identity();
  mpc.set_gains(q, p, r);

  const Eigen::Vector3d u_lim = Eigen::Vector3d::Constant(6.0);
  mpc.set_input_bounds(-u_lim, u_lim);

  // In rigid_pendulum(), rho = [0, 0, -0.5] and gravity acts along -e3.
  // Rotating by pi about X puts R * rho = [0, 0, +0.5] vertically above pivot (unstable
  // equilibrium).
  const Eigen::Matrix3d r_inverted = nlc::utils::rotm_x(3.14159265358979323846);
  const Eigen::VectorXd x_eq = nlc::models::RigidPendulumModel::pack_state(r_inverted);
  const Eigen::VectorXd u_eq = Eigen::Vector3d::Zero();
  mpc.linearize_at(x_eq, u_eq);

  Eigen::VectorXd state = nlc::models::RigidPendulumModel::pack_state(
      r_inverted * nlc::utils::rotm_xyz(Eigen::Vector3d(0.22, -0.18, 0.1)),
      Eigen::Vector3d(0.15, -0.1, 0.0));

  for (int step = 0; step < 160; ++step) {
    const auto res = mpc.solve(state);
    if (!res.has_value()) {
      ADD_FAILURE() << "RigidPendulum solve failed at step " << step;
      return;
    }
    EXPECT_TRUE((res->u0.array() >= -6.0 - 1.0e-6).all());
    EXPECT_TRUE((res->u0.array() <= 6.0 + 1.0e-6).all());
    state = model.step_rkmk4(state, res->u0, config.dt);
  }
  EXPECT_LT(model.state_error(state, x_eq).norm(), 0.03);
}

TEST(GeometricMPCTest, SphericalPendulumStabilizesInvertedEquilibriumViaS2Reduction) {
  const nlc::models::SphericalPendulumModel model;
  ASSERT_EQ(model.reduced_state_dim(), 4);

  nlc::GeometricMPCConfig config;
  config.horizon = 15;
  config.dt = 0.02;

  nlc::GeometricMPC mpc(model, config);
  Eigen::Vector4d q_diag(150.0, 150.0, 15.0, 15.0);
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  const Eigen::MatrixXd p = 5.0 * q;
  const Eigen::MatrixXd r = 0.2 * Eigen::Matrix3d::Identity();
  mpc.set_gains(q, p, r);

  const Eigen::Vector3d u_lim = Eigen::Vector3d::Constant(8.0);
  mpc.set_input_bounds(-u_lim, u_lim);

  // Upright inverted equilibrium q = +e3 on S^2 (unstable open-loop)
  const Eigen::VectorXd x_eq =
      nlc::models::SphericalPendulumModel::pack_state(Eigen::Vector3d::UnitZ());
  const Eigen::VectorXd u_eq = Eigen::Vector3d::Zero();
  mpc.linearize_at(x_eq, u_eq);

  const Eigen::Vector3d q0 = Eigen::Vector3d(0.28, -0.22, 0.93).normalized();
  const Eigen::Vector3d w0 = q0.cross(Eigen::Vector3d(0.1, 0.15, 0.0));
  Eigen::VectorXd state = nlc::models::SphericalPendulumModel::pack_state(q0, w0);
  ASSERT_TRUE(model.is_valid_state(state, 1.0e-10));

  for (int step = 0; step < 150; ++step) {
    const auto res = mpc.solve(state);
    if (!res.has_value()) {
      ADD_FAILURE() << "SphericalPendulum solve failed at step " << step;
      return;
    }
    state = model.step_rkmk4(state, res->u0, config.dt);
    ASSERT_TRUE(model.is_valid_state(state, 1.0e-11));
  }
  EXPECT_LT(model.state_error(state, x_eq).norm(), 0.02);
}

TEST(GeometricMPCTest, QuadrotorHoverAndLtvTrackingWithBounds) {
  const nlc::models::QuadrotorModel model;
  nlc::GeometricMPCConfig config;
  config.horizon = 12;
  config.dt = 0.02;

  nlc::GeometricMPC mpc(model, config);
  Eigen::VectorXd q_diag(12);
  q_diag << 40.0, 40.0, 60.0, 20.0, 20.0, 15.0, 10.0, 10.0, 12.0, 4.0, 4.0, 2.0;
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  Eigen::Vector4d r_diag(0.2, 2.0, 2.0, 2.0);
  const Eigen::MatrixXd r = r_diag.asDiagonal();

  Eigen::Vector4d u_min(0.0, -2.5, -2.5, -1.5);
  Eigen::Vector4d u_max(40.0, 2.5, 2.5, 1.5);
  mpc.set_input_bounds(u_min, u_max);

  // LTI hover
  const Eigen::VectorXd x_eq = nlc::models::QuadrotorModel::pack_state(
      Eigen::Vector3d(0.0, 0.0, 1.0), Eigen::Matrix3d::Identity());
  Eigen::VectorXd u_eq = Eigen::VectorXd::Zero(4);
  u_eq(0) = model.params().m * model.params().g;
  mpc.linearize_at(x_eq, u_eq);
  const Eigen::MatrixXd p_hover = solve_discrete_are(mpc.last_a_d(), mpc.last_b_d(), q, r);
  mpc.set_gains(q, p_hover, r);

  Eigen::VectorXd state = nlc::models::QuadrotorModel::pack_state(
      Eigen::Vector3d(0.35, -0.3, 0.75), nlc::utils::rotm_zyx(Eigen::Vector3d(0.2, -0.12, 0.12)));

  for (int step = 0; step < 200; ++step) {
    const auto res = mpc.solve(state);
    if (!res.has_value()) {
      ADD_FAILURE() << "Quadrotor LTI solve failed at step " << step;
      return;
    }
    EXPECT_TRUE((res->u0.array() >= u_min.array() - 1.0e-6).all());
    EXPECT_TRUE((res->u0.array() <= u_max.array() + 1.0e-6).all());
    state = model.step_rkmk4(state, res->u0, config.dt);
    ASSERT_TRUE(model.is_valid_state(state, 1.0e-11));
  }
  EXPECT_LT(model.state_error(state, x_eq).norm(), 0.02);

  // LTV circular yawing hover trajectory
  const auto circle_ref = [&](double t) {
    static constexpr double kRadius = 0.6;
    static constexpr double kOmega = 1.0;
    const Eigen::Vector3d pos(kRadius * std::sin(kOmega * t), 0.0, 1.0);
    const Eigen::Vector3d vel(kRadius * kOmega * std::cos(kOmega * t), 0.0, 0.0);
    const Eigen::Vector3d acc(-kRadius * kOmega * kOmega * std::sin(kOmega * t), 0.0, 0.0);
    const Eigen::Vector3d force = model.params().m * (acc + model.params().g * model.params().e3);
    const Eigen::Vector3d b3 = force.normalized();
    const Eigen::Vector3d b2 = b3.cross(Eigen::Vector3d::UnitX()).normalized();
    const Eigen::Vector3d b1 = b2.cross(b3);
    Eigen::Matrix3d rot;
    rot.col(0) = b1;
    rot.col(1) = b2;
    rot.col(2) = b3;
    Eigen::VectorXd x_r =
        nlc::models::QuadrotorModel::pack_state(pos, rot, vel, Eigen::Vector3d::Zero());
    Eigen::VectorXd u_r(4);
    u_r << force.norm(), 0.0, 0.0, 0.0;
    return std::pair<Eigen::VectorXd, Eigen::VectorXd>(x_r, u_r);
  };

  const auto [x0_r, u0_r] = circle_ref(0.0);
  (void)u0_r;
  state = nlc::models::QuadrotorModel::pack_state(
      x0_r.segment<3>(0) + Eigen::Vector3d(-0.15, 0.2, -0.15), nlc::utils::rotm_z(0.1),
      x0_r.segment<3>(12));

  for (int step = 0; step < 80; ++step) {
    std::vector<Eigen::VectorXd> x_traj;
    std::vector<Eigen::VectorXd> u_traj;
    for (long k = 0; k <= config.horizon; ++k) {
      const double t_k = (static_cast<double>(step) + static_cast<double>(k)) * config.dt;
      const auto [xk, uk] = circle_ref(t_k);
      x_traj.push_back(xk);
      if (k < config.horizon) {
        u_traj.push_back(uk);
      }
    }
    const auto res = mpc.solve_trajectory(state, x_traj, u_traj);
    if (!res.has_value()) {
      ADD_FAILURE() << "Quadrotor LTV solve_trajectory failed at step " << step;
      return;
    }
    state = model.step_rkmk4(state, res->u0, config.dt);
  }
  const auto [x_final_r, u_final_r] = circle_ref(80.0 * config.dt);
  (void)u_final_r;
  EXPECT_LT((state.head<3>() - x_final_r.head<3>()).norm(), 0.08);
}

TEST(GeometricMPCTest, QuadrotorSuspendedLoadStabilizesCoupledHoverEquilibrium) {
  const nlc::models::QuadrotorSuspendedLoadModel model;
  ASSERT_EQ(model.reduced_state_dim(), 16);

  nlc::GeometricMPCConfig config;
  config.horizon = 15;
  config.dt = 0.02;

  nlc::GeometricMPC mpc(model, config);
  Eigen::VectorXd q_diag(16);
  // x_L(3), xi_q(2), eta_R(3), x_L_dot(3), d_omega_q(2), d_Omega_R(3)
  q_diag << 30.0, 30.0, 50.0, 20.0, 20.0, 15.0, 15.0, 10.0, 10.0, 10.0, 12.0, 4.0, 4.0, 2.0, 2.0,
      1.0;
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  Eigen::Vector4d r_diag(0.2, 2.0, 2.0, 2.0);
  const Eigen::MatrixXd r = r_diag.asDiagonal();

  Eigen::Vector4d u_min(0.0, -4.0, -4.0, -2.0);
  Eigen::Vector4d u_max(40.0, 4.0, 4.0, 2.0);
  mpc.set_input_bounds(u_min, u_max);

  // Hanging cable q = -e3, R = I, u_eq = [(m_q + m_l)*g, 0, 0, 0]
  const Eigen::VectorXd x_eq = nlc::models::QuadrotorSuspendedLoadModel::pack_state(
      Eigen::Vector3d(0.0, 0.0, 1.0), -Eigen::Vector3d::UnitZ(), Eigen::Matrix3d::Identity());
  Eigen::VectorXd u_eq = Eigen::VectorXd::Zero(4);
  u_eq(0) = (model.params().m_q + model.params().m_l) * model.params().g;
  mpc.linearize_at(x_eq, u_eq);
  const Eigen::MatrixXd p_dare = solve_discrete_are(mpc.last_a_d(), mpc.last_b_d(), q, r);
  mpc.set_gains(q, p_dare, r);

  // Perturb load position, swing angle (~10 deg), and quadrotor attitude
  const Eigen::Vector3d q0 = Eigen::Vector3d(0.15, -0.1, -0.98).normalized();
  Eigen::VectorXd state = nlc::models::QuadrotorSuspendedLoadModel::pack_state(
      Eigen::Vector3d(0.2, -0.15, 0.85), q0,
      nlc::utils::rotm_zyx(Eigen::Vector3d(0.1, 0.08, -0.08)));

  for (int step = 0; step < 250; ++step) {
    const auto res = mpc.solve(state);
    if (!res.has_value()) {
      ADD_FAILURE() << "QuadrotorSuspendedLoad solve failed at step " << step;
      return;
    }
    EXPECT_TRUE((res->u0.array() >= u_min.array() - 1.0e-6).all());
    EXPECT_TRUE((res->u0.array() <= u_max.array() + 1.0e-6).all());
    state = model.step_rkmk4(state, res->u0, config.dt);
    ASSERT_TRUE(model.is_valid_state(state, 1.0e-10));
  }
  EXPECT_LT(model.state_error(state, x_eq).norm(), 0.05);
}

TEST(GeometricMPCTest, ValidationAndErrorHandling) {
  const nlc::models::FreeRigidBodyModel model;

  nlc::GeometricMPCConfig bad_horizon;
  bad_horizon.horizon = 0;
  EXPECT_THROW(nlc::GeometricMPC(model, bad_horizon), std::invalid_argument);

  nlc::GeometricMPCConfig bad_dt;
  bad_dt.dt = -0.01;
  EXPECT_THROW(nlc::GeometricMPC(model, bad_dt), std::invalid_argument);

  const Eigen::VectorXd x_default = nlc::models::FreeRigidBodyModel::default_state();
  nlc::GeometricMPC mpc(model);
  EXPECT_THROW((void)mpc.solve(x_default), std::logic_error);
  EXPECT_THROW(mpc.linearize_at(Eigen::VectorXd::Zero(3), Eigen::Vector3d::Zero()),
               std::invalid_argument);
  EXPECT_THROW(mpc.set_input_bounds(Eigen::Vector3d::Ones(), -Eigen::Vector3d::Ones()),
               std::invalid_argument);
  EXPECT_THROW((void)mpc.solve_trajectory(x_default, std::vector<Eigen::VectorXd>(3, x_default),
                                          std::vector<Eigen::VectorXd>(3, Eigen::Vector3d::Zero())),
               std::invalid_argument);

  // Impossible error state bounds yield nullopt cleanly
  const Eigen::VectorXd err_tight = Eigen::VectorXd::Constant(6, 0.01);
  mpc.set_error_state_bounds(-err_tight, err_tight);
  mpc.linearize_at(nlc::models::FreeRigidBodyModel::pack_state(Eigen::Matrix3d::Identity()),
                   Eigen::Vector3d::Zero());
  EXPECT_FALSE(mpc.solve(x_default).has_value());
}
