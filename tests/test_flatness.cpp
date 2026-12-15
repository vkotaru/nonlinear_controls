/**
 * @file test_flatness.cpp
 * @brief Unit tests for quadrotor differential flatness (`flat2state` and
 * `unit_vector_derivatives`), kinematic/dynamic consistency, and MPC tracking.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "common/flatness.hpp"
#include "common/utils.hpp"
#include "controls/geometric_mpc.hpp"
#include "models/quadrotor_model.hpp"
#include "nonlinear_controls.h"

namespace nlc = nonlinear_controls;

namespace {

nlc::FlatOutput evaluate_figure_eight_with_yaw(double t) {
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

  nlc::FlatOutput flat;
  flat.position = Eigen::Vector3d(0.9 * s1, 0.5 * s2, 1.0 + 0.2 * (1.0 - c2));
  flat.velocity = Eigen::Vector3d(0.9 * w * c1, 1.0 * w * c2, 0.4 * w * s2);
  flat.acceleration = Eigen::Vector3d(-0.9 * w2 * s1, -2.0 * w2 * s2, 0.8 * w2 * c2);
  flat.jerk = Eigen::Vector3d(-0.9 * w3 * c1, -4.0 * w3 * c2, -1.6 * w3 * s2);
  flat.snap = Eigen::Vector3d(0.9 * w4 * s1, 8.0 * w4 * s2, -3.2 * w4 * c2);

  static constexpr double kYawAmp = 0.6;
  static constexpr double kYawRate = 0.7;
  flat.yaw = kYawAmp * std::sin(kYawRate * t);
  flat.yaw_rate = kYawAmp * kYawRate * std::cos(kYawRate * t);
  flat.yaw_acceleration = -kYawAmp * kYawRate * kYawRate * std::sin(kYawRate * t);
  return flat;
}

Eigen::MatrixXd solve_discrete_are(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b,
                                   const Eigen::MatrixXd& q, const Eigen::MatrixXd& r) {
  Eigen::MatrixXd p = q;
  for (int iter = 0; iter < 1500; ++iter) {
    const Eigen::MatrixXd bt_p = b.transpose() * p;
    const Eigen::MatrixXd k = (r + bt_p * b).ldlt().solve(bt_p * a);
    const Eigen::MatrixXd a_cl = a - (b * k);
    Eigen::MatrixXd p_next = q + (a_cl.transpose() * p * a_cl) + (k.transpose() * r * k);
    p_next = 0.5 * (p_next + p_next.transpose());
    if ((p_next - p).cwiseAbs().maxCoeff() < 1.0e-8) {
      return p_next;
    }
    p = p_next;
  }
  return p;
}

}  // namespace

TEST(FlatnessTest, HoverStatesAndDefaultOverload) {
  nlc::FlatOutput flat;
  flat.position = Eigen::Vector3d(1.2, -0.7, 2.5);
  flat.yaw = 0.0;

  nlc::FlatQuadrotorParams params;
  params.mass = 2.4;
  params.gravity = 9.81;
  params.inertia = Eigen::Vector3d(0.03, 0.04, 0.06).asDiagonal();

  const nlc::FlatState hover_zero = nlc::flat2state(flat, params);
  EXPECT_TRUE(hover_zero.se3.position.isApprox(flat.position, 1.0e-12));
  EXPECT_TRUE(hover_zero.se3.velocity.isZero(1.0e-12));
  EXPECT_TRUE(hover_zero.se3.acceleration.isZero(1.0e-12));
  EXPECT_TRUE(hover_zero.se3.rotation.is_identity(1.0e-12));
  EXPECT_TRUE(hover_zero.se3.omega.isZero(1.0e-12));
  EXPECT_TRUE(hover_zero.se3.d_omega.isZero(1.0e-12));
  EXPECT_NEAR(hover_zero.total_thrust, params.mass * params.gravity, 1.0e-12);
  EXPECT_TRUE(
      hover_zero.force.isApprox(Eigen::Vector3d(0.0, 0.0, params.mass * params.gravity), 1.0e-12));
  EXPECT_TRUE(hover_zero.moment.isZero(1.0e-12));

  static constexpr double kYaw = 1.0471975511965976;  // pi / 3
  flat.yaw = kYaw;
  const nlc::FlatState hover_yaw = nlc::flat2state(flat, params);
  EXPECT_TRUE(hover_yaw.se3.rotation.matrix().isApprox(nlc::utils::rotm_z(kYaw), 1.0e-12));
  EXPECT_TRUE(hover_yaw.se3.omega.isZero(1.0e-12));
  EXPECT_TRUE(hover_yaw.se3.d_omega.isZero(1.0e-12));
  EXPECT_NEAR(hover_yaw.total_thrust, params.mass * params.gravity, 1.0e-12);
  EXPECT_TRUE(hover_yaw.moment.isZero(1.0e-12));

  const nlc::FlatState default_overload = nlc::flat2state(flat);
  const nlc::FlatState explicit_default = nlc::flat2state(flat, nlc::FlatQuadrotorParams{});
  EXPECT_TRUE(default_overload.to_quadrotor_state().isApprox(explicit_default.to_quadrotor_state(),
                                                             1.0e-12));
  EXPECT_TRUE(default_overload.to_quadrotor_input().isApprox(explicit_default.to_quadrotor_input(),
                                                             1.0e-12));
}

TEST(FlatnessTest, PureYawRateAndAcceleration) {
  nlc::FlatOutput flat;
  flat.position = Eigen::Vector3d(0.0, 0.0, 1.5);
  flat.yaw = 0.45;
  flat.yaw_rate = -1.25;
  flat.yaw_acceleration = 2.1;

  nlc::FlatQuadrotorParams params;
  params.mass = 1.8;
  params.gravity = 9.81;
  params.inertia << 0.04, 0.002, -0.001, 0.002, 0.05, 0.003, -0.001, 0.003, 0.08;

  const nlc::FlatState state = nlc::flat2state(flat, params);
  const Eigen::Vector3d expected_omega(0.0, 0.0, flat.yaw_rate);
  const Eigen::Vector3d expected_omega_dot(0.0, 0.0, flat.yaw_acceleration);
  const Eigen::Vector3d expected_moment =
      (params.inertia * expected_omega_dot) + expected_omega.cross(params.inertia * expected_omega);

  EXPECT_TRUE(state.se3.rotation.matrix().isApprox(nlc::utils::rotm_z(flat.yaw), 1.0e-12));
  EXPECT_TRUE(state.se3.omega.isApprox(expected_omega, 1.0e-12));
  EXPECT_TRUE(state.se3.d_omega.isApprox(expected_omega_dot, 1.0e-12));
  EXPECT_NEAR(state.total_thrust, params.mass * params.gravity, 1.0e-12);
  EXPECT_TRUE(state.moment.isApprox(expected_moment, 1.0e-12));
}

TEST(FlatnessTest, UnitVectorAndKinematicCentralDifferenceChecks) {
  static constexpr double kStep = 1.0e-4;
  auto vector_fn = [](double t) {
    return Eigen::Vector3d(1.5 * std::cos(0.9 * t) + 0.3, -0.8 * std::sin(1.4 * t) + 0.4,
                           3.0 + 0.7 * std::cos(0.5 * t));
  };
  auto vector_dot_fn = [](double t) {
    return Eigen::Vector3d(-1.35 * std::sin(0.9 * t), -1.12 * std::cos(1.4 * t),
                           -0.35 * std::sin(0.5 * t));
  };
  auto vector_ddot_fn = [](double t) {
    return Eigen::Vector3d(-1.215 * std::cos(0.9 * t), 1.568 * std::sin(1.4 * t),
                           -0.175 * std::cos(0.5 * t));
  };

  for (int idx = 0; idx <= 5; ++idx) {
    const double t = static_cast<double>(idx) * 0.8;
    const nlc::UnitVectorDerivatives analytic =
        nlc::unit_vector_derivatives(vector_fn(t), vector_dot_fn(t), vector_ddot_fn(t));
    EXPECT_NEAR(analytic.unit.norm(), 1.0, 1.0e-12);
    EXPECT_NEAR(analytic.unit.dot(analytic.dot), 0.0, 1.0e-12);

    const auto eval_u = [&](double tau) {
      return nlc::unit_vector_derivatives(vector_fn(tau), vector_dot_fn(tau), vector_ddot_fn(tau));
    };
    const Eigen::Vector3d u_dot_fd =
        (-eval_u(t + 2.0 * kStep).unit + (8.0 * eval_u(t + kStep).unit) -
         (8.0 * eval_u(t - kStep).unit) + eval_u(t - 2.0 * kStep).unit) /
        (12.0 * kStep);
    const Eigen::Vector3d u_ddot_fd =
        (-eval_u(t + 2.0 * kStep).dot + (8.0 * eval_u(t + kStep).dot) -
         (8.0 * eval_u(t - kStep).dot) + eval_u(t - 2.0 * kStep).dot) /
        (12.0 * kStep);
    EXPECT_LT((analytic.dot - u_dot_fd).norm(), 1.0e-9);
    EXPECT_LT((analytic.ddot - u_ddot_fd).norm(), 1.0e-8);
  }

  nlc::FlatQuadrotorParams params;
  params.mass = 3.1;
  params.gravity = 9.81;
  params.inertia << 0.08, 0.005, -0.002, 0.005, 0.09, 0.004, -0.002, 0.004, 0.14;

  for (int idx = 0; idx <= 10; ++idx) {
    const double t = static_cast<double>(idx) * 0.7;
    const nlc::FlatState s0 = nlc::flat2state(evaluate_figure_eight_with_yaw(t), params);
    const nlc::FlatState s_p1 = nlc::flat2state(evaluate_figure_eight_with_yaw(t + kStep), params);
    const nlc::FlatState s_m1 = nlc::flat2state(evaluate_figure_eight_with_yaw(t - kStep), params);
    const nlc::FlatState s_p2 =
        nlc::flat2state(evaluate_figure_eight_with_yaw(t + 2.0 * kStep), params);
    const nlc::FlatState s_m2 =
        nlc::flat2state(evaluate_figure_eight_with_yaw(t - 2.0 * kStep), params);

    const Eigen::Matrix3d& r = s0.se3.rotation.matrix();
    EXPECT_TRUE((r.transpose() * r).isIdentity(1.0e-12));
    EXPECT_NEAR(r.determinant(), 1.0, 1.0e-12);

    const Eigen::Matrix3d r_dot_fd =
        (-s_p2.se3.rotation.matrix() + (8.0 * s_p1.se3.rotation.matrix()) -
         (8.0 * s_m1.se3.rotation.matrix()) + s_m2.se3.rotation.matrix()) /
        (12.0 * kStep);
    const Eigen::Matrix3d r_dot_analytic = r * nlc::utils::hat(s0.se3.omega);
    EXPECT_LT((r_dot_analytic - r_dot_fd).norm(), 1.0e-9);

    const Eigen::Vector3d omega_dot_fd =
        (-s_p2.se3.omega + (8.0 * s_p1.se3.omega) - (8.0 * s_m1.se3.omega) + s_m2.se3.omega) /
        (12.0 * kStep);
    EXPECT_LT((s0.se3.d_omega - omega_dot_fd).norm(), 1.0e-8);
  }
}

TEST(FlatnessTest, QuadrotorModelAccelerationsAndOpenLoopRkmk4Parity) {
  nlc::models::QuadrotorModel::Params model_params;
  model_params.m = 2.6;
  model_params.g = 9.81;
  model_params.e3 = nlc::constants::kE3;
  model_params.j << 0.06, 0.003, -0.002, 0.003, 0.075, 0.001, -0.002, 0.001, 0.12;
  const nlc::models::QuadrotorModel quadrotor(model_params);

  nlc::FlatQuadrotorParams flat_params;
  flat_params.mass = model_params.m;
  flat_params.gravity = model_params.g;
  flat_params.inertia = model_params.j;
  flat_params.e3 = model_params.e3;

  // Verify instantaneous continuous-time equations of motion match flatness state/input exactly.
  for (int idx = 0; idx <= 16; ++idx) {
    const double t = static_cast<double>(idx) * 0.5;
    const nlc::FlatOutput flat = evaluate_figure_eight_with_yaw(t);
    const nlc::FlatState flat_state = nlc::flat2state(flat, flat_params);
    const Eigen::VectorXd x = flat_state.to_quadrotor_state();
    const Eigen::VectorXd u = flat_state.to_quadrotor_input();
    ASSERT_TRUE(quadrotor.is_valid_state(x, 1.0e-11));

    const Eigen::VectorXd acc = quadrotor.accelerations(x, u);
    EXPECT_TRUE(acc.segment<3>(0).isApprox(flat.acceleration, 1.0e-12));
    EXPECT_TRUE(acc.segment<3>(3).isApprox(flat_state.se3.d_omega, 1.0e-12));
  }

  // Open-loop RKMK4 integration along the flat feedforward controls (zero-order hold per fine
  // step).
  static constexpr double kDt = 0.002;
  static constexpr int kSteps = 1000;
  Eigen::VectorXd sim_state =
      nlc::flat2state(evaluate_figure_eight_with_yaw(0.0), flat_params).to_quadrotor_state();
  for (int step = 0; step < kSteps; ++step) {
    const double t_mid = (static_cast<double>(step) + 0.5) * kDt;
    const Eigen::VectorXd u_ff =
        nlc::flat2state(evaluate_figure_eight_with_yaw(t_mid), flat_params).to_quadrotor_input();
    sim_state = quadrotor.step_rkmk4(sim_state, u_ff, kDt);
    ASSERT_TRUE(quadrotor.is_valid_state(sim_state, 1.0e-11));
  }

  const Eigen::VectorXd expected_end =
      nlc::flat2state(evaluate_figure_eight_with_yaw(static_cast<double>(kSteps) * kDt),
                      flat_params)
          .to_quadrotor_state();
  EXPECT_LT((sim_state.segment<3>(0) - expected_end.segment<3>(0)).norm(), 5.0e-4);
  EXPECT_LT((sim_state.segment<3>(12) - expected_end.segment<3>(12)).norm(), 5.0e-4);
  EXPECT_LT(quadrotor.state_error(sim_state, expected_end).norm(), 2.0e-3);
}

TEST(FlatnessTest, ClosedLoopGeometricMpcFigureEightTracking) {
  const nlc::models::QuadrotorModel quadrotor;
  const auto& model_params = quadrotor.params();

  nlc::FlatQuadrotorParams flat_params;
  flat_params.mass = model_params.m;
  flat_params.gravity = model_params.g;
  flat_params.inertia = model_params.j;
  flat_params.e3 = model_params.e3;

  nlc::GeometricMPCConfig config;
  config.horizon = 12;
  config.dt = 0.02;
  nlc::GeometricMPC mpc(quadrotor, config);

  Eigen::VectorXd q_diag(12);
  q_diag << 60.0, 60.0, 80.0, 25.0, 25.0, 20.0, 12.0, 12.0, 15.0, 4.0, 4.0, 3.0;
  const Eigen::MatrixXd q = q_diag.asDiagonal();
  const Eigen::MatrixXd r = Eigen::Vector4d(0.2, 2.0, 2.0, 2.0).asDiagonal();

  const Eigen::VectorXd x_hover =
      nlc::models::QuadrotorModel::pack_state(Eigen::Vector3d::Zero(), Eigen::Matrix3d::Identity());
  Eigen::VectorXd u_hover = Eigen::VectorXd::Zero(4);
  u_hover(0) = model_params.m * model_params.g;
  mpc.linearize_at(x_hover, u_hover);
  const Eigen::MatrixXd p = solve_discrete_are(mpc.last_a_d(), mpc.last_b_d(), q, r);
  mpc.set_gains(q, p, r);

  const nlc::FlatState x0_ref = nlc::flat2state(evaluate_figure_eight_with_yaw(0.0), flat_params);
  Eigen::VectorXd state = nlc::models::QuadrotorModel::pack_state(
      x0_ref.se3.position + Eigen::Vector3d(0.15, -0.12, -0.1),
      (x0_ref.se3.rotation * nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.08, -0.06, 0.07))))
          .matrix(),
      x0_ref.se3.velocity, x0_ref.se3.omega);
  const double initial_pos_err = (state.segment<3>(0) - x0_ref.se3.position).norm();

  static constexpr int kSimSteps = 120;
  for (int step = 0; step < kSimSteps; ++step) {
    std::vector<Eigen::VectorXd> x_traj;
    std::vector<Eigen::VectorXd> u_traj;
    x_traj.reserve(static_cast<std::size_t>(config.horizon) + 1U);
    u_traj.reserve(static_cast<std::size_t>(config.horizon));

    for (long k = 0; k <= config.horizon; ++k) {
      const double t_k = (static_cast<double>(step) + static_cast<double>(k)) * config.dt;
      const nlc::FlatState ref = nlc::flat2state(evaluate_figure_eight_with_yaw(t_k), flat_params);
      x_traj.push_back(ref.to_quadrotor_state());
      if (k < config.horizon) {
        u_traj.emplace_back(ref.to_quadrotor_input());
      }
    }

    const auto solution = mpc.solve_trajectory(state, x_traj, u_traj);
    if (!solution.has_value()) {
      ADD_FAILURE() << "Quadrotor LTV solve_trajectory failed at step " << step;
      return;
    }
    state = quadrotor.step_rkmk4(state, solution->u0, config.dt);
    ASSERT_TRUE(quadrotor.is_valid_state(state, 1.0e-11));
  }

  const nlc::FlatState end_ref = nlc::flat2state(
      evaluate_figure_eight_with_yaw(static_cast<double>(kSimSteps) * config.dt), flat_params);
  const double final_pos_err = (state.segment<3>(0) - end_ref.se3.position).norm();
  EXPECT_LT(final_pos_err, 0.25 * initial_pos_err);
  EXPECT_LT(final_pos_err, 0.03);
}

TEST(FlatnessTest, ParameterValidationAndSingularityDetection) {
  nlc::FlatOutput valid_flat;
  nlc::FlatQuadrotorParams bad_params;

  bad_params.mass = 0.0;
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);
  bad_params.mass = -2.0;
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);
  bad_params.mass = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);

  bad_params = nlc::FlatQuadrotorParams{};
  bad_params.gravity = -0.1;
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);
  bad_params.gravity = std::numeric_limits<double>::infinity();
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);

  bad_params = nlc::FlatQuadrotorParams{};
  bad_params.e3 = Eigen::Vector3d::Zero();
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);

  bad_params = nlc::FlatQuadrotorParams{};
  bad_params.inertia(0, 1) = 0.2;
  bad_params.inertia(1, 0) = 0.0;
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);

  bad_params = nlc::FlatQuadrotorParams{};
  bad_params.inertia = Eigen::Vector3d(1.0, 0.0, 1.0).asDiagonal();
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);

  bad_params = nlc::FlatQuadrotorParams{};
  bad_params.inertia = Eigen::Vector3d(1.0, -0.5, 1.0).asDiagonal();
  EXPECT_THROW(nlc::flat2state(valid_flat, bad_params), std::invalid_argument);

  nlc::FlatOutput bad_flat;
  bad_flat.snap.z() = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(nlc::flat2state(bad_flat), std::invalid_argument);
  bad_flat = nlc::FlatOutput{};
  bad_flat.yaw_rate = std::numeric_limits<double>::infinity();
  EXPECT_THROW(nlc::flat2state(bad_flat), std::invalid_argument);

  // Zero-thrust singularity (freefall acceleration cancels gravity).
  nlc::FlatOutput freefall;
  freefall.acceleration = Eigen::Vector3d(0.0, 0.0, -nlc::constants::kGravity);
  EXPECT_THROW(nlc::flat2state(freefall), std::domain_error);

  // Collinear heading singularity (force aligned with b1c).
  nlc::FlatOutput collinear;
  collinear.acceleration = Eigen::Vector3d(10.0, 0.0, -nlc::constants::kGravity);
  collinear.yaw = 0.0;
  EXPECT_THROW(nlc::flat2state(collinear), std::domain_error);

  // Direct unit_vector_derivatives validation.
  EXPECT_THROW(nlc::unit_vector_derivatives(Eigen::Vector3d::UnitZ(), Eigen::Vector3d::Zero(),
                                            Eigen::Vector3d::Zero(), 0.0),
               std::invalid_argument);
  EXPECT_THROW(nlc::unit_vector_derivatives(
                   Eigen::Vector3d(std::numeric_limits<double>::quiet_NaN(), 0.0, 1.0),
                   Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()),
               std::invalid_argument);
  EXPECT_THROW(nlc::unit_vector_derivatives(Eigen::Vector3d(1.0e-12, 0.0, 0.0),
                                            Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()),
               std::domain_error);
}
