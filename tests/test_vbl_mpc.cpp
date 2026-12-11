/**
 * @file test_vbl_mpc.cpp
 * @brief Unit tests for DoubleIntMPC, SO3VblMPC, and SE3VblMPC.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <cmath>
#include <stdexcept>

#include "common/constants.h"
#include "common/utils.hpp"
#include "controls/SE3_vblmpc.h"
#include "controls/SO3_vblmpc.h"
#include "controls/double_int_mpc.hpp"

namespace nlc = nonlinear_controls;

// =============================================================================
// DoubleIntMPC Tests (1D, 2D, 3D)
// =============================================================================

TEST(DoubleIntMPCTest, ValidationThrows) {
  EXPECT_THROW((nlc::DoubleIntMPC<3>(0, 0.01)), std::invalid_argument);
  EXPECT_THROW((nlc::DoubleIntMPC<3>(5, 0.0)), std::invalid_argument);
}

TEST(DoubleIntMPCTest, ConvergesInOneTwoAndThreeDimensions) {
  const double dt = 0.02;
  const int horizon = 10;

  // 1D
  nlc::DoubleIntMPC<1> mpc1(horizon, dt);
  nlc::VectorXd x1(2);
  x1 << 1.2, -0.3;
  for (int i = 0; i < 150; ++i) {
    const auto u = mpc1.run(x1);
    if (!u.has_value()) {
      ADD_FAILURE() << "1D MPC failed at step " << i;
      return;
    }
    EXPECT_LE(std::abs(u->coeff(0)), nlc::constants::kGravity + 1.0e-6);
    x1 = mpc1.update_state(x1, *u);
  }
  EXPECT_LT(x1.norm(), 0.05);

  // 2D with non-zero goal
  nlc::DoubleIntMPC<2> mpc2(horizon, dt);
  nlc::VectorXd x2(4);
  x2 << -0.5, 0.8, 0.0, 0.0;
  nlc::VectorXd g2(4);
  g2 << 0.4, -0.2, 0.0, 0.0;
  for (int i = 0; i < 150; ++i) {
    const auto u = mpc2.run(x2, g2);
    if (!u.has_value()) {
      ADD_FAILURE() << "2D MPC failed at step " << i;
      return;
    }
    x2 = mpc2.update_state(x2, *u);
  }
  EXPECT_LT((x2 - g2).norm(), 0.05);

  // 3D
  nlc::DoubleIntMPC<3> mpc3(horizon, dt);
  nlc::VectorXd x3(6);
  x3 << 0.8, -0.6, 1.0, 0.1, -0.2, 0.1;
  for (int i = 0; i < 150; ++i) {
    const auto u = mpc3.run(x3);
    if (!u.has_value()) {
      ADD_FAILURE() << "3D MPC failed at step " << i;
      return;
    }
    x3 = mpc3.update_state(x3, *u);
  }
  EXPECT_LT(x3.norm(), 0.05);
}

// =============================================================================
// SO3VblMPC Tests (LTI and LTV)
// =============================================================================

TEST(SO3VblMPCTest, ValidationAndDelegatingConstructor) {
  EXPECT_THROW(nlc::SO3VblMPC(true, 0, 0.005), std::invalid_argument);
  EXPECT_THROW(nlc::SO3VblMPC(true, 5, -0.005), std::invalid_argument);

  Eigen::Matrix3d bad_inertia = Eigen::Matrix3d::Identity();
  bad_inertia(1, 1) = -1.0;
  EXPECT_THROW(nlc::SO3VblMPC(true, 5, 0.005, bad_inertia), std::invalid_argument);

  // Delegating 3-arg constructor must initialize inertia properly
  nlc::SO3VblMPC default_mpc(true, 5, 0.005);
  nlc::TSO3 state;
  state.rotation = nlc::SO3(nlc::utils::rotm_z(0.2));
  const auto torque = default_mpc.run(state);
  if (!torque.has_value()) {
    ADD_FAILURE() << "Delegating SO3VblMPC run failed";
    return;
  }
  EXPECT_GT(torque->norm(), 0.0);
}

TEST(SO3VblMPCTest, LtiClosedLoopConvergence) {
  const double dt = 0.005;
  const int horizon = 5;
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.112533, 0.036203, 0.042673).asDiagonal();

  nlc::SO3VblMPC mpc(true, horizon, dt, inertia);
  nlc::TSO3 x;
  x.rotation = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.5, -0.3, 0.4)));
  x.omega = Eigen::Vector3d(0.2, -0.1, 0.1);
  const nlc::TSO3 xd;

  Eigen::Vector3d u = Eigen::Vector3d::Zero();
  for (int step = 0; step < 600; ++step) {
    ASSERT_TRUE(mpc.run(dt, x, xd, u));
    mpc.update_state(x, u);
  }

  EXPECT_LT(x.rotation.config_error(xd.rotation), 1.0e-3);
  EXPECT_LT(x.omega.norm(), 1.0e-2);
}

TEST(SO3VblMPCTest, LtvClosedLoopTrajectoryTracking) {
  const double dt = 0.005;
  const int horizon = 5;
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.112533, 0.036203, 0.042673).asDiagonal();

  nlc::SO3VblMPC mpc(false, horizon, dt, inertia);

  nlc::TSO3 x;
  x.rotation = nlc::SO3(nlc::utils::rotm_y(0.3));

  nlc::TSO3 xd;
  Eigen::Vector3d u = Eigen::Vector3d::Zero();
  const double freq = 1.0;
  const double amp = 0.25;

  for (int step = 0; step < 800; ++step) {
    const double t = static_cast<double>(step) * dt;
    const double theta = amp * std::sin(freq * t);
    const double d_theta = amp * freq * std::cos(freq * t);
    const double d2_theta = -amp * freq * freq * std::sin(freq * t);

    xd.rotation = nlc::SO3(nlc::utils::rotm_y(theta));
    xd.omega = Eigen::Vector3d(0.0, d_theta, 0.0);
    xd.d_omega = Eigen::Vector3d(0.0, d2_theta, 0.0);

    ASSERT_TRUE(mpc.run(dt, x, xd, u));
    mpc.update_state(x, u);
  }

  EXPECT_LT(x.rotation.config_error(xd.rotation), 5.0e-3);
  EXPECT_LT((x.omega - xd.omega).norm(), 0.05);
}

// =============================================================================
// SE3VblMPC Tests
// =============================================================================

TEST(SE3VblMPCTest, ValidationAndClosedLoopNonUnitMass) {
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.112533, 0.036203, 0.042673).asDiagonal();
  EXPECT_THROW(nlc::SE3VblMPC(true, 5, 0.005, 0.0, inertia), std::invalid_argument);
  EXPECT_THROW(nlc::SE3VblMPC(true, 5, 0.005, -2.0, inertia), std::invalid_argument);

  const double dt = 0.01;
  const double mass = 2.5;
  const Eigen::Matrix3d inertia_inv = inertia.inverse();
  nlc::SE3VblMPC mpc(true, 8, dt, mass, inertia);
  mpc.init();

  nlc::TSE3 x;
  x.position = Eigen::Vector3d(0.8, -0.6, 1.5);
  x.velocity = Eigen::Vector3d(0.0, 0.0, 0.0);
  x.rotation = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.4, -0.25, 0.3)));

  nlc::TSE3 xd;
  xd.position = Eigen::Vector3d(0.0, 0.0, 1.0);

  nlc::Wrench u;
  for (int step = 0; step < 300; ++step) {
    ASSERT_TRUE(mpc.run(dt, x, xd, u));

    const Eigen::Vector3d accel = u.force / mass - nlc::constants::kGravityVector;
    x.position += x.velocity * dt + 0.5 * accel * dt * dt;
    x.velocity += accel * dt;

    x.rotation = nlc::SO3(x.rotation * nlc::utils::exp_so3(x.omega * dt));
    const Eigen::Vector3d d_omega = inertia_inv * (u.torque - x.omega.cross(inertia * x.omega));
    x.omega += d_omega * dt;
  }

  EXPECT_LT((x.position - xd.position).norm(), 0.05);
  EXPECT_LT(x.velocity.norm(), 0.05);
  EXPECT_LT(x.rotation.config_error(xd.rotation), 1.0e-3);
}
