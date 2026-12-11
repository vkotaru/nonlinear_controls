/**
 * @file test_geometric_controllers.cpp
 * @brief Unit tests for SO3Controller, SE3Controller, and SO3Clf.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <stdexcept>

#include "common/constants.h"
#include "common/utils.hpp"
#include "controls/SE3_control.h"
#include "controls/SO3_clf.h"
#include "controls/SO3_control.h"

namespace nlc = nonlinear_controls;

namespace {

nlc::TSO3 step_attitude(const nlc::TSO3& state, const Eigen::Vector3d& torque,
                        const Eigen::Matrix3d& inertia, const Eigen::Matrix3d& inertia_inv,
                        double dt) {
  nlc::TSO3 next = state;
  next.rotation = nlc::SO3(state.rotation * nlc::utils::exp_so3(state.omega * dt));
  const Eigen::Vector3d d_omega = inertia_inv * (torque - state.omega.cross(inertia * state.omega));
  next.omega = state.omega + d_omega * dt;
  return next;
}

}  // namespace

// =============================================================================
// SO3Controller Tests
// =============================================================================

TEST(SO3ControllerTest, EquilibriumAndFeedforwardTorque) {
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.02, 0.03, 0.04).asDiagonal();
  nlc::SO3Controller ctrl(inertia);

  nlc::TSO3 x;
  nlc::TSO3 xd;
  Eigen::Vector3d u;

  // At rest equilibrium, torque must be zero
  ctrl.run(0.005, x, xd, u);
  EXPECT_LT(u.norm(), 1.0e-12);

  // Tracking matching non-zero angular velocity/acceleration yields exact feedforward torque
  x.omega = Eigen::Vector3d(0.5, -0.3, 0.2);
  x.d_omega = Eigen::Vector3d(1.0, 2.0, -0.5);
  xd = x;
  ctrl.run(0.005, x, xd, u);

  const Eigen::Vector3d expected = inertia * xd.d_omega + x.omega.cross(inertia * x.omega);
  EXPECT_LT((u - expected).norm(), 1.0e-12);
}

TEST(SO3ControllerTest, ClosedLoopAttitudeConvergence) {
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.08, 0.05, 0.04).asDiagonal();
  const Eigen::Matrix3d inertia_inv = inertia.inverse();

  nlc::SO3Controller ctrl(inertia);
  nlc::Gains gains;
  gains.set_kp(Eigen::Vector3d(15.0, 15.0, 15.0));
  gains.set_kd(Eigen::Vector3d(4.0, 4.0, 4.0));
  ctrl.set_gains(gains);

  nlc::TSO3 x;
  x.rotation = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.9, -0.5, 0.7)));
  x.omega = Eigen::Vector3d(0.2, -0.3, 0.1);

  const nlc::TSO3 xd;
  const double dt = 0.002;
  Eigen::Vector3d u = Eigen::Vector3d::Zero();

  for (int step = 0; step < 2500; ++step) {
    ctrl.run(dt, x, xd, u);
    x = step_attitude(x, u, inertia, inertia_inv, dt);
  }

  EXPECT_LT(x.rotation.config_error(xd.rotation), 1.0e-3);
  EXPECT_LT(x.omega.norm(), 1.0e-3);
}

// =============================================================================
// SE3Controller Tests
// =============================================================================

TEST(SE3ControllerTest, ValidationAndHoverForce) {
  EXPECT_THROW(nlc::SE3Controller(Eigen::Matrix3d::Identity(), 0.0), std::invalid_argument);
  EXPECT_THROW(nlc::SE3Controller(Eigen::Matrix3d::Identity(), -1.5), std::invalid_argument);

  const double mass = 2.2;
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.05, 0.05, 0.09).asDiagonal();
  nlc::SE3Controller ctrl(inertia, mass);

  const nlc::TSE3 x;
  nlc::TSE3 xd;
  nlc::Wrench u;

  ctrl.run(0.005, x, xd, u);
  EXPECT_LT((u.force - mass * nlc::constants::kGravityVector).norm(), 1.0e-12);
  EXPECT_LT(u.torque.norm(), 1.0e-12);

  // Desired feedforward acceleration
  xd.acceleration = Eigen::Vector3d(1.0, -0.5, 2.0);
  ctrl.run(0.005, x, xd, u);
  EXPECT_LT((u.force - mass * (nlc::constants::kGravityVector + xd.acceleration)).norm(), 1.0e-12);
}

TEST(SE3ControllerTest, ClosedLoopPoseConvergence) {
  const double mass = 1.5;
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.06, 0.04, 0.05).asDiagonal();
  const Eigen::Matrix3d inertia_inv = inertia.inverse();

  nlc::SE3Controller ctrl(inertia, mass);
  ctrl.set_position_gains(
      nlc::Gains(Eigen::Vector3d(20.0, 20.0, 25.0), Eigen::Vector3d(12.0, 12.0, 14.0)));
  ctrl.set_gains(nlc::Gains(Eigen::Vector3d(12.0, 12.0, 12.0), Eigen::Vector3d(3.5, 3.5, 3.5)));

  nlc::TSE3 x;
  x.position = Eigen::Vector3d(1.5, -1.0, 2.0);
  x.velocity = Eigen::Vector3d(-0.3, 0.4, -0.2);
  x.rotation = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.6, -0.4, 0.5)));

  nlc::TSE3 xd;
  xd.position = Eigen::Vector3d(0.0, 0.0, 1.0);

  const double dt = 0.002;
  nlc::Wrench u;
  for (int step = 0; step < 3000; ++step) {
    ctrl.run(dt, x, xd, u);

    const Eigen::Vector3d accel = u.force / mass - nlc::constants::kGravityVector;
    x.position += x.velocity * dt + 0.5 * accel * dt * dt;
    x.velocity += accel * dt;

    const nlc::TSO3 att = step_attitude(x.extract_tso3(), u.torque, inertia, inertia_inv, dt);
    x.rotation = att.rotation;
    x.omega = att.omega;
  }

  EXPECT_LT((x.position - xd.position).norm(), 1.0e-3);
  EXPECT_LT(x.velocity.norm(), 1.0e-3);
  EXPECT_LT(x.rotation.config_error(xd.rotation), 1.0e-3);
}

// =============================================================================
// SO3Clf Tests
// =============================================================================

TEST(SO3ClfTest, ValidationRejectsInvalidInertiaAndGains) {
  Eigen::Matrix3d non_pd = Eigen::Matrix3d::Identity();
  non_pd(2, 2) = -0.1;
  EXPECT_THROW(nlc::SO3Clf{non_pd}, std::invalid_argument);

  Eigen::Matrix3d non_sym = Eigen::Matrix3d::Identity();
  non_sym(0, 1) = 0.5;
  EXPECT_THROW(nlc::SO3Clf{non_sym}, std::invalid_argument);

  nlc::SO3Clf clf(Eigen::Matrix3d::Identity());
  EXPECT_THROW(clf.set_clf_gains(0.0, 1.0, 1.0), std::invalid_argument);
  EXPECT_THROW(clf.set_cpu_time_limit(-1.0), std::invalid_argument);
}

TEST(SO3ClfTest, ClosedLoopConvergenceWithAutoInit) {
  const Eigen::Matrix3d inertia = Eigen::Vector3d(0.112533, 0.036203, 0.042673).asDiagonal();
  const Eigen::Matrix3d inertia_inv = inertia.inverse();

  // Deliberately omit clf.init() to verify auto-initialization works safely
  nlc::SO3Clf clf(inertia);

  nlc::TSO3 x;
  x.rotation = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.7, -0.5, 0.4)));
  x.omega = Eigen::Vector3d(0.2, -0.1, 0.15);
  const nlc::TSO3 xd;

  const double dt = 0.002;
  Eigen::Vector3d u = Eigen::Vector3d::Zero();
  double initial_v2 = -1.0;

  for (int step = 0; step < 3000; ++step) {
    ASSERT_TRUE(clf.run(dt, x, xd, u));
    EXPECT_TRUE(clf.last_solve_succeeded());
    if (step == 0) {
      initial_v2 = clf.lyapunov_value();
    }
    x = step_attitude(x, u, inertia, inertia_inv, dt);
  }

  EXPECT_GT(initial_v2, 0.0);
  EXPECT_LT(clf.lyapunov_value(), 1.0e-4);
  EXPECT_LT(x.rotation.config_error(xd.rotation), 1.0e-3);
  EXPECT_LT(x.omega.norm(), 1.0e-3);
}
