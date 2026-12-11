/**
 * @file test_linear_mpc.cpp
 * @brief Unit tests for LinearMPCBase, LinearMPC, and MPCQPOases.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <algorithm>
#include <stdexcept>

#include "controls/linear_mpc.hpp"
#include "controls/mpc_qpoases.hpp"

namespace nlc = nonlinear_controls;

// =============================================================================
// LinearMPCBase Validation Tests
// =============================================================================

TEST(LinearMPCBaseTest, ConstructionAndValidation) {
  EXPECT_NO_THROW(nlc::LinearMPCBase(10, 4, 2));
  EXPECT_THROW(nlc::LinearMPCBase(0, 4, 2), std::invalid_argument);
  EXPECT_THROW(nlc::LinearMPCBase(10, 0, 2), std::invalid_argument);
  EXPECT_THROW(nlc::LinearMPCBase(10, 4, -1), std::invalid_argument);

  nlc::LinearMPC mpc(5, 2, 1);
  EXPECT_THROW(mpc.set_gains(Eigen::Matrix3d::Identity(), Eigen::Matrix2d::Identity(),
                             Eigen::MatrixXd::Identity(1, 1)),
               std::invalid_argument);
  EXPECT_THROW(mpc.set_input_bounds(Eigen::VectorXd::Ones(1), -Eigen::VectorXd::Ones(1)),
               std::invalid_argument);
  EXPECT_THROW(mpc.set_state_bounds(Eigen::Vector2d::Ones(), -Eigen::Vector2d::Ones()),
               std::invalid_argument);
  EXPECT_THROW(mpc.update_dynamics(Eigen::Matrix3d::Identity(), Eigen::MatrixXd::Zero(2, 1)),
               std::invalid_argument);
  EXPECT_THROW(mpc.set_max_iter(0), std::invalid_argument);
  EXPECT_THROW(mpc.set_cpu_time_limit(-0.1), std::invalid_argument);
}

// =============================================================================
// LinearMPC & MPCQPOases Tests
// =============================================================================

class MPCQPOasesTest : public ::testing::Test {
protected:
  void SetUp() override {
    const double dt = 0.1;

    a_.resize(kNx, kNx);
    a_ << 1.0, dt, 0.0, 1.0;

    b_.resize(kNx, kNu);
    b_ << 0.5 * dt * dt, dt;

    q_ = Eigen::MatrixXd::Identity(kNx, kNx);
    r_ = 0.1 * Eigen::MatrixXd::Identity(kNu, kNu);
    p_ = q_;

    state_lb_.resize(kNx);
    state_ub_.resize(kNx);
    state_lb_ << -10.0, -5.0;
    state_ub_ << 10.0, 5.0;

    input_lb_.resize(kNu);
    input_ub_.resize(kNu);
    input_lb_ << -2.0;
    input_ub_ << 2.0;
  }

  static constexpr int kN = 10;
  static constexpr int kNx = 2;
  static constexpr int kNu = 1;

  Eigen::MatrixXd a_, b_, q_, r_, p_;
  Eigen::VectorXd state_lb_, state_ub_, input_lb_, input_ub_;
};

TEST_F(MPCQPOasesTest, BoundInclusivityChecks) {
  nlc::LinearMPC mpc(kN, kNx, kNu);
  mpc.set_state_bounds(state_lb_, state_ub_);
  mpc.set_input_bounds(input_lb_, input_ub_);

  EXPECT_TRUE(mpc.valid_state(Eigen::Vector2d(0.0, 0.0)));
  EXPECT_TRUE(mpc.valid_state(state_lb_));
  EXPECT_TRUE(mpc.valid_state(state_ub_));
  EXPECT_FALSE(mpc.valid_state(Eigen::Vector2d(10.1, 0.0)));

  EXPECT_TRUE(mpc.valid_input(Eigen::VectorXd::Constant(kNu, 2.0)));
  EXPECT_TRUE(mpc.valid_input(Eigen::VectorXd::Constant(kNu, -2.0)));
  EXPECT_FALSE(mpc.valid_input(Eigen::VectorXd::Constant(kNu, 2.1)));
}

TEST_F(MPCQPOasesTest, UnconstrainedMatchesExactClosedFormSolution) {
  nlc::MPCQPOases mpc(kN, kNx, kNu);
  mpc.init_dynamics(a_, b_);
  mpc.set_gains(q_, p_, r_);

  // Wide bounds so no constraint is active
  const Eigen::VectorXd wide_x = Eigen::VectorXd::Constant(kNx, 1.0e4);
  const Eigen::VectorXd wide_u = Eigen::VectorXd::Constant(kNu, 1.0e4);
  mpc.set_state_bounds(-wide_x, wide_x);
  mpc.set_input_bounds(-wide_u, wide_u);
  mpc.construct();

  const Eigen::Vector2d x0(1.5, -0.8);
  const auto result = mpc.run(x0);
  if (!result.has_value()) {
    ADD_FAILURE() << "Unconstrained MPC failed";
    return;
  }

  // Closed-form unconstrained solution: U* = -H^{-1} F^T x0
  const Eigen::VectorXd u_analytical =
      -mpc.hessian().ldlt().solve(mpc.gradient_map().transpose() * x0);
  EXPECT_LT((*result - u_analytical).norm(), 1.0e-7);
}

TEST_F(MPCQPOasesTest, ActiveStateConstraintsEnforcedStrictly) {
  // 2D decoupled double integrator (nx=4, nu=2, non-square Su matrix)
  const double dt = 0.1;
  Eigen::Matrix4d a2 = Eigen::Matrix4d::Identity();
  a2.topRightCorner<2, 2>() = dt * Eigen::Matrix2d::Identity();
  Eigen::Matrix<double, 4, 2> b2 = Eigen::Matrix<double, 4, 2>::Zero();
  b2.topRows<2>() = 0.5 * dt * dt * Eigen::Matrix2d::Identity();
  b2.bottomRows<2>() = dt * Eigen::Matrix2d::Identity();

  nlc::MPCQPOases mpc(8, 4, 2);
  mpc.init_dynamics(a2, b2);

  Eigen::Vector4d lb_x(-5.0, -5.0, -0.35, -0.35);
  Eigen::Vector4d ub_x(5.0, 5.0, 0.35, 0.35);
  mpc.set_state_bounds(lb_x, ub_x);
  mpc.set_input_bounds(Eigen::Vector2d::Constant(-5.0), Eigen::Vector2d::Constant(5.0));
  mpc.construct();

  const Eigen::Vector4d x0(2.0, -1.5, 0.0, 0.0);
  const auto result = mpc.run(x0);
  ASSERT_TRUE(result.has_value());

  const Eigen::MatrixXd x_traj = mpc.state_trajectory();
  ASSERT_EQ(x_traj.rows(), 4);
  ASSERT_EQ(x_traj.cols(), 8);

  for (int col = 0; col < x_traj.cols(); ++col) {
    for (int row = 0; row < x_traj.rows(); ++row) {
      EXPECT_GE(x_traj(row, col), lb_x(row) - 1.0e-6);
      EXPECT_LE(x_traj(row, col), ub_x(row) + 1.0e-6);
    }
  }
}

TEST_F(MPCQPOasesTest, DrivesToNonZeroReferenceAndOrigin) {
  nlc::MPCQPOases mpc(kN, kNx, kNu);
  mpc.init_dynamics(a_, b_);
  mpc.set_gains(q_, p_, r_);
  mpc.set_state_bounds(state_lb_, state_ub_);
  mpc.set_input_bounds(input_lb_, input_ub_);
  mpc.construct();

  Eigen::VectorXd x = Eigen::Vector2d(2.0, 0.0);
  const Eigen::VectorXd x_ref = Eigen::Vector2d(-1.5, 0.0);

  for (int i = 0; i < 80; ++i) {
    const auto result = mpc.run(x, x_ref);
    if (!result.has_value()) {
      ADD_FAILURE() << "MPC failed tracking step " << i;
      return;
    }
    const double u = result->coeff(0, 0);
    EXPECT_GE(u, input_lb_(0) - 1.0e-6);
    EXPECT_LE(u, input_ub_(0) + 1.0e-6);
    x = a_ * x + b_ * Eigen::Matrix<double, 1, 1>(u);
  }

  EXPECT_NEAR(x(0), x_ref(0), 0.05);
  EXPECT_NEAR(x(1), x_ref(1), 0.05);

  // Also verify single-argument run(x) regulates back to origin
  mpc.reset();
  for (int i = 0; i < 80; ++i) {
    const auto result = mpc.run(x);
    if (!result.has_value()) {
      ADD_FAILURE() << "MPC failed regulation step " << i;
      return;
    }
    x = a_ * x + b_ * result->topRows(kNu);
  }
  EXPECT_NEAR(x(0), 0.0, 0.05);
  EXPECT_NEAR(x(1), 0.0, 0.05);
}

TEST_F(MPCQPOasesTest, InfeasibleCasesReturnNulloptAndRecover) {
  nlc::MPCQPOases mpc(kN, kNx, kNu);
  mpc.init_dynamics(a_, b_);
  mpc.set_gains(q_, p_, r_);
  mpc.set_state_bounds(state_lb_, state_ub_);
  mpc.set_input_bounds(input_lb_, input_ub_);
  mpc.construct();

  // Out-of-bounds initial state
  EXPECT_FALSE(mpc.run(Eigen::Vector2d(15.0, 0.0)).has_value());

  // Physically unreachable state bound at step 1: x0=[9.9, 4.9], dt=0.1 -> x1 >= 10.39 > 10.0
  const auto infeasible = mpc.run(Eigen::Vector2d(9.95, 4.9), Eigen::Vector2d::Zero());
  EXPECT_FALSE(infeasible.has_value());

  // Subsequent valid run should recover cleanly
  const auto valid = mpc.run(Eigen::Vector2d(1.0, 0.0));
  ASSERT_TRUE(valid.has_value());
}

TEST_F(MPCQPOasesTest, ConstructAfterDynamicsUpdateReinitializesSolver) {
  nlc::MPCQPOases mpc(5, kNx, kNu);
  mpc.init_dynamics(a_, b_);
  mpc.set_gains(q_, p_, r_);
  mpc.set_state_bounds(state_lb_, state_ub_);
  mpc.set_input_bounds(input_lb_, input_ub_);
  mpc.construct();

  const Eigen::Vector2d x0(1.0, 0.0);
  const auto sol1 = mpc.run(x0);
  if (!sol1.has_value()) {
    ADD_FAILURE() << "Initial MPC solve failed";
    return;
  }

  // Double the control effectiveness B -> control effort should change
  const auto sol2 = mpc.run(x0, a_, 2.0 * b_);
  if (!sol2.has_value()) {
    ADD_FAILURE() << "Updated dynamics MPC solve failed";
    return;
  }
  EXPECT_GT((*sol1 - *sol2).norm(), 1.0e-3);
}
