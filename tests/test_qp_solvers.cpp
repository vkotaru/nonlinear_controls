/**
 * @file test_qp_solvers.cpp
 * @brief Unit tests for QPOasesEigen wrapper and RowMajor QP layout.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <stdexcept>

#include "common/qpoases_eigen.hpp"

namespace nlc = nonlinear_controls;

TEST(QPOasesEigenTest, InvalidDimensionsThrow) {
  EXPECT_THROW(nlc::QPOasesEigen(0, 0), std::invalid_argument);
  EXPECT_THROW(nlc::QPOasesEigen(-2, 1), std::invalid_argument);
  EXPECT_THROW(nlc::QPOasesEigen(2, -1), std::invalid_argument);
}

TEST(QPOasesEigenTest, MismatchedDataThrows) {
  nlc::QPOasesEigen qp(2, 1);
  qp.data().h = Eigen::Matrix3d::Identity();
  EXPECT_THROW(qp.solve(), std::invalid_argument);

  qp.reset_data();
  qp.data().g = Eigen::Vector3d::Zero();
  EXPECT_THROW(qp.solve(), std::invalid_argument);
}

TEST(QPOasesEigenTest, SimpleUnconstrainedQP) {
  nlc::QPOasesEigen qp(2, 0);
  qp.data().h = Eigen::Matrix2d::Identity();
  qp.data().g = Eigen::Vector2d::Zero();
  qp.data().lb = -100.0 * Eigen::Vector2d::Ones();
  qp.data().ub = 100.0 * Eigen::Vector2d::Ones();

  qp.setup();
  const auto status = qp.solve();

  EXPECT_EQ(status, qpOASES::SUCCESSFUL_RETURN);
  EXPECT_TRUE(qp.is_solved());

  const auto x_opt = qp.get_optimizer();
  EXPECT_NEAR(x_opt(0), 0.0, 1.0e-6);
  EXPECT_NEAR(x_opt(1), 0.0, 1.0e-6);
  EXPECT_NEAR(qp.get_objective_value(), 0.0, 1.0e-6);
}

TEST(QPOasesEigenTest, SimpleLinearCostQP) {
  nlc::QPOasesEigen qp(2, 0);
  qp.data().h = Eigen::Matrix2d::Identity();
  qp.data().g << -1.0, -1.0;
  qp.data().lb = -100.0 * Eigen::Vector2d::Ones();
  qp.data().ub = 100.0 * Eigen::Vector2d::Ones();

  qp.setup();
  EXPECT_EQ(qp.solve(), qpOASES::SUCCESSFUL_RETURN);

  const auto x_opt = qp.get_optimizer();
  EXPECT_NEAR(x_opt(0), 1.0, 1.0e-6);
  EXPECT_NEAR(x_opt(1), 1.0, 1.0e-6);
}

TEST(QPOasesEigenTest, QPWithLinearConstraints) {
  nlc::QPOasesEigen qp(2, 1);
  qp.data().h << 1.0, 0.0, 0.0, 0.5;
  qp.data().g << 1.5, 1.0;
  qp.data().a << 1.0, 1.0;
  qp.data().lb_a << -1.0;
  qp.data().ub_a << 2.0;
  qp.data().lb << 0.5, -2.0;
  qp.data().ub << 5.0, 2.0;

  qp.options().setToFast();
  qp.options().printLevel = qpOASES::PL_NONE;
  qp.setup();
  EXPECT_EQ(qp.solve(), qpOASES::SUCCESSFUL_RETURN);

  const auto x_opt = qp.get_optimizer();
  EXPECT_GE(x_opt(0), 0.5 - 1.0e-6);
  EXPECT_LE(x_opt(0), 5.0 + 1.0e-6);
  EXPECT_GE(x_opt(1), -2.0 - 1.0e-6);
  EXPECT_LE(x_opt(1), 2.0 + 1.0e-6);

  const double ax = x_opt(0) + x_opt(1);
  EXPECT_GE(ax, -1.0 - 1.0e-6);
  EXPECT_LE(ax, 2.0 + 1.0e-6);
}

TEST(QPOasesEigenTest, RectangularMultiConstraintExactSolution) {
  // Verify RowMajor constraint matrix A (3x4, non-square and non-symmetric):
  //   min 0.5 * x^T * (2I) * x = ||x||^2
  //   s.t. x0 + 2*x1 >= 5        -> min norm on (x0, x1) is (1, 2)
  //        x2 - x3 >= 2          -> min norm on (x2, x3) is (1, -1)
  //        x0 + x1 + x2 + x3 <= 3  (satisfied with equality at [1, 2, 1, -1])
  nlc::QPOasesEigen qp(4, 3);
  qp.data().h = 2.0 * Eigen::Matrix4d::Identity();
  qp.data().g = Eigen::Vector4d::Zero();
  qp.data().lb = Eigen::Vector4d::Constant(-100.0);
  qp.data().ub = Eigen::Vector4d::Constant(100.0);

  qp.data().a << 1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 1.0, -1.0, 1.0, 1.0, 1.0, 1.0;
  qp.data().lb_a << 5.0, 2.0, -100.0;
  qp.data().ub_a << 100.0, 100.0, 3.0;

  qp.setup();
  ASSERT_EQ(qp.solve(), qpOASES::SUCCESSFUL_RETURN);

  const Eigen::Vector4d expected(1.0, 2.0, 1.0, -1.0);
  EXPECT_LT((qp.get_optimizer() - expected).norm(), 1.0e-6);
}

TEST(QPOasesEigenTest, HotstartUpdatesSolution) {
  nlc::QPOasesEigen qp(2, 1);
  qp.data().h = Eigen::Matrix2d::Identity();
  qp.data().g << -1.0, -1.0;
  qp.data().a << 1.0, 1.0;
  qp.data().lb_a << -10.0;
  qp.data().ub_a << 10.0;
  qp.data().lb << -10.0, -10.0;
  qp.data().ub << 10.0, 10.0;

  ASSERT_EQ(qp.solve(), qpOASES::SUCCESSFUL_RETURN);
  EXPECT_LT((qp.get_optimizer() - Eigen::Vector2d(1.0, 1.0)).norm(), 1.0e-6);

  qp.data().g << 2.0, -3.0;
  ASSERT_EQ(qp.hotstart(), qpOASES::SUCCESSFUL_RETURN);
  EXPECT_LT((qp.get_optimizer() - Eigen::Vector2d(-2.0, 3.0)).norm(), 1.0e-6);
}

TEST(QPOasesEigenTest, InfeasibleQPReturnsFailureAndResetClearsState) {
  nlc::QPOasesEigen qp(2, 1);
  qp.data().h = Eigen::Matrix2d::Identity();
  qp.data().g = Eigen::Vector2d::Zero();
  qp.data().a << 1.0, 1.0;
  qp.data().lb_a << 10.0;
  qp.data().ub_a << 20.0;
  qp.data().lb << -1.0, -1.0;
  qp.data().ub << 1.0, 1.0;

  const auto status = qp.solve();
  EXPECT_NE(status, qpOASES::SUCCESSFUL_RETURN);
  EXPECT_FALSE(qp.is_solved());

  qp.reset_data();
  EXPECT_FALSE(qp.is_solved());
  EXPECT_LT((qp.data().h - Eigen::Matrix2d::Identity()).norm(), 1.0e-12);
}
