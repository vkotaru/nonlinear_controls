/**
 * @file test_data_types.cpp
 * @brief Unit tests for manifold data types (SpecialOrthogonal, SO3, TSO3, TSE3, S2, TS2, Gains,
 * Wrench).
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <memory>

#include "common/utils.hpp"
#include "data_types/data_types.hpp"

namespace nlc = nonlinear_controls;

// =============================================================================
// SpecialOrthogonal & Sn Tests
// =============================================================================

TEST(SpecialOrthogonalTest, DefaultIdentityAndValidity) {
  nlc::manifolds::SpecialOrthogonal<float, 4> r4;
  EXPECT_LT((r4 - Eigen::Matrix4f::Identity()).norm(), 1.0e-6F);
  EXPECT_TRUE(r4.is_valid());

  const auto r4_inv = r4.inverse();
  EXPECT_LT((r4 - r4_inv).norm(), 1.0e-6F);

  // Reflection (det = -1) is not in SO(3)
  Eigen::Matrix3d reflection = Eigen::Matrix3d::Identity();
  reflection(0, 0) = -1.0;
  const nlc::SO3 invalid_r(reflection);
  EXPECT_FALSE(invalid_r.is_valid());
}

TEST(SnTest, DefaultUnitVectorAndValidity) {
  nlc::manifolds::Sn<double, 3> q;
  EXPECT_LT((q - Eigen::Vector3d::UnitZ()).norm(), 1.0e-12);
  EXPECT_TRUE(q.is_valid());

  const nlc::S2 non_unit(Eigen::Vector3d(1.0, 2.0, 3.0));
  EXPECT_FALSE(non_unit.is_valid());
}

// =============================================================================
// SO3 Tests
// =============================================================================

class SO3Test : public ::testing::Test {
protected:
  void SetUp() override {
    r_ = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.4, -0.2, 0.5)));
    r_d_ = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(-0.6, 0.3, -0.1)));
  }

  nlc::SO3 r_;
  nlc::SO3 r_d_;
};

TEST_F(SO3Test, IdentityAndInverse) {
  const nlc::SO3 r_id = nlc::SO3::identity();
  EXPECT_LT((r_id - Eigen::Matrix3d::Identity()).norm(), 1.0e-12);
  EXPECT_LT((r_.inverse() - r_.transpose()).norm(), 1.0e-12);
  EXPECT_TRUE(r_.is_valid());
  EXPECT_TRUE(r_d_.is_valid());
}

TEST_F(SO3Test, ErrorComputationConsistencyAndManualMatch) {
  const Eigen::Vector3d error_member = r_.error(r_d_);
  const Eigen::Vector3d error_static = nlc::SO3::error(r_, r_d_);
  EXPECT_LT((error_member - error_static).norm(), 1.0e-12);

  const Eigen::Matrix3d e_r_hat = 0.5 * (r_d_.transpose() * r_ - r_.transpose() * r_d_);
  const Eigen::Vector3d e_r_manual(e_r_hat(2, 1), e_r_hat(0, 2), e_r_hat(1, 0));
  EXPECT_LT((e_r_manual - error_member).norm(), 1.0e-12);
}

TEST_F(SO3Test, ConfigErrorBounds) {
  EXPECT_NEAR(r_.config_error(r_), 0.0, 1.0e-12);

  const nlc::SO3 r_180(nlc::utils::rotm_z(3.14159265358979323846));
  EXPECT_NEAR(nlc::SO3::config_error(nlc::SO3::identity(), r_180), 2.0, 1.0e-12);
}

// =============================================================================
// TSE3 / TSO3 Tests
// =============================================================================

class TSE3Test : public ::testing::Test {
protected:
  void SetUp() override {
    x_.position = Eigen::Vector3d(1.2, -0.5, 2.3);
    x_.velocity = Eigen::Vector3d(-0.3, 0.8, 0.1);
    x_.acceleration = Eigen::Vector3d(0.0, 0.0, 1.0);
    x_.rotation = nlc::SO3(nlc::utils::rotm_zyx(Eigen::Vector3d(0.3, 0.2, -0.4)));
    x_.omega = Eigen::Vector3d(0.1, -0.2, 0.3);
    x_.d_omega = Eigen::Vector3d(0.5, 0.6, -0.7);

    xd_.position = Eigen::Vector3d::Ones();
    xd_.velocity = Eigen::Vector3d::Zero();
    xd_.rotation = nlc::SO3::identity();
    xd_.omega = Eigen::Vector3d(0.2, 0.1, -0.1);
  }

  nlc::TSE3 x_;
  nlc::TSE3 xd_;
};

TEST_F(TSE3Test, DefaultInitialization) {
  const nlc::TSE3 fresh;
  EXPECT_LT(fresh.position.norm(), 1.0e-12);
  EXPECT_LT(fresh.velocity.norm(), 1.0e-12);
  EXPECT_LT(fresh.acceleration.norm(), 1.0e-12);
  EXPECT_LT(fresh.omega.norm(), 1.0e-12);
  EXPECT_LT(fresh.d_omega.norm(), 1.0e-12);
  EXPECT_LT((fresh.rotation - Eigen::Matrix3d::Identity()).norm(), 1.0e-12);
}

TEST_F(TSE3Test, ErrorOperatorAndManualMatch) {
  const auto error_operator = x_ - xd_;
  const auto error_member = x_.error(xd_);
  EXPECT_LT((error_operator - error_member).norm(), 1.0e-12);

  const Eigen::Matrix3d e_r_hat =
      0.5 * (xd_.rotation.transpose() * x_.rotation - x_.rotation.transpose() * xd_.rotation);
  const Eigen::Vector3d e_r(e_r_hat(2, 1), e_r_hat(0, 2), e_r_hat(1, 0));

  Eigen::Matrix<double, 12, 1> manual_error;
  manual_error << (x_.position - xd_.position), (x_.velocity - xd_.velocity), e_r,
      x_.omega - x_.rotation.transpose() * xd_.rotation * xd_.omega;

  EXPECT_LT((error_operator - manual_error).norm(), 1.0e-12);
}

TEST_F(TSE3Test, ZeroErrorForIdenticalStatesAndExtractTSO3) {
  nlc::TSE3 copy;
  copy = x_;
  EXPECT_LT((x_ - copy).norm(), 1.0e-12);

  const nlc::TSO3 att = x_.extract_tso3();
  EXPECT_LT((att.rotation - x_.rotation).norm(), 1.0e-12);
  EXPECT_LT((att.omega - x_.omega).norm(), 1.0e-12);
  EXPECT_LT((att.d_omega - x_.d_omega).norm(), 1.0e-12);
}

TEST(TSO3Test, PolymorphicDeletion) {
  std::unique_ptr<nlc::TSO3> base_ptr = std::make_unique<nlc::TSE3>();
  EXPECT_LT((base_ptr->rotation - Eigen::Matrix3d::Identity()).norm(), 1.0e-12);
  base_ptr.reset();
}

// =============================================================================
// S2 / TS2 Tests
// =============================================================================

TEST(S2Test, ErrorSignMatchesLyapunovDerivative) {
  const nlc::S2 q(Eigen::Vector3d(1.0, 2.0, 3.0).normalized());
  const nlc::S2 q_d(Eigen::Vector3d(-0.5, 1.0, 2.0).normalized());

  const Eigen::Vector3d eq = q.error(q_d);
  EXPECT_LT((eq - Eigen::Vector3d(q_d).cross(Eigen::Vector3d(q))).norm(), 1.0e-12);

  // Verify d/dt (1 - q . q_d) = -(omega x q) . q_d = (q_d x q) . omega = eq . omega
  const Eigen::Vector3d omega(0.4, -0.7, 1.1);
  const Eigen::Vector3d q_dot = omega.cross(Eigen::Vector3d(q));
  const double psi_dot_direct = -q_dot.dot(Eigen::Vector3d(q_d));
  const double psi_dot_error = eq.dot(omega);
  EXPECT_NEAR(psi_dot_direct, psi_dot_error, 1.0e-12);

  EXPECT_NEAR(q.config_error(q), 0.0, 1.0e-12);
  EXPECT_NEAR(nlc::S2::config_error(nlc::S2::unit_z(), nlc::S2(-Eigen::Vector3d::UnitZ())), 2.0,
              1.0e-12);
}

TEST(TS2Test, AssignmentChainingAndError) {
  nlc::TS2 a;
  nlc::TS2 b;
  nlc::TS2 c;

  c.q = nlc::S2(Eigen::Vector3d(0.0, 1.0, 0.0));
  c.dq = Eigen::Vector3d(0.1, 0.0, 0.0);
  c.omega = Eigen::Vector3d(0.0, 0.0, 0.5);
  c.d_omega = Eigen::Vector3d(0.1, 0.2, 0.3);

  a = b = c;
  EXPECT_LT((a - c).norm(), 1.0e-12);
  EXPECT_LT((b.d_omega - c.d_omega).norm(), 1.0e-12);
}

// =============================================================================
// Gains & Wrench Tests
// =============================================================================

TEST(DataTypesTest, GainsAndWrench) {
  const nlc::Gains default_gains;
  EXPECT_LT(default_gains.kp().norm(), 1.0e-12);
  EXPECT_LT(default_gains.kd().norm(), 1.0e-12);
  EXPECT_LT(default_gains.ki().norm(), 1.0e-12);

  const nlc::Gains custom_gains(Eigen::Vector3d(10.0, 20.0, 30.0), Eigen::Vector3d(1.0, 2.0, 3.0),
                                Eigen::Vector3d(0.1, 0.2, 0.3));
  EXPECT_NEAR(custom_gains.kp().y(), 20.0, 1.0e-12);
  EXPECT_NEAR(custom_gains.kd().z(), 3.0, 1.0e-12);
  EXPECT_NEAR(custom_gains.ki().x(), 0.1, 1.0e-12);

  nlc::Wrench w;
  EXPECT_LT(w.to_vector().norm(), 1.0e-12);
  w.force = Eigen::Vector3d(1.0, 2.0, 3.0);
  w.torque = Eigen::Vector3d(4.0, 5.0, 6.0);
  EXPECT_NEAR(w()(3), 4.0, 1.0e-12);
  EXPECT_NEAR(w.to_vector().sum(), 21.0, 1.0e-12);

  w.reset();
  EXPECT_LT(w.to_vector().norm(), 1.0e-12);
}
