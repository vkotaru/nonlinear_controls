/**
 * @file test_data_types.cpp
 * @brief Unit tests for manifold data types (SpecialOrthogonal, Sn, SO3, SE3, TSO3, TSE3, S2,
 * TS2, Gains, Wrench).
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "common/utils.hpp"
#include "data_types/data_types.hpp"

namespace nlc = nonlinear_controls;

// Compile-time encapsulation & value-type checks
static_assert(!std::is_base_of_v<Eigen::Matrix3d, nlc::SO3>,
              "SO3 should use composition instead of inheriting Eigen::Matrix3d");
static_assert(!std::is_base_of_v<Eigen::Vector3d, nlc::S2>,
              "S2 should use composition instead of inheriting Eigen::Vector3d");
static_assert(!std::is_base_of_v<nlc::TSO3, nlc::TSE3>,
              "TSE3 should compose attitude state instead of inheriting TSO3");
static_assert(!std::is_polymorphic_v<nlc::TSO3>, "TSO3 should be a non-polymorphic value type");
static_assert(!std::is_polymorphic_v<nlc::TSE3>, "TSE3 should be a non-polymorphic value type");
static_assert(std::is_same_v<decltype(std::declval<nlc::SO3>().inverse()), nlc::SO3>,
              "SO3::inverse() must return SO3 rather than base SpecialOrthogonal");

// =============================================================================
// SpecialOrthogonal & Sn Tests
// =============================================================================

TEST(SpecialOrthogonalTest, DefaultIdentityValidityAndProjection) {
  nlc::manifolds::SpecialOrthogonal<float, 4> r4;
  EXPECT_TRUE(r4.is_identity(1.0e-6F));
  EXPECT_TRUE(r4.is_valid());
  EXPECT_TRUE(r4.inverse().is_approx(r4, 1.0e-6F));

  // Reflection (det = -1) is not in SO(3)
  Eigen::Matrix3d reflection = Eigen::Matrix3d::Identity();
  reflection(0, 0) = -1.0;
  nlc::SO3 invalid_r(reflection);
  EXPECT_FALSE(invalid_r.is_valid());

  // projecting improper / noisy matrix restores valid SO(3)
  Eigen::Matrix3d noisy = nlc::utils::rotm_zyx(Eigen::Vector3d(0.4, -0.2, 0.5));
  noisy(0, 0) += 0.05;
  noisy(1, 2) -= 0.03;
  const nlc::SO3 projected = nlc::SO3::project(noisy);
  EXPECT_TRUE(projected.is_valid(1.0e-12));
  EXPECT_NEAR(projected.determinant(), 1.0, 1.0e-12);

  invalid_r.project_in_place();
  EXPECT_TRUE(invalid_r.is_valid(1.0e-12));
  EXPECT_NEAR(invalid_r.determinant(), 1.0, 1.0e-12);

  Eigen::Matrix3d non_finite = Eigen::Matrix3d::Identity();
  non_finite(0, 0) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW((void)nlc::SO3::project(non_finite), std::invalid_argument);
}

TEST(SnTest, DefaultUnitVectorValidityAndProjection) {
  const nlc::manifolds::Sn<double, 3> q;
  EXPECT_TRUE(q.vector().isApprox(Eigen::Vector3d::UnitZ(), 1.0e-12));
  EXPECT_TRUE(q.is_valid());

  nlc::S2 non_unit(Eigen::Vector3d(1.0, 2.0, 3.0));
  EXPECT_FALSE(non_unit.is_valid());

  const nlc::S2 proj = non_unit.projected();
  EXPECT_TRUE(proj.is_valid(1.0e-12));
  EXPECT_TRUE(proj.vector().isApprox(Eigen::Vector3d(1.0, 2.0, 3.0).normalized(), 1.0e-12));

  non_unit.project_in_place();
  EXPECT_TRUE(non_unit.is_valid(1.0e-12));

  EXPECT_THROW((void)nlc::S2::project(Eigen::Vector3d::Zero()), std::domain_error);
  EXPECT_THROW((void)nlc::S2::project(Eigen::Vector3d::UnitZ(), 0.0), std::invalid_argument);
  EXPECT_THROW(
      (void)nlc::S2::project(Eigen::Vector3d(std::numeric_limits<double>::infinity(), 0.0, 1.0)),
      std::invalid_argument);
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

TEST_F(SO3Test, IdentityInverseGroupCompositionAndExpLog) {
  const nlc::SO3 r_id = nlc::SO3::identity();
  EXPECT_TRUE(r_id.is_identity(1.0e-12));
  EXPECT_TRUE(r_.inverse().matrix().isApprox(r_.transpose(), 1.0e-12));
  EXPECT_TRUE((r_ * r_.inverse()).is_identity(1.0e-12));
  EXPECT_TRUE((r_.inverse() * r_).is_identity(1.0e-12));
  EXPECT_TRUE(r_.is_valid());
  EXPECT_TRUE(r_d_.is_valid());

  // Chaining SO3::inverse() directly into SO3::error()
  EXPECT_TRUE(
      r_.inverse().error(r_d_).isApprox(nlc::SO3::error(r_.transpose(), r_d_.matrix()), 1.0e-12));

  // Action on vector matches composition
  const Eigen::Vector3d v(0.7, -1.2, 0.4);
  EXPECT_TRUE(((r_ * r_d_) * v).isApprox(r_ * (r_d_ * v), 1.0e-12));

  // Exp / Log round trips
  const std::vector<Eigen::Vector3d> omegas = {
      Eigen::Vector3d::Zero(),
      Eigen::Vector3d(1.0e-9, -2.0e-9, 1.5e-9),
      Eigen::Vector3d(0.3, -0.5, 0.8),
      Eigen::Vector3d(3.14159 - 1.0e-4, 0.0, 0.0),
  };
  for (const auto& omega : omegas) {
    const nlc::SO3 r_exp = nlc::SO3::exp(omega);
    EXPECT_TRUE(r_exp.is_valid(1.0e-11));
    EXPECT_TRUE(r_exp.log().isApprox(omega, 1.0e-8));
  }
}

TEST_F(SO3Test, ErrorComputationConsistencyAndManualMatch) {
  const Eigen::Vector3d error_member = r_.error(r_d_);
  const Eigen::Vector3d error_static = nlc::SO3::error(r_, r_d_);
  EXPECT_LT((error_member - error_static).norm(), 1.0e-12);

  const Eigen::Matrix3d e_r_hat =
      0.5 * (r_d_.transpose() * r_.matrix() - r_.transpose() * r_d_.matrix());
  const Eigen::Vector3d e_r_manual(e_r_hat(2, 1), e_r_hat(0, 2), e_r_hat(1, 0));
  EXPECT_LT((e_r_manual - error_member).norm(), 1.0e-12);
}

TEST_F(SO3Test, ConfigErrorBounds) {
  EXPECT_NEAR(r_.config_error(r_), 0.0, 1.0e-12);

  const nlc::SO3 r_180(nlc::utils::rotm_z(3.14159265358979323846));
  EXPECT_NEAR(nlc::SO3::config_error(nlc::SO3::identity(), r_180), 2.0, 1.0e-12);
}

// =============================================================================
// SE3 Tests
// =============================================================================

TEST(SE3Test, GroupOperationsMatrixRoundTripAndValidation) {
  const nlc::SE3 id = nlc::SE3::identity();
  EXPECT_TRUE(id.is_valid(1.0e-12));
  EXPECT_TRUE(id.matrix().isIdentity(1.0e-12));

  const nlc::SO3 r1(nlc::utils::rotm_zyx(Eigen::Vector3d(0.5, -0.3, 0.7)));
  const Eigen::Vector3d p1(1.5, -2.0, 0.8);
  const nlc::SE3 t1(r1, p1);

  const nlc::SO3 r2(nlc::utils::rotm_zyx(Eigen::Vector3d(-0.2, 0.4, 0.9)));
  const Eigen::Vector3d p2(-0.5, 1.2, 3.1);
  const nlc::SE3 t2(r2, p2);

  EXPECT_TRUE(t1.is_valid(1.0e-12));
  EXPECT_TRUE((t1 * t1.inverse()).is_approx(id, 1.0e-12));
  EXPECT_TRUE((t1.inverse() * t1).is_approx(id, 1.0e-12));

  const nlc::SE3 t12 = t1 * t2;
  EXPECT_TRUE(t12.matrix().isApprox(t1.matrix() * t2.matrix(), 1.0e-12));

  const Eigen::Vector3d pt(0.3, -1.1, 2.4);
  EXPECT_TRUE((t12 * pt).isApprox(t1 * (t2 * pt), 1.0e-12));

  // Homogeneous matrix reconstruction & projection
  const nlc::SE3 rebuilt = nlc::SE3::from_matrix(t1.matrix());
  EXPECT_TRUE(rebuilt.is_approx(t1, 1.0e-12));

  Eigen::Matrix4d corrupted = t1.matrix();
  corrupted(0, 0) += 0.04;
  corrupted(2, 1) -= 0.02;
  EXPECT_FALSE(nlc::SE3::from_matrix(corrupted).is_valid(1.0e-6));
  EXPECT_TRUE(nlc::SE3::project(corrupted).is_valid(1.0e-12));

  Eigen::Matrix4d bad_mat = Eigen::Matrix4d::Identity();
  bad_mat(1, 3) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW((void)nlc::SE3::from_matrix(bad_mat), std::invalid_argument);
  EXPECT_THROW((void)nlc::SE3::project(bad_mat), std::invalid_argument);

  // Tracking error and configuration error
  EXPECT_TRUE(t1.error(t1).isZero(1.0e-12));
  EXPECT_NEAR(t1.config_error(t1), 0.0, 1.0e-12);
  const Eigen::Matrix<double, 6, 1> err = t1.error(t2);
  EXPECT_TRUE(err.head<3>().isApprox(p1 - p2, 1.0e-12));
  EXPECT_TRUE(err.tail<3>().isApprox(r1.error(r2), 1.0e-12));
}

TEST(SE3Test, ExpLogTwistRoundTrips) {
  std::vector<Eigen::Matrix<double, 6, 1>> twists;
  {
    Eigen::Matrix<double, 6, 1> xi;
    xi << 0.0, 0.0, 0.0, 0.0, 0.0, 0.0;
    twists.push_back(xi);

    xi << 1.2, -0.4, 2.5, 0.0, 0.0, 0.0;
    twists.push_back(xi);

    xi << 0.4, -0.9, 1.3, 1.0e-9, -2.0e-9, 1.5e-9;
    twists.push_back(xi);

    xi << 0.8, -1.5, 0.6, 0.3, -0.5, 0.9;
    twists.push_back(xi);

    xi << 0.5, 1.1, -0.7, 3.14159 - 1.0e-4, 0.0, 0.0;
    twists.push_back(xi);
  }

  for (const auto& xi : twists) {
    const nlc::SE3 pose = nlc::SE3::exp(xi);
    EXPECT_TRUE(pose.is_valid(1.0e-11));
    EXPECT_TRUE(pose.log().isApprox(xi, 1.0e-8));
  }

  Eigen::Matrix<double, 6, 1> non_finite = Eigen::Matrix<double, 6, 1>::Zero();
  non_finite(4) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW((void)nlc::SE3::exp(non_finite), std::invalid_argument);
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
  EXPECT_TRUE(fresh.rotation.is_identity(1.0e-12));
}

TEST_F(TSE3Test, ErrorOperatorAndManualMatch) {
  const auto error_operator = x_ - xd_;
  const auto error_member = x_.error(xd_);
  EXPECT_LT((error_operator - error_member).norm(), 1.0e-12);

  const Eigen::Matrix3d e_r_hat = 0.5 * (xd_.rotation.transpose() * x_.rotation.matrix() -
                                         x_.rotation.transpose() * xd_.rotation.matrix());
  const Eigen::Vector3d e_r(e_r_hat(2, 1), e_r_hat(0, 2), e_r_hat(1, 0));

  Eigen::Matrix<double, 12, 1> manual_error;
  manual_error << (x_.position - xd_.position), (x_.velocity - xd_.velocity), e_r,
      x_.omega - x_.rotation.transpose() * xd_.rotation.matrix() * xd_.omega;

  EXPECT_LT((error_operator - manual_error).norm(), 1.0e-12);
}

TEST_F(TSE3Test, PoseAndAttitudeCompositionHelpers) {
  nlc::TSE3 copy;
  copy = x_;
  EXPECT_LT((x_ - copy).norm(), 1.0e-12);

  const nlc::SE3 pose = x_.pose();
  EXPECT_TRUE(pose.rotation.is_approx(x_.rotation, 1.0e-12));
  EXPECT_TRUE(pose.position.isApprox(x_.position, 1.0e-12));

  const nlc::TSO3 att = x_.extract_tso3();
  EXPECT_TRUE(att.rotation.is_approx(x_.rotation, 1.0e-12));
  EXPECT_LT((att.omega - x_.omega).norm(), 1.0e-12);
  EXPECT_LT((att.d_omega - x_.d_omega).norm(), 1.0e-12);

  nlc::TSE3 rebuilt;
  rebuilt.set_pose(pose);
  rebuilt.set_attitude(att);
  EXPECT_TRUE(rebuilt.pose().is_approx(pose, 1.0e-12));
  EXPECT_TRUE((rebuilt.extract_tso3() - att).isZero(1.0e-12));
}

// =============================================================================
// S2 / TS2 Tests
// =============================================================================

TEST(S2Test, ErrorSignAntipodalAndLyapunovDerivative) {
  const nlc::S2 q(Eigen::Vector3d(1.0, 2.0, 3.0).normalized());
  const nlc::S2 q_d(Eigen::Vector3d(-0.5, 1.0, 2.0).normalized());

  const Eigen::Vector3d eq = q.error(q_d);
  EXPECT_LT((eq - q_d.vector().cross(q.vector())).norm(), 1.0e-12);

  // Verify d/dt (1 - q . q_d) = -(omega x q) . q_d = (q_d x q) . omega = eq . omega
  const Eigen::Vector3d omega(0.4, -0.7, 1.1);
  const Eigen::Vector3d q_dot = omega.cross(q.vector());
  const double psi_dot_direct = -q_dot.dot(q_d.vector());
  const double psi_dot_error = eq.dot(omega);
  EXPECT_NEAR(psi_dot_direct, psi_dot_error, 1.0e-12);

  EXPECT_NEAR(q.config_error(q), 0.0, 1.0e-12);
  EXPECT_NEAR(nlc::S2::config_error(nlc::S2::unit_z(), -nlc::S2::unit_z()), 2.0, 1.0e-12);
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
