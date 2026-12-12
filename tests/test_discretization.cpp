/**
 * @file test_discretization.cpp
 * @brief Unit tests for SO(3)/S2 manifold helpers, discretization schemes, and LTV MPC.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <cmath>
#include <stdexcept>
#include <vector>

#include "common/discretization.hpp"
#include "common/utils.hpp"
#include "controls/mpc_qpoases.hpp"

namespace nlc = nonlinear_controls;

namespace {

constexpr double kPi = 3.14159265358979323846;

}  // namespace

// =============================================================================
// Manifold Math Helpers: log_so3 & tangent_basis
// =============================================================================

TEST(UtilsMathTest, LogSo3RoundTripSmallModerateAndNearPi) {
  // Identity
  EXPECT_LT(nlc::utils::log_so3(Eigen::Matrix3d::Identity()).norm(), 1.0e-12);

  // Small rotations
  for (const double angle : {1.0e-9, 1.0e-7, 1.0e-5, 1.0e-3}) {
    const Eigen::Vector3d axis(1.0, -2.0, 3.0);
    const Eigen::Vector3d omega = angle * axis.normalized();
    const Eigen::Matrix3d r = nlc::utils::exp_so3(omega);
    const Eigen::Vector3d recovered = nlc::utils::log_so3(r);
    EXPECT_LT((recovered - omega).norm(), 1.0e-12);
    EXPECT_LT((nlc::utils::exp_so3(recovered) - r).norm(), 1.0e-12);
  }

  // Moderate rotations across arbitrary axes
  const std::vector<Eigen::Vector3d> axes = {
      Eigen::Vector3d::UnitX(),
      Eigen::Vector3d::UnitY(),
      Eigen::Vector3d::UnitZ(),
      Eigen::Vector3d(0.3, -0.7, 1.1).normalized(),
      Eigen::Vector3d(-1.2, 0.5, -0.4).normalized(),
  };
  for (const auto& axis : axes) {
    for (const double angle : {0.25, 1.1, 2.3, kPi - 1.0e-4, kPi - 1.0e-7}) {
      const Eigen::Vector3d omega = angle * axis;
      const Eigen::Matrix3d r = nlc::utils::exp_so3(omega);
      const Eigen::Vector3d recovered = nlc::utils::log_so3(r);
      EXPECT_LT((recovered - omega).norm(), 1.0e-9);
      EXPECT_LT((nlc::utils::exp_so3(recovered) - r).norm(), 1.0e-11);
    }
  }

  // Exact pi rotations: recovered vector has norm pi and maps back identically to R
  for (const auto& axis : axes) {
    const Eigen::Matrix3d r_pi = nlc::utils::exp_so3(kPi * axis);
    const Eigen::Vector3d recovered = nlc::utils::log_so3(r_pi);
    EXPECT_NEAR(recovered.norm(), kPi, 1.0e-10);
    EXPECT_LT((nlc::utils::exp_so3(recovered) - r_pi).norm(), 1.0e-10);
  }
}

TEST(UtilsMathTest, S2TangentBasisOrthonormalRightHandedAndDeterministic) {
  EXPECT_THROW((void)nlc::utils::tangent_basis(Eigen::Vector3d::Zero()), std::invalid_argument);

  const std::vector<Eigen::Vector3d> unit_vectors = {
      Eigen::Vector3d::UnitX(),
      -Eigen::Vector3d::UnitX(),
      Eigen::Vector3d::UnitY(),
      -Eigen::Vector3d::UnitY(),
      Eigen::Vector3d::UnitZ(),
      -Eigen::Vector3d::UnitZ(),
      Eigen::Vector3d(1.0, 1.0, 0.0).normalized(),
      Eigen::Vector3d(0.4, -0.7, 0.5).normalized(),
      Eigen::Vector3d(-0.6, 0.2, -0.77).normalized(),
  };

  for (const auto& q : unit_vectors) {
    const Eigen::Matrix<double, 3, 2> basis = nlc::utils::tangent_basis(2.5 * q);
    EXPECT_LT((basis.transpose() * basis - Eigen::Matrix2d::Identity()).norm(), 1.0e-12);
    EXPECT_LT((basis.transpose() * q).norm(), 1.0e-12);
    EXPECT_LT((basis.col(0).cross(basis.col(1)) - q).norm(), 1.0e-12);
  }
}

// =============================================================================
// Matrix Exponential & Linear System Discretization
// =============================================================================

TEST(DiscretizationTest, MatrixExpMatchesAnalyticalCasesAndScaling) {
  EXPECT_THROW((void)nlc::matrix_exp(Eigen::MatrixXd::Zero(2, 3)), std::invalid_argument);

  // Zero matrix -> Identity
  EXPECT_LT((nlc::matrix_exp(Eigen::Matrix3d::Zero()) - Eigen::Matrix3d::Identity()).norm(),
            1.0e-14);

  // Diagonal matrix
  Eigen::Matrix3d diag = Eigen::Vector3d(-1.5, 0.0, 2.25).asDiagonal();
  Eigen::Matrix3d exp_diag_expected =
      Eigen::Vector3d(std::exp(-1.5), 1.0, std::exp(2.25)).asDiagonal();
  EXPECT_LT((nlc::matrix_exp(diag) - exp_diag_expected).norm(), 1.0e-13);

  // Nilpotent Jordan block [[0, 1], [0, 0]]
  Eigen::Matrix2d nilpotent;
  nilpotent << 0.0, 2.5, 0.0, 0.0;
  Eigen::Matrix2d nilpotent_expected;
  nilpotent_expected << 1.0, 2.5, 0.0, 1.0;
  EXPECT_LT((nlc::matrix_exp(nilpotent) - nilpotent_expected).norm(), 1.0e-14);

  // Skew-symmetric matrix vs Rodrigues exp_so3
  const Eigen::Vector3d w(0.4, -0.9, 1.2);
  EXPECT_LT((nlc::matrix_exp(nlc::utils::hat(w)) - nlc::utils::exp_so3(w)).norm(), 1.0e-13);

  // Large-norm matrix forcing scaling-and-squaring (||M||_1 > theta_13)
  Eigen::Matrix3d p;
  p << 1.0, 0.4, -0.2, 0.0, 1.2, 0.5, 0.3, -0.1, 1.1;
  Eigen::Matrix3d d = Eigen::Vector3d(-4.0, 8.5, -15.0).asDiagonal();
  Eigen::Matrix3d big = p * d * p.inverse();
  Eigen::Matrix3d exp_d =
      Eigen::Vector3d(std::exp(-4.0), std::exp(8.5), std::exp(-15.0)).asDiagonal();
  Eigen::Matrix3d big_expected = p * exp_d * p.inverse();
  EXPECT_LT((nlc::matrix_exp(big) - big_expected).norm() / big_expected.norm(), 1.0e-12);
}

TEST(DiscretizationTest, ZohRk4AndEulerOnSingularDoubleIntegratorAndOscillator) {
  EXPECT_THROW((void)nlc::discretize_linear_system(Eigen::MatrixXd::Zero(2, 3),
                                                   Eigen::MatrixXd::Zero(2, 1), 0.1),
               std::invalid_argument);
  EXPECT_THROW((void)nlc::discretize_linear_system(Eigen::Matrix2d::Zero(),
                                                   Eigen::MatrixXd::Zero(3, 1), 0.1),
               std::invalid_argument);
  EXPECT_THROW((void)nlc::discretize_linear_system(Eigen::Matrix2d::Zero(),
                                                   Eigen::MatrixXd::Zero(2, 1), -0.01),
               std::invalid_argument);

  // Singular continuous-time double integrator with affine drift
  const double dt = 0.05;
  Eigen::Matrix2d a_c;
  a_c << 0.0, 1.0, 0.0, 0.0;
  Eigen::Vector2d b_c(0.0, 1.0);
  Eigen::Vector2d d_c(0.3, -1.2);

  const auto zoh =
      nlc::discretize_linear_system(a_c, b_c, d_c, dt, nlc::DiscretizationMethod::kZOH);
  const auto rk4 =
      nlc::discretize_linear_system(a_c, b_c, d_c, dt, nlc::DiscretizationMethod::kRK4);
  const auto eul =
      nlc::discretize_linear_system(a_c, b_c, d_c, dt, nlc::DiscretizationMethod::kEuler);

  Eigen::Matrix2d ad_exact;
  ad_exact << 1.0, dt, 0.0, 1.0;
  Eigen::Vector2d bd_exact(0.5 * dt * dt, dt);
  Eigen::Vector2d dd_exact(dt * d_c(0) + 0.5 * dt * dt * d_c(1), dt * d_c(1));

  EXPECT_LT((zoh.a_d - ad_exact).norm(), 1.0e-13);
  EXPECT_LT((zoh.b_d - bd_exact).norm(), 1.0e-13);
  EXPECT_LT((zoh.d_d - dd_exact).norm(), 1.0e-13);

  // Since A_c^2 == 0, RK4 matches exact ZOH to machine precision too
  EXPECT_LT((rk4.a_d - ad_exact).norm(), 1.0e-13);
  EXPECT_LT((rk4.b_d - bd_exact).norm(), 1.0e-13);
  EXPECT_LT((rk4.d_d - dd_exact).norm(), 1.0e-13);

  EXPECT_LT((eul.a_d - (Eigen::Matrix2d::Identity() + dt * a_c)).norm(), 1.0e-14);
  EXPECT_LT((eul.b_d - dt * b_c).norm(), 1.0e-14);
  EXPECT_LT((eul.d_d - dt * d_c).norm(), 1.0e-14);

  // Coupled harmonic oscillator against closed-form ZOH
  Eigen::Matrix2d a_osc;
  a_osc << 0.0, 2.0, -2.0, 0.0;
  Eigen::Vector2d b_osc(0.0, 1.0);
  const double h = 0.1;
  const auto osc_zoh =
      nlc::discretize_linear_system(a_osc, b_osc, h, nlc::DiscretizationMethod::kZOH);
  const auto osc_rk4 =
      nlc::discretize_linear_system(a_osc, b_osc, h, nlc::DiscretizationMethod::kRK4);

  Eigen::Matrix2d osc_ad_exact;
  osc_ad_exact << std::cos(2.0 * h), std::sin(2.0 * h), -std::sin(2.0 * h), std::cos(2.0 * h);
  Eigen::Vector2d osc_bd_exact((1.0 - std::cos(2.0 * h)) / 2.0, std::sin(2.0 * h) / 2.0);
  EXPECT_LT((osc_zoh.a_d - osc_ad_exact).norm(), 1.0e-13);
  EXPECT_LT((osc_zoh.b_d - osc_bd_exact).norm(), 1.0e-13);
  EXPECT_LT((osc_rk4.a_d - osc_ad_exact).norm(), 1.0e-5);
}

// =============================================================================
// LTV Horizon Support in MPCQPOases
// =============================================================================

TEST(LtvMpcTest, ConstantSequenceMatchesLtiSolution) {
  static constexpr long kHorizon = 8;
  static constexpr long kNx = 2;
  static constexpr long kNu = 1;

  Eigen::Matrix2d a;
  a << 1.0, 0.1, 0.0, 1.0;
  Eigen::Vector2d b(0.005, 0.1);

  const Eigen::Matrix2d q = Eigen::Matrix2d::Identity();
  const Eigen::Matrix2d p = 5.0 * Eigen::Matrix2d::Identity();
  const Eigen::MatrixXd r = 0.2 * Eigen::MatrixXd::Identity(kNu, kNu);
  const Eigen::Vector2d x_lb(-4.0, -2.0);
  const Eigen::Vector2d x_ub(4.0, 2.0);
  const Eigen::VectorXd u_lb = Eigen::VectorXd::Constant(kNu, -1.5);
  const Eigen::VectorXd u_ub = Eigen::VectorXd::Constant(kNu, 1.5);

  nlc::MPCQPOases lti(kHorizon, kNx, kNu);
  lti.init_dynamics(a, b);
  lti.set_gains(q, p, r);
  lti.set_state_bounds(x_lb, x_ub);
  lti.set_input_bounds(u_lb, u_ub);
  lti.construct();

  nlc::MPCQPOases ltv(kHorizon, kNx, kNu);
  ltv.set_gains(q, p, r);
  ltv.set_state_bounds(x_lb, x_ub);
  ltv.set_input_bounds(u_lb, u_ub);
  std::vector<nlc::MatrixXd> a_seq(static_cast<std::size_t>(kHorizon), a);
  std::vector<nlc::MatrixXd> b_seq(static_cast<std::size_t>(kHorizon), b);
  ltv.set_ltv_dynamics(a_seq, b_seq);
  ltv.construct();

  const Eigen::Vector2d x0(1.4, -0.5);
  const auto res_lti = lti.run(x0);
  const auto res_ltv = ltv.run(x0);
  if (!res_lti.has_value() || !res_ltv.has_value()) {
    ADD_FAILURE() << "LTI or LTV MPC failed";
    return;
  }

  EXPECT_LT((lti.hessian() - ltv.hessian()).norm(), 1.0e-12);
  EXPECT_LT((*res_lti - *res_ltv).norm(), 1.0e-10);
  EXPECT_LT((lti.state_trajectory() - ltv.state_trajectory()).norm(), 1.0e-10);
}

TEST(LtvMpcTest, TimeVaryingAffineDynamicsAndPerStepHorizonBounds) {
  static constexpr long kHorizon = 6;
  static constexpr long kNx = 2;
  static constexpr long kNu = 1;

  std::vector<nlc::MatrixXd> a_seq;
  std::vector<nlc::MatrixXd> b_seq;
  std::vector<nlc::VectorXd> d_seq;
  for (long k = 0; k < kHorizon; ++k) {
    const double dk = 0.08 + 0.02 * static_cast<double>(k);
    Eigen::Matrix2d a_k;
    a_k << 1.0, dk, -0.05 * static_cast<double>(k), 0.98;
    Eigen::Vector2d b_k(0.5 * dk * dk, dk);
    Eigen::Vector2d d_k(0.02 * static_cast<double>(k), -0.05);
    a_seq.emplace_back(a_k);
    b_seq.emplace_back(b_k);
    d_seq.emplace_back(d_k);
  }

  nlc::MPCQPOases mpc(kHorizon, kNx, kNu);
  EXPECT_THROW(mpc.set_ltv_dynamics(std::vector<nlc::MatrixXd>(2, Eigen::Matrix2d::Identity()),
                                    b_seq, d_seq),
               std::invalid_argument);
  mpc.set_ltv_dynamics(a_seq, b_seq, d_seq);
  EXPECT_TRUE(mpc.is_ltv());

  const Eigen::Matrix2d q = 10.0 * Eigen::Matrix2d::Identity();
  const Eigen::Matrix2d p = 20.0 * Eigen::Matrix2d::Identity();
  const Eigen::MatrixXd r = 0.5 * Eigen::MatrixXd::Identity(kNu, kNu);
  mpc.set_gains(q, p, r);

  // Per-step tightening input bounds and state bounds
  Eigen::VectorXd u_lb(kHorizon * kNu);
  Eigen::VectorXd u_ub(kHorizon * kNu);
  for (long k = 0; k < kHorizon; ++k) {
    const double lim = 1.2 - 0.1 * static_cast<double>(k);
    u_lb(k) = -lim;
    u_ub(k) = lim;
  }
  mpc.set_horizon_input_bounds(u_lb, u_ub);

  Eigen::VectorXd x_lb = Eigen::VectorXd::Constant((kHorizon + 1) * kNx, -3.0);
  Eigen::VectorXd x_ub = Eigen::VectorXd::Constant((kHorizon + 1) * kNx, 3.0);
  x_ub(2 * 3 + 1) = 0.35;  // Tighten velocity bound specifically at step k = 3
  mpc.set_horizon_state_bounds(x_lb, x_ub);
  mpc.construct();

  const Eigen::Vector2d x0(0.8, 0.25);
  const auto res = mpc.run(x0);
  if (!res.has_value()) {
    ADD_FAILURE() << "LTV affine MPC solve failed";
    return;
  }
  const Eigen::MatrixXd& u_opt = *res;

  // Verify predicted trajectory matches explicit LTV affine rollout and respects per-step bounds
  const Eigen::MatrixXd x_pred = mpc.state_trajectory();
  Eigen::Vector2d x = x0;
  for (long k = 0; k < kHorizon; ++k) {
    const double uk = u_opt(k, 0);
    EXPECT_GE(uk, u_lb(k) - 1.0e-6);
    EXPECT_LE(uk, u_ub(k) + 1.0e-6);
    const auto idx = static_cast<std::size_t>(k);
    x = a_seq[idx] * x + b_seq[idx] * Eigen::Matrix<double, 1, 1>(uk) + d_seq[idx];
    EXPECT_LT((x - x_pred.col(k)).norm(), 1.0e-10);
    for (long r_idx = 0; r_idx < kNx; ++r_idx) {
      const long flat_idx = (k + 1) * kNx + r_idx;
      EXPECT_GE(x(r_idx), x_lb(flat_idx) - 1.0e-6);
      EXPECT_LE(x(r_idx), x_ub(flat_idx) + 1.0e-6);
    }
  }
}
