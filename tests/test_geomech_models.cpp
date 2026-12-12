/**
 * @file test_geomech_models.cpp
 * @brief Numerical verification of all 5 geomech-generated C++ models:
 * finite-difference Jacobian parity, S2 moving-reference reduction, SO3VblMPC
 * equivalence, and RKMK4 manifold invariant & energy conservation.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

#include "common/utils.hpp"
#include "controls/SO3_vblmpc.h"
#include "dynamics/geometric_model.hpp"
#include "models/free_rigid_body_model.hpp"
#include "models/quadrotor_model.hpp"
#include "models/quadrotor_suspended_load_model.hpp"
#include "models/rigid_pendulum_model.hpp"
#include "models/spherical_pendulum_model.hpp"

namespace nlc = nonlinear_controls;

namespace {

// Retract a reduced tangent vector z onto the state manifold around reference state x_ref so that
// model.state_error(retract_reduced(model, x_ref, z), x_ref) == z + O(||z||^3).
Eigen::VectorXd retract_reduced(const nlc::GeometricDynamicsModel& model,
                                const Eigen::VectorXd& x_ref, const Eigen::VectorXd& z,
                                const std::vector<Eigen::Matrix<double, 3, 2>>& bases) {
  Eigen::VectorXd x = x_ref;
  std::size_t s2_idx = 0;
  for (const auto& var : model.variables()) {
    const Eigen::VectorXd z_cfg = z.segment(var.reduced_cfg_offset, var.reduced_dim);
    const Eigen::VectorXd z_vel = z.segment(var.reduced_vel_offset, var.reduced_dim);

    switch (var.manifold) {
      case nlc::ManifoldType::kR:
      case nlc::ManifoldType::kR3:
        x.segment(var.cfg_offset, var.cfg_dim) += z_cfg;
        x.segment(var.vel_offset, var.vel_dim) += z_vel;
        break;
      case nlc::ManifoldType::kS1: {
        const Eigen::Matrix3d rot = nlc::utils::exp_so3(z_cfg(0) * var.s1_axis);
        x.segment<3>(var.cfg_offset) = rot * x_ref.segment<3>(var.cfg_offset);
        x(var.vel_offset) += z_vel(0);
        break;
      }
      case nlc::ManifoldType::kS2: {
        const Eigen::Matrix<double, 3, 2>& b_q = bases[s2_idx++];
        const Eigen::Vector3d q_ref = x_ref.segment<3>(var.cfg_offset);
        const Eigen::Vector3d q = nlc::utils::exp_so3(b_q * z_cfg) * q_ref;
        Eigen::Vector3d omega = x_ref.segment<3>(var.vel_offset) + b_q * z_vel;
        omega -= q_ref * (omega.dot(q) / q_ref.dot(q));
        x.segment<3>(var.cfg_offset) = q;
        x.segment<3>(var.vel_offset) = omega;
        break;
      }
      case nlc::ManifoldType::kSO3: {
        const Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r_ref(x_ref.data() +
                                                                                   var.cfg_offset);
        Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r_out(x.data() + var.cfg_offset);
        r_out = r_ref * nlc::utils::exp_so3(z_cfg);
        x.segment<3>(var.vel_offset) += z_vel;
        break;
      }
    }
  }
  return x;
}

// Advance manifold state for a small time step dt along instantaneous (velocity, accel).
Eigen::VectorXd euler_manifold_flow(const nlc::GeometricDynamicsModel& model,
                                    const Eigen::VectorXd& x, const Eigen::VectorXd& u, double h) {
  const Eigen::VectorXd a = model.accelerations(x, u);
  Eigen::VectorXd y = x;
  for (const auto& var : model.variables()) {
    switch (var.manifold) {
      case nlc::ManifoldType::kR:
      case nlc::ManifoldType::kR3:
        y.segment(var.cfg_offset, var.cfg_dim) += h * x.segment(var.vel_offset, var.vel_dim);
        break;
      case nlc::ManifoldType::kS1: {
        const Eigen::Matrix3d rot = nlc::utils::exp_so3(h * x(var.vel_offset) * var.s1_axis);
        y.segment<3>(var.cfg_offset) = rot * x.segment<3>(var.cfg_offset);
        break;
      }
      case nlc::ManifoldType::kS2: {
        const Eigen::Matrix3d rot = nlc::utils::exp_so3(h * x.segment<3>(var.vel_offset));
        y.segment<3>(var.cfg_offset) = rot * x.segment<3>(var.cfg_offset);
        break;
      }
      case nlc::ManifoldType::kSO3: {
        const Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r(x.data() +
                                                                               var.cfg_offset);
        Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>> r_out(y.data() + var.cfg_offset);
        r_out = r * nlc::utils::exp_so3(h * x.segment<3>(var.vel_offset));
        break;
      }
    }
    y.segment(var.vel_offset, var.vel_dim) += h * a.segment(var.acc_offset, var.acc_dim);
  }
  return y;
}

Eigen::VectorXd sample_test_input(const nlc::GeometricDynamicsModel& model) {
  Eigen::VectorXd u(model.input_dim());
  for (long i = 0; i < model.input_dim(); ++i) {
    u(i) = (i == 0 && model.input_dim() == 4) ? 18.5 : (0.15 * static_cast<double>(i + 1) - 0.3);
  }
  return u;
}

void verify_model_jacobians_against_finite_differences(const nlc::GeometricDynamicsModel& model,
                                                       const Eigen::VectorXd& x_ref,
                                                       const Eigen::VectorXd& u_ref) {
  ASSERT_TRUE(model.is_valid_state(x_ref, 1.0e-10));

  const Eigen::VectorXd a_ref = model.accelerations(x_ref, u_ref);
  EXPECT_EQ(a_ref.size(), model.accel_dim());

  // 1) Verify tangent-projected EOM residual vanishes at solved accelerations
  Eigen::VectorXd eom_res = model.mass_matrix(x_ref) * a_ref + model.bias_vector(x_ref) +
                            model.input_matrix(x_ref) * u_ref;
  for (const auto& var : model.variables()) {
    if (var.manifold == nlc::ManifoldType::kS2) {
      const Eigen::Vector3d q = x_ref.segment<3>(var.cfg_offset).normalized();
      eom_res.segment<3>(var.acc_offset) -= q * q.dot(eom_res.segment<3>(var.acc_offset));
      EXPECT_NEAR(q.dot(a_ref.segment<3>(var.acc_offset)), 0.0, 1.0e-11);
    }
  }
  EXPECT_LT(eom_res.norm(), 1.0e-10);

  // 2) Verify raw M_lin_dyn = -dE/da and B_lin_dyn = +dE/du via finite differences of residual
  const nlc::LinearizationResult raw = model.linearize_raw(x_ref, a_ref, u_ref);
  const long half = model.full_pert_dim() / 2;
  static constexpr double kEps = 1.0e-6;

  auto residual = [&](const Eigen::VectorXd& x, const Eigen::VectorXd& a,
                      const Eigen::VectorXd& u) -> Eigen::VectorXd {
    return model.mass_matrix(x) * a + model.bias_vector(x) + model.input_matrix(x) * u;
  };

  for (long j = 0; j < model.accel_dim(); ++j) {
    Eigen::VectorXd ap = a_ref;
    Eigen::VectorXd am = a_ref;
    ap(j) += kEps;
    am(j) -= kEps;
    const Eigen::VectorXd d_e_da =
        (residual(x_ref, ap, u_ref) - residual(x_ref, am, u_ref)) / (2.0 * kEps);
    const Eigen::VectorXd col_m = raw.m_lin.block(half, half + j, half, 1);
    EXPECT_LT((col_m + d_e_da).norm(), 1.0e-6);
  }

  for (long j = 0; j < model.input_dim(); ++j) {
    Eigen::VectorXd up = u_ref;
    Eigen::VectorXd um = u_ref;
    up(j) += kEps;
    um(j) -= kEps;
    const Eigen::VectorXd d_e_du =
        (residual(x_ref, a_ref, up) - residual(x_ref, a_ref, um)) / (2.0 * kEps);
    const Eigen::VectorXd col_b = raw.b_lin.block(half, j, half, 1);
    EXPECT_LT((col_b - d_e_du).norm(), 1.0e-6);
  }

  // 3) Verify reduced (A, B) against central differences of closed-form reduced error ODE z_dot(z,
  // u)
  const nlc::ReducedLinearization red = model.linearize_reduced(x_ref, u_ref, true);
  const long n_red = model.reduced_state_dim();
  const long n_in = model.input_dim();

  auto z_dot = [&](const Eigen::VectorXd& x, const Eigen::VectorXd& u) -> Eigen::VectorXd {
    static constexpr double kFlowH = 1.0e-6;
    const Eigen::VectorXd xp = euler_manifold_flow(model, x, u, kFlowH);
    const Eigen::VectorXd xrp = euler_manifold_flow(model, x_ref, u_ref, kFlowH);
    const Eigen::VectorXd xm = euler_manifold_flow(model, x, u, -kFlowH);
    const Eigen::VectorXd xrm = euler_manifold_flow(model, x_ref, u_ref, -kFlowH);
    return (model.state_error(xp, xrp) - model.state_error(xm, xrm)) / (2.0 * kFlowH);
  };

  Eigen::MatrixXd a_fd(n_red, n_red);
  for (long j = 0; j < n_red; ++j) {
    Eigen::VectorXd dz = Eigen::VectorXd::Zero(n_red);
    dz(j) = kEps;
    const Eigen::VectorXd xp = retract_reduced(model, x_ref, dz, red.s2_bases);
    const Eigen::VectorXd xm = retract_reduced(model, x_ref, -dz, red.s2_bases);
    a_fd.col(j) = (z_dot(xp, u_ref) - z_dot(xm, u_ref)) / (2.0 * kEps);
  }

  Eigen::MatrixXd b_fd(n_red, n_in);
  for (long j = 0; j < n_in; ++j) {
    Eigen::VectorXd up = u_ref;
    Eigen::VectorXd um = u_ref;
    up(j) += kEps;
    um(j) -= kEps;
    b_fd.col(j) = (z_dot(x_ref, up) - z_dot(x_ref, um)) / (2.0 * kEps);
  }

  const double a_scale = std::max(1.0, a_fd.cwiseAbs().maxCoeff());
  const double b_scale = std::max(1.0, b_fd.cwiseAbs().maxCoeff());
  EXPECT_LT((red.a - a_fd).cwiseAbs().maxCoeff() / a_scale, 1.0e-4)
      << "Model: " << model.name() << "\nAnalytical A:\n"
      << red.a << "\nFinite-diff A:\n"
      << a_fd;
  EXPECT_LT((red.b - b_fd).cwiseAbs().maxCoeff() / b_scale, 1.0e-4)
      << "Model: " << model.name() << "\nAnalytical B:\n"
      << red.b << "\nFinite-diff B:\n"
      << b_fd;
}

}  // namespace

TEST(GeomechModelsTest, AllFiveModelsMatchFiniteDifferenceJacobiansAtNonTrivialStates) {
  const nlc::models::FreeRigidBodyModel free_body;
  verify_model_jacobians_against_finite_differences(
      free_body, nlc::models::FreeRigidBodyModel::default_state(), sample_test_input(free_body));

  const nlc::models::RigidPendulumModel rigid_pend;
  verify_model_jacobians_against_finite_differences(
      rigid_pend, nlc::models::RigidPendulumModel::default_state(), sample_test_input(rigid_pend));

  const nlc::models::SphericalPendulumModel sph_pend;
  verify_model_jacobians_against_finite_differences(
      sph_pend, nlc::models::SphericalPendulumModel::default_state(), sample_test_input(sph_pend));

  const nlc::models::QuadrotorModel quad;
  verify_model_jacobians_against_finite_differences(
      quad, nlc::models::QuadrotorModel::default_state(), sample_test_input(quad));

  const nlc::models::QuadrotorSuspendedLoadModel quad_load;
  verify_model_jacobians_against_finite_differences(
      quad_load, nlc::models::QuadrotorSuspendedLoadModel::default_state(),
      sample_test_input(quad_load));
}

TEST(GeomechModelsTest, FreeRigidBodyMatchesHandCodedSO3VblMPCJacobian) {
  nlc::models::FreeRigidBodyModel model;
  const Eigen::Matrix3d j_custom = Eigen::Vector3d(0.112533, 0.036203, 0.042673).asDiagonal();
  nlc::models::FreeRigidBodyModel::Params params;
  params.j = j_custom;
  nlc::models::FreeRigidBodyModel custom_model(params);

  static constexpr double kDt = 0.005;
  nlc::SO3VblMPC vbl_mpc(false, 5, kDt, j_custom);

  const Eigen::Matrix3d r_des = nlc::utils::rotm_zyx(Eigen::Vector3d(0.2, -0.35, 0.5));
  const Eigen::Vector3d omega_d(0.4, -0.7, 1.1);
  const Eigen::VectorXd x_eq = nlc::models::FreeRigidBodyModel::pack_state(r_des, omega_d);
  const Eigen::Vector3d u_eq = omega_d.cross(j_custom * omega_d);

  const nlc::ReducedLinearization red = custom_model.linearize_reduced(x_eq, u_eq);
  Eigen::MatrixXd a_euler_vbl(6, 6);
  vbl_mpc.generate_dynamics(omega_d, a_euler_vbl);
  const Eigen::MatrixXd a_cont_vbl = (a_euler_vbl - Eigen::MatrixXd::Identity(6, 6)) / kDt;
  Eigen::MatrixXd b_cont_vbl = Eigen::MatrixXd::Zero(6, 3);
  b_cont_vbl.bottomRows<3>() = j_custom.inverse();

  EXPECT_LT((red.a - a_cont_vbl).norm(), 1.0e-12);
  EXPECT_LT((red.b - b_cont_vbl).norm(), 1.0e-12);
}

TEST(GeomechModelsTest, Rkmk4PreservesManifoldInvariantsAndConservesEnergy) {
  // 1) FreeRigidBody rotational kinetic energy conservation
  const nlc::models::FreeRigidBodyModel free_body;
  Eigen::VectorXd x_rb = nlc::models::FreeRigidBodyModel::default_state();
  const Eigen::VectorXd u_zero3 = Eigen::VectorXd::Zero(3);
  const auto rb_energy = [&](const Eigen::VectorXd& x) {
    const Eigen::Vector3d w = x.segment<3>(9);
    return 0.5 * w.dot(free_body.params().j * w);
  };
  const double e0_rb = rb_energy(x_rb);
  for (int i = 0; i < 200; ++i) {
    x_rb = free_body.step_rkmk4(x_rb, u_zero3, 0.005);
    ASSERT_TRUE(free_body.is_valid_state(x_rb, 1.0e-11));
  }
  EXPECT_NEAR(rb_energy(x_rb), e0_rb, 1.0e-7);

  // 2) SphericalPendulum mechanical energy & S2 tangency conservation
  const nlc::models::SphericalPendulumModel sph;
  Eigen::VectorXd x_sp = nlc::models::SphericalPendulumModel::default_state();
  const auto sp_energy = [&](const Eigen::VectorXd& x) {
    const Eigen::Vector3d q = x.segment<3>(0);
    const Eigen::Vector3d w = x.segment<3>(3);
    const auto& p = sph.params();
    return 0.5 * p.m * p.l * p.l * w.squaredNorm() + p.m * p.g * p.l * q.dot(p.e3);
  };
  const double e0_sp = sp_energy(x_sp);
  for (int i = 0; i < 200; ++i) {
    x_sp = sph.step_rkmk4(x_sp, u_zero3, 0.005);
    ASSERT_TRUE(sph.is_valid_state(x_sp, 1.0e-11));
  }
  EXPECT_NEAR(sp_energy(x_sp), e0_sp, 1.0e-6);

  // 3) QuadrotorSuspendedLoad coupled R^3 x S^2 x SO(3) invariant preservation
  const nlc::models::QuadrotorSuspendedLoadModel quad_load;
  Eigen::VectorXd x_ql = nlc::models::QuadrotorSuspendedLoadModel::default_state();
  Eigen::VectorXd u_hover(4);
  u_hover << (quad_load.params().m_q + quad_load.params().m_l) * quad_load.params().g, 0.02, -0.01,
      0.0;
  for (int i = 0; i < 100; ++i) {
    x_ql = quad_load.step_rkmk4(x_ql, u_hover, 0.005);
    ASSERT_TRUE(quad_load.is_valid_state(x_ql, 1.0e-11));
  }
}

TEST(GeomechModelsTest, InputAndStateValidationThrowsOnBadDimensions) {
  const nlc::models::QuadrotorModel quad;
  const Eigen::VectorXd x_quad = nlc::models::QuadrotorModel::default_state();
  EXPECT_THROW((void)quad.mass_matrix(Eigen::VectorXd::Zero(5)), std::invalid_argument);
  EXPECT_THROW((void)quad.bias_vector(Eigen::VectorXd::Zero(5)), std::invalid_argument);
  EXPECT_THROW((void)quad.input_matrix(Eigen::VectorXd::Zero(5)), std::invalid_argument);
  EXPECT_THROW((void)quad.accelerations(x_quad, Eigen::VectorXd::Zero(2)), std::invalid_argument);
  EXPECT_THROW((void)quad.step_rkmk4(x_quad, Eigen::VectorXd::Zero(4), -0.01),
               std::invalid_argument);

  Eigen::VectorXd bad_state = x_quad;
  bad_state(3) = 5.0;  // corrupt R rotation matrix
  EXPECT_FALSE(quad.is_valid_state(bad_state, 1.0e-6));
}
