/**
 * @file test_point_mass.cpp
 * @brief Unit tests for PointMass3D dynamics, logging, CSV export, and closed-loop MPC.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include "common/constants.h"
#include "controls/mpc_qpoases.hpp"
#include "dynamics/point_mass.hpp"

namespace nlc = nonlinear_controls;

TEST(PointMass3DTest, ValidationThrows) {
  EXPECT_THROW(nlc::PointMass3D(0.0, 1.0), std::invalid_argument);
  EXPECT_THROW(nlc::PointMass3D(-0.01, 1.0), std::invalid_argument);
  EXPECT_THROW(nlc::PointMass3D(0.01, 0.0), std::invalid_argument);
  EXPECT_THROW(nlc::PointMass3D(0.01, -2.0), std::invalid_argument);
}

TEST(PointMass3DTest, FreeFallKinematics) {
  const double dt = 0.01;
  nlc::PointMass3D pm(dt, 1.5);

  Eigen::Matrix<double, 6, 1> x0 = Eigen::Matrix<double, 6, 1>::Zero();
  x0(2) = 10.0;
  pm.init(x0);

  const int steps = 100;  // 1.0 second
  for (int i = 0; i < steps; ++i) {
    pm.step(Eigen::Vector3d::Zero());
  }

  const double t = static_cast<double>(steps) * dt;
  const double expected_z = 10.0 - 0.5 * nlc::constants::kGravity * t * t;
  const double expected_vz = -nlc::constants::kGravity * t;

  EXPECT_NEAR(pm.time(), t, 1.0e-12);
  EXPECT_NEAR(pm.state()(2), expected_z, 1.0e-10);
  EXPECT_NEAR(pm.state()(5), expected_vz, 1.0e-10);
}

TEST(PointMass3DTest, HoverEquilibriumWithCustomMass) {
  for (const double mass : {1.0, 2.5}) {
    nlc::PointMass3D pm(0.01, mass);
    Eigen::Matrix<double, 6, 1> x0;
    x0 << 0.5, -0.3, 2.0, 0.0, 0.0, 0.0;
    pm.init(x0);

    const Eigen::Vector3d hover_force = mass * nlc::constants::kGravityVector;
    for (int i = 0; i < 50; ++i) {
      pm.step(hover_force);
    }

    EXPECT_LT((pm.state() - x0).norm(), 1.0e-10);
  }
}

TEST(PointMass3DTest, LoggingAndCsvExport) {
  nlc::PointMass3D pm(0.01, 1.0);
  pm.init(Eigen::Matrix<double, 6, 1>::Zero(), true, 0.0);
  pm.step(nlc::constants::kGravityVector, true, 0.0001);
  pm.step(nlc::constants::kGravityVector, true, 0.0002);

  ASSERT_EQ(pm.log_data().t.size(), 3U);

  const auto csv_path = std::filesystem::temp_directory_path() / "nlc_point_mass_test.csv";
  ASSERT_TRUE(pm.export_csv(csv_path.string()));

  std::ifstream in(csv_path);
  ASSERT_TRUE(in.is_open());
  std::string line;
  int line_count = 0;
  while (std::getline(in, line)) {
    ++line_count;
  }
  EXPECT_EQ(line_count, 4);  // 1 header + 3 samples

  in.close();
  std::filesystem::remove(csv_path);

  pm.clear_log();
  EXPECT_TRUE(pm.log_data().t.empty());
}

TEST(PointMass3DTest, ClosedLoopWithMPCQPOases) {
  const double dt = 0.02;
  const double mass = 2.0;
  nlc::PointMass3D pm(dt, mass);

  nlc::MPCQPOases mpc(12, 6, 3);
  mpc.init_dynamics(pm.a(), pm.b());

  Eigen::Matrix<double, 6, 1> q_diag;
  q_diag << 20.0, 20.0, 20.0, 5.0, 5.0, 5.0;
  mpc.set_gains(q_diag.asDiagonal(), 5.0 * q_diag.asDiagonal(), Eigen::Matrix3d::Identity());

  Eigen::Matrix<double, 6, 1> state_lb;
  Eigen::Matrix<double, 6, 1> state_ub;
  state_lb << -5.0, -5.0, 0.0, -3.0, -3.0, -3.0;
  state_ub << 5.0, 5.0, 5.0, 3.0, 3.0, 3.0;
  mpc.set_state_bounds(state_lb, state_ub);

  const Eigen::Vector3d input_lb = Eigen::Vector3d::Constant(-nlc::constants::kGravity);
  const Eigen::Vector3d input_ub = Eigen::Vector3d::Constant(nlc::constants::kGravity);
  mpc.set_input_bounds(input_lb, input_ub);
  mpc.construct();

  Eigen::Matrix<double, 6, 1> x0;
  x0 << 1.5, -1.0, 2.5, 0.0, 0.0, 0.0;
  Eigen::Matrix<double, 6, 1> goal;
  goal << -0.5, 0.5, 1.0, 0.0, 0.0, 0.0;
  pm.init(x0);

  for (int step = 0; step < 350; ++step) {
    const auto z_opt = mpc.run(pm.state(), goal);
    if (!z_opt.has_value()) {
      ADD_FAILURE() << "MPC failed at step " << step;
      return;
    }
    const Eigen::Vector3d accel_cmd = z_opt->topRows(3);
    const Eigen::Vector3d force = mass * (accel_cmd + nlc::constants::kGravityVector);
    pm.step(force);
  }

  EXPECT_LT((pm.state() - goal).norm(), 0.05);
}
