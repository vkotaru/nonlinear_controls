/**
 * @file test_utils.cpp
 * @brief Unit tests for SO(3)/SE(3) math utilities, timing, and logging.
 */

#include <gtest/gtest.h>

#include <Eigen/Dense>

#include <cmath>
#include <string>

#include "common/constants.h"
#include "common/log.hpp"
#include "common/utils.hpp"

namespace nlc = nonlinear_controls;

namespace {

constexpr double kPi = 3.14159265358979323846;

}  // namespace

TEST(UtilsTest, HatVeeRoundTripAndCrossProduct) {
  const Eigen::Vector3d a(1.2, -3.4, 5.6);
  const Eigen::Vector3d b(-0.7, 2.1, 4.3);

  const Eigen::Matrix3d a_hat = nlc::utils::hat(a);
  EXPECT_LT((a_hat + a_hat.transpose()).norm(), 1.0e-12);
  EXPECT_LT((nlc::utils::vee(a_hat) - a).norm(), 1.0e-12);
  EXPECT_LT((a_hat * b - a.cross(b)).norm(), 1.0e-12);
}

TEST(UtilsTest, ElementaryRotationMatrices) {
  const double angle = kPi / 4.0;
  const Eigen::Matrix3d rx = nlc::utils::rotm_x(angle);
  const Eigen::Matrix3d ry = nlc::utils::rotm_y(angle);
  const Eigen::Matrix3d rz = nlc::utils::rotm_z(angle);

  for (const auto& r : {rx, ry, rz}) {
    EXPECT_LT((r.transpose() * r - Eigen::Matrix3d::Identity()).norm(), 1.0e-12);
    EXPECT_NEAR(r.determinant(), 1.0, 1.0e-12);
  }

  EXPECT_LT((rx * Eigen::Vector3d::UnitY() - Eigen::Vector3d(0.0, std::cos(angle), std::sin(angle)))
                .norm(),
            1.0e-12);
  EXPECT_LT((ry * Eigen::Vector3d::UnitZ() - Eigen::Vector3d(std::sin(angle), 0.0, std::cos(angle)))
                .norm(),
            1.0e-12);
  EXPECT_LT((rz * Eigen::Vector3d::UnitX() - Eigen::Vector3d(std::cos(angle), std::sin(angle), 0.0))
                .norm(),
            1.0e-12);
}

TEST(UtilsTest, ZyxEulerRoundTrip) {
  const Eigen::Vector3d zyx(0.45, -0.32, 0.78);
  const Eigen::Matrix3d r = nlc::utils::rotm_zyx(zyx);
  const Eigen::Vector3d recovered = nlc::utils::rotm_to_zyx_euler_angles(r);
  EXPECT_LT((recovered - zyx).norm(), 1.0e-12);
}

TEST(UtilsTest, ZyxEulerHandlesGimbalLockAndClamp) {
  for (const double pitch : {kPi / 2.0, -kPi / 2.0}) {
    const Eigen::Vector3d zyx(0.7, pitch, -0.4);
    const Eigen::Matrix3d r = nlc::utils::rotm_zyx(zyx);
    const Eigen::Vector3d recovered = nlc::utils::rotm_to_zyx_euler_angles(r);
    EXPECT_FALSE(recovered.hasNaN());
    EXPECT_NEAR(recovered(1), pitch, 1.0e-10);
    EXPECT_LT((nlc::utils::rotm_zyx(recovered) - r).norm(), 1.0e-10);
  }

  // Matrix with slightly perturbed entry r(2, 0) beyond +-1 must not produce NaN
  Eigen::Matrix3d perturbed = nlc::utils::rotm_y(kPi / 2.0);
  perturbed(2, 0) = -1.0000001;
  const Eigen::Vector3d clamped = nlc::utils::rotm_to_zyx_euler_angles(perturbed);
  EXPECT_FALSE(clamped.hasNaN());
}

TEST(UtilsTest, XyzToZyxEulerConversion) {
  const Eigen::Vector3d rpy(0.25, -0.4, 1.1);
  const Eigen::Matrix3d r_xyz = nlc::utils::rotm_xyz(rpy);
  const Eigen::Vector3d zyx = nlc::utils::euler_angle_xyz_to_zyx(rpy);
  EXPECT_LT((nlc::utils::rotm_zyx(zyx) - r_xyz).norm(), 1.0e-12);
}

TEST(UtilsTest, HomogeneousTransformMatrix) {
  const Eigen::Matrix3d r = nlc::utils::rotm_z(0.6);
  const Eigen::Vector3d p(1.0, -2.0, 3.5);
  const Eigen::Matrix4d t = nlc::utils::get_transform_matrix(r, p);

  EXPECT_LT((t.block<3, 3>(0, 0) - r).norm(), 1.0e-12);
  EXPECT_LT((t.block<3, 1>(0, 3) - p).norm(), 1.0e-12);
  EXPECT_LT((t.row(3) - Eigen::RowVector4d(0.0, 0.0, 0.0, 1.0)).norm(), 1.0e-12);
}

TEST(UtilsTest, ExponentialMapSO3) {
  EXPECT_LT((nlc::utils::exp_so3(Eigen::Vector3d::Zero()) - Eigen::Matrix3d::Identity()).norm(),
            1.0e-12);

  // Small-angle branch
  const Eigen::Vector3d small_vec(1.0e-10, -2.0e-10, 3.0e-10);
  const Eigen::Matrix3d r_small = nlc::utils::exp_so3(small_vec);
  EXPECT_LT((r_small.transpose() * r_small - Eigen::Matrix3d::Identity()).norm(), 1.0e-12);

  // Finite rotation around Z axis
  const double theta = 0.85;
  const Eigen::Matrix3d r_z = nlc::utils::exp_so3(Eigen::Vector3d(0.0, 0.0, theta));
  EXPECT_LT((r_z - nlc::utils::rotm_z(theta)).norm(), 1.0e-12);
}

TEST(UtilsTest, MonotonicTime) {
  const std::uint64_t t1 = nlc::utils::get_current_time();
  const std::uint64_t t2 = nlc::utils::get_current_time();
  EXPECT_GE(t2, t1);
}

TEST(UtilsTest, CatAndLoggerLevel) {
  const std::string s = nlc::cat("x=", 42, ", y=", 3.5);
  EXPECT_EQ(s, "x=42, y=3.5");

  const auto prev_level = nlc::Logger::level();
  nlc::Logger::set_level(nlc::LogLevel::kOff);
  EXPECT_EQ(nlc::Logger::level(), nlc::LogLevel::kOff);

  testing::internal::CaptureStdout();
  nlc::Logger::info("should_be_filtered");
  nlc::Logger::warn("should_be_filtered");
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_TRUE(output.empty());

  nlc::Logger::set_level(prev_level);
  EXPECT_EQ(nlc::Logger::level(), prev_level);
}
