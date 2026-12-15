#include "controls/SE3_control.h"

#include <stdexcept>

#include "common/constants.h"

namespace nonlinear_controls {

SE3Controller::SE3Controller() {
  position_gains_.set_kp(Eigen::Vector3d(100.0, 100.0, 100.0));
  position_gains_.set_kd(Eigen::Vector3d(20.0, 20.0, 20.0));
}

SE3Controller::SE3Controller(const Eigen::Matrix3d& inertia, double mass) : SO3Controller(inertia) {
  if (mass <= 0.0) {
    throw std::invalid_argument("SE3Controller: mass must be positive");
  }
  mass_ = mass;
  position_gains_.set_kp(Eigen::Vector3d(100.0, 100.0, 100.0));
  position_gains_.set_kd(Eigen::Vector3d(20.0, 20.0, 20.0));
}

SE3Controller::~SE3Controller() = default;

void SE3Controller::init(const Eigen::Matrix3d& inertia, double mass) {
  if (mass <= 0.0) {
    throw std::invalid_argument("SE3Controller::init: mass must be positive");
  }
  inertia_ = inertia;
  mass_ = mass;
}

void SE3Controller::run(double dt, const TSE3& x, const TSE3& xd, Wrench& u) {
  const Eigen::Vector3d e_x = x.position - xd.position;
  const Eigen::Vector3d e_v = x.velocity - xd.velocity;

  u.force = -position_gains_.kp().cwiseProduct(e_x) - position_gains_.kd().cwiseProduct(e_v);
  u.force += mass_ * (constants::kGravityVector + xd.acceleration);

  SO3Controller::run(dt, x.extract_tso3(), xd.extract_tso3(), u.torque);
}

}  // namespace nonlinear_controls
