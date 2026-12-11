#include "controls/SE3_vblmpc.h"

#include <stdexcept>

#include "common/constants.h"

namespace nonlinear_controls {

namespace {

double validate_positive_mass(double mass) {
  if (mass <= 0.0) {
    throw std::invalid_argument("SE3VblMPC: mass must be positive");
  }
  return mass;
}

}  // namespace

SE3VblMPC::SE3VblMPC(bool is_lti, int horizon, double dt, double mass,
                     const Eigen::Matrix3d& inertia)
    : is_lti_(is_lti),
      horizon_(horizon),
      mass_(validate_positive_mass(mass)),
      inertia_(inertia),
      pos_mpc_(horizon, dt),
      att_mpc_(is_lti, horizon, dt, inertia) {}

SE3VblMPC::~SE3VblMPC() = default;

void SE3VblMPC::init() {
  att_mpc_.init_dynamics(Eigen::Vector3d::Zero());
}

void SE3VblMPC::reset() {
  pos_mpc_.reset();
  att_mpc_.reset();
}

bool SE3VblMPC::run(double dt, const TSE3& x, const TSE3& xd, Wrench& u) {
  const Eigen::Matrix<double, 12, 1> errors = x - xd;
  const auto accel_opt = pos_mpc_.run(errors.head<6>());
  if (!accel_opt.has_value()) {
    return false;
  }

  Eigen::Vector3d torque = Eigen::Vector3d::Zero();
  if (!att_mpc_.run(dt, x.extract_tso3(), xd.extract_tso3(), torque)) {
    return false;
  }

  u.force = mass_ * (*accel_opt + constants::kGravityVector + xd.acceleration);
  u.torque = torque;
  return true;
}

}  // namespace nonlinear_controls
