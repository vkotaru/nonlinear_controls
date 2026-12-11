#include "controls/SO3_control.h"

namespace nonlinear_controls {

SO3Controller::SO3Controller() {
  gains_.set_kp(Eigen::Vector3d(1000.0, 1000.0, 1000.0));
  gains_.set_kd(Eigen::Vector3d(100.0, 100.0, 100.0));
}

SO3Controller::SO3Controller(const Eigen::Matrix3d& inertia) : SO3Controller() {
  inertia_ = inertia;
}

SO3Controller::~SO3Controller() = default;

void SO3Controller::init() {}

void SO3Controller::init(const Eigen::Matrix3d& inertia) {
  inertia_ = inertia;
}

void SO3Controller::run(double /*dt*/) {}

bool SO3Controller::run(double dt, const TSO3& xd, Eigen::Vector3d& u) {
  return run(dt, state_, xd, u);
}

bool SO3Controller::run(double /*dt*/, const TSO3& x, const TSO3& xd, Eigen::Vector3d& u) {
  const Eigen::Matrix<double, 6, 1> errors = x - xd;
  const Eigen::Vector3d e_r = errors.head<3>();
  const Eigen::Vector3d e_omega = errors.tail<3>();

  u = -gains_.kp().cwiseProduct(e_r) - gains_.kd().cwiseProduct(e_omega);
  u += x.omega.cross(inertia_ * x.omega);
  u += -inertia_ * (x.omega.cross(x.rotation.transpose() * xd.rotation * xd.omega) -
                    x.rotation.transpose() * xd.rotation * xd.d_omega);
  return true;
}

}  // namespace nonlinear_controls
