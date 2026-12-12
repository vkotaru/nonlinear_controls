#ifndef NONLINEAR_CONTROLS_MODELS_SPHERICAL_PENDULUM_MODEL_HPP_
#define NONLINEAR_CONTROLS_MODELS_SPHERICAL_PENDULUM_MODEL_HPP_

// Generated offline by tools/geomech_to_cpp.py from vkotaru/geomech.
// System: spherical_pendulum | Manifold: S²

#include <Eigen/Dense>

#include <string>
#include <utility>
#include <vector>

#include "common/utils.hpp"
#include "dynamics/geometric_model.hpp"

namespace nonlinear_controls::models {

/**
 * @brief Auto-generated `geomech` geometric dynamics model for `spherical_pendulum`
 * (S²).
 *
 * State slots (6): configuration [('q', 3)]
 * followed by velocity [('omega_q', 3)].
 * Input slots (3): [('M', 3)].
 */
class SphericalPendulumModel final : public GeometricDynamicsModel {
public:
  static constexpr const char* kName = "spherical_pendulum";
  static constexpr long kStateDim = 6;
  static constexpr long kConfigDim = 3;
  static constexpr long kAccelDim = 3;
  static constexpr long kInputDim = 3;
  static constexpr long kFullPertDim = 6;
  static constexpr long kReducedStateDim = 4;

  /// @brief Physical parameters for `spherical_pendulum`.
  struct Params {
    Eigen::Vector3d e3{Eigen::Vector3d::UnitZ()};
    double g{9.81};
    double l{1.0};
    double m{1.0};
  };

  /// @brief Return default parameters matching `geomech.systems.spherical_pendulum()`.
  [[nodiscard]] static Params default_params() {
    Params p;
    p.e3 << 0.0, 0.0, 1.0;
    p.g = 9.81;
    p.l = 1.0;
    p.m = 1.0;
    return p;
  }

  /// @brief Construct `spherical_pendulum` with default physical parameters.
  SphericalPendulumModel() : SphericalPendulumModel(default_params()) {}

  /// @brief Construct `spherical_pendulum` with custom physical parameters.
  explicit SphericalPendulumModel(Params params) : params_(std::move(params)) { init_variables(); }

  /// @brief Access configured physical parameters.
  [[nodiscard]] const Params& params() const { return params_; }

  /// @brief Default non-trivial state `x0` provided by `geomech`.
  [[nodiscard]] static Eigen::VectorXd default_state() {
    Eigen::VectorXd x(kStateDim);
    x << 0.8414709848078965, 0.0, -0.5403023058681398, -0.003351768164639501, 1.5,
        -0.005220069630861995;
    return x;
  }

  /// @brief Pack typed configuration and velocity slots into a flat `geomech` state vector.
  [[nodiscard]] static Eigen::VectorXd pack_state(
      const Eigen::Vector3d& q, const Eigen::Vector3d& omega_q = Eigen::Vector3d::Zero()) {
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kStateDim);
    out.segment<3>(0) = q;
    out.segment<3>(3) = omega_q;
    return out;
  }

  [[nodiscard]] std::string name() const override { return kName; }
  [[nodiscard]] long state_dim() const override { return kStateDim; }
  [[nodiscard]] long config_dim() const override { return kConfigDim; }
  [[nodiscard]] long accel_dim() const override { return kAccelDim; }
  [[nodiscard]] long input_dim() const override { return kInputDim; }
  [[nodiscard]] long full_pert_dim() const override { return kFullPertDim; }
  [[nodiscard]] long reduced_state_dim() const override { return kReducedStateDim; }
  [[nodiscard]] const std::vector<ManifoldVariable>& variables() const override {
    return variables_;
  }

  [[nodiscard]] Eigen::MatrixXd mass_matrix(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "SphericalPendulumModel::mass_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kAccelDim);
    const double t0 = params_.m * params_.l * params_.l * (-1.0);
    out.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity() * t0;
    return out;
  }

  [[nodiscard]] Eigen::VectorXd bias_vector(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "SphericalPendulumModel::bias_vector");
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kAccelDim);
    const Eigen::Vector3d q = state.segment<3>(0);
    const double t0 = params_.m * params_.g * params_.l * (-1.0);
    out.segment<3>(0) = q.cross(params_.e3) * t0;
    return out;
  }

  [[nodiscard]] Eigen::MatrixXd input_matrix(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "SphericalPendulumModel::input_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kInputDim);
    out.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    return out;
  }

  [[nodiscard]] LinearizationResult linearize_raw(const Eigen::VectorXd& state,
                                                  const Eigen::VectorXd& accel,
                                                  const Eigen::VectorXd& u) const override {
    validate_state_size(state, "SphericalPendulumModel::linearize_raw");
    validate_accel_size(accel, "SphericalPendulumModel::linearize_raw");
    validate_input_size(u, "SphericalPendulumModel::linearize_raw");

    LinearizationResult res;
    res.m_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.a_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.b_lin = Eigen::MatrixXd::Zero(kFullPertDim, kInputDim);
    const Eigen::Vector3d q = state.segment<3>(0);
    const Eigen::Vector3d omega_q = state.segment<3>(3);
    const Eigen::Matrix3d t0 = q * q.transpose();
    const Eigen::Matrix3d t1 = utils::hat(params_.e3) * utils::hat(q);
    const double t2 = params_.m * params_.g * params_.l * (-1.0);
    res.m_lin.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(3, 3) = Eigen::Matrix3d::Identity() * (params_.m * params_.l * params_.l);
    res.a_lin.block<3, 3>(0, 0) = t0 * utils::hat(omega_q);
    res.a_lin.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity() + t0 * (-1.0);
    res.a_lin.block<3, 3>(3, 0) = t1 * t2;
    res.b_lin.block<3, 3>(3, 0) = Eigen::Matrix3d::Identity();
    return res;
  }

private:
  void init_variables() {
    variables_.clear();
    variables_.reserve(1);
    {
      ManifoldVariable var;
      var.name = "q";
      var.manifold = ManifoldType::kS2;
      var.cfg_offset = 0;
      var.cfg_dim = 3;
      var.vel_offset = 3;
      var.vel_dim = 3;
      var.acc_offset = 0;
      var.acc_dim = 3;
      var.pert_cfg_offset = 0;
      var.pert_vel_offset = 3;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 0;
      var.reduced_vel_offset = 2;
      var.reduced_dim = 2;
      variables_.push_back(var);
    }
  }

  Params params_;
  std::vector<ManifoldVariable> variables_;
};

}  // namespace nonlinear_controls::models

#endif  // NONLINEAR_CONTROLS_MODELS_SPHERICAL_PENDULUM_MODEL_HPP_
