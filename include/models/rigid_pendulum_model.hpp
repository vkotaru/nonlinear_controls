#ifndef NONLINEAR_CONTROLS_MODELS_RIGID_PENDULUM_MODEL_HPP_
#define NONLINEAR_CONTROLS_MODELS_RIGID_PENDULUM_MODEL_HPP_

// Generated offline by tools/geomech_to_cpp.py from vkotaru/geomech.
// System: rigid_pendulum | Manifold: SO(3)

#include <Eigen/Dense>

#include <string>
#include <utility>
#include <vector>

#include "common/utils.hpp"
#include "dynamics/geometric_model.hpp"

namespace nonlinear_controls::models {

/**
 * @brief Auto-generated `geomech` geometric dynamics model for `rigid_pendulum`
 * (SO(3)).
 *
 * State slots (12): configuration [('R', 9)]
 * followed by velocity [('Omega_R', 3)].
 * Input slots (3): [('M', 3)].
 */
class RigidPendulumModel final : public GeometricDynamicsModel {
public:
  static constexpr const char* kName = "rigid_pendulum";
  static constexpr long kStateDim = 12;
  static constexpr long kConfigDim = 9;
  static constexpr long kAccelDim = 3;
  static constexpr long kInputDim = 3;
  static constexpr long kFullPertDim = 6;
  static constexpr long kReducedStateDim = 6;

  /// @brief Physical parameters for `rigid_pendulum`.
  struct Params {
    Eigen::Matrix3d j{Eigen::Matrix3d::Identity()};
    Eigen::Vector3d rho{Eigen::Vector3d::UnitZ()};
    Eigen::Vector3d e3{Eigen::Vector3d::UnitZ()};
    double g{9.81};
    double m{1.0};
  };

  /// @brief Return default parameters matching `geomech.systems.rigid_pendulum()`.
  [[nodiscard]] static Params default_params() {
    Params p;
    p.j << 0.334, 0.0, 0.0, 0.0, 0.335, 0.0, 0.0, 0.0, 0.0014;
    p.rho << 0.0, 0.0, -0.5;
    p.e3 << 0.0, 0.0, 1.0;
    p.g = 9.81;
    p.m = 1.0;
    return p;
  }

  /// @brief Construct `rigid_pendulum` with default physical parameters.
  RigidPendulumModel() : RigidPendulumModel(default_params()) {}

  /// @brief Construct `rigid_pendulum` with custom physical parameters.
  explicit RigidPendulumModel(Params params) : params_(std::move(params)) { init_variables(); }

  /// @brief Access configured physical parameters.
  [[nodiscard]] const Params& params() const { return params_; }

  /// @brief Default non-trivial state `x0` provided by `geomech`.
  [[nodiscard]] static Eigen::VectorXd default_state() {
    Eigen::VectorXd x(kStateDim);
    x << 0.9571333827234797, 0.1000221069785475, 0.2718294792546994, 0.1000221069785475,
        0.7666150837167226, -0.6342687849276318, -0.2718294792546994, 0.6342687849276318,
        0.7237484664402022, 0.4, -0.6, 4.0;
    return x;
  }

  /// @brief Pack typed configuration and velocity slots into a flat `geomech` state vector.
  [[nodiscard]] static Eigen::VectorXd pack_state(
      const Eigen::Matrix3d& r, const Eigen::Vector3d& omega_r = Eigen::Vector3d::Zero()) {
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kStateDim);
    Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(out.data() + 0) = r;
    out.segment<3>(9) = omega_r;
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
    validate_state_size(state, "RigidPendulumModel::mass_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kAccelDim);
    out.block<3, 3>(0, 0) = params_.j * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::VectorXd bias_vector(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "RigidPendulumModel::bias_vector");
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kAccelDim);
    const Eigen::Matrix3d r =
        Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(state.data() + 0);
    const Eigen::Vector3d omega_r = state.segment<3>(9);
    const Eigen::Vector3d t0 = omega_r.cross(params_.j * omega_r) * (-1.0);
    const Eigen::Vector3d t1 =
        params_.rho.cross(r.transpose() * params_.e3) * (params_.m * params_.g * (-1.0));
    out.segment<3>(0) = t0 + t1;
    return out;
  }

  [[nodiscard]] Eigen::MatrixXd input_matrix(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "RigidPendulumModel::input_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kInputDim);
    out.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    return out;
  }

  [[nodiscard]] LinearizationResult linearize_raw(const Eigen::VectorXd& state,
                                                  const Eigen::VectorXd& accel,
                                                  const Eigen::VectorXd& u) const override {
    validate_state_size(state, "RigidPendulumModel::linearize_raw");
    validate_accel_size(accel, "RigidPendulumModel::linearize_raw");
    validate_input_size(u, "RigidPendulumModel::linearize_raw");

    LinearizationResult res;
    res.m_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.a_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.b_lin = Eigen::MatrixXd::Zero(kFullPertDim, kInputDim);
    const Eigen::Matrix3d r =
        Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(state.data() + 0);
    const Eigen::Vector3d omega_r = state.segment<3>(9);
    const Eigen::Matrix3d t0 = utils::hat(omega_r);
    const Eigen::Matrix3d t1 = utils::hat(params_.rho) * utils::hat(r.transpose() * params_.e3);
    res.m_lin.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(3, 3) = params_.j;
    res.a_lin.block<3, 3>(0, 0) = t0 * (-1.0);
    res.a_lin.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
    res.a_lin.block<3, 3>(3, 0) = t1 * (params_.m * params_.g * (-1.0));
    res.a_lin.block<3, 3>(3, 3) = utils::hat(params_.j * omega_r) + t0 * params_.j * (-1.0);
    res.b_lin.block<3, 3>(3, 0) = Eigen::Matrix3d::Identity();
    return res;
  }

private:
  void init_variables() {
    variables_.clear();
    variables_.reserve(1);
    {
      ManifoldVariable var;
      var.name = "r";
      var.manifold = ManifoldType::kSO3;
      var.cfg_offset = 0;
      var.cfg_dim = 9;
      var.vel_offset = 9;
      var.vel_dim = 3;
      var.acc_offset = 0;
      var.acc_dim = 3;
      var.pert_cfg_offset = 0;
      var.pert_vel_offset = 3;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 0;
      var.reduced_vel_offset = 3;
      var.reduced_dim = 3;
      variables_.push_back(var);
    }
  }

  Params params_;
  std::vector<ManifoldVariable> variables_;
};

}  // namespace nonlinear_controls::models

#endif  // NONLINEAR_CONTROLS_MODELS_RIGID_PENDULUM_MODEL_HPP_
