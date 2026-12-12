#ifndef NONLINEAR_CONTROLS_MODELS_QUADROTOR_MODEL_HPP_
#define NONLINEAR_CONTROLS_MODELS_QUADROTOR_MODEL_HPP_

// Generated offline by tools/geomech_to_cpp.py from vkotaru/geomech.
// System: quadrotor | Manifold: R³ × SO(3)

#include <Eigen/Dense>

#include <string>
#include <utility>
#include <vector>

#include "common/utils.hpp"
#include "dynamics/geometric_model.hpp"

namespace nonlinear_controls::models {

/**
 * @brief Auto-generated `geomech` geometric dynamics model for `quadrotor`
 * (R³ × SO(3)).
 *
 * State slots (18): configuration [('x', 3), ('R', 9)]
 * followed by velocity [('x_dot', 3), ('Omega_R', 3)].
 * Input slots (4): [('f', 1), ('M', 3)].
 */
class QuadrotorModel final : public GeometricDynamicsModel {
public:
  static constexpr const char* kName = "quadrotor";
  static constexpr long kStateDim = 18;
  static constexpr long kConfigDim = 12;
  static constexpr long kAccelDim = 6;
  static constexpr long kInputDim = 4;
  static constexpr long kFullPertDim = 12;
  static constexpr long kReducedStateDim = 12;

  /// @brief Physical parameters for `quadrotor`.
  struct Params {
    Eigen::Matrix3d j{Eigen::Matrix3d::Identity()};
    Eigen::Vector3d e3{Eigen::Vector3d::UnitZ()};
    double g{9.81};
    double m{2.0};
  };

  /// @brief Return default parameters matching `geomech.systems.quadrotor()`.
  [[nodiscard]] static Params default_params() {
    Params p;
    p.j << 0.02, 0.0005, 0.0, 0.0005, 0.025, 0.001, 0.0, 0.001, 0.04;
    p.e3 << 0.0, 0.0, 1.0;
    p.g = 9.81;
    p.m = 2.0;
    return p;
  }

  /// @brief Construct `quadrotor` with default physical parameters.
  QuadrotorModel() : QuadrotorModel(default_params()) {}

  /// @brief Construct `quadrotor` with custom physical parameters.
  explicit QuadrotorModel(Params params) : params_(std::move(params)) { init_variables(); }

  /// @brief Access configured physical parameters.
  [[nodiscard]] const Params& params() const { return params_; }

  /// @brief Default non-trivial state `x0` provided by `geomech`.
  [[nodiscard]] static Eigen::VectorXd default_state() {
    Eigen::VectorXd x(kStateDim);
    x << 0.0, 0.5, 1.0, 0.9164771264559104, -0.3959724875566147, -0.05723168511710884,
        0.3763200467227112, 0.9017377958304827, -0.2127255744037349, 0.1358414484527226,
        0.173420692735928, 0.9754344489576207, 0.3, -0.2, 0.5, 0.3, -0.2, 0.5;
    return x;
  }

  /// @brief Pack typed configuration and velocity slots into a flat `geomech` state vector.
  [[nodiscard]] static Eigen::VectorXd pack_state(
      const Eigen::Vector3d& x, const Eigen::Matrix3d& r,
      const Eigen::Vector3d& x_dot = Eigen::Vector3d::Zero(),
      const Eigen::Vector3d& omega_r = Eigen::Vector3d::Zero()) {
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kStateDim);
    out.segment<3>(0) = x;
    Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(out.data() + 3) = r;
    out.segment<3>(12) = x_dot;
    out.segment<3>(15) = omega_r;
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
    validate_state_size(state, "QuadrotorModel::mass_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kAccelDim);
    out.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity() * (params_.m * (-1.0));
    out.block<3, 3>(3, 3) = params_.j * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::VectorXd bias_vector(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "QuadrotorModel::bias_vector");
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kAccelDim);
    const Eigen::Vector3d omega_r = state.segment<3>(15);
    out.segment<3>(0) = params_.e3 * (params_.m * params_.g * (-1.0));
    out.segment<3>(3) = omega_r.cross(params_.j * omega_r) * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::MatrixXd input_matrix(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "QuadrotorModel::input_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kInputDim);
    const Eigen::Matrix3d r =
        Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(state.data() + 3);
    out.block<3, 1>(0, 0) = r * params_.e3;
    out.block<3, 3>(3, 1) = Eigen::Matrix3d::Identity();
    return out;
  }

  [[nodiscard]] LinearizationResult linearize_raw(const Eigen::VectorXd& state,
                                                  const Eigen::VectorXd& accel,
                                                  const Eigen::VectorXd& u) const override {
    validate_state_size(state, "QuadrotorModel::linearize_raw");
    validate_accel_size(accel, "QuadrotorModel::linearize_raw");
    validate_input_size(u, "QuadrotorModel::linearize_raw");

    LinearizationResult res;
    res.m_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.a_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.b_lin = Eigen::MatrixXd::Zero(kFullPertDim, kInputDim);
    const Eigen::Matrix3d r =
        Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(state.data() + 3);
    const Eigen::Vector3d omega_r = state.segment<3>(15);
    const double f = u(0);
    const Eigen::Matrix3d t0 = utils::hat(omega_r);
    res.m_lin.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(3, 3) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(6, 6) = Eigen::Matrix3d::Identity() * params_.m;
    res.m_lin.block<3, 3>(9, 9) = params_.j;
    res.a_lin.block<3, 3>(0, 6) = Eigen::Matrix3d::Identity();
    res.a_lin.block<3, 3>(3, 3) = t0 * (-1.0);
    res.a_lin.block<3, 3>(3, 9) = Eigen::Matrix3d::Identity();
    res.a_lin.block<3, 3>(6, 3) = r * utils::hat(params_.e3) * (f * (-1.0));
    res.a_lin.block<3, 3>(9, 9) = utils::hat(params_.j * omega_r) + t0 * params_.j * (-1.0);
    res.b_lin.block<3, 1>(6, 0) = r * params_.e3;
    res.b_lin.block<3, 3>(9, 1) = Eigen::Matrix3d::Identity();
    return res;
  }

private:
  void init_variables() {
    variables_.clear();
    variables_.reserve(2);
    {
      ManifoldVariable var;
      var.name = "x";
      var.manifold = ManifoldType::kR3;
      var.cfg_offset = 0;
      var.cfg_dim = 3;
      var.vel_offset = 12;
      var.vel_dim = 3;
      var.acc_offset = 0;
      var.acc_dim = 3;
      var.pert_cfg_offset = 0;
      var.pert_vel_offset = 6;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 0;
      var.reduced_vel_offset = 6;
      var.reduced_dim = 3;
      variables_.push_back(var);
    }
    {
      ManifoldVariable var;
      var.name = "r";
      var.manifold = ManifoldType::kSO3;
      var.cfg_offset = 3;
      var.cfg_dim = 9;
      var.vel_offset = 15;
      var.vel_dim = 3;
      var.acc_offset = 3;
      var.acc_dim = 3;
      var.pert_cfg_offset = 3;
      var.pert_vel_offset = 9;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 3;
      var.reduced_vel_offset = 9;
      var.reduced_dim = 3;
      variables_.push_back(var);
    }
  }

  Params params_;
  std::vector<ManifoldVariable> variables_;
};

}  // namespace nonlinear_controls::models

#endif  // NONLINEAR_CONTROLS_MODELS_QUADROTOR_MODEL_HPP_
