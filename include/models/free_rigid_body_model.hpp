#ifndef NONLINEAR_CONTROLS_MODELS_FREE_RIGID_BODY_MODEL_HPP_
#define NONLINEAR_CONTROLS_MODELS_FREE_RIGID_BODY_MODEL_HPP_

// Generated offline by tools/geomech_to_cpp.py from vkotaru/geomech.
// System: free_rigid_body | Manifold: SO(3)

#include <Eigen/Dense>

#include <string>
#include <utility>
#include <vector>

#include "common/utils.hpp"
#include "dynamics/geometric_model.hpp"

namespace nonlinear_controls::models {

/**
 * @brief Auto-generated `geomech` geometric dynamics model for `free_rigid_body`
 * (SO(3)).
 *
 * State slots (12): configuration [('R', 9)]
 * followed by velocity [('Omega_R', 3)].
 * Input slots (3): [('M', 3)].
 */
class FreeRigidBodyModel final : public GeometricDynamicsModel {
public:
  static constexpr const char* kName = "free_rigid_body";
  static constexpr long kStateDim = 12;
  static constexpr long kConfigDim = 9;
  static constexpr long kAccelDim = 3;
  static constexpr long kInputDim = 3;
  static constexpr long kFullPertDim = 6;
  static constexpr long kReducedStateDim = 6;

  /// @brief Physical parameters for `free_rigid_body`.
  struct Params {
    Eigen::Matrix3d j{Eigen::Matrix3d::Identity()};
  };

  /// @brief Return default parameters matching `geomech.systems.free_rigid_body()`.
  [[nodiscard]] static Params default_params() {
    Params p;
    p.j << 0.5, 0.0, 0.05, 0.0, 0.7, 0.0, 0.05, 0.0, 0.4;
    return p;
  }

  /// @brief Construct `free_rigid_body` with default physical parameters.
  FreeRigidBodyModel() : FreeRigidBodyModel(default_params()) {}

  /// @brief Construct `free_rigid_body` with custom physical parameters.
  explicit FreeRigidBodyModel(Params params) : params_(std::move(params)) { init_variables(); }

  /// @brief Access configured physical parameters.
  [[nodiscard]] const Params& params() const { return params_; }

  /// @brief Default non-trivial state `x0` provided by `geomech`.
  [[nodiscard]] static Eigen::VectorXd default_state() {
    Eigen::VectorXd x(kStateDim);
    x << 0.9357548032779188, -0.2831649605650737, 0.2101917059507429, 0.3029327134026371,
        0.9505806179060914, -0.06803131640494001, -0.1805400766943977, 0.1273345749176303,
        0.9752903089530457, 0.3, -1.2, 0.8;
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
    validate_state_size(state, "FreeRigidBodyModel::mass_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kAccelDim);
    out.block<3, 3>(0, 0) = params_.j * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::VectorXd bias_vector(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "FreeRigidBodyModel::bias_vector");
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kAccelDim);
    const Eigen::Vector3d omega_r = state.segment<3>(9);
    out.segment<3>(0) = omega_r.cross(params_.j * omega_r) * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::MatrixXd input_matrix(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "FreeRigidBodyModel::input_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kInputDim);
    out.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    return out;
  }

  [[nodiscard]] LinearizationResult linearize_raw(const Eigen::VectorXd& state,
                                                  const Eigen::VectorXd& accel,
                                                  const Eigen::VectorXd& u) const override {
    validate_state_size(state, "FreeRigidBodyModel::linearize_raw");
    validate_accel_size(accel, "FreeRigidBodyModel::linearize_raw");
    validate_input_size(u, "FreeRigidBodyModel::linearize_raw");

    LinearizationResult res;
    res.m_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.a_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.b_lin = Eigen::MatrixXd::Zero(kFullPertDim, kInputDim);
    const Eigen::Vector3d omega_r = state.segment<3>(9);
    const Eigen::Matrix3d t0 = utils::hat(omega_r);
    res.m_lin.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(3, 3) = params_.j;
    res.a_lin.block<3, 3>(0, 0) = t0 * (-1.0);
    res.a_lin.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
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

#endif  // NONLINEAR_CONTROLS_MODELS_FREE_RIGID_BODY_MODEL_HPP_
