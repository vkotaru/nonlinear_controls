#ifndef NONLINEAR_CONTROLS_MODELS_QUADROTOR_SUSPENDED_LOAD_MODEL_HPP_
#define NONLINEAR_CONTROLS_MODELS_QUADROTOR_SUSPENDED_LOAD_MODEL_HPP_

// Generated offline by tools/geomech_to_cpp.py from vkotaru/geomech.
// System: quadrotor_suspended_load | Manifold: R³ × SO(3) × S²

#include <Eigen/Dense>

#include <string>
#include <utility>
#include <vector>

#include "common/utils.hpp"
#include "dynamics/geometric_model.hpp"

namespace nonlinear_controls::models {

/**
 * @brief Auto-generated `geomech` geometric dynamics model for `quadrotor_suspended_load`
 * (R³ × SO(3) × S²).
 *
 * State slots (24): configuration [('x_L', 3), ('q', 3), ('R', 9)]
 * followed by velocity [('x_L_dot', 3), ('omega_q', 3), ('Omega_R', 3)].
 * Input slots (4): [('f', 1), ('M', 3)].
 */
class QuadrotorSuspendedLoadModel final : public GeometricDynamicsModel {
public:
  static constexpr const char* kName = "quadrotor_suspended_load";
  static constexpr long kStateDim = 24;
  static constexpr long kConfigDim = 15;
  static constexpr long kAccelDim = 9;
  static constexpr long kInputDim = 4;
  static constexpr long kFullPertDim = 18;
  static constexpr long kReducedStateDim = 16;

  /// @brief Physical parameters for `quadrotor_suspended_load`.
  struct Params {
    Eigen::Matrix3d j{Eigen::Matrix3d::Identity()};
    Eigen::Vector3d e3{Eigen::Vector3d::UnitZ()};
    double g{9.81};
    double l{1.0};
    double m_l{0.3};
    double m_q{1.5};
  };

  /// @brief Return default parameters matching `geomech.systems.quadrotor_suspended_load()`.
  [[nodiscard]] static Params default_params() {
    Params p;
    p.j << 0.02, 0.0005, 0.0, 0.0005, 0.025, 0.001, 0.0, 0.001, 0.04;
    p.e3 << 0.0, 0.0, 1.0;
    p.g = 9.81;
    p.l = 1.0;
    p.m_l = 0.3;
    p.m_q = 1.5;
    return p;
  }

  /// @brief Construct `quadrotor_suspended_load` with default physical parameters.
  QuadrotorSuspendedLoadModel() : QuadrotorSuspendedLoadModel(default_params()) {}

  /// @brief Construct `quadrotor_suspended_load` with custom physical parameters.
  explicit QuadrotorSuspendedLoadModel(Params params) : params_(std::move(params)) {
    init_variables();
  }

  /// @brief Access configured physical parameters.
  [[nodiscard]] const Params& params() const { return params_; }

  /// @brief Default non-trivial state `x0` provided by `geomech`.
  [[nodiscard]] static Eigen::VectorXd default_state() {
    Eigen::VectorXd x(kStateDim);
    x << 0.0, 0.2, 0.5, 0.479425538604203, 0.0, -0.8775825618903728, 0.9164771264559104,
        -0.3959724875566147, -0.05723168511710884, 0.3763200467227112, 0.9017377958304827,
        -0.2127255744037349, 0.1358414484527226, 0.173420692735928, 0.9754344489576207, 0.2, -0.1,
        0.3, 0.0, 1.0, 0.0, 0.3, -0.2, 0.5;
    return x;
  }

  /// @brief Pack typed configuration and velocity slots into a flat `geomech` state vector.
  [[nodiscard]] static Eigen::VectorXd pack_state(
      const Eigen::Vector3d& x_l, const Eigen::Vector3d& q, const Eigen::Matrix3d& r,
      const Eigen::Vector3d& x_l_dot = Eigen::Vector3d::Zero(),
      const Eigen::Vector3d& omega_q = Eigen::Vector3d::Zero(),
      const Eigen::Vector3d& omega_r = Eigen::Vector3d::Zero()) {
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kStateDim);
    out.segment<3>(0) = x_l;
    out.segment<3>(3) = q;
    Eigen::Map<Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(out.data() + 6) = r;
    out.segment<3>(15) = x_l_dot;
    out.segment<3>(18) = omega_q;
    out.segment<3>(21) = omega_r;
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
    validate_state_size(state, "QuadrotorSuspendedLoadModel::mass_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kAccelDim);
    const Eigen::Vector3d q = state.segment<3>(3);
    const Eigen::Matrix3d t0 = Eigen::Matrix3d::Identity() * (params_.m_q * (-1.0));
    const Eigen::Matrix3d t1 = Eigen::Matrix3d::Identity() * (params_.m_l * (-1.0));
    const Eigen::Matrix3d t2 = utils::hat(q);
    const double t3 = params_.m_q * params_.l;
    out.block<3, 3>(0, 0) = t0 + t1;
    out.block<3, 3>(0, 3) = t2 * (t3 * (-1.0));
    out.block<3, 3>(3, 0) = t2 * t3;
    out.block<3, 3>(3, 3) = t2 * t2 * (t3 * params_.l);
    out.block<3, 3>(6, 6) = params_.j * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::VectorXd bias_vector(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "QuadrotorSuspendedLoadModel::bias_vector");
    Eigen::VectorXd out = Eigen::VectorXd::Zero(kAccelDim);
    const Eigen::Vector3d q = state.segment<3>(3);
    const Eigen::Vector3d x_l_dot = state.segment<3>(15);
    const Eigen::Vector3d omega_q = state.segment<3>(18);
    const Eigen::Vector3d omega_r = state.segment<3>(21);
    const double t0 = omega_q.dot(omega_q) * params_.m_q * params_.l;
    const double t1 = params_.m_q * params_.g;
    const Eigen::Vector3d t2 = params_.e3 * (params_.m_l * params_.g * (-1.0));
    const double t3 = params_.m_q * params_.l;
    const Eigen::Vector3d t4 = omega_q.cross(q).cross(x_l_dot) * t3;
    const Eigen::Vector3d t5 = omega_q.cross(q.cross(x_l_dot)) * (t3 * (-2.0));
    const Eigen::Vector3d t6 = q.cross(omega_q.cross(x_l_dot)) * t3;
    const Eigen::Vector3d t7 = q.cross(params_.e3) * (t1 * params_.l);
    out.segment<3>(0) = q * (t0 * (-1.0)) + params_.e3 * (t1 * (-1.0)) + t2;
    out.segment<3>(3) = t4 + t5 + t6 + t7;
    out.segment<3>(6) = omega_r.cross(params_.j * omega_r) * (-1.0);
    return out;
  }

  [[nodiscard]] Eigen::MatrixXd input_matrix(const Eigen::VectorXd& state) const override {
    validate_state_size(state, "QuadrotorSuspendedLoadModel::input_matrix");
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero(kAccelDim, kInputDim);
    const Eigen::Vector3d q = state.segment<3>(3);
    const Eigen::Matrix3d r =
        Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(state.data() + 6);
    const Eigen::Vector3d t0 = r * params_.e3;
    out.block<3, 1>(0, 0) = t0;
    out.block<3, 1>(3, 0) = q.cross(t0) * (params_.l * (-1.0));
    out.block<3, 3>(6, 1) = Eigen::Matrix3d::Identity();
    return out;
  }

  [[nodiscard]] LinearizationResult linearize_raw(const Eigen::VectorXd& state,
                                                  const Eigen::VectorXd& accel,
                                                  const Eigen::VectorXd& u) const override {
    validate_state_size(state, "QuadrotorSuspendedLoadModel::linearize_raw");
    validate_accel_size(accel, "QuadrotorSuspendedLoadModel::linearize_raw");
    validate_input_size(u, "QuadrotorSuspendedLoadModel::linearize_raw");

    LinearizationResult res;
    res.m_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.a_lin = Eigen::MatrixXd::Zero(kFullPertDim, kFullPertDim);
    res.b_lin = Eigen::MatrixXd::Zero(kFullPertDim, kInputDim);
    const Eigen::Vector3d q = state.segment<3>(3);
    const Eigen::Matrix3d r =
        Eigen::Map<const Eigen::Matrix<double, 3, 3, Eigen::RowMajor>>(state.data() + 6);
    const Eigen::Vector3d x_l_dot = state.segment<3>(15);
    const Eigen::Vector3d omega_q = state.segment<3>(18);
    const Eigen::Vector3d omega_r = state.segment<3>(21);
    const Eigen::Vector3d x_l_ddot = accel.segment<3>(0);
    const Eigen::Vector3d omega_q_dot = accel.segment<3>(3);
    const double f = u(0);
    const Eigen::Matrix3d t0 = Eigen::Matrix3d::Identity() * params_.m_q;
    const Eigen::Matrix3d t1 = Eigen::Matrix3d::Identity() * params_.m_l;
    const Eigen::Matrix3d t2 = utils::hat(q);
    const double t3 = params_.m_q * params_.l;
    const double t4 = t3 * (-1.0);
    const double t5 = t3 * params_.l;
    const double t6 = t5 * (-1.0);
    const Eigen::Matrix3d t7 = q * q.transpose();
    const Eigen::Matrix3d t8 = utils::hat(omega_q);
    const Eigen::Matrix3d t9 = utils::hat(omega_r);
    const Eigen::Matrix3d t10 = utils::hat(omega_q_dot) * t2;
    const double t11 = omega_q.dot(omega_q) * params_.m_q * params_.l;
    const Eigen::Matrix3d t12 = utils::hat(params_.e3);
    const Eigen::Matrix3d t13 = r * t12;
    const Eigen::Matrix3d t14 = utils::hat(x_l_dot);
    const Eigen::Matrix3d t15 = t8 * t2;
    const Eigen::Matrix3d t16 = utils::hat(omega_q_dot.cross(q)) * t2;
    const Eigen::Matrix3d t17 = t14 * t2;
    const double t18 = t3 * (-2.0);
    const Eigen::Matrix3d t19 = utils::hat(omega_q.cross(x_l_dot)) * t2;
    const Eigen::Matrix3d t20 = t12 * t2 * (params_.m_q * params_.g * params_.l);
    const Eigen::Vector3d t21 = r * params_.e3;
    const double t22 = params_.l * f;
    const Eigen::Matrix3d t23 = utils::hat(t21) * t2 * (t22 * (-1.0));
    const Eigen::Matrix3d t24 = t14 * t15 * t3 + utils::hat(x_l_ddot) * t2 * t3 + t16 * t6;
    const Eigen::Matrix3d t25 = utils::hat(q.cross(x_l_dot)) * (t3 * 2.0);
    res.m_lin.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(3, 3) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(6, 6) = Eigen::Matrix3d::Identity();
    res.m_lin.block<3, 3>(9, 9) = t0 + t1;
    res.m_lin.block<3, 3>(9, 12) = t2 * t3;
    res.m_lin.block<3, 3>(12, 9) = t2 * t4;
    res.m_lin.block<3, 3>(12, 12) = t2 * t2 * t6;
    res.m_lin.block<3, 3>(15, 15) = params_.j;
    res.a_lin.block<3, 3>(0, 9) = Eigen::Matrix3d::Identity();
    res.a_lin.block<3, 3>(3, 3) = t7 * t8;
    res.a_lin.block<3, 3>(3, 12) = Eigen::Matrix3d::Identity() + t7 * (-1.0);
    res.a_lin.block<3, 3>(6, 6) = t9 * (-1.0);
    res.a_lin.block<3, 3>(6, 15) = Eigen::Matrix3d::Identity();
    res.a_lin.block<3, 3>(9, 3) = t10 * t4 + t2 * t11;
    res.a_lin.block<3, 3>(9, 6) = t13 * (f * (-1.0));
    res.a_lin.block<3, 3>(9, 12) = q * omega_q.transpose() * (params_.l * params_.m_q * (-2.0));
    res.a_lin.block<3, 3>(12, 3) = t24 + t2 * t10 * t5 + t8 * t17 * t18 + t19 * t3 + t20 + t23;
    res.a_lin.block<3, 3>(12, 6) = t2 * t13 * t22;
    res.a_lin.block<3, 3>(12, 9) = utils::hat(omega_q.cross(q)) * t3 + t15 * t18 + t2 * t8 * t3;
    res.a_lin.block<3, 3>(12, 12) = t17 * t3 + t25 + t2 * t14 * t4;
    res.a_lin.block<3, 3>(15, 15) = utils::hat(params_.j * omega_r) + t9 * params_.j * (-1.0);
    res.b_lin.block<3, 1>(9, 0) = t21;
    res.b_lin.block<3, 1>(12, 0) = q.cross(t21) * (params_.l * (-1.0));
    res.b_lin.block<3, 3>(15, 1) = Eigen::Matrix3d::Identity();
    return res;
  }

private:
  void init_variables() {
    variables_.clear();
    variables_.reserve(3);
    {
      ManifoldVariable var;
      var.name = "x_l";
      var.manifold = ManifoldType::kR3;
      var.cfg_offset = 0;
      var.cfg_dim = 3;
      var.vel_offset = 15;
      var.vel_dim = 3;
      var.acc_offset = 0;
      var.acc_dim = 3;
      var.pert_cfg_offset = 0;
      var.pert_vel_offset = 9;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 0;
      var.reduced_vel_offset = 8;
      var.reduced_dim = 3;
      variables_.push_back(var);
    }
    {
      ManifoldVariable var;
      var.name = "q";
      var.manifold = ManifoldType::kS2;
      var.cfg_offset = 3;
      var.cfg_dim = 3;
      var.vel_offset = 18;
      var.vel_dim = 3;
      var.acc_offset = 3;
      var.acc_dim = 3;
      var.pert_cfg_offset = 3;
      var.pert_vel_offset = 12;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 3;
      var.reduced_vel_offset = 11;
      var.reduced_dim = 2;
      variables_.push_back(var);
    }
    {
      ManifoldVariable var;
      var.name = "r";
      var.manifold = ManifoldType::kSO3;
      var.cfg_offset = 6;
      var.cfg_dim = 9;
      var.vel_offset = 21;
      var.vel_dim = 3;
      var.acc_offset = 6;
      var.acc_dim = 3;
      var.pert_cfg_offset = 6;
      var.pert_vel_offset = 15;
      var.pert_dim = 3;
      var.reduced_cfg_offset = 5;
      var.reduced_vel_offset = 13;
      var.reduced_dim = 3;
      variables_.push_back(var);
    }
  }

  Params params_;
  std::vector<ManifoldVariable> variables_;
};

}  // namespace nonlinear_controls::models

#endif  // NONLINEAR_CONTROLS_MODELS_QUADROTOR_SUSPENDED_LOAD_MODEL_HPP_
