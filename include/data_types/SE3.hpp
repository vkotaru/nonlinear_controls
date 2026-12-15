#ifndef NONLINEAR_CONTROLS_DATA_TYPES_SE3_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_SE3_HPP_

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "common/log.hpp"
#include "common/utils.hpp"
#include "data_types/SO3.hpp"

namespace nonlinear_controls {

/**
 * @brief Rigid-body pose on the special Euclidean group \f$SE(3) = \mathbb{R}^3 \rtimes SO(3)\f$.
 *
 * Represents a homogeneous transformation \f$T = \begin{bmatrix} R & p \\ 0 & 1 \end{bmatrix}\f$
 * with rotation @ref rotation and translation @ref position.
 */
class SE3 {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  SO3 rotation{SO3::identity()};  ///< Orientation \f$R \in SO(3)\f$
  Eigen::Vector3d position{
      Eigen::Vector3d::Zero()};  ///< Translation vector \f$p \in \mathbb{R}^3\f$

  /// @brief Default construct as the identity pose \f$(I, 0)\f$.
  SE3() = default;

  /// @brief Construct from orientation @p rot and translation @p pos.
  SE3(SO3 rot, Eigen::Vector3d pos) : rotation(std::move(rot)), position(std::move(pos)) {}

  /// @brief Return the identity pose in \f$SE(3)\f$.
  [[nodiscard]] static SE3 identity() { return {}; }

  /**
   * @brief Construct from a finite 4x4 homogeneous matrix without projecting \f$R\f$.
   * @param mat 4x4 homogeneous transformation matrix.
   * @return Pose containing top-left 3x3 block and top-right 3x1 translation.
   * @throws std::invalid_argument if @p mat contains non-finite entries.
   */
  [[nodiscard]] static SE3 from_matrix(const Eigen::Matrix4d& mat) {
    if (!mat.allFinite()) {
      throw std::invalid_argument("SE3::from_matrix: input matrix must contain finite values");
    }
    return {SO3(mat.topLeftCorner<3, 3>()), mat.topRightCorner<3, 1>()};
  }

  /**
   * @brief Construct from a 4x4 matrix while projecting its rotational block onto \f$SO(3)\f$.
   * @param mat 4x4 matrix.
   * @return Valid @ref SE3 pose with orthonormal rotation (\f$\det = +1\f$).
   * @throws std::invalid_argument if @p mat contains non-finite entries.
   */
  [[nodiscard]] static SE3 project(const Eigen::Matrix4d& mat) {
    if (!mat.allFinite()) {
      throw std::invalid_argument("SE3::project: input matrix must contain finite values");
    }
    return {SO3::project(mat.topLeftCorner<3, 3>()), mat.topRightCorner<3, 1>()};
  }

  /// @brief Return a copy with its @ref rotation projected onto \f$SO(3)\f$.
  [[nodiscard]] SE3 projected() const { return {rotation.projected(), position}; }

  /// @brief Return 4x4 homogeneous transformation matrix representation.
  [[nodiscard]] Eigen::Matrix4d matrix() const {
    Eigen::Matrix4d mat = Eigen::Matrix4d::Identity();
    mat.topLeftCorner<3, 3>() = rotation.matrix();
    mat.topRightCorner<3, 1>() = position;
    return mat;
  }

  /// @brief Return group inverse \f$T^{-1} = (R^T, -R^T p)\f$.
  [[nodiscard]] SE3 inverse() const {
    const SO3 r_inv = rotation.inverse();
    return {r_inv, -(r_inv * position)};
  }

  /// @brief Compose two rigid transforms \f$T_1 T_2\f$.
  [[nodiscard]] SE3 operator*(const SE3& rhs) const {
    return {rotation * rhs.rotation, position + (rotation * rhs.position)};
  }

  /// @brief Transform a 3D point \f$R p + t\f$.
  [[nodiscard]] Eigen::Vector3d operator*(const Eigen::Vector3d& point) const {
    return (rotation * point) + position;
  }

  /**
   * @brief Check pose validity: finite position/rotation and valid \f$R \in SO(3)\f$.
   * @param tol Tolerance passed to @ref SO3::is_valid.
   * @return True if both components are finite and @ref rotation lies on \f$SO(3)\f$.
   */
  [[nodiscard]] bool is_valid(double tol = 1.0e-6) const {
    return position.allFinite() && rotation.is_valid(tol);
  }

  /// @brief Compare against another @ref SE3 pose within tolerance @p tol.
  [[nodiscard]] bool is_approx(const SE3& other, double tol = 1.0e-9) const {
    return rotation.is_approx(other.rotation, tol) && position.isApprox(other.position, tol);
  }

  /**
   * @brief Exponential map \f$\exp(\hat{\xi}) : \mathbb{R}^6 \to SE(3)\f$ for twist
   * \f$\xi = [v; \omega]\f$.
   * @param twist 6D twist vector with linear part \f$v \in \mathbb{R}^3\f$ (`head<3>()`) and
   * angular part \f$\omega \in \mathbb{R}^3\f$ (`tail<3>()`).
   * @return Pose \f$(\exp(\hat{\omega}), V(\omega) v)\f$.
   * @throws std::invalid_argument if @p twist contains non-finite values.
   */
  [[nodiscard]] static SE3 exp(const Eigen::Matrix<double, 6, 1>& twist) {
    if (!twist.allFinite()) {
      throw std::invalid_argument("SE3::exp: twist must contain finite values");
    }
    const Eigen::Vector3d v = twist.head<3>();
    const Eigen::Vector3d omega = twist.tail<3>();
    const double theta = omega.norm();
    const double theta_sq = theta * theta;

    static constexpr double kSmallAngleTol = 1.0e-7;
    double coeff_a = 0.0;
    double coeff_b = 0.0;
    if (theta < kSmallAngleTol) {
      coeff_a = 0.5 - (theta_sq / 24.0);
      coeff_b = (1.0 / 6.0) - (theta_sq / 120.0);
    } else {
      coeff_a = (1.0 - std::cos(theta)) / theta_sq;
      coeff_b = (theta - std::sin(theta)) / (theta_sq * theta);
    }

    const Eigen::Matrix3d omega_hat = utils::hat(omega);
    const Eigen::Matrix3d v_mat =
        Eigen::Matrix3d::Identity() + (coeff_a * omega_hat) + (coeff_b * omega_hat * omega_hat);
    return {SO3::exp(omega), v_mat * v};
  }

  /**
   * @brief Logarithm map \f$\log(T)^\vee : SE(3) \to \mathbb{R}^6\f$ returning twist
   * \f$\xi = [v; \omega]\f$.
   * @return 6D twist vector \f$[V^{-1}(\omega) p; \log(R)^\vee]\f$.
   */
  [[nodiscard]] Eigen::Matrix<double, 6, 1> log() const {
    const Eigen::Vector3d omega = rotation.log();
    const double theta = omega.norm();
    const double theta_sq = theta * theta;

    static constexpr double kSmallAngleTol = 1.0e-7;
    double coeff_c = 0.0;
    if (theta < kSmallAngleTol) {
      coeff_c = (1.0 / 12.0) + (theta_sq / 720.0);
    } else {
      const double half_theta = 0.5 * theta;
      const double cot_factor = (half_theta * std::cos(half_theta)) / std::sin(half_theta);
      coeff_c = (1.0 - cot_factor) / theta_sq;
    }

    const Eigen::Matrix3d omega_hat = utils::hat(omega);
    const Eigen::Matrix3d v_inv =
        Eigen::Matrix3d::Identity() - (0.5 * omega_hat) + (coeff_c * omega_hat * omega_hat);

    Eigen::Matrix<double, 6, 1> twist;
    twist.head<3>() = v_inv * position;
    twist.tail<3>() = omega;
    return twist;
  }

  /**
   * @brief Compute geometric tracking error vector \f$[p - p_d; e_R(R, R_d)] \in \mathbb{R}^6\f$.
   * @param other Desired @ref SE3 pose.
   * @return 6D pose error vector.
   */
  [[nodiscard]] Eigen::Matrix<double, 6, 1> error(const SE3& other) const {
    Eigen::Matrix<double, 6, 1> err;
    err.head<3>() = position - other.position;
    err.tail<3>() = rotation.error(other.rotation);
    return err;
  }

  /**
   * @brief Compute scalar configuration error \f$\frac{1}{2}\|p - p_d\|^2 + \Psi(R, R_d)\f$.
   * @param other Desired @ref SE3 pose.
   * @return Non-negative scalar pose error.
   */
  [[nodiscard]] double config_error(const SE3& other) const {
    return 0.5 * (position - other.position).squaredNorm() + rotation.config_error(other.rotation);
  }

  /// @brief Stream rotation and translation components.
  friend std::ostream& operator<<(std::ostream& os, const SE3& pose) {
    return os << "rotation:\n" << pose.rotation << "\nposition: " << pose.position.transpose();
  }
};

/**
 * @brief Non-polymorphic state on the tangent bundle \f$TSE(3)\f$ (pose, translational
 * velocity/acceleration, angular velocity/acceleration).
 */
class TSE3 {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  Eigen::Vector3d position{Eigen::Vector3d::Zero()};      ///< Inertial position [m]
  Eigen::Vector3d velocity{Eigen::Vector3d::Zero()};      ///< Inertial velocity [m/s]
  Eigen::Vector3d acceleration{Eigen::Vector3d::Zero()};  ///< Feed-forward acceleration [m/s^2]
  SO3 rotation{SO3::identity()};                          ///< Orientation \f$R \in SO(3)\f$
  Eigen::Vector3d omega{Eigen::Vector3d::Zero()};  ///< Body angular velocity \f$\Omega\f$ [rad/s]
  Eigen::Vector3d d_omega{
      Eigen::Vector3d::Zero()};  ///< Feed-forward angular acceleration \f$\dot{\Omega}\f$

  /// @brief Extract rigid-body pose \f$(R, p) \in SE(3)\f$.
  [[nodiscard]] SE3 pose() const { return {rotation, position}; }

  /// @brief Update @ref rotation and @ref position from an @ref SE3 pose.
  void set_pose(const SE3& pose_in) {
    rotation = pose_in.rotation;
    position = pose_in.position;
  }

  /// @brief Extract rotational state \f$TSO(3)\f$.
  [[nodiscard]] TSO3 extract_tso3() const {
    TSO3 att;
    att.rotation = rotation;
    att.omega = omega;
    att.d_omega = d_omega;
    return att;
  }

  /// @brief Update @ref rotation, @ref omega, and @ref d_omega from a @ref TSO3 state.
  void set_attitude(const TSO3& att) {
    rotation = att.rotation;
    omega = att.omega;
    d_omega = att.d_omega;
  }

  /// @brief Log translational and rotational state via Logger::info.
  void print() const {
    std::ostringstream oss;
    oss << "position: " << position.transpose() << "\nvelocity: " << velocity.transpose();
    Logger::info(oss.str());
    extract_tso3().print();
  }

  /**
   * @brief Compute stacked 12D error \f$[e_x; e_v; e_R; e_\Omega]\f$.
   * @param other Desired \f$TSE(3)\f$ state.
   * @return 12D error vector.
   */
  [[nodiscard]] Eigen::Matrix<double, 12, 1> error(const TSE3& other) const {
    const Eigen::Vector3d pos_err = position - other.position;
    const Eigen::Vector3d vel_err = velocity - other.velocity;
    const Eigen::Vector3d rot_err = rotation.error(other.rotation);
    const Eigen::Vector3d ang_vel_err = omega - (rotation.inverse() * other.rotation) * other.omega;

    Eigen::Matrix<double, 12, 1> err;
    err << pos_err, vel_err, rot_err, ang_vel_err;
    return err;
  }

  /// @brief Shorthand for @ref error.
  [[nodiscard]] Eigen::Matrix<double, 12, 1> operator-(const TSE3& other) const {
    return error(other);
  }
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_SE3_HPP_