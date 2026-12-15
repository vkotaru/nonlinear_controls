#ifndef NONLINEAR_CONTROLS_DATA_TYPES_SO3_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_SO3_HPP_

#include <Eigen/Dense>

#include <sstream>

#include "common/log.hpp"
#include "common/utils.hpp"
#include "data_types/manifolds.hpp"

namespace nonlinear_controls {

/**
 * @brief Element of the 3D special orthogonal group \f$SO(3)\f$.
 */
class SO3 : public manifolds::SpecialOrthogonal<double, 3> {
public:
  using Base = manifolds::SpecialOrthogonal<double, 3>;

  /// @brief Default construct as the 3x3 identity rotation matrix.
  SO3() = default;

  /// @brief Construct from a base `SpecialOrthogonal<double, 3>` value.
  explicit SO3(const Base& base) : Base(base) {}

  /// @brief Construct from a 3x3 Eigen matrix expression.
  template <typename OtherDerived>
  explicit SO3(const Eigen::MatrixBase<OtherDerived>& other) : Base(other) {}

  /// @brief Return the identity rotation in \f$SO(3)\f$.
  [[nodiscard]] static SO3 identity() { return {}; }

  /// @brief Return group inverse \f$R^{-1} = R^T\f$.
  [[nodiscard]] SO3 inverse() const { return SO3(transpose()); }

  /// @brief Compose two \f$SO(3)\f$ rotations \f$R_1 R_2\f$.
  [[nodiscard]] SO3 operator*(const SO3& rhs) const { return SO3(matrix() * rhs.matrix()); }

  /// @brief Rotate a 3D Euclidean vector \f$R v\f$.
  [[nodiscard]] Eigen::Vector3d operator*(const Eigen::Vector3d& vec) const {
    return matrix() * vec;
  }

  /// @brief Project a 3x3 finite matrix onto \f$SO(3)\f$ via SVD (\f$\det = +1\f$).
  [[nodiscard]] static SO3 project(const Eigen::Matrix3d& mat) { return SO3(Base::project(mat)); }

  /// @brief Return a copy projected onto \f$SO(3)\f$.
  [[nodiscard]] SO3 projected() const { return project(matrix()); }

  /**
   * @brief Exponential map \f$\exp(\hat{\omega}) : \mathbb{R}^3 \to SO(3)\f$.
   * @param omega Axis-angle rotation vector [rad].
   * @return Rotation matrix on \f$SO(3)\f$.
   */
  [[nodiscard]] static SO3 exp(const Eigen::Vector3d& omega) { return SO3(utils::exp_so3(omega)); }

  /**
   * @brief Logarithm map \f$\log(R)^\vee : SO(3) \to \mathbb{R}^3\f$.
   * @return Axis-angle rotation vector [rad].
   */
  [[nodiscard]] Eigen::Vector3d log() const { return utils::log_so3(matrix()); }

  /**
   * @brief Compute attitude error vector \f$e_R = \frac{1}{2}(R_d^T R - R^T R_d)^\vee\f$.
   * @param r Current rotation matrix.
   * @param r_d Desired rotation matrix.
   * @return 3D attitude error vector.
   */
  template <typename T1, typename T2>
  static Eigen::Vector3d error(const Eigen::MatrixBase<T1>& r, const Eigen::MatrixBase<T2>& r_d) {
    const Eigen::Matrix3d skew = 0.5 * (r_d.transpose() * r - r.transpose() * r_d);
    return {skew(2, 1), skew(0, 2), skew(1, 0)};
  }

  /// @brief Compute attitude error vector between two @ref SO3 rotations.
  [[nodiscard]] static Eigen::Vector3d error(const SO3& r, const SO3& r_d) {
    return SO3::error(r.matrix(), r_d.matrix());
  }

  /// @brief Compute attitude error vector with respect to @p other.
  [[nodiscard]] Eigen::Vector3d error(const SO3& other) const {
    return SO3::error(matrix(), other.matrix());
  }

  /**
   * @brief Compute geometric configuration error \f$\Psi = \frac{1}{2} \operatorname{tr}(I - R_d^T
   * R)\f$.
   * @param r Current rotation matrix.
   * @param r_d Desired rotation matrix.
   * @return Scalar configuration error in \f$[0, 2]\f$.
   */
  template <typename T1, typename T2>
  static double config_error(const Eigen::MatrixBase<T1>& r, const Eigen::MatrixBase<T2>& r_d) {
    return 0.5 * (Eigen::Matrix3d::Identity() - r_d.transpose() * r).trace();
  }

  /// @brief Compute geometric configuration error between two @ref SO3 rotations.
  [[nodiscard]] static double config_error(const SO3& r, const SO3& r_d) {
    return SO3::config_error(r.matrix(), r_d.matrix());
  }

  /// @brief Compute geometric configuration error with respect to @p other.
  [[nodiscard]] double config_error(const SO3& other) const {
    return SO3::config_error(matrix(), other.matrix());
  }
};

/**
 * @brief Non-polymorphic state on the tangent bundle \f$TSO(3)\f$ (attitude, body rate, and
 * angular acceleration).
 */
class TSO3 {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  SO3 rotation{SO3::identity()};                   ///< Orientation \f$R \in SO(3)\f$
  Eigen::Vector3d omega{Eigen::Vector3d::Zero()};  ///< Body angular velocity \f$\Omega\f$ [rad/s]
  Eigen::Vector3d d_omega{
      Eigen::Vector3d::Zero()};  ///< Feed-forward angular acceleration \f$\dot{\Omega}\f$

  /**
   * @brief Compute stacked tangent-bundle tracking error \f$[e_R; e_\Omega] \in \mathbb{R}^6\f$.
   * @param other Desired \f$TSO(3)\f$ state.
   * @return 6D error vector \f$[e_R; \Omega - R^T R_d \Omega_d]\f$.
   */
  [[nodiscard]] Eigen::Matrix<double, 6, 1> error(const TSO3& other) const {
    Eigen::Matrix<double, 6, 1> err;
    err << rotation.error(other.rotation),
        omega - (rotation.inverse() * other.rotation) * other.omega;
    return err;
  }

  /// @brief Shorthand for @ref error.
  [[nodiscard]] Eigen::Matrix<double, 6, 1> operator-(const TSO3& other) const {
    return error(other);
  }

  /// @brief Log rotation and angular velocity via Logger::info.
  void print() const {
    std::ostringstream oss;
    oss << "rotation:\n" << rotation << "\nangular velocity: " << omega.transpose();
    Logger::info(oss.str());
  }
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_SO3_HPP_