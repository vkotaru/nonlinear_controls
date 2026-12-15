#ifndef NONLINEAR_CONTROLS_DATA_TYPES_S2_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_S2_HPP_

#include <Eigen/Dense>

#include "data_types/manifolds.hpp"

namespace nonlinear_controls {

/**
 * @brief Point on the unit 2-sphere \f$S^2 \subset \mathbb{R}^3\f$.
 */
class S2 : public manifolds::Sn<double, 3> {
public:
  using Base = manifolds::Sn<double, 3>;

  /// @brief Default construct as \f$[0, 0, 1]^T\f$.
  S2() = default;

  /// @brief Construct from a base `Sn<double, 3>` value.
  explicit S2(const Base& base) : Base(base) {}

  /// @brief Construct from a 3D Eigen vector expression.
  template <typename OtherDerived>
  explicit S2(const Eigen::MatrixBase<OtherDerived>& other) : Base(other) {}

  /// @brief Return canonical unit Z vector \f$[0, 0, 1]^T\f$.
  [[nodiscard]] static S2 unit_z() { return S2(Eigen::Vector3d::UnitZ()); }

  /// @brief Project a non-zero finite 3D vector onto \f$S^2\f$.
  [[nodiscard]] static S2 project(const Eigen::Vector3d& vec, double min_norm = 1.0e-12) {
    return S2(Base::project(vec, min_norm));
  }

  /// @brief Return a normalized copy projected onto \f$S^2\f$.
  [[nodiscard]] S2 projected(double min_norm = 1.0e-12) const {
    return project(vector(), min_norm);
  }

  /// @brief Return antipodal point \f$-q \in S^2\f$.
  [[nodiscard]] S2 operator-() const { return S2(-vector()); }

  /**
   * @brief Compute attitude error on \f$S^2\f$ as \f$e_q = q_d \times q\f$.
   * @param q Current unit vector.
   * @param q_d Desired unit vector.
   * @return 3D error vector \f$q_d \times q\f$.
   */
  template <typename T1, typename T2>
  static Eigen::Vector3d error(const Eigen::MatrixBase<T1>& q, const Eigen::MatrixBase<T2>& q_d) {
    return Eigen::Vector3d(q_d).cross(Eigen::Vector3d(q));
  }

  /// @brief Compute error \f$e_q = q_d \times q\f$ between two @ref S2 vectors.
  [[nodiscard]] static Eigen::Vector3d error(const S2& q, const S2& q_d) {
    return q_d.vector().cross(q.vector());
  }

  /// @brief Compute error \f$e_q = q_d \times q\f$ with respect to @p other.
  [[nodiscard]] Eigen::Vector3d error(const S2& other) const { return S2::error(*this, other); }

  /**
   * @brief Compute scalar configuration error \f$\Psi = 1 - q \cdot q_d\f$.
   * @param q Current unit vector.
   * @param q_d Desired unit vector.
   * @return Configuration error in \f$[0, 2]\f$.
   */
  template <typename T1, typename T2>
  static double config_error(const Eigen::MatrixBase<T1>& q, const Eigen::MatrixBase<T2>& q_d) {
    return 1.0 - q.dot(q_d);
  }

  /// @brief Compute scalar configuration error between two @ref S2 vectors.
  [[nodiscard]] static double config_error(const S2& q, const S2& q_d) { return 1.0 - q.dot(q_d); }

  /// @brief Compute scalar configuration error with respect to @p other.
  [[nodiscard]] double config_error(const S2& other) const {
    return S2::config_error(*this, other);
  }
};

/**
 * @brief State on the tangent bundle \f$TS^2\f$.
 */
class TS2 {
public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  S2 q{S2::unit_z()};                                ///< Unit direction vector on \f$S^2\f$
  Eigen::Vector3d dq{Eigen::Vector3d::Zero()};       ///< Time derivative \f$\dot{q}\f$
  Eigen::Vector3d omega{Eigen::Vector3d::Zero()};    ///< Angular velocity \f$\omega\f$
  Eigen::Vector3d d_omega{Eigen::Vector3d::Zero()};  ///< Angular acceleration \f$\dot{\omega}\f$

  /**
   * @brief Compute tangent-bundle error \f$[e_q; \omega - (I - q q^T)\omega_d]\f$.
   * @param other Desired \f$TS^2\f$ state.
   * @return 6D error vector.
   */
  [[nodiscard]] Eigen::Matrix<double, 6, 1> error(const TS2& other) const {
    Eigen::Matrix3d transport_operator;
    transport_operator << q(1) * q(1) + q(2) * q(2), -q(0) * q(1), -q(0) * q(2), -q(0) * q(1),
        q(0) * q(0) + q(2) * q(2), -q(1) * q(2), -q(0) * q(2), -q(1) * q(2),
        q(0) * q(0) + q(1) * q(1);
    Eigen::Matrix<double, 6, 1> err;
    err << q.error(other.q), omega - transport_operator * other.omega;
    return err;
  }

  /// @brief Shorthand for @ref error.
  [[nodiscard]] Eigen::Matrix<double, 6, 1> operator-(const TS2& other) const {
    return error(other);
  }
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_S2_HPP_
