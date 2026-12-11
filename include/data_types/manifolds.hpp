#ifndef NONLINEAR_CONTROLS_DATA_TYPES_MANIFOLDS_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_MANIFOLDS_HPP_

#include <Eigen/Dense>

#include <cmath>

namespace nonlinear_controls::manifolds {

/**
 * @brief Base class representing elements of the special orthogonal group \f$SO(n)\f$.
 * @tparam T Scalar floating-point type.
 * @tparam Dim Matrix dimension \f$n > 0\f$.
 */
template <typename T, int Dim>
class SpecialOrthogonal : public Eigen::Matrix<T, Dim, Dim> {
  static_assert(Dim > 0, "SpecialOrthogonal dimension must be positive");

public:
  using Base = Eigen::Matrix<T, Dim, Dim>;

  /// @brief Construct an identity element in \f$SO(\text{Dim})\f$.
  SpecialOrthogonal() : Base(Base::Identity()) {}

  /// @brief Construct from an Eigen matrix expression.
  template <typename OtherDerived>
  explicit SpecialOrthogonal(const Eigen::MatrixBase<OtherDerived>& other) : Base(other) {}

  /// @brief Assign from an Eigen matrix expression.
  template <typename OtherDerived>
  SpecialOrthogonal& operator=(const Eigen::MatrixBase<OtherDerived>& other) {
    Base::operator=(other);
    return *this;
  }

  /// @brief Return the group inverse \f$R^{-1} = R^T\f$.
  [[nodiscard]] SpecialOrthogonal inverse() const { return SpecialOrthogonal(this->transpose()); }

  /**
   * @brief Check orthogonality (\f$R^T R = I\f$) and orientation (\f$\det(R) = +1\f$).
   * @param tol Tolerance for matrix norm and determinant checks.
   * @return True if the matrix lies on \f$SO(\text{Dim})\f$ within @p tol.
   */
  [[nodiscard]] bool is_valid(T tol = static_cast<T>(1.0e-6)) const {
    const T ortho_err = (this->transpose() * (*this) - Base::Identity()).norm();
    const T det_err = std::abs(this->determinant() - static_cast<T>(1));
    return ortho_err < tol && det_err < tol;
  }
};

/**
 * @brief Base class representing unit vectors on an embedded sphere \f$S^{n-1} \subset
 * \mathbb{R}^n\f$.
 * @tparam T Scalar floating-point type.
 * @tparam Dim Ambient Euclidean space dimension \f$n > 0\f$.
 */
template <typename T, int Dim>
class Sn : public Eigen::Matrix<T, Dim, 1> {
  static_assert(Dim > 0, "Sn dimension must be positive");

public:
  using Base = Eigen::Matrix<T, Dim, 1>;

  /// @brief Construct the canonical north-pole unit vector \f$[0, \dots, 0, 1]^T\f$.
  Sn() : Base(Base::Unit(Dim - 1)) {}

  /// @brief Construct from an Eigen vector expression.
  template <typename OtherDerived>
  explicit Sn(const Eigen::MatrixBase<OtherDerived>& other) : Base(other) {}

  /// @brief Assign from an Eigen vector expression.
  template <typename OtherDerived>
  Sn& operator=(const Eigen::MatrixBase<OtherDerived>& other) {
    Base::operator=(other);
    return *this;
  }

  Sn inverse() = delete;

  /**
   * @brief Check whether the vector has unit Euclidean norm.
   * @param tol Tolerance on \f$|\|q\| - 1|\f$.
   * @return True if unit norm within @p tol.
   */
  [[nodiscard]] bool is_valid(T tol = static_cast<T>(1.0e-6)) const {
    return std::abs(this->norm() - static_cast<T>(1)) < tol;
  }
};

}  // namespace nonlinear_controls::manifolds

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_MANIFOLDS_HPP_
