#ifndef NONLINEAR_CONTROLS_DATA_TYPES_MANIFOLDS_HPP_
#define NONLINEAR_CONTROLS_DATA_TYPES_MANIFOLDS_HPP_

#include <Eigen/Dense>

#include <cmath>
#include <ostream>
#include <stdexcept>

namespace nonlinear_controls::manifolds {

/**
 * @brief Value-type container representing elements of the special orthogonal group \f$SO(n)\f$.
 *
 * Uses private composition around `Eigen::Matrix<T, Dim, Dim>` rather than public Eigen
 * inheritance so arbitrary linear-algebra mutations cannot silently break orthogonality or
 * orientation invariants.
 *
 * @tparam T Scalar floating-point type.
 * @tparam Dim Matrix dimension \f$n > 0\f$.
 */
template <typename T, int Dim>
class SpecialOrthogonal {
  static_assert(Dim > 0, "SpecialOrthogonal dimension must be positive");

public:
  using MatrixType = Eigen::Matrix<T, Dim, Dim>;
  using VectorType = Eigen::Matrix<T, Dim, 1>;

  /// @brief Construct an identity element in \f$SO(\text{Dim})\f$.
  SpecialOrthogonal() = default;

  /// @brief Construct from an Eigen matrix expression.
  template <typename OtherDerived>
  explicit SpecialOrthogonal(const Eigen::MatrixBase<OtherDerived>& other) : data_(other) {}

  /// @brief Return read-only reference to the underlying orthogonal matrix.
  [[nodiscard]] const MatrixType& matrix() const { return data_; }

  /// @brief Element-wise read access \f$R(i, j)\f$.
  [[nodiscard]] T operator()(Eigen::Index row, Eigen::Index col) const { return data_(row, col); }

  /// @brief Return matrix transpose \f$R^T\f$.
  [[nodiscard]] MatrixType transpose() const { return data_.transpose(); }

  /// @brief Return matrix determinant \f$\det(R)\f$.
  [[nodiscard]] T determinant() const { return data_.determinant(); }

  /// @brief Return identity element in \f$SO(\text{Dim})\f$.
  [[nodiscard]] static SpecialOrthogonal identity() { return SpecialOrthogonal(); }

  /// @brief Return group inverse \f$R^{-1} = R^T\f$.
  [[nodiscard]] SpecialOrthogonal inverse() const { return SpecialOrthogonal(data_.transpose()); }

  /// @brief Compose two rotations \f$R_1 R_2\f$.
  [[nodiscard]] SpecialOrthogonal operator*(const SpecialOrthogonal& rhs) const {
    return SpecialOrthogonal(data_ * rhs.data_);
  }

  /// @brief Rotate an ambient Euclidean vector \f$R v\f$.
  [[nodiscard]] VectorType operator*(const VectorType& vec) const { return data_ * vec; }

  /// @brief Compare against another rotation within tolerance @p tol.
  [[nodiscard]] bool is_approx(const SpecialOrthogonal& other,
                               T tol = static_cast<T>(1.0e-9)) const {
    return data_.isApprox(other.data_, tol);
  }

  /// @brief Check whether rotation equals identity within tolerance @p tol.
  [[nodiscard]] bool is_identity(T tol = static_cast<T>(1.0e-9)) const {
    return data_.isIdentity(tol);
  }

  /**
   * @brief Check finiteness, orthogonality (\f$R^T R = I\f$), and orientation (\f$\det(R) = +1\f$).
   * @param tol Tolerance for matrix norm and determinant checks.
   * @return True if the matrix lies on \f$SO(\text{Dim})\f$ within @p tol.
   */
  [[nodiscard]] bool is_valid(T tol = static_cast<T>(1.0e-6)) const {
    if (!data_.allFinite()) {
      return false;
    }
    const T ortho_err = (data_.transpose() * data_ - MatrixType::Identity()).norm();
    const T det_err = std::abs(data_.determinant() - static_cast<T>(1));
    return ortho_err < tol && det_err < tol;
  }

  /**
   * @brief Project an arbitrary matrix onto \f$SO(\text{Dim})\f$ via SVD (\f$\det = +1\f$).
   * @param mat Input square matrix.
   * @return Nearest special orthogonal matrix in Frobenius norm.
   * @throws std::invalid_argument if @p mat contains non-finite values.
   */
  [[nodiscard]] static SpecialOrthogonal project(const MatrixType& mat) {
    if (!mat.allFinite()) {
      throw std::invalid_argument(
          "SpecialOrthogonal::project: input matrix must contain finite values");
    }
    const Eigen::JacobiSVD<MatrixType> svd(mat, Eigen::ComputeFullU | Eigen::ComputeFullV);
    MatrixType u = svd.matrixU();
    const MatrixType& v = svd.matrixV();
    if ((u * v.transpose()).determinant() < static_cast<T>(0)) {
      u.col(Dim - 1) *= static_cast<T>(-1);
    }
    return SpecialOrthogonal(u * v.transpose());
  }

  /// @brief Return a copy projected onto \f$SO(\text{Dim})\f$.
  [[nodiscard]] SpecialOrthogonal projected() const { return project(data_); }

  /// @brief Re-project this rotation in place onto \f$SO(\text{Dim})\f$.
  void project_in_place() { data_ = project(data_).matrix(); }

  /// @brief Stream matrix representation.
  friend std::ostream& operator<<(std::ostream& os, const SpecialOrthogonal& rot) {
    return os << rot.data_;
  }

private:
  MatrixType data_{MatrixType::Identity()};
};

/**
 * @brief Value-type container representing unit vectors on \f$S^{n-1} \subset \mathbb{R}^n\f$.
 *
 * Uses private composition around `Eigen::Matrix<T, Dim, 1>` so arbitrary vector scaling cannot
 * silently break the unit-norm invariant.
 *
 * @tparam T Scalar floating-point type.
 * @tparam Dim Ambient Euclidean space dimension \f$n > 0\f$.
 */
template <typename T, int Dim>
class Sn {
  static_assert(Dim > 0, "Sn dimension must be positive");

public:
  using VectorType = Eigen::Matrix<T, Dim, 1>;

  /// @brief Construct the canonical north-pole unit vector \f$[0, \dots, 0, 1]^T\f$.
  Sn() = default;

  /// @brief Construct from an Eigen vector expression.
  template <typename OtherDerived>
  explicit Sn(const Eigen::MatrixBase<OtherDerived>& other) : data_(other) {}

  /// @brief Return read-only reference to the underlying vector.
  [[nodiscard]] const VectorType& vector() const { return data_; }

  /// @brief Element-wise read access \f$q(i)\f$.
  [[nodiscard]] T operator()(Eigen::Index idx) const { return data_(idx); }

  /// @brief Compute dot product \f$q \cdot p\f$ with another unit vector.
  [[nodiscard]] T dot(const Sn& other) const { return data_.dot(other.data_); }

  /// @brief Compute dot product \f$q \cdot v\f$ with a Euclidean vector.
  [[nodiscard]] T dot(const VectorType& vec) const { return data_.dot(vec); }

  /// @brief Return Euclidean norm \f$\|q\|\f$.
  [[nodiscard]] T norm() const { return data_.norm(); }

  /// @brief Compare against another sphere element within tolerance @p tol.
  [[nodiscard]] bool is_approx(const Sn& other, T tol = static_cast<T>(1.0e-9)) const {
    return data_.isApprox(other.data_, tol);
  }

  Sn inverse() = delete;

  /**
   * @brief Check finiteness and unit Euclidean norm.
   * @param tol Tolerance on \f$|\|q\| - 1|\f$.
   * @return True if unit norm within @p tol.
   */
  [[nodiscard]] bool is_valid(T tol = static_cast<T>(1.0e-6)) const {
    return data_.allFinite() && std::abs(data_.norm() - static_cast<T>(1)) < tol;
  }

  /**
   * @brief Normalize a non-zero finite vector onto \f$S^{\text{Dim}-1}\f$.
   * @param vec Input Euclidean vector.
   * @param min_norm Minimum allowed vector norm.
   * @return Unit vector on \f$S^{\text{Dim}-1}\f$.
   * @throws std::invalid_argument if @p vec is non-finite or @p min_norm <= 0.
   * @throws std::domain_error if \f$\|v\| \le \text{min\_norm}\f$.
   */
  [[nodiscard]] static Sn project(const VectorType& vec, T min_norm = static_cast<T>(1.0e-12)) {
    if (!vec.allFinite()) {
      throw std::invalid_argument("Sn::project: input vector must contain finite values");
    }
    if (!std::isfinite(min_norm) || min_norm <= static_cast<T>(0)) {
      throw std::invalid_argument("Sn::project: min_norm must be finite and positive");
    }
    const T len = vec.norm();
    if (len <= min_norm) {
      throw std::domain_error("Sn::project: cannot normalize near-zero vector onto sphere");
    }
    return Sn(vec / len);
  }

  /// @brief Return normalized copy projected onto \f$S^{\text{Dim}-1}\f$.
  [[nodiscard]] Sn projected(T min_norm = static_cast<T>(1.0e-12)) const {
    return project(data_, min_norm);
  }

  /// @brief Re-normalize this vector in place onto \f$S^{\text{Dim}-1}\f$.
  void project_in_place(T min_norm = static_cast<T>(1.0e-12)) {
    data_ = project(data_, min_norm).vector();
  }

  /// @brief Stream vector representation.
  friend std::ostream& operator<<(std::ostream& os, const Sn& vec) { return os << vec.data_; }

private:
  VectorType data_{VectorType::Unit(Dim - 1)};
};

}  // namespace nonlinear_controls::manifolds

#endif  // NONLINEAR_CONTROLS_DATA_TYPES_MANIFOLDS_HPP_
