#ifndef NONLINEAR_CONTROLS_COMMON_DISCRETIZATION_HPP_
#define NONLINEAR_CONTROLS_COMMON_DISCRETIZATION_HPP_

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace nonlinear_controls {

/// @brief Discretization schemes for continuous-time linear systems.
enum class DiscretizationMethod : std::uint8_t {
  kEuler,  ///< Forward Euler: A_d = I + dt A_c, B_d = dt B_c
  kZOH,    ///< Zero-order hold via augmented matrix exponential
  kRK4     ///< Explicit 4th-order Runge-Kutta on linear time-invariant ODE
};

/// @brief Discrete-time linear/affine dynamics matrices \f$x_{k+1} = A_d x_k + B_d u_k + d_d\f$.
struct DiscreteLinearSystem {
  Eigen::MatrixXd a_d;
  Eigen::MatrixXd b_d;
  Eigen::VectorXd d_d;
};

/**
 * @brief Compute the matrix exponential \f$\exp(M)\f$ via scaling-and-squaring Pade [13/13].
 *
 * Implements Algorithm 2.3 from Higham (2005) using pure Eigen dense linear algebra without
 * requiring `unsupported/Eigen`.
 *
 * @param m Square input matrix (\f$n \times n\f$).
 * @return Matrix exponential \f$\exp(M)\f$ (\f$n \times n\f$).
 * @throws std::invalid_argument if @p m is not square.
 */
[[nodiscard]] inline Eigen::MatrixXd matrix_exp(const Eigen::MatrixXd& m) {
  if (m.rows() != m.cols()) {
    throw std::invalid_argument("matrix_exp: input matrix must be square");
  }
  const long n = m.rows();
  if (n == 0) {
    return m;
  }

  static constexpr std::array<double, 14> kPadeCoeffs = {64764752532480000.0,
                                                         32382376266240000.0,
                                                         7771770303897600.0,
                                                         1187353796428800.0,
                                                         129060195264000.0,
                                                         10559470521600.0,
                                                         670442572800.0,
                                                         33522128640.0,
                                                         1323241920.0,
                                                         40840800.0,
                                                         960960.0,
                                                         16380.0,
                                                         182.0,
                                                         1.0};
  static constexpr double kTheta13 = 5.371920351148152;

  const double norm1 = m.cwiseAbs().colwise().sum().maxCoeff();
  const int squarings = (norm1 > kTheta13)
                            ? std::max(0, static_cast<int>(std::ceil(std::log2(norm1 / kTheta13))))
                            : 0;

  const Eigen::MatrixXd a = m / std::ldexp(1.0, squarings);
  const Eigen::MatrixXd a2 = a * a;
  const Eigen::MatrixXd a4 = a2 * a2;
  const Eigen::MatrixXd a6 = a4 * a2;
  const Eigen::MatrixXd eye = Eigen::MatrixXd::Identity(n, n);

  const Eigen::MatrixXd u =
      a * (a6 * (kPadeCoeffs[13] * a6 + kPadeCoeffs[11] * a4 + kPadeCoeffs[9] * a2) +
           kPadeCoeffs[7] * a6 + kPadeCoeffs[5] * a4 + kPadeCoeffs[3] * a2 + kPadeCoeffs[1] * eye);
  const Eigen::MatrixXd v =
      a6 * (kPadeCoeffs[12] * a6 + kPadeCoeffs[10] * a4 + kPadeCoeffs[8] * a2) +
      kPadeCoeffs[6] * a6 + kPadeCoeffs[4] * a4 + kPadeCoeffs[2] * a2 + kPadeCoeffs[0] * eye;

  Eigen::MatrixXd result = (v - u).partialPivLu().solve(v + u);
  for (int i = 0; i < squarings; ++i) {
    result = result * result;
  }
  return result;
}

/**
 * @brief Discretize a continuous-time affine linear system
 * \f$\dot{x} = A_c x + B_c u + d_c\f$ with sampling period @p dt.
 *
 * @param a_c Continuous-time state matrix (\f$n_x \times n_x\f$).
 * @param b_c Continuous-time input matrix (\f$n_x \times n_u\f$).
 * @param d_c Continuous-time affine drift vector (\f$n_x\f$).
 * @param dt Sampling period [s] (must be > 0).
 * @param method Discretization scheme (`DiscretizationMethod::kZOH` by default).
 * @return Discretized matrices \f$(A_d, B_d, d_d)\f$.
 * @throws std::invalid_argument on dimension mismatches or non-positive @p dt.
 */
[[nodiscard]] inline DiscreteLinearSystem discretize_linear_system(
    const Eigen::MatrixXd& a_c, const Eigen::MatrixXd& b_c, const Eigen::VectorXd& d_c, double dt,
    DiscretizationMethod method = DiscretizationMethod::kZOH) {
  if (a_c.rows() != a_c.cols()) {
    throw std::invalid_argument("discretize_linear_system: a_c must be square");
  }
  const long nx = a_c.rows();
  const long nu = b_c.cols();
  if (b_c.rows() != nx) {
    throw std::invalid_argument("discretize_linear_system: b_c row count must match a_c");
  }
  if (d_c.size() != nx) {
    throw std::invalid_argument("discretize_linear_system: d_c size must match a_c");
  }
  if (dt <= 0.0) {
    throw std::invalid_argument("discretize_linear_system: dt must be positive");
  }

  const Eigen::MatrixXd eye = Eigen::MatrixXd::Identity(nx, nx);
  DiscreteLinearSystem out;

  switch (method) {
    case DiscretizationMethod::kEuler: {
      out.a_d = eye + dt * a_c;
      out.b_d = dt * b_c;
      out.d_d = dt * d_c;
      break;
    }
    case DiscretizationMethod::kZOH: {
      const long aug_dim = nx + nu + 1;
      Eigen::MatrixXd aug = Eigen::MatrixXd::Zero(aug_dim, aug_dim);
      aug.topLeftCorner(nx, nx) = a_c * dt;
      if (nu > 0) {
        aug.block(0, nx, nx, nu) = b_c * dt;
      }
      aug.block(0, nx + nu, nx, 1) = d_c * dt;

      const Eigen::MatrixXd exp_aug = matrix_exp(aug);
      out.a_d = exp_aug.topLeftCorner(nx, nx);
      out.b_d =
          (nu > 0) ? Eigen::MatrixXd(exp_aug.block(0, nx, nx, nu)) : Eigen::MatrixXd::Zero(nx, 0);
      out.d_d = exp_aug.block(0, nx + nu, nx, 1);
      break;
    }
    case DiscretizationMethod::kRK4: {
      const Eigen::MatrixXd dt_a = dt * a_c;
      const Eigen::MatrixXd dt_a2 = dt_a * dt_a;
      const Eigen::MatrixXd dt_a3 = dt_a2 * dt_a;
      const Eigen::MatrixXd dt_a4 = dt_a3 * dt_a;
      out.a_d = eye + dt_a + 0.5 * dt_a2 + (1.0 / 6.0) * dt_a3 + (1.0 / 24.0) * dt_a4;
      const Eigen::MatrixXd psi =
          dt * (eye + 0.5 * dt_a + (1.0 / 6.0) * dt_a2 + (1.0 / 24.0) * dt_a3);
      out.b_d = psi * b_c;
      out.d_d = psi * d_c;
      break;
    }
  }
  return out;
}

/**
 * @brief Discretize a continuous-time homogeneous linear system \f$\dot{x} = A_c x + B_c u\f$.
 * @param a_c Continuous-time state matrix (\f$n_x \times n_x\f$).
 * @param b_c Continuous-time input matrix (\f$n_x \times n_u\f$).
 * @param dt Sampling period [s] (must be > 0).
 * @param method Discretization scheme (`DiscretizationMethod::kZOH` by default).
 * @return Discretized matrices \f$(A_d, B_d, d_d = 0)\f$.
 */
[[nodiscard]] inline DiscreteLinearSystem discretize_linear_system(
    const Eigen::MatrixXd& a_c, const Eigen::MatrixXd& b_c, double dt,
    DiscretizationMethod method = DiscretizationMethod::kZOH) {
  return discretize_linear_system(a_c, b_c, Eigen::VectorXd::Zero(a_c.rows()), dt, method);
}

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_COMMON_DISCRETIZATION_HPP_
