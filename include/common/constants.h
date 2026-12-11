#ifndef NONLINEAR_CONTROLS_COMMON_CONSTANTS_H_
#define NONLINEAR_CONTROLS_COMMON_CONSTANTS_H_

#include <Eigen/Dense>

namespace nonlinear_controls::constants {

/// @brief Standard gravitational acceleration [m/s^2].
inline constexpr double kGravity = 9.81;

/// @brief Default numerical convergence / comparison tolerance.
inline constexpr double kErrorTol = 1.0e-3;

/// @brief Default finite bound sentinel used for unconstrained QP variables.
inline constexpr double kInfinity = 1.0e6;

/// @brief Gravitational acceleration vector [0, 0, g]^T [m/s^2].
inline const Eigen::Vector3d kGravityVector{0.0, 0.0, kGravity};

/// @brief Standard Euclidean basis vector e1 = [1, 0, 0]^T.
inline const Eigen::Vector3d kE1{1.0, 0.0, 0.0};

/// @brief Standard Euclidean basis vector e2 = [0, 1, 0]^T.
inline const Eigen::Vector3d kE2{0.0, 1.0, 0.0};

/// @brief Standard Euclidean basis vector e3 = [0, 0, 1]^T.
inline const Eigen::Vector3d kE3{0.0, 0.0, 1.0};

}  // namespace nonlinear_controls::constants

#endif  // NONLINEAR_CONTROLS_COMMON_CONSTANTS_H_
