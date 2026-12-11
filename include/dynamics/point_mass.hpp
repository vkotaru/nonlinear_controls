#ifndef NONLINEAR_CONTROLS_DYNAMICS_POINT_MASS_HPP_
#define NONLINEAR_CONTROLS_DYNAMICS_POINT_MASS_HPP_

#include <Eigen/Dense>

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/constants.h"

namespace nonlinear_controls {

/**
 * @brief Discrete-time 3D point-mass translational dynamics under gravity.
 *
 * State is \f$x = [p_x, p_y, p_z, v_x, v_y, v_z]^T\f$ and input is 3D force \f$u \in
 * \mathbb{R}^3\f$ [N]: \f[ \dot{p} = v, \qquad \dot{v} = \frac{u}{m} - g e_3. \f]
 */
class PointMass3D {
public:
  /// @brief Recorded time-series simulation data.
  struct LogData {
    std::vector<double> t;
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
    std::vector<double> vx;
    std::vector<double> vy;
    std::vector<double> vz;
    std::vector<double> ux;
    std::vector<double> uy;
    std::vector<double> uz;
    std::vector<double> time_elapsed;

    /// @brief Clear all recorded samples.
    void clear() {
      t.clear();
      x.clear();
      y.clear();
      z.clear();
      vx.clear();
      vy.clear();
      vz.clear();
      ux.clear();
      uy.clear();
      uz.clear();
      time_elapsed.clear();
    }
  };

  /**
   * @brief Construct point-mass dynamics model.
   * @param dt Discretization time step [s] (must be > 0).
   * @param mass Particle mass [kg] (must be > 0).
   * @throws std::invalid_argument if @p dt <= 0 or @p mass <= 0.
   */
  explicit PointMass3D(double dt = 0.005, double mass = 1.0)
      : dt_(validate_positive(dt, "dt")), mass_(validate_positive(mass, "mass")) {
    a_.setIdentity();
    a_.topRightCorner<3, 3>() += dt_ * Eigen::Matrix3d::Identity();
    b_.topRows<3>() = 0.5 * dt_ * dt_ * Eigen::Matrix3d::Identity();
    b_.bottomRows<3>() = dt_ * Eigen::Matrix3d::Identity();
  }

  ~PointMass3D() = default;

  /**
   * @brief Initialize simulation state and reset time to zero.
   * @param state Initial 6D state \f$[p; v]\f$.
   * @param do_log If true, record initial state sample.
   * @param time_elapsed Optional controller solve duration [s].
   */
  void init(const Eigen::Matrix<double, 6, 1>& state, bool do_log = false,
            double time_elapsed = 0.0) {
    state_ = state;
    time_ = 0.0;
    if (do_log) {
      log(0.0, state_, Eigen::Vector3d::Zero(), time_elapsed);
    }
  }

  /**
   * @brief Advance dynamics by one step @ref dt() under applied force @p u [N].
   * @param u Applied 3D force vector [N].
   * @param do_log If true, append state/input sample to log.
   * @param time_elapsed Optional controller solve duration [s].
   */
  void step(const Eigen::Vector3d& u, bool do_log = false, double time_elapsed = 0.0) {
    const Eigen::Vector3d net_accel = u / mass_ - constants::kGravityVector;
    state_ = a_ * state_ + b_ * net_accel;
    time_ += dt_;
    if (do_log) {
      log(time_, state_, u, time_elapsed);
    }
  }

  /// @brief Append a simulation sample to @ref log_data().
  void log(double t, const Eigen::Matrix<double, 6, 1>& state, const Eigen::Vector3d& u,
           double time_elapsed = 0.0) {
    log_data_.t.push_back(t);
    log_data_.x.push_back(state(0));
    log_data_.y.push_back(state(1));
    log_data_.z.push_back(state(2));
    log_data_.vx.push_back(state(3));
    log_data_.vy.push_back(state(4));
    log_data_.vz.push_back(state(5));
    log_data_.ux.push_back(u(0));
    log_data_.uy.push_back(u(1));
    log_data_.uz.push_back(u(2));
    log_data_.time_elapsed.push_back(time_elapsed);
  }

  /// @brief Clear all recorded trajectory samples.
  void clear_log() { log_data_.clear(); }

  /**
   * @brief Export recorded trajectory data to a CSV file.
   * @param filepath Destination file path.
   * @return True if the file was written successfully.
   */
  [[nodiscard]] bool export_csv(const std::string& filepath) const {
    std::ofstream out(filepath);
    if (!out.is_open()) {
      return false;
    }
    out << "t,x,y,z,vx,vy,vz,ux,uy,uz,time_elapsed\n";
    out << std::setprecision(10);
    const std::size_t n = log_data_.t.size();
    for (std::size_t i = 0; i < n; ++i) {
      out << log_data_.t[i] << ',' << log_data_.x[i] << ',' << log_data_.y[i] << ','
          << log_data_.z[i] << ',' << log_data_.vx[i] << ',' << log_data_.vy[i] << ','
          << log_data_.vz[i] << ',' << log_data_.ux[i] << ',' << log_data_.uy[i] << ','
          << log_data_.uz[i] << ',' << log_data_.time_elapsed[i] << '\n';
    }
    return out.good();
  }

  /// @brief Get recorded simulation log data.
  [[nodiscard]] const LogData& log_data() const { return log_data_; }
  /// @brief Get discrete state transition matrix \f$A\f$.
  [[nodiscard]] const Eigen::Matrix<double, 6, 6>& a() const { return a_; }
  /// @brief Get discrete acceleration input matrix \f$B\f$.
  [[nodiscard]] const Eigen::Matrix<double, 6, 3>& b() const { return b_; }
  /// @brief Get current 6D state \f$[p; v]\f$.
  [[nodiscard]] const Eigen::Matrix<double, 6, 1>& state() const { return state_; }
  /// @brief Get current simulation time [s].
  [[nodiscard]] double time() const { return time_; }
  /// @brief Get integration step size [s].
  [[nodiscard]] double dt() const { return dt_; }
  /// @brief Get particle mass [kg].
  [[nodiscard]] double mass() const { return mass_; }

private:
  static double validate_positive(double value, const char* name) {
    if (value <= 0.0) {
      throw std::invalid_argument(std::string("PointMass3D: ") + name + " must be positive");
    }
    return value;
  }

  LogData log_data_;
  Eigen::Matrix<double, 6, 1> state_{Eigen::Matrix<double, 6, 1>::Zero()};
  double time_{0.0};
  Eigen::Matrix<double, 6, 6> a_{Eigen::Matrix<double, 6, 6>::Identity()};
  Eigen::Matrix<double, 6, 3> b_{Eigen::Matrix<double, 6, 3>::Zero()};
  double dt_;
  double mass_;
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_DYNAMICS_POINT_MASS_HPP_
