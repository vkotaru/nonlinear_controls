#include <Eigen/Dense>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "nonlinear_controls.h"

namespace nlc = nonlinear_controls;

namespace {

int run_simulation(int horizon, const std::string& csv_path) {
  nlc::Logger::info("Running 3D point-mass LTI MPC simulation...");

  static constexpr double kDt = 1.0 / 200.0;
  static constexpr double kSimulateSeconds = 5.0;
  static constexpr int kMaxSteps = static_cast<int>(kSimulateSeconds / kDt);
  static constexpr int kNx = 6;
  static constexpr int kNu = 3;

  nlc::PointMass3D dynamics(kDt);
  nlc::MPCQPOases controller(horizon, kNx, kNu);
  controller.init_dynamics(dynamics.a(), dynamics.b());

  nlc::VectorXd q_diag(kNx);
  q_diag << 20.0, 20.0, 10.0, 20.0, 20.0, 20.0;
  const nlc::MatrixXd q = q_diag.asDiagonal();
  const nlc::MatrixXd r = Eigen::Matrix3d::Identity();

  nlc::MatrixXd p(kNx, kNx);
  p << 4.8221, 0.0, 0.0, 0.8945, 0.0, 0.0, 0.0, 4.8221, 0.0, 0.0, 0.8945, 0.0, 0.0, 0.0, 3.2500,
      0.0, 0.0, 0.8945, 0.8945, 0.0, 0.0, 1.0861, 0.0, 0.0, 0.0, 0.8945, 0.0, 0.0, 1.0861, 0.0, 0.0,
      0.0, 0.8945, 0.0, 0.0, 1.0861;
  p *= 1.0e3;
  controller.set_gains(q, p, r);

  Eigen::Matrix<double, kNx, 1> state_lb;
  Eigen::Matrix<double, kNx, 1> state_ub;
  state_lb << -2.0, -2.5, 0.0, -2.0, -2.0, -2.0;
  state_ub << 2.0, 2.5, 4.0, 2.0, 2.0, 2.0;

  const Eigen::Vector3d input_lb = -nlc::constants::kGravity * Eigen::Vector3d::Ones();
  const Eigen::Vector3d input_ub = -input_lb;

  controller.set_state_bounds(state_lb, state_ub);
  controller.set_input_bounds(input_lb, input_ub);
  controller.construct();

  const std::vector<Eigen::Matrix<double, kNx, 1>> initial_states = {
      (Eigen::Matrix<double, kNx, 1>() << -1.0, -1.0, 1.0, 0.0, 0.0, 0.0).finished(),
      (Eigen::Matrix<double, kNx, 1>() << 0.5, 0.9, 0.4, 0.3, -0.2, 0.5).finished(),
      (Eigen::Matrix<double, kNx, 1>() << 0.0, 0.0, 2.5, 0.0, 0.0, 0.0).finished(),
  };

  const Eigen::Matrix<double, kNx, 1> goal_state =
      (Eigen::Matrix<double, kNx, 1>() << 0.0, 0.0, 1.0, 0.0, 0.0, 0.0).finished();

  for (std::size_t trial = 0; trial < initial_states.size(); ++trial) {
    Eigen::Matrix<double, kNx, 1> state = initial_states[trial];
    dynamics.clear_log();
    dynamics.init(state, true, 0.0);

    double total_solve_sec = 0.0;
    double max_solve_sec = 0.0;
    int steps_executed = 0;

    for (int step = 0; step < kMaxSteps; ++step) {
      const auto start = nlc::utils::get_current_time();
      const auto z_opt = controller.run(state, goal_state);
      const auto end = nlc::utils::get_current_time();

      if (!z_opt.has_value()) {
        nlc::Logger::error("MPC solver failed at step " + std::to_string(step));
        return 1;
      }

      const double elapsed_sec = static_cast<double>(end - start) * 1.0e-6;
      total_solve_sec += elapsed_sec;
      max_solve_sec = std::max(max_solve_sec, elapsed_sec);

      const Eigen::Vector3d force_cmd =
          dynamics.mass() * (Eigen::Vector3d(z_opt->topRows(kNu)) + nlc::constants::kGravityVector);
      dynamics.step(force_cmd, true, elapsed_sec);
      state = dynamics.state();
      ++steps_executed;
    }

    const double avg_solve_us = (total_solve_sec / static_cast<double>(steps_executed)) * 1.0e6;
    const double max_solve_us = max_solve_sec * 1.0e6;
    const double final_err = (state - goal_state).norm();

    std::cout << std::fixed << std::setprecision(4) << "Trial " << trial
              << " | final_err=" << final_err << " | avg_solve_us=" << avg_solve_us
              << " | max_solve_us=" << max_solve_us << '\n';

    if (trial == 0 && !csv_path.empty()) {
      if (dynamics.export_csv(csv_path)) {
        nlc::Logger::info("Exported trial 0 trajectory to " + csv_path);
      } else {
        nlc::Logger::warn("Failed to export CSV to " + csv_path);
      }
    }

    controller.reset();
  }

  return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
  try {
    int horizon = 10;
    std::string csv_path;

    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      if ((arg == "--horizon" || arg == "-N" || arg == "N") && i + 1 < argc) {
        horizon = std::stoi(argv[++i]);
      } else if (arg == "--csv" && i + 1 < argc) {
        csv_path = argv[++i];
      }
    }

    return run_simulation(horizon, csv_path);
  } catch (const std::exception& e) {
    nlc::Logger::error(e.what());
    return 1;
  }
}
