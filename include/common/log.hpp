#ifndef NONLINEAR_CONTROLS_COMMON_LOG_HPP_
#define NONLINEAR_CONTROLS_COMMON_LOG_HPP_

#include <atomic>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>

#include "common/utils.hpp"

namespace nonlinear_controls {

/// @brief Logging severity threshold levels.
enum class LogLevel : std::uint8_t {
  kDebug = 0,
  kInfo = 1,
  kStatus = 2,
  kSuccess = 3,
  kWarn = 4,
  kError = 5,
  kOff = 6,
};

namespace detail {

inline constexpr std::string_view kColorReset = "\033[0m";
inline constexpr std::string_view kColorGreen = "\033[01;32m";
inline constexpr std::string_view kColorRed = "\033[01;31m";
inline constexpr std::string_view kColorYellow = "\033[01;33m";
inline constexpr std::string_view kColorCyan = "\033[01;36m";
inline constexpr std::string_view kColorWhite = "\033[0;37m";
inline constexpr std::string_view kColorMagenta = "\033[01;35m";

inline std::atomic<LogLevel>& log_level_storage() {
  static std::atomic<LogLevel> level{LogLevel::kInfo};
  return level;
}

}  // namespace detail

/**
 * @brief Concatenate arbitrary streamable arguments into a std::string.
 * @tparam Args Streamable argument types.
 * @param args Values to concatenate.
 * @return Concatenated string.
 */
template <typename... Args>
std::string cat(Args&&... args) {
  std::ostringstream oss;
  (oss << ... << std::forward<Args>(args));
  return oss.str();
}

/**
 * @brief Lightweight thread-safe static logger with severity filtering.
 */
class Logger {
public:
  Logger() = delete;

  /// @brief Set the global minimum log level.
  static void set_level(LogLevel level) {
    detail::log_level_storage().store(level, std::memory_order_relaxed);
  }

  /// @brief Get the current global minimum log level.
  static LogLevel level() { return detail::log_level_storage().load(std::memory_order_relaxed); }

  /// @brief Format elapsed time since startup in seconds.
  static std::string get_curr_time_as_string() {
    const double seconds = static_cast<double>(utils::get_current_time()) * 1.0e-6;
    return std::to_string(seconds) + "s";
  }

  /// @brief Log a debug message (stdout).
  static void debug(const std::string& msg) {
    log_to(std::cout, LogLevel::kDebug, detail::kColorMagenta, "DEBUG", msg);
  }

  /// @brief Log an informational message (stdout).
  static void info(const std::string& msg) {
    log_to(std::cout, LogLevel::kInfo, detail::kColorWhite, "INFO", msg);
  }

  /// @brief Log a status message (stdout).
  static void status(const std::string& msg) {
    log_to(std::cout, LogLevel::kStatus, detail::kColorCyan, "STATUS", msg);
  }

  /// @brief Log a success message (stdout).
  static void success(const std::string& msg) {
    log_to(std::cout, LogLevel::kSuccess, detail::kColorGreen, "SUCCESS", msg);
  }

  /// @brief Log a warning message (stdout).
  static void warn(const std::string& msg) {
    log_to(std::cout, LogLevel::kWarn, detail::kColorYellow, "WARN", msg);
  }

  /// @brief Log an error message (stderr).
  static void error(const std::string& msg) {
    log_to(std::cerr, LogLevel::kError, detail::kColorRed, "ERROR", msg);
  }

private:
  static void log_to(std::ostream& os, LogLevel msg_level, std::string_view color,
                     std::string_view tag, const std::string& msg) {
    if (static_cast<int>(msg_level) < static_cast<int>(level())) {
      return;
    }
    os << color << '[' << tag << "] [" << get_curr_time_as_string() << "]: " << msg
       << detail::kColorReset << '\n';
  }
};

}  // namespace nonlinear_controls

#endif  // NONLINEAR_CONTROLS_COMMON_LOG_HPP_
