cmake_minimum_required(VERSION 3.20)

project(nonlinear_controls
  VERSION 1.0.0
  LANGUAGES CXX
  DESCRIPTION "C++ library for nonlinear control systems"
)

# ------------------------------------------------------------------------------
# Build Configuration
# ------------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
    "Debug" "Release" "RelWithDebInfo" "MinSizeRel")
endif()

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(NLC_IS_TOP_LEVEL ON)
else()
  set(NLC_IS_TOP_LEVEL OFF)
endif()

# ------------------------------------------------------------------------------
# Options
# ------------------------------------------------------------------------------
option(NLC_BUILD_TESTS "Build unit tests" ${NLC_IS_TOP_LEVEL})
option(NLC_BUILD_EXAMPLES "Build example applications" ${NLC_IS_TOP_LEVEL})
option(NLC_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(NLC_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(NLC_ENABLE_COVERAGE "Enable code coverage instrumentation" OFF)
option(NLC_ALLOW_FETCHCONTENT "Allow FetchContent fallback for missing dependencies" ON)

# ------------------------------------------------------------------------------
# Dependencies
# ------------------------------------------------------------------------------
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Dependencies.cmake)

# ------------------------------------------------------------------------------
# Compiler Flags Helper
# ------------------------------------------------------------------------------
function(nlc_configure_target TARGET_NAME)
  target_compile_features(${TARGET_NAME} PUBLIC cxx_std_17)

  target_compile_options(${TARGET_NAME} PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:
      -Wall
      -Wextra
      -Wpedantic
      -Wshadow
      -Wnon-virtual-dtor
      -Wold-style-cast
      -Wcast-align
      -Woverloaded-virtual
      -Wnull-dereference
    >
    $<$<CXX_COMPILER_ID:MSVC>:/W4>
  )

  if(NLC_WARNINGS_AS_ERRORS)
    target_compile_options(${TARGET_NAME} PRIVATE
      $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Werror>
      $<$<CXX_COMPILER_ID:MSVC>:/WX>
    )
  endif()

  if(NLC_ENABLE_SANITIZERS)
    target_compile_options(${TARGET_NAME} PRIVATE
      $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-fsanitize=address,undefined -fno-omit-frame-pointer>
    )
    target_link_options(${TARGET_NAME} PUBLIC
      $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-fsanitize=address,undefined>
    )
  endif()

  if(NLC_ENABLE_COVERAGE)
    target_compile_options(${TARGET_NAME} PRIVATE
      $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:--coverage>
    )
    target_link_options(${TARGET_NAME} PUBLIC
      $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:--coverage>
    )
  endif()
endfunction()

# ------------------------------------------------------------------------------
# Main Library Target
# ------------------------------------------------------------------------------
set(NLC_SOURCES
  src/SE3_control.cpp
  src/SE3_vblmpc.cpp
  src/SO3_clf.cpp
  src/SO3_control.cpp
  src/SO3_vblmpc.cpp
  src/geometric_model.cpp
  src/geometric_mpc.cpp
)

add_library(nonlinear_controls ${NLC_SOURCES})
add_library(nonlinear_controls::nonlinear_controls ALIAS nonlinear_controls)

target_include_directories(nonlinear_controls
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(nonlinear_controls
  PUBLIC
    Eigen3::Eigen
    $<BUILD_INTERFACE:${NLC_QPOASES_TARGET}>
)

nlc_configure_target(nonlinear_controls)

# ------------------------------------------------------------------------------
# Tests
# ------------------------------------------------------------------------------
if(NLC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

# ------------------------------------------------------------------------------
# Examples
# ------------------------------------------------------------------------------
if(NLC_BUILD_EXAMPLES)
  add_executable(example_point_mass examples/mpc_point_mass.cpp)
  target_link_libraries(example_point_mass PRIVATE nonlinear_controls::nonlinear_controls)
  nlc_configure_target(example_point_mass)

  add_executable(example_geometric_mpc_quadrotor examples/geometric_mpc_quadrotor.cpp)
  target_link_libraries(example_geometric_mpc_quadrotor
    PRIVATE
      nonlinear_controls::nonlinear_controls
  )
  nlc_configure_target(example_geometric_mpc_quadrotor)
endif()

# ------------------------------------------------------------------------------
# Installation
# ------------------------------------------------------------------------------
install(TARGETS nonlinear_controls
  EXPORT nonlinear_controls-targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(DIRECTORY include/
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  FILES_MATCHING
    PATTERN "*.h"
    PATTERN "*.hpp"
)

install(EXPORT nonlinear_controls-targets
  FILE nonlinear_controls-targets.cmake
  NAMESPACE nonlinear_controls::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/nonlinear_controls
)

write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/nonlinear_controls-config-version.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)

configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/nonlinear_controls-config.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/nonlinear_controls-config.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/nonlinear_controls
)

install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/nonlinear_controls-config.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/nonlinear_controls-config-version.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/nonlinear_controls
)

# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
message(STATUS "")
message(STATUS "nonlinear_controls ${PROJECT_VERSION}")
message(STATUS "  Build type:         ${CMAKE_BUILD_TYPE}")
message(STATUS "  Tests:              ${NLC_BUILD_TESTS}")
message(STATUS "  Examples:           ${NLC_BUILD_EXAMPLES}")
message(STATUS "  Warnings as errors: ${NLC_WARNINGS_AS_ERRORS}")
message(STATUS "  Sanitizers:         ${NLC_ENABLE_SANITIZERS}")
message(STATUS "  Coverage:           ${NLC_ENABLE_COVERAGE}")
message(STATUS "  FetchContent:       ${NLC_ALLOW_FETCHCONTENT}")
message(STATUS "")
