# ------------------------------------------------------------------------------
# External Dependencies for nonlinear_controls
# ------------------------------------------------------------------------------

include(FetchContent)

# ------------------------------------------------------------------------------
# Eigen3
# ------------------------------------------------------------------------------
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(NOT Eigen3_FOUND)
  if(NOT NLC_ALLOW_FETCHCONTENT)
    message(FATAL_ERROR "Eigen3 (>= 3.3) not found and NLC_ALLOW_FETCHCONTENT is OFF.")
  endif()
  message(STATUS "Eigen3 not found locally; fetching Eigen 3.4.0 via FetchContent...")
  set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
  set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
  set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(
    Eigen3
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
    GIT_SHALLOW TRUE
  )
  FetchContent_MakeAvailable(Eigen3)
endif()

# ------------------------------------------------------------------------------
# qpOASES
# ------------------------------------------------------------------------------
find_package(qpOASES QUIET)
if(qpOASES_FOUND)
  if(NOT TARGET qpOASES::qpOASES)
    add_library(qpOASES::qpOASES UNKNOWN IMPORTED)
    set_target_properties(qpOASES::qpOASES PROPERTIES
      IMPORTED_LOCATION "${qpOASES_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${qpOASES_INCLUDE_DIR}"
      INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${qpOASES_INCLUDE_DIR}"
    )
  endif()
  set(NLC_QPOASES_TARGET qpOASES::qpOASES)
else()
  if(NOT NLC_ALLOW_FETCHCONTENT)
    message(FATAL_ERROR "qpOASES not found and NLC_ALLOW_FETCHCONTENT is OFF.")
  endif()
  message(STATUS "qpOASES not found locally; fetching releases/3.2.2 via FetchContent...")

  # Ensure GNUInstallDirs is loaded before qpOASES so its install paths match
  include(GNUInstallDirs)
  set(QPOASES_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)

  # Upstream qpOASES declares cmake_minimum_required(VERSION 2.6); ensure CMake 3.27+/4.x compat
  set(_nlc_saved_policy_version_min "${CMAKE_POLICY_VERSION_MINIMUM}")
  set(CMAKE_POLICY_VERSION_MINIMUM 3.5)

  FetchContent_Declare(
    qpOASES
    GIT_REPOSITORY https://github.com/coin-or/qpOASES.git
    GIT_TAG releases/3.2.2
    GIT_SHALLOW TRUE
  )
  FetchContent_MakeAvailable(qpOASES)

  if(_nlc_saved_policy_version_min)
    set(CMAKE_POLICY_VERSION_MINIMUM "${_nlc_saved_policy_version_min}")
  else()
    unset(CMAKE_POLICY_VERSION_MINIMUM)
  endif()

  target_include_directories(qpOASES
    SYSTEM PUBLIC
      $<BUILD_INTERFACE:${qpoases_SOURCE_DIR}/include>
      $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  )
  set(NLC_QPOASES_TARGET qpOASES)
endif()

# ------------------------------------------------------------------------------
# GoogleTest (only when building tests)
# ------------------------------------------------------------------------------
if(NLC_BUILD_TESTS)
  find_package(GTest QUIET)
  if(NOT GTest_FOUND)
    if(NOT NLC_ALLOW_FETCHCONTENT)
      message(FATAL_ERROR "GTest not found and NLC_ALLOW_FETCHCONTENT is OFF.")
    endif()
    message(STATUS "GTest not found locally; fetching googletest v1.14.0 via FetchContent...")
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    FetchContent_Declare(
      googletest
      GIT_REPOSITORY https://github.com/google/googletest.git
      GIT_TAG v1.14.0
      GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(googletest)
  endif()
endif()
