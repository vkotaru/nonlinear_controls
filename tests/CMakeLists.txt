# ------------------------------------------------------------------------------
# Unit Tests for nonlinear_controls
# ------------------------------------------------------------------------------

include(GoogleTest)

function(nlc_add_test TEST_NAME)
  add_executable(${TEST_NAME} ${ARGN})
  target_link_libraries(${TEST_NAME}
    PRIVATE
      nonlinear_controls::nonlinear_controls
      GTest::gtest
      GTest::gtest_main
  )
  nlc_configure_target(${TEST_NAME})
  gtest_discover_tests(${TEST_NAME})
endfunction()

nlc_add_test(test_utils test_utils.cpp)
nlc_add_test(test_data_types test_data_types.cpp)
nlc_add_test(test_qp_solvers test_qp_solvers.cpp)
nlc_add_test(test_linear_mpc test_linear_mpc.cpp)
nlc_add_test(test_geometric_controllers test_geometric_controllers.cpp)
nlc_add_test(test_vbl_mpc test_vbl_mpc.cpp)
nlc_add_test(test_point_mass test_point_mass.cpp)
nlc_add_test(test_discretization test_discretization.cpp)
nlc_add_test(test_geomech_models test_geomech_models.cpp)
nlc_add_test(test_geometric_mpc test_geometric_mpc.cpp)
nlc_add_test(test_flatness test_flatness.cpp)
