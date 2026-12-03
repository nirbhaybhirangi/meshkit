include(FetchContent)

FetchContent_Declare(
  googletest
  URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.tar.gz
  URL_HASH SHA256=8ad598c73ad796e0d8280b082cebd82a630d73e73cd3c70057938a6501bba5d7
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE)

# Use the shared CRT on MSVC so gtest matches the rest of the build.
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_executable(
  meshkit_tests
  test_generators.cpp
  test_geometry.cpp
  test_half_edge.cpp
  test_io_obj.cpp
  test_io_stl.cpp
  test_mesh.cpp
  test_simplify.cpp
  test_smoothing.cpp
  test_topology.cpp)
target_link_libraries(meshkit_tests PRIVATE meshkit meshkit_warnings GTest::gtest_main)

include(GoogleTest)
gtest_discover_tests(meshkit_tests DISCOVERY_MODE PRE_TEST)

# End-to-end smoke tests of the command-line tool.
if(TARGET meshkit_cli)
  set(cli_dir ${CMAKE_CURRENT_BINARY_DIR}/cli)
  file(MAKE_DIRECTORY ${cli_dir})
  add_test(NAME cli.generate COMMAND meshkit_cli generate icosphere --level 3 ${cli_dir}/ico.obj)
  add_test(NAME cli.info COMMAND meshkit_cli info ${cli_dir}/ico.obj)
  add_test(NAME cli.convert COMMAND meshkit_cli convert ${cli_dir}/ico.obj ${cli_dir}/ico.stl)
  add_test(NAME cli.weld COMMAND meshkit_cli weld ${cli_dir}/ico.stl ${cli_dir}/welded.obj)
  add_test(NAME cli.smooth COMMAND meshkit_cli smooth ${cli_dir}/ico.obj ${cli_dir}/smooth.obj
                                   --method taubin --iters 5)
  add_test(NAME cli.simplify COMMAND meshkit_cli simplify ${cli_dir}/ico.obj ${cli_dir}/small.obj
                                     --ratio 0.25)
  add_test(NAME cli.bad_usage COMMAND meshkit_cli simplify ${cli_dir}/ico.obj)
  set_tests_properties(cli.bad_usage PROPERTIES WILL_FAIL TRUE)
  set_tests_properties(cli.info cli.convert cli.smooth cli.simplify PROPERTIES DEPENDS
                                                                         cli.generate)
  set_tests_properties(cli.weld PROPERTIES DEPENDS cli.convert)
  set_tests_properties(cli.info PROPERTIES PASS_REGULAR_EXPRESSION "watertight        yes")
endif()
