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
