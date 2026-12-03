cmake_minimum_required(VERSION 3.20)

project(
  meshkit
  VERSION 1.0.0
  DESCRIPTION "Triangle mesh processing library and CLI"
  LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(MESHKIT_TOP_LEVEL ON)
else()
  set(MESHKIT_TOP_LEVEL OFF)
endif()

option(MESHKIT_BUILD_TESTS "Build the GoogleTest unit tests" ${MESHKIT_TOP_LEVEL})
option(MESHKIT_BUILD_CLI "Build the meshkit command-line tool" ON)
option(MESHKIT_BUILD_BENCH "Build the benchmark executable" ${MESHKIT_TOP_LEVEL})
option(MESHKIT_BUILD_PYTHON "Build the pybind11 Python module" OFF)
option(MESHKIT_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# MinGW executables otherwise need libstdc++/libgcc DLLs on PATH at runtime.
if(MINGW)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
endif()

# Warning flags shared by every first-party target.
add_library(meshkit_warnings INTERFACE)
if(MSVC)
  target_compile_options(meshkit_warnings INTERFACE /W4 /permissive-
                                                    $<$<BOOL:${MESHKIT_WARNINGS_AS_ERRORS}>:/WX>)
else()
  target_compile_options(
    meshkit_warnings INTERFACE -Wall -Wextra -Wpedantic -Wshadow
                               $<$<BOOL:${MESHKIT_WARNINGS_AS_ERRORS}>:-Werror>)
endif()

add_library(
  meshkit STATIC
  src/generators.cpp
  src/geometry.cpp
  src/half_edge.cpp
  src/mesh.cpp
  src/simplify.cpp
  src/smoothing.cpp
  src/topology.cpp
  src/weld.cpp
  src/io.cpp
  src/io_obj.cpp
  src/io_stl.cpp)
add_library(meshkit::meshkit ALIAS meshkit)
target_include_directories(meshkit PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>)
target_compile_features(meshkit PUBLIC cxx_std_17)
target_link_libraries(meshkit PRIVATE meshkit_warnings)
if(MSVC)
  # M_PI and friends; silence fopen deprecation noise.
  target_compile_definitions(meshkit PUBLIC _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
endif()

if(MESHKIT_BUILD_CLI)
  add_executable(meshkit_cli cli/main.cpp)
  set_target_properties(meshkit_cli PROPERTIES OUTPUT_NAME meshkit)
  target_link_libraries(meshkit_cli PRIVATE meshkit meshkit_warnings)
endif()

if(MESHKIT_BUILD_BENCH)
  add_executable(meshkit_bench bench/bench.cpp)
  target_link_libraries(meshkit_bench PRIVATE meshkit meshkit_warnings)
endif()

if(MESHKIT_BUILD_PYTHON)
  find_package(Python 3.11 REQUIRED COMPONENTS Interpreter Development.Module)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(meshkit_python MODULE python/meshkit_py.cpp)
  set_target_properties(meshkit_python PROPERTIES OUTPUT_NAME meshkit)
  target_link_libraries(meshkit_python PRIVATE meshkit)
  if(MINGW)
    # Python does not search PATH for DLL dependencies, so bundle the runtime.
    target_link_options(meshkit_python PRIVATE -static)
  endif()
  install(TARGETS meshkit_python LIBRARY DESTINATION .)
endif()

if(MESHKIT_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
