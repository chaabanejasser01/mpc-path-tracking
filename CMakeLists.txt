cmake_minimum_required(VERSION 3.16)
project(mpc_path_tracking LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MPC_BUILD_TESTS "Build the unit and closed-loop tests" ON)
option(MPC_BUILD_SIM "Build the simulator and the mpcsim tool" ON)
option(MPC_WERROR "Treat compiler warnings as errors" OFF)
option(MPC_SANITIZE "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)

add_library(mpc_warnings INTERFACE)
target_compile_options(mpc_warnings INTERFACE
  -Wall -Wextra -Wpedantic -Wshadow -Wnon-virtual-dtor -Wold-style-cast
  -Woverloaded-virtual -Wnull-dereference -Wformat=2 -Wimplicit-fallthrough
  $<$<BOOL:${MPC_WERROR}>:-Werror>)
if(MPC_SANITIZE)
  target_compile_options(mpc_warnings INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer
                                                -fno-sanitize-recover=all)
  target_link_options(mpc_warnings INTERFACE -fsanitize=address,undefined)
endif()

# Controllers: model, path, QP solver, NMPC and the pure-pursuit baseline.
add_library(mpc_core
  src/model.cpp
  src/path.cpp
  src/qp_solver.cpp
  src/nmpc.cpp
  src/pure_pursuit.cpp)
target_include_directories(mpc_core PUBLIC include)
target_link_libraries(mpc_core PUBLIC Eigen3::Eigen PRIVATE mpc_warnings)

if(MPC_BUILD_SIM)
  add_library(mpc_sim
    sim/src/plant.cpp
    sim/src/scenarios.cpp
    sim/src/runner.cpp)
  target_include_directories(mpc_sim PUBLIC sim/include)
  target_link_libraries(mpc_sim PUBLIC mpc_core PRIVATE mpc_warnings)

  add_executable(mpcsim sim/app/mpcsim.cpp)
  target_link_libraries(mpcsim PRIVATE mpc_sim mpc_warnings)
endif()

if(MPC_BUILD_TESTS)
  enable_testing()
  find_package(GTest REQUIRED)
  set(MPC_TESTS test_model test_path test_qp test_nmpc)
  if(MPC_BUILD_SIM)
    list(APPEND MPC_TESTS test_closed_loop)
  endif()
  foreach(t IN LISTS MPC_TESTS)
    add_executable(${t} tests/${t}.cpp)
    target_link_libraries(${t} PRIVATE mpc_core GTest::gtest_main mpc_warnings)
    if(MPC_BUILD_SIM)
      target_link_libraries(${t} PRIVATE mpc_sim)
    endif()
    add_test(NAME ${t} COMMAND ${t})
  endforeach()
  # The dense reference solver in test_qp uses dynamic-size Eigen matrices, in
  # which GCC 13 at -O3 reports a null dereference that cannot happen.
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(tests/test_qp.cpp PROPERTIES COMPILE_OPTIONS -Wno-null-dereference)
  endif()

  # Checks that the solver and controller do not allocate in the control loop.
  # Built without sanitizers: it replaces the global operator new.
  if(NOT MPC_SANITIZE)
    add_executable(test_no_alloc tests/test_no_alloc.cpp)
    target_link_libraries(test_no_alloc PRIVATE mpc_core GTest::gtest mpc_warnings)
    add_test(NAME test_no_alloc COMMAND test_no_alloc)
  endif()
endif()
