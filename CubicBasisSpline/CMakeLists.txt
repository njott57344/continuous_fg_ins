cmake_minimum_required(VERSION 3.16)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

project(CubicBasisSpline VERSION 0.1.0 LANGUAGES CXX)

enable_testing()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(FetchContent)

find_package(Eigen3 3.4 REQUIRED)
find_package(GTSAM REQUIRED)
find_package(GTest REQUIRED)

option(BUILD_EXAMPLE "Build main executable" OFF)
option(BUILD_VIEWER "Include rerun viewer and make the bspline viewer" OFF)
option(BUILD_SPLINE_IO "Include MCAP Parsing for ROS2 Bags" OFF)

add_library(${PROJECT_NAME}
  src/cubic_spline_factors.cpp
  src/nav_utils.cpp
  src/spline_viewer.cpp
)

add_library(${PROJECT_NAME}::${PROJECT_NAME} ALIAS ${PROJECT_NAME})

target_include_directories(${PROJECT_NAME}
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(${PROJECT_NAME}
  PUBLIC
    Eigen3::Eigen
    gtsam
)

if(BUILD_VIEWER OR BUILD_EXAMPLE)
  message(STATUS "Building Re-RUN SDK and Spline Viewer")
  FetchContent_Declare(
    rerun_sdk
    URL https://github.com/rerun-io/rerun/releases/latest/download/rerun_cpp_sdk.zip
  )
  FetchContent_MakeAvailable(rerun_sdk)

  target_link_libraries(${PROJECT_NAME}
    PUBLIC
      rerun_sdk
  )
endif()

if(BUILD_EXAMPLE)
  message(STATUS "Building Example Executable")

  add_executable(solveSpline apps/bspline_solver.cpp)
  target_link_libraries(solveSpline PRIVATE ${PROJECT_NAME}::${PROJECT_NAME})
endif()

if(BUILD_SPLINE_IO)
  FetchContent_Declare(
    mcap
    GIT_REPOSITORY https://github.com/foxglove/mcap.git
    GIT_TAG main
    GIT_SHALLOW TRUE
  )
  FetchContent_Populate(mcap)

  target_sources(${PROJECT_NAME} PRIVATE src/spline_io.cpp)
  target_include_directories(${PROJECT_NAME}
    PRIVATE
      ${mcap_SOURCE_DIR}/cpp/mcap/include
  )
  target_compile_definitions(${PROJECT_NAME}
    PUBLIC
      CUBIC_BASIS_SPLINE_HAS_MCAP_IO
  )
endif()

if(BUILD_TESTS)


  add_executable(unit_tests 
      apps/unit_tests.cpp
  )

  target_link_libraries(unit_tests
    PRIVATE
      GTest::gtest
      GTest::gtest_main
      ${PROJECT_NAME}::${PROJECT_NAME}
  )

  add_test(NAME unit_tests COMMAND unit_tests)

endif()

install(TARGETS ${PROJECT_NAME}
  EXPORT ${PROJECT_NAME}Targets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(DIRECTORY include/${PROJECT_NAME}/
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${PROJECT_NAME}
)

install(EXPORT ${PROJECT_NAME}Targets
  FILE ${PROJECT_NAME}Targets.cmake
  NAMESPACE ${PROJECT_NAME}::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}
)

write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake"
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/${PROJECT_NAME}Config.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake"
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}
)

install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake"
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}
)