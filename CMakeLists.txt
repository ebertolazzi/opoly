############################################################################
#                                                                          #
#  OPoly -- header-only library for orthogonal polynomials.               #
#  Modern CMake build, same conventions as Splines.                       #
#                                                                          #
############################################################################

cmake_minimum_required(VERSION 3.20)

# --------------------------------------------------------------------------
# Version from the most recent git tag ("v1.2.3" or "1.2.3"), else 0.0.0
# --------------------------------------------------------------------------
find_package(Git QUIET)
if(Git_FOUND)
  execute_process(
    COMMAND ${GIT_EXECUTABLE} describe --tags --abbrev=0
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_VERSION
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
  )
  if(GIT_VERSION MATCHES "^v")
    string(SUBSTRING ${GIT_VERSION} 1 -1 GIT_VERSION)
  endif()
endif()
if(NOT GIT_VERSION MATCHES "^[0-9]+(\\.[0-9]+)*$")
  set(GIT_VERSION "0.0.0")
endif()

project(
  OPoly
  VERSION ${GIT_VERSION}
  DESCRIPTION "Header-only C++ library for orthogonal polynomials and Gauss quadrature"
  HOMEPAGE_URL "https://github.com/ebertolazzi/opoly"
  LANGUAGES CXX
)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# Tests and install only when OPoly is the top-level project, not when it is
# pulled in by FetchContent / add_subdirectory.
option(OPOLY_INSTALL "Generate the install target" ${PROJECT_IS_TOP_LEVEL})
option(OPOLY_ENABLE_SANITIZERS "Build the tests with ASan + UBSan" OFF)

if(PROJECT_IS_TOP_LEVEL AND NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# --------------------------------------------------------------------------
# The library: an INTERFACE target, OPoly::OPoly
# --------------------------------------------------------------------------
add_library(OPoly INTERFACE)
add_library(OPoly::OPoly ALIAS OPoly)
target_include_directories(
  OPoly INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/toolbox/src>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_features(OPoly INTERFACE cxx_std_11)

# --------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------
if(PROJECT_IS_TOP_LEVEL)
  include(CTest)   # defines BUILD_TESTING (ON by default)
endif()

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  file(GLOB OPOLY_TEST_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cc")
  set(OPOLY_TESTS)
  foreach(src IN LISTS OPOLY_TEST_SOURCES)
    get_filename_component(name ${src} NAME_WE)
    add_executable(${name} ${src})
    target_link_libraries(${name} PRIVATE OPoly::OPoly)
    if(MSVC)
      target_compile_options(${name} PRIVATE /W4)
    else()
      target_compile_options(${name} PRIVATE -Wall -Wextra)
    endif()
    if(OPOLY_ENABLE_SANITIZERS AND NOT MSVC)
      target_compile_options(${name} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
      target_link_options(${name} PRIVATE -fsanitize=address,undefined)
    endif()
    set_target_properties(${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/bin)
    add_test(NAME ${name} COMMAND ${name} WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    list(APPEND OPOLY_TESTS ${name})
  endforeach()
  add_custom_target(OPoly_all_tests DEPENDS ${OPOLY_TESTS})
endif()

# --------------------------------------------------------------------------
# Install, package config (find_package(OPoly)) and CPack
# --------------------------------------------------------------------------
if(OPOLY_INSTALL)
  install(TARGETS OPoly EXPORT OPolyTargets)
  install(FILES toolbox/src/opoly.hh DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

  set(OPOLY_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/OPoly)
  install(EXPORT OPolyTargets NAMESPACE OPoly:: DESTINATION ${OPOLY_CMAKE_DIR})
  configure_package_config_file(
    cmake/OPolyConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/OPolyConfig.cmake
    INSTALL_DESTINATION ${OPOLY_CMAKE_DIR}
  )
  write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/OPolyConfigVersion.cmake
    COMPATIBILITY SameMajorVersion
    ARCH_INDEPENDENT
  )
  install(
    FILES ${CMAKE_CURRENT_BINARY_DIR}/OPolyConfig.cmake
          ${CMAKE_CURRENT_BINARY_DIR}/OPolyConfigVersion.cmake
    DESTINATION ${OPOLY_CMAKE_DIR}
  )

  set(CPACK_PACKAGE_NAME "${PROJECT_NAME}")
  set(CPACK_PACKAGE_VERSION "${PROJECT_VERSION}")
  set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "${PROJECT_DESCRIPTION}")
  set(CPACK_GENERATOR "TGZ;ZIP")
  set(CPACK_SOURCE_GENERATOR "TGZ;ZIP")
  set(CPACK_SOURCE_IGNORE_FILES "${CMAKE_CURRENT_BINARY_DIR}/;/\\\\.git/;/build.*/;/bin/")
  include(CPack)
endif()

message(STATUS "OPoly ${PROJECT_VERSION}: install=${OPOLY_INSTALL} tests=${BUILD_TESTING} sanitizers=${OPOLY_ENABLE_SANITIZERS}")
