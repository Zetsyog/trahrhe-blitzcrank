# C23 support needs CMake 3.21
cmake_minimum_required(VERSION 3.21)

# The version comes from the VERSION file: X.Y.Z, plus a suffix such as -dev
# between releases. flake.nix and scripts/release.sh read the same file.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" _trahrhe_version_line
     LIMIT_COUNT 1)
if(NOT _trahrhe_version_line MATCHES
   "^([0-9]+\\.[0-9]+\\.[0-9]+)(-[0-9A-Za-z.-]+)?$")
  message(
    FATAL_ERROR
      "VERSION: expected X.Y.Z or X.Y.Z-suffix, got '${_trahrhe_version_line}'")
endif()
set(_trahrhe_version_number "${CMAKE_MATCH_1}")
# appended to the version string (empty for a release)
set(TRAHRHE_VERSION_SUFFIX "${CMAKE_MATCH_2}")
# re-run configure when VERSION changes
set_property(
  DIRECTORY
  APPEND
  PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION")

# barvinok is C++ but only linked (static archive + libstdc++): C is enough
project(
  trahrhe
  VERSION ${_trahrhe_version_number}
  DESCRIPTION "Inverted ranking Ehrhart polynomial calculator"
  LANGUAGES C)

set(TRAHRHE_VERSION_MAJOR ${PROJECT_VERSION_MAJOR})
set(TRAHRHE_VERSION_MINOR ${PROJECT_VERSION_MINOR})
set(TRAHRHE_VERSION_PATCH ${PROJECT_VERSION_PATCH})
set(TRAHRHE_VERSION "${PROJECT_VERSION}${TRAHRHE_VERSION_SUFFIX}")

include(GNUInstallDirs)

# ##############################################################################
# Options
# ##############################################################################
# Used as a subproject (add_subdirectory, FetchContent), only the library is
# built and nothing is installed by default.
option(BUILD_CLI "Build the command line interface" ${PROJECT_IS_TOP_LEVEL})
option(TRAHRHE_BUILD_TESTS "Build the trahrhe test suite (needs the CLI)"
       ${PROJECT_IS_TOP_LEVEL})
option(TRAHRHE_INSTALL "Install the library, headers, CLI and CMake package"
       ${PROJECT_IS_TOP_LEVEL})
option(TRAHRHE_SANITIZE "Build with -fsanitize=address,undefined" OFF)
option(TRAHRHE_ENABLE_CLANG_TIDY "Run clang-tidy while compiling" OFF)

# Counting of integer points (Ehrhart quasi-polynomials): barvinok's
# isl_set_card, the interpolation counter, which only needs isl, or PolyLib's
# Ehrhart polynomials.
set(TRAHRHE_COUNT_BACKEND
    barvinok
    CACHE STRING "Counter of integer points: barvinok, interp or polylib")
set_property(CACHE TRAHRHE_COUNT_BACKEND PROPERTY STRINGS barvinok interp
                                                  polylib)
option(TRAHRHE_WITH_BARVINOK
       "Link barvinok (needed by the barvinok counter and the count tests)" ON)
if(NOT TRAHRHE_COUNT_BACKEND MATCHES "^(barvinok|interp|polylib)$")
  message(FATAL_ERROR "TRAHRHE_COUNT_BACKEND must be barvinok, interp or "
                      "polylib, "
                      "not '${TRAHRHE_COUNT_BACKEND}'")
endif()
if(TRAHRHE_COUNT_BACKEND STREQUAL "barvinok" AND NOT TRAHRHE_WITH_BARVINOK)
  message(FATAL_ERROR "TRAHRHE_COUNT_BACKEND=barvinok needs "
                      "TRAHRHE_WITH_BARVINOK=ON")
endif()

# the build type of a parent project is left alone
if(PROJECT_IS_TOP_LEVEL
   AND NOT CMAKE_BUILD_TYPE
   AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE
      Release
      CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)

# Warnings of our own targets (see trahrhe_target_warnings)
set(TRAHRHE_WARNING_FLAGS -Wall -Wextra)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# AddressSanitizer + UndefinedBehaviorSanitizer for every target (and for the
# test programs compiled from generated headers)
if(TRAHRHE_SANITIZE)
  set(TRAHRHE_SANITIZE_FLAGS -fsanitize=address,undefined
                             -fno-omit-frame-pointer -fno-sanitize-recover=all)
  add_compile_options(${TRAHRHE_SANITIZE_FLAGS})
  add_link_options(${TRAHRHE_SANITIZE_FLAGS})
endif()

if(TRAHRHE_ENABLE_CLANG_TIDY)
  find_program(CLANG_TIDY_EXE NAMES clang-tidy REQUIRED)
  set(CMAKE_C_CLANG_TIDY ${CLANG_TIDY_EXE})
endif()

# ##############################################################################
# Dependencies
# ##############################################################################
# A parent project may provide barvinok::barvinok (or isl::isl) itself (e.g.
# built in-tree)
if(TRAHRHE_WITH_BARVINOK)
  if(NOT TARGET barvinok::barvinok)
    find_package(NTL REQUIRED)
    find_package(barvinok REQUIRED)
  endif()
elseif(NOT TARGET isl::isl)
  find_package(isl REQUIRED)
endif()
# with barvinok, this is the PolyLib it bundles
if(TRAHRHE_COUNT_BACKEND STREQUAL "polylib" AND NOT TARGET polylib::polylib)
  find_package(polylib REQUIRED)
endif()

# ##############################################################################
# Targets
# ##############################################################################
set(TRAHRHE_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/include)
# generated public headers (trahrhe/version.h)
set(TRAHRHE_GENERATED_INCLUDE_DIR ${CMAKE_CURRENT_BINARY_DIR}/include)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/include/trahrhe/version.h.in
               ${TRAHRHE_GENERATED_INCLUDE_DIR}/trahrhe/version.h @ONLY)

add_subdirectory(lib)

if(BUILD_CLI)
  add_subdirectory(cli)
endif()

# Tests drive the CLI, so they need it
if(TRAHRHE_BUILD_TESTS AND BUILD_CLI)
  enable_testing()
  add_subdirectory(test)
endif()

# ##############################################################################
# Installation: library, headers, CLI and the CMake package
#
#   find_package(trahrhe REQUIRED)
#   target_link_libraries(my_target PRIVATE trahrhe::trahrhe)
# ##############################################################################
if(TRAHRHE_INSTALL)
  set(TRAHRHE_CMAKE_INSTALL_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/trahrhe)

  install(
    TARGETS trahrhe
    EXPORT trahrheTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    INCLUDES
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

  install(
    DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/include/
              ${TRAHRHE_GENERATED_INCLUDE_DIR}/
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING
    PATTERN "*.h")

  # build tree export (find_package from a build directory)
  export(
    EXPORT trahrheTargets
    NAMESPACE trahrhe::
    FILE "${CMAKE_CURRENT_BINARY_DIR}/trahrhe-targets.cmake")

  include(CMakePackageConfigHelpers)
  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfigVersion.cmake"
    VERSION "${TRAHRHE_VERSION_MAJOR}.${TRAHRHE_VERSION_MINOR}.0"
    COMPATIBILITY SameMajorVersion)

  configure_package_config_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/trahrheConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfig.cmake"
    INSTALL_DESTINATION ${TRAHRHE_CMAKE_INSTALL_DIR})

  # the dependencies are found with our find modules: ship them
  install(
    FILES "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfig.cmake"
          "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfigVersion.cmake"
          "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Findbarvinok.cmake"
          "${CMAKE_CURRENT_SOURCE_DIR}/cmake/FindNTL.cmake"
          "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Findisl.cmake"
          "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Findpolylib.cmake"
    DESTINATION ${TRAHRHE_CMAKE_INSTALL_DIR})

  install(
    EXPORT trahrheTargets
    NAMESPACE trahrhe::
    FILE trahrhe-targets.cmake
    DESTINATION ${TRAHRHE_CMAKE_INSTALL_DIR})

  if(BUILD_CLI)
    # Install the CLI executable
    install(TARGETS trahrhe-cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  endif()
endif()
