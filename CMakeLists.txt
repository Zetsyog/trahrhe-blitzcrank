# Minimum CMake version required
cmake_minimum_required(VERSION 3.10)

# Project name and language
project(trahrhe)

include(GNUInstallDirs)

# Default behaviour is to build the CLI, but allow the user to disable it
option(BUILD_CLI "Build the command line interface" ON)

# Trahrhe version
set(TRAHRHE_VERSION_MAJOR 6)
set(TRAHRHE_VERSION_MINOR 0)
set(TRAHRHE_VERSION_PATCH 0-dev)
set(TRAHRHE_VERSION
  ${TRAHRHE_VERSION_MAJOR}.${TRAHRHE_VERSION_MINOR}.${TRAHRHE_VERSION_PATCH})

# Set the C standard
set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wall -Wextra")

# Print the chosen C compiler
message(STATUS "C Compiler: ${CMAKE_C_COMPILER}")
# Print the chosen C++ compiler
message(STATUS "CXX Compiler: ${CMAKE_CXX_COMPILER}")
# Print linker path
message(STATUS "C Linker: ${CMAKE_LINKER}")

# Set the CFLAGS

# Set the C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# Set the CXXFLAGS
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra")

# Set the CMAKE_BUILD_TYPE
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# AddressSanitizer + UndefinedBehaviorSanitizer for every target (and for the
# test programs compiled from generated headers)
option(TRAHRHE_SANITIZE "Build with -fsanitize=address,undefined" OFF)
if(TRAHRHE_SANITIZE)
  set(TRAHRHE_SANITIZE_FLAGS -fsanitize=address,undefined
                             -fno-omit-frame-pointer -fno-sanitize-recover=all)
  add_compile_options(${TRAHRHE_SANITIZE_FLAGS})
  add_link_options(${TRAHRHE_SANITIZE_FLAGS})
endif()

if(CMAKE_EXPORT_COMPILE_COMMANDS)
  set(CMAKE_CXX_STANDARD_INCLUDE_DIRECTORIES
    ${CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES})
endif()

# Add clang-tidy target
find_program(CLANG_TIDY_EXE NAMES clang-tidy)

if(CLANG_TIDY_EXE)
  set(CMAKE_C_CLANG_TIDY ${CLANG_TIDY_EXE})
else()
  message(STATUS "clang-tidy not found. Skipping clang-tidy checks.")
endif()

# Bison & Flex dependencies
find_package(BISON REQUIRED)
find_package(FLEX REQUIRED)

find_package(NTL REQUIRED)
find_package(PkgConfig REQUIRED)
pkg_check_modules(GMP REQUIRED gmp)

find_package(barvinok REQUIRED)

set(TRAHRHE_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/include)

# Add the library
add_subdirectory(lib)

# Add the CLI program
add_subdirectory(cli)

# Tests drive the CLI, so they need it
option(TRAHRHE_BUILD_TESTS "Build the trahrhe test suite" ON)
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
