# Minimum CMake version required
cmake_minimum_required(VERSION 3.10)

# Project name and language
project(trahrhe)

include(GNUInstallDirs)

# Trahrhe version
set(TRAHRHE_VERSION_MAJOR 6)
set(TRAHRHE_VERSION_MINOR 0)
set(TRAHRHE_VERSION_PATCH 0-dev)
set(TRAHRHE_VERSION
    ${TRAHRHE_VERSION_MAJOR}.${TRAHRHE_VERSION_MINOR}.${TRAHRHE_VERSION_PATCH})

# Set the C standard
set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)

# Print the chosen C compiler
message(STATUS "C Compiler: ${CMAKE_C_COMPILER}")
# Print the chosen C++ compiler
message(STATUS "CXX Compiler: ${CMAKE_CXX_COMPILER}")
# Print linker path
message(STATUS "C Linker: ${CMAKE_LINKER}")

include(CheckCCompilerFlag)
# check for gcc analyser flag
check_c_compiler_flag("-fanalyzer" HAVE_FANALYZER)
if(HAVE_FANALYZER)
  message(STATUS "C compiler supports -fanalyzer")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fanalyzer")
else()
  message(STATUS "C compiler does not support -fanalyzer")
endif()
# Set the CFLAGS
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wall -Wextra")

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

if(CMAKE_EXPORT_COMPILE_COMMANDS)
  set(CMAKE_CXX_STANDARD_INCLUDE_DIRECTORIES
      ${CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES})
endif()

# Add clang-tidy target
find_program(CLANG_TIDY_EXE NAMES clang-tidy)

if(CLANG_TIDY_EXE)
  set(CMAKE_C_CLANG_TIDY ${CLANG_TIDY_EXE})
else()
  message(WARNING "clang-tidy not found. Skipping clang-tidy checks.")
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

# Add the CLI program add_subdirectory(cli)
add_subdirectory(cli)

# Install the library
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

export(EXPORT trahrheTargets
       FILE "${CMAKE_CURRENT_BINARY_DIR}/trahrhe-targets.cmake")

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfigVersion.cmake"
  VERSION "${TRAHRHE_VERSION}"
  COMPATIBILITY AnyNewerVersion)

configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/trahrheConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfig.cmake"
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/)

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/trahrheConfigVersion.cmake"
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/)

install(
  EXPORT trahrheTargets
  FILE trahrhe-targets.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/trahrhe)

# Install the CLI executable
install(TARGETS trahrhe-cli RUNTIME DESTINATION bin)
