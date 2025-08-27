# FindBarvinok.cmake - A script to locate the Barvinok library and its headers

find_package(PkgConfig REQUIRED)

pkg_check_modules(GMP REQUIRED gmp)
find_package(NTL REQUIRED)

# Allow the user to specify a custom root directory for Barvinok
set(BARVINOK_PATH
    ""
    CACHE PATH "Path to the Barvinok installation")

set(ISL_INSTALL_PATH
    ""
    CACHE PATH "Path to the isl installation")

if(NOT NTL_FOUND)
  message(
    FATAL_ERROR
      "NTL library not found. Please install it or provide a custom path.")
endif()

# Check if gmp is there
pkg_check_modules(GMP REQUIRED gmp)

# If BARVINOK_PATH is provided, use it to locate the library and headers
if(BARVINOK_PATH)
  message(STATUS "A Barvinok path was provided: ${BARVINOK_PATH}")
  set(CMAKE_PREFIX_PATH ${BARVINOK_PATH})
endif()

# Use pkg-config to locate Barvinok
pkg_search_module(BARVINOK REQUIRED IMPORTED_TARGET GLOBAL barvinok)

if(ISL_INSTALL_PATH)
  message(STATUS "A isl path was provided: ${ISL_INSTALL_PATH}")
  set(CMAKE_PREFIX_PATH ${ISL_INSTALL_PATH} ${CMAKE_PREFIX_PATH})
  pkg_search_module(ISL REQUIRED IMPORTED_TARGET GLOBAL isl)
  message(STATUS "isl found via pkg-config" " (version: ${ISL_VERSION})")
  message(STATUS "isl include dirs: ${ISL_INCLUDE_DIRS}")
  message(STATUS "isl libraries: ${ISL_LIBRARIES}")

  set(BARVINOK_INCLUDE_DIRS ${BARVINOK_INCLUDE_DIRS} ${ISL_INCLUDE_DIRS})

  set(BARVINOK_LIBRARIES ${BARVINOK_LIBRARIES} ${ISL_LIBRARIES})
endif()

message(STATUS "Barvinok found via pkg-config"
               " (version: ${BARVINOK_VERSION})")
message(STATUS "Barvinok include dirs: ${BARVINOK_INCLUDE_DIRS}")
message(STATUS "Barvinok libraries: ${BARVINOK_LIBRARIES}")

# Mark the variables as advanced to hide them in GUIs
mark_as_advanced(BARVINOK_LIBRARY BARVINOK_INCLUDE_DIR)
