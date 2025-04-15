include(ExternalProject)

find_package(PkgConfig REQUIRED)
pkg_check_modules(GMP REQUIRED gmp)

set(NTL_VERSION 11.5.1)
set(NTL_URL "https://libntl.org/ntl-${NTL_VERSION}.tar.gz")
set(NTL_INSTALL_DIR "${CMAKE_CURRENT_BINARY_DIR}/ntl")

# Locate the Barvinok library
ExternalProject_Add(
  ntl-src
  URL ${NTL_URL} DOWNLOAD_EXTRACT_TIMESTAMP true
  PREFIX ${NTL_INSTALL_DIR}
  BUILD_IN_SOURCE true
  CONFIGURE_COMMAND cd src/ && ./configure PREFIX=${NTL_INSTALL_DIR}
                    NTL_GMP_LIP=on CXX=${CMAKE_CXX_COMPILER}
  BUILD_COMMAND cd src/ && make -j
  INSTALL_COMMAND cd src/ && make install)

set(NTL_INCLUDE_DIR
    "${NTL_INSTALL_DIR}/include"
    CACHE INTERNAL "Path to NTL include directory")
set(NTL_LIBRARY
    "${NTL_INSTALL_DIR}/lib/libntl.a"
    CACHE INTERNAL "Path to NTL library")

message(STATUS "NTL_INCLUDE_DIR: ${NTL_INCLUDE_DIR}")
message(STATUS "NTL_LIBRARY: ${NTL_LIBRARY}")

set(BARVINOK_VERSION 0.41.8)
set(BARVINOK_URL
    "https://barvinok.sourceforge.io/barvinok-${BARVINOK_VERSION}.tar.gz")
set(BARVINOK_INSTALL_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/barvinok"
    CACHE INTERNAL "Path to Barvinok installation directory")

# Locate the Barvinok library
ExternalProject_Add(
  barvinok-src
  URL ${BARVINOK_URL} DOWNLOAD_EXTRACT_TIMESTAMP true
  PREFIX ${CMAKE_CURRENT_BINARY_DIR}/barvinok
  BUILD_IN_SOURCE true
  CONFIGURE_COMMAND
    ./configure --prefix=${BARVINOK_INSTALL_DIR}
    --with-ntl-prefix=${NTL_INSTALL_DIR} CC=${CMAKE_C_COMPILER}
    CXX=${CMAKE_CXX_COMPILER} LD=${CMAKE_LINKER}
  BUILD_COMMAND make
  INSTALL_COMMAND make install)

add_dependencies(barvinok-src ntl-src)

# find_library( BARVINOK_LIBRARY NAMES barvinok PATHS
# ${BARVINOK_INSTALL_DIR}/lib)
set(BARVINOK_LIBRARY ${BARVINOK_INSTALL_DIR}/lib/libbarvinok.a)
set(BARVINOK_INCLUDE_DIR ${BARVINOK_INSTALL_DIR}/include)

set(ISL_LIBRARY ${BARVINOK_INSTALL_DIR}/lib/libisl.a)
set(POLYLIB_LIBRARY ${BARVINOK_INSTALL_DIR}/lib/libpolylibgmp.a)

# find_library( ISL_LIBRARY NAMES isl PATHS ${BARVINOK_INSTALL_DIR}/lib)
# find_library( POLYLIB_LIBRARY NAMES polylib polylibgmp PATHS
# ${BARVINOK_INSTALL_DIR}/lib)

set(BARVINOK_LIBRARIES ${BARVINOK_LIBRARY} ${ISL_LIBRARY} ${POLYLIB_LIBRARY}
                       ${GMP_LIBRARIES} ${NTL_LIBRARY})
message(STATUS "Found Barvinok: ${BARVINOK_LIBRARY}")
message(STATUS "Found Isl: ${ISL_LIBRARY}")
message(STATUS "Found Polylib: ${POLYLIB_LIBRARY}")
message(STATUS "Found GMP: ${GMP_LIBRARIES}")
message(STATUS "Found NTL: ${NTL_LIBRARY}")
