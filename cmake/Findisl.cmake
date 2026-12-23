# Findisl.cmake - locate isl alone (builds without barvinok)
#
# Uses pkg-config by default. Set ISL_INSTALL_PATH to use a given installation
# instead.
#
# Defines isl_FOUND, ISL_LIBRARIES, ISL_INCLUDE_DIRS and the imported target
# isl::isl (which also links GMP).

set(ISL_INSTALL_PATH
    ""
    CACHE PATH "Path to the isl installation")

find_package(PkgConfig REQUIRED)
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)

set(_isl_libraries)
set(_isl_include_dirs)

if(ISL_INSTALL_PATH)
  find_library(
    ISL_LIBRARY
    NAMES isl
    PATHS ${ISL_INSTALL_PATH}/lib ${ISL_INSTALL_PATH}/lib64
    NO_DEFAULT_PATH)
  find_path(
    ISL_INCLUDE_DIR
    NAMES isl/vertices.h
    PATHS ${ISL_INSTALL_PATH}/include
    NO_DEFAULT_PATH)
  if(ISL_LIBRARY AND ISL_INCLUDE_DIR)
    list(APPEND _isl_libraries ${ISL_LIBRARY})
    list(APPEND _isl_include_dirs ${ISL_INCLUDE_DIR})
  endif()
  mark_as_advanced(ISL_LIBRARY ISL_INCLUDE_DIR)
else()
  pkg_check_modules(_PC_ISL QUIET IMPORTED_TARGET isl)
  if(_PC_ISL_FOUND)
    list(APPEND _isl_libraries PkgConfig::_PC_ISL)
    set(ISL_INCLUDE_DIR ${_PC_ISL_INCLUDE_DIRS})
    set(ISL_LIBRARY ${_PC_ISL_LINK_LIBRARIES})
    list(APPEND _isl_include_dirs ${_PC_ISL_INCLUDE_DIRS})
  endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(isl REQUIRED_VARS ISL_LIBRARY)

if(isl_FOUND)
  list(APPEND _isl_libraries PkgConfig::GMP m)
  set(ISL_LIBRARIES ${_isl_libraries})
  set(ISL_INCLUDE_DIRS ${_isl_include_dirs})
  if(NOT TARGET isl::isl)
    add_library(isl::isl INTERFACE IMPORTED)
    set_target_properties(
      isl::isl PROPERTIES INTERFACE_LINK_LIBRARIES "${_isl_libraries}"
                          INTERFACE_INCLUDE_DIRECTORIES "${_isl_include_dirs}")
  endif()
endif()
