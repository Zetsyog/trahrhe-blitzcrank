# Findpolylib.cmake - locate PolyLib, GMP version (polylibgmp)
#
# Uses pkg-config by default. Set POLYLIB_INSTALL_PATH to use a given
# installation instead. barvinok installs the PolyLib it bundles, which is
# then the one found.
#
# Defines polylib_FOUND, POLYLIB_LIBRARIES, POLYLIB_INCLUDE_DIRS and the
# imported target polylib::polylib (which also links GMP).

set(POLYLIB_INSTALL_PATH
    ""
    CACHE PATH "Path to the PolyLib installation")

find_package(PkgConfig REQUIRED)
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)

set(_polylib_libraries)
set(_polylib_include_dirs)

if(POLYLIB_INSTALL_PATH)
  find_library(
    POLYLIB_LIBRARY
    NAMES polylibgmp
    PATHS ${POLYLIB_INSTALL_PATH}/lib ${POLYLIB_INSTALL_PATH}/lib64
    NO_DEFAULT_PATH)
  find_path(
    POLYLIB_INCLUDE_DIR
    NAMES polylib/polylibgmp.h
    PATHS ${POLYLIB_INSTALL_PATH}/include
    NO_DEFAULT_PATH)
  if(POLYLIB_LIBRARY AND POLYLIB_INCLUDE_DIR)
    list(APPEND _polylib_libraries ${POLYLIB_LIBRARY})
    list(APPEND _polylib_include_dirs ${POLYLIB_INCLUDE_DIR})
  endif()
  mark_as_advanced(POLYLIB_LIBRARY POLYLIB_INCLUDE_DIR)
else()
  pkg_check_modules(_PC_POLYLIB QUIET IMPORTED_TARGET polylibgmp)
  if(_PC_POLYLIB_FOUND)
    list(APPEND _polylib_libraries PkgConfig::_PC_POLYLIB)
    set(POLYLIB_INCLUDE_DIR ${_PC_POLYLIB_INCLUDE_DIRS})
    set(POLYLIB_LIBRARY ${_PC_POLYLIB_LINK_LIBRARIES})
    list(APPEND _polylib_include_dirs ${_PC_POLYLIB_INCLUDE_DIRS})
  endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(polylib REQUIRED_VARS POLYLIB_LIBRARY)

if(polylib_FOUND)
  list(APPEND _polylib_libraries PkgConfig::GMP)
  set(POLYLIB_LIBRARIES ${_polylib_libraries})
  set(POLYLIB_INCLUDE_DIRS ${_polylib_include_dirs})
  if(NOT TARGET polylib::polylib)
    add_library(polylib::polylib INTERFACE IMPORTED)
    set_target_properties(
      polylib::polylib
      PROPERTIES INTERFACE_LINK_LIBRARIES "${_polylib_libraries}"
                 INTERFACE_INCLUDE_DIRECTORIES "${_polylib_include_dirs}")
  endif()
endif()
