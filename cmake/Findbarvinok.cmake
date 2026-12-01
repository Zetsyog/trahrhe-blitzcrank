# Findbarvinok.cmake - locate barvinok (and the isl/polylib it ships)
#
# Uses pkg-config by default. Set BARVINOK_PATH (and optionally
# ISL_INSTALL_PATH) to use a given installation instead.
#
# Defines barvinok_FOUND, BARVINOK_LIBRARIES, BARVINOK_INCLUDE_DIRS and the
# imported target barvinok::barvinok (which also links NTL and GMP).

set(BARVINOK_PATH
    ""
    CACHE PATH "Path to the Barvinok installation")

set(ISL_INSTALL_PATH
    ""
    CACHE PATH "Path to the isl installation")

if(NOT TARGET NTL::NTL)
  find_package(NTL REQUIRED)
endif()

find_package(PkgConfig REQUIRED)
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)

set(_barvinok_libraries)
set(_barvinok_include_dirs)
set(_barvinok_options)

if(BARVINOK_PATH)
  message(STATUS "A Barvinok path was provided: ${BARVINOK_PATH}")
  find_library(
    BARVINOK_LIBRARY
    NAMES barvinok
    PATHS ${BARVINOK_PATH}/lib ${BARVINOK_PATH}/lib64
    NO_DEFAULT_PATH)
  find_path(
    BARVINOK_INCLUDE_DIR
    NAMES barvinok/barvinok.h
    PATHS ${BARVINOK_PATH}/include
    NO_DEFAULT_PATH)
  find_library(
    POLYLIB_LIBRARY
    NAMES polylibgmp polylib
    PATHS ${BARVINOK_PATH}/lib ${BARVINOK_PATH}/lib64
    NO_DEFAULT_PATH)
  find_library(
    ISL_LIBRARY
    NAMES isl
    PATHS ${BARVINOK_PATH}/lib ${BARVINOK_PATH}/lib64
    NO_DEFAULT_PATH)

  if(BARVINOK_LIBRARY AND BARVINOK_INCLUDE_DIR)
    list(APPEND _barvinok_libraries ${BARVINOK_LIBRARY})
    list(APPEND _barvinok_include_dirs ${BARVINOK_INCLUDE_DIR})
    foreach(lib IN ITEMS ${POLYLIB_LIBRARY} ${ISL_LIBRARY})
      list(APPEND _barvinok_libraries ${lib})
    endforeach()
    if(NOT POLYLIB_LIBRARY)
      message(WARNING "polylib library not found in Barvinok path.")
    endif()
    if(NOT ISL_LIBRARY)
      message(WARNING "isl library not found in Barvinok path.")
    endif()
  endif()
  mark_as_advanced(BARVINOK_LIBRARY BARVINOK_INCLUDE_DIR POLYLIB_LIBRARY
                   ISL_LIBRARY)
else()
  pkg_check_modules(_PC_BARVINOK QUIET IMPORTED_TARGET barvinok)
  if(_PC_BARVINOK_FOUND)
    list(APPEND _barvinok_libraries PkgConfig::_PC_BARVINOK)
    set(BARVINOK_INCLUDE_DIR ${_PC_BARVINOK_INCLUDE_DIRS})
    set(BARVINOK_LIBRARY ${_PC_BARVINOK_LINK_LIBRARIES})
    list(APPEND _barvinok_include_dirs ${_PC_BARVINOK_INCLUDE_DIRS})
  endif()
endif()

if(ISL_INSTALL_PATH)
  message(STATUS "An ISL installation path was provided: ${ISL_INSTALL_PATH}")
  find_library(
    ISL_EXTERNAL_LIBRARY
    NAMES isl
    PATHS ${ISL_INSTALL_PATH}/lib ${ISL_INSTALL_PATH}/lib64
    NO_DEFAULT_PATH)
  find_path(
    ISL_EXTERNAL_INCLUDE_DIR
    NAMES isl/map.h
    PATHS ${ISL_INSTALL_PATH}/include
    NO_DEFAULT_PATH)
  if(ISL_EXTERNAL_LIBRARY AND ISL_EXTERNAL_INCLUDE_DIR)
    list(APPEND _barvinok_libraries ${ISL_EXTERNAL_LIBRARY})
    list(APPEND _barvinok_include_dirs ${ISL_EXTERNAL_INCLUDE_DIR})
  else()
    message(
      WARNING "isl not found. Please provide a valid ISL_INSTALL_PATH.")
  endif()
  mark_as_advanced(ISL_EXTERNAL_LIBRARY ISL_EXTERNAL_INCLUDE_DIR)
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(barvinok REQUIRED_VARS BARVINOK_LIBRARY
                                                         BARVINOK_INCLUDE_DIR)

if(barvinok_FOUND)
  # barvinok is written in C++ and uses NTL and GMP
  list(APPEND _barvinok_libraries NTL::NTL PkgConfig::GMP stdc++ m)
  set(BARVINOK_LIBRARIES ${_barvinok_libraries})
  set(BARVINOK_INCLUDE_DIRS ${_barvinok_include_dirs})
  if(NOT TARGET barvinok::barvinok)
    add_library(barvinok::barvinok INTERFACE IMPORTED)
    set_target_properties(
      barvinok::barvinok
      PROPERTIES INTERFACE_LINK_LIBRARIES "${_barvinok_libraries}"
                 INTERFACE_INCLUDE_DIRECTORIES "${_barvinok_include_dirs}")
  endif()
endif()
