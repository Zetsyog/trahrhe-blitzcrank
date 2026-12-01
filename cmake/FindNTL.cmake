# FindNTL.cmake - locate the NTL library and its headers
#
# Defines NTL_FOUND, NTL_LIBRARIES, NTL_INCLUDE_DIRS and the imported target
# NTL::NTL (which also links GMP).

find_package(PkgConfig REQUIRED)

# GMP is a required dependency for NTL
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)

find_library(
  NTL_LIBRARY
  NAMES ntl
  PATHS /usr/lib /usr/local/lib /opt/lib
  PATH_SUFFIXES lib)

find_path(
  NTL_INCLUDE_DIR
  NAMES NTL/ZZ.h
  PATHS /usr/include /usr/local/include /opt/include
  PATH_SUFFIXES include)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(NTL REQUIRED_VARS NTL_LIBRARY
                                                    NTL_INCLUDE_DIR)

if(NTL_FOUND)
  set(NTL_LIBRARIES ${NTL_LIBRARY})
  set(NTL_INCLUDE_DIRS ${NTL_INCLUDE_DIR})
  if(NOT TARGET NTL::NTL)
    add_library(NTL::NTL UNKNOWN IMPORTED)
    set_target_properties(
      NTL::NTL
      PROPERTIES IMPORTED_LOCATION "${NTL_LIBRARY}"
                 INTERFACE_INCLUDE_DIRECTORIES "${NTL_INCLUDE_DIR}"
                 INTERFACE_LINK_LIBRARIES PkgConfig::GMP)
  endif()
endif()

mark_as_advanced(NTL_LIBRARY NTL_INCLUDE_DIR)
