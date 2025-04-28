# FindBarvinok.cmake - A script to locate the Barvinok library and its headers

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
find_package(PkgConfig REQUIRED)
pkg_check_modules(GMP REQUIRED gmp)

# If BARVINOK_PATH is provided, use it to locate the library and headers
if(BARVINOK_PATH)
  message(STATUS "A Barvinok path was provided: ${BARVINOK_PATH}")
  find_library(
    BARVINOK_LIBRARY
    NAMES barvinok
    PATHS ${BARVINOK_PATH}/lib ${BARVINOK_PATH}/lib64)

  find_path(
    BARVINOK_INCLUDE_DIR
    NAMES barvinok/barvinok.h
    PATHS ${BARVINOK_PATH}/include)

  if(BARVINOK_LIBRARY AND BARVINOK_INCLUDE_DIR)
    set(BARVINOK_LIBRARIES ${BARVINOK_LIBRARY} ${NTL_LIBRARIES}
                           ${GMP_LIBRARIES})
    set(BARVINOK_INCLUDE_DIRS ${BARVINOK_INCLUDE_DIR} ${NTL_INCLUDE_DIRS}
                              ${GMP_INCLUDE_DIRS})
  else()
    message(
      FATAL_ERROR
        "Could not find barvinok. Please provide a valid BARVINOK_PATH.")
  endif()

  # Check if the barvinok contains polylib
  find_library(
    POLYLIB_LIBRARY
    NAMES polylib polylibgmp
    PATHS ${BARVINOK_PATH}/lib ${BARVINOK_PATH}/lib64)

  if(POLYLIB_LIBRARY)
    message(STATUS "Found polylib library: ${POLYLIB_LIBRARY}")
    set(BARVINOK_LIBRARIES ${BARVINOK_LIBRARIES} ${POLYLIB_LIBRARY})
  else()
    message(WARNING "polylib library not found in Barvinok path.")
  endif()

  # Check if the barvinok contains isl
  find_library(
    ISL_LIBRARY
    NAMES isl
    PATHS ${BARVINOK_PATH}/lib ${BARVINOK_PATH}/lib64)

  if(ISL_LIBRARY)
    message(STATUS "Found ISL library: ${ISL_LIBRARY}")
    set(BARVINOK_LIBRARIES ${BARVINOK_LIBRARIES} ${ISL_LIBRARY})
  else()
    message(WARNING "ISL library not found in Barvinok path.")
  endif()

else()
  # Use pkg-config to locate Barvinok
  find_package(PkgConfig REQUIRED)
  pkg_check_modules(BARVINOK REQUIRED barvinok)
endif()

if(ISL_INSTALL_PATH)
  message(STATUS "An ISL installation path was provided: ${ISL_INSTALL_PATH}")
  find_library(
    ISL_LIBRARY
    NAMES isl
    PATHS ${ISL_INSTALL_PATH}/lib ${ISL_INSTALL_PATH}/lib64)

  find_path(
    ISL_INCLUDE_DIR
    NAMES isl/map.h
    PATHS ${ISL_INSTALL_PATH}/include)

  if(ISL_LIBRARY AND ISL_INCLUDE_DIR)
    set(ISL_FOUND TRUE)
    set(BARVINOK_LIBRARIES ${BARVINOK_LIBRARIES} ${ISL_LIBRARY})
    set(BARVINOK_INCLUDE_DIRS ${BARVINOK_INCLUDE_DIRS} ${ISL_INCLUDE_DIR})

    message(STATUS "Found ISL library: ${ISL_LIBRARY}")
    message(STATUS "Found ISL include directory: ${ISL_INCLUDE_DIR}")
  else()
    set(ISL_FOUND FALSE)
    message(
      WARNING "ISL library not found. Please provide a valid ISL_INSTALL_PATH.")
  endif()
endif()

# Check if both the library and include directory were found
if(BARVINOK_LIBRARIES AND BARVINOK_INCLUDE_DIRS)
  set(BARVINOK_FOUND TRUE)
  message(STATUS "Found Barvinok library: ${BARVINOK_LIBRARIES}")
  message(STATUS "Found Barvinok include directory: ${BARVINOK_INCLUDE_DIRS}")
else()
  set(BARVINOK_FOUND FALSE)
  message(
    WARNING
      "Barvinok library not found. Please install it or provide a custom path using BARVINOK_PATH."
  )
endif()

# Mark the variables as advanced to hide them in GUIs
mark_as_advanced(BARVINOK_LIBRARY BARVINOK_INCLUDE_DIR)
