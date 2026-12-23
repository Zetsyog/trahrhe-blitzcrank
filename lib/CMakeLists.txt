# ##############################################################################
# Trahrhe library CMake configuration
# ##############################################################################

# The root finder of the generated closed forms is real C code
# (solver/real_roots.h, unit tested), copied as text into the generated
# headers
set(TRAHRHE_REAL_ROOTS_H ${CMAKE_CURRENT_SOURCE_DIR}/trahrhe/solver/real_roots.h)
set(TRAHRHE_REAL_ROOTS_TEXT_C
    ${CMAKE_CURRENT_BINARY_DIR}/trahrhe/solver/real_roots_text.c)
add_custom_command(
  OUTPUT ${TRAHRHE_REAL_ROOTS_TEXT_C}
  COMMAND
    ${CMAKE_COMMAND} -DINPUT=${TRAHRHE_REAL_ROOTS_H}
    -DOUTPUT=${TRAHRHE_REAL_ROOTS_TEXT_C} -DNAME=trahrhe_real_roots_text -P
    ${PROJECT_SOURCE_DIR}/cmake/embed_text.cmake
  DEPENDS ${TRAHRHE_REAL_ROOTS_H} ${PROJECT_SOURCE_DIR}/cmake/embed_text.cmake
  COMMENT "Embedding solver/real_roots.h"
  VERBATIM)
set_source_files_properties(${TRAHRHE_REAL_ROOTS_TEXT_C}
                            PROPERTIES SKIP_LINTING TRUE)

# ##############################################################################
# Trahrhe library sources
# ##############################################################################
set(TRAHRHE_OWN_SOURCES
    trahrhe.c
    trahrhe/domain/ranking.c
    trahrhe/domain/tiling.c
    trahrhe/codegen/header.c
    trahrhe/codegen/inverse.c
    trahrhe/codegen/pw.c
    trahrhe/codegen/maxcut.c
    trahrhe/codegen/isl_c.c
    trahrhe/count/count.c
    trahrhe/count/interp.c
    trahrhe/count/qp.c
    trahrhe/solver/emit.c
    trahrhe/solver/poly.c
    trahrhe/solver/solve.c
    trahrhe/internal.c
    trahrhe/expr.c
    trahrhe/util.c)
if(TRAHRHE_WITH_BARVINOK)
  list(APPEND TRAHRHE_OWN_SOURCES trahrhe/count/barvinok.c)
endif()
if(TRAHRHE_COUNT_BACKEND STREQUAL "polylib")
  list(APPEND TRAHRHE_OWN_SOURCES trahrhe/count/polylib.c)
endif()

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_OWN_SOURCES} ${TRAHRHE_REAL_ROOTS_TEXT_C})

add_library(trahrhe::trahrhe ALIAS trahrhe)

# Ensure include directories are set correctly
target_include_directories(
  trahrhe PUBLIC $<BUILD_INTERFACE:${TRAHRHE_GENERATED_INCLUDE_DIR}>
                 $<BUILD_INTERFACE:${TRAHRHE_INCLUDE_DIR}>
                 $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

# The public header includes isl: barvinok (with isl, NTL, GMP), or isl alone
# without barvinok, is a public dependency
if(TRAHRHE_WITH_BARVINOK)
  target_link_libraries(trahrhe PUBLIC barvinok::barvinok)
  target_compile_definitions(trahrhe PRIVATE TRAHRHE_HAVE_BARVINOK)
else()
  target_link_libraries(trahrhe PUBLIC isl::isl)
endif()
if(TRAHRHE_COUNT_BACKEND STREQUAL "interp")
  target_compile_definitions(trahrhe PRIVATE TRAHRHE_COUNT_INTERP)
elseif(TRAHRHE_COUNT_BACKEND STREQUAL "polylib")
  target_compile_definitions(trahrhe PRIVATE TRAHRHE_COUNT_POLYLIB)
  target_link_libraries(trahrhe PUBLIC polylib::polylib)
endif()

# internal headers
target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# warnings for our own sources only (not the generated text)
set_source_files_properties(${TRAHRHE_OWN_SOURCES}
                            PROPERTIES COMPILE_OPTIONS "${TRAHRHE_WARNING_FLAGS}")
