# ##############################################################################
# Trahrhe library CMake configuration
# ##############################################################################

# Flex/Bison targets for Maxima2Cfloat parser
set(TRAHRHE_PARSER_DIR ${CMAKE_CURRENT_BINARY_DIR}/trahrhe/legacy)
set(MAXIMA2CFLOAT_DIR ${TRAHRHE_PARSER_DIR}/maxima2cfloat)
if(NOT EXISTS ${MAXIMA2CFLOAT_DIR})
  file(MAKE_DIRECTORY ${MAXIMA2CFLOAT_DIR})
endif()
bison_target(
  Maxima2CfloatParser trahrhe/legacy/Maxima2Cfloat/expression.y
  ${MAXIMA2CFLOAT_DIR}/parser.c
  DEFINES_FILE ${MAXIMA2CFLOAT_DIR}/parser.h
  COMPILE_FLAGS "--name-prefix=maxima2cfloat_")
flex_target(
  Maxima2CfloatLexer trahrhe/legacy/Maxima2Cfloat/expression.l
  ${MAXIMA2CFLOAT_DIR}/lexer.c
  DEFINES_FILE ${MAXIMA2CFLOAT_DIR}/lexer.h
  COMPILE_FLAGS "--prefix=maxima2cfloat_")
add_flex_bison_dependency(Maxima2CfloatLexer Maxima2CfloatParser)
# prevent linting for generated files
set_source_files_properties(
  ${BISON_Maxima2CfloatParser_OUTPUTS} ${FLEX_Maxima2CfloatLexer_OUTPUTS}
  PROPERTIES SKIP_LINTING TRUE)

# ##############################################################################
# Trahrhe library sources
# ##############################################################################
set(TRAHRHE_SOURCES
    trahrhe.c
    trahrhe/legacy/math.c
    trahrhe/legacy/codegen.c
    trahrhe/internal.c
    trahrhe/expr.c
    trahrhe/util.c
    ${BISON_Maxima2CfloatParser_OUTPUTS}
    ${FLEX_Maxima2CfloatLexer_OUTPUTS})

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_SOURCES})

add_library(trahrhe::trahrhe ALIAS trahrhe)

# Ensure include directories are set correctly
target_include_directories(
  trahrhe PUBLIC $<BUILD_INTERFACE:${TRAHRHE_GENERATED_INCLUDE_DIR}>
                 $<BUILD_INTERFACE:${TRAHRHE_INCLUDE_DIR}>
                 $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

# The public header includes isl: barvinok (with isl, NTL, GMP) is a public
# dependency
target_link_libraries(trahrhe PUBLIC barvinok::barvinok)

# internal headers and generated parser
target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}
                                           ${CMAKE_CURRENT_BINARY_DIR})

# warnings for our own sources only (not the generated parser)
set_source_files_properties(
  trahrhe.c trahrhe/legacy/math.c trahrhe/legacy/codegen.c trahrhe/internal.c trahrhe/expr.c
  trahrhe/util.c PROPERTIES COMPILE_OPTIONS "${TRAHRHE_WARNING_FLAGS}")
