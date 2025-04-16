include(barvinok)

# Bison & Flex dependencies
find_package(BISON REQUIRED)
find_package(FLEX REQUIRED)

set(TRAHRHE_PARSER_DIR ${CMAKE_CURRENT_BINARY_DIR}/trahrhe/legacy)
# Flex/Bison targets for Maxima2Cfloat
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
    ${BISON_Dom2CondParser_OUTPUTS}
    ${FLEX_Dom2CondLexer_OUTPUTS}
    ${BISON_Maxima2CfloatParser_OUTPUTS}
    ${FLEX_Maxima2CfloatLexer_OUTPUTS}
    ${BISON_Maxima2CintParser_OUTPUTS}
    ${FLEX_Maxima2CintLexer_OUTPUTS})

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_SOURCES})
add_dependencies(trahrhe barvinok-src)
target_compile_features(trahrhe PUBLIC c_std_23)

target_include_directories(trahrhe PUBLIC ${CMAKE_SOURCE_DIR}/include)

if(NOT BARVINOK_LIBRARY)
  message(FATAL_ERROR "Barvinok library not found")
endif()
target_include_directories(trahrhe PUBLIC ${BARVINOK_INCLUDE_DIR}
                                          ${NTL_INCLUDE_DIR})
target_link_libraries(trahrhe ${BARVINOK_LIBRARIES} c++ m)

target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
