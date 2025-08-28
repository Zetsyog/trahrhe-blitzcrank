# ##############################################################################
# Trahrhe library CMake configuration
# ##############################################################################

find_package(barvinok REQUIRED)

# Bison & Flex dependencies
find_package(BISON REQUIRED)
find_package(FLEX REQUIRED)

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
    trahrhe/util.c
    ${BISON_Dom2CondParser_OUTPUTS}
    ${FLEX_Dom2CondLexer_OUTPUTS}
    ${BISON_Maxima2CfloatParser_OUTPUTS}
    ${FLEX_Maxima2CfloatLexer_OUTPUTS}
    ${BISON_Maxima2CintParser_OUTPUTS}
    ${FLEX_Maxima2CintLexer_OUTPUTS})

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_SOURCES})

# Ensure include directories are set correctly
target_include_directories(
  trahrhe PUBLIC $<BUILD_INTERFACE:${TRAHRHE_INCLUDE_DIR}>
                 $<INSTALL_INTERFACE:include>)
target_include_directories(trahrhe PRIVATE ${BARVINOK_INCLUDE_DIRS}
                                           ${NTL_INCLUDE_DIR})

target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}
                                           ${BARVINOK_INCLUDE_DIRS})
target_include_directories(
  trahrhe PRIVATE "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
                  "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")
target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_BINARY_DIR})

if(ISL_INSTALL_PATH)
  target_include_directories(trahrhe PRIVATE ${ISL_INCLUDE_DIRS})
endif()

# link libraries
set(LDLIBS ${BARVINOK_LIBRARIES} stdc++ m)
if(BARVINOK_PATH)
  list(APPEND LDLIBS ${BARVINOK_LDFLAGS})
endif()
if(ISL_INSTALL_PATH)
  message(STATUS "ISL include dirs: ${ISL_INCLUDE_DIRS}")
  list(APPEND LDLIBS ${ISL_LDFLAGS})
endif()
message(STATUS "LDLIBS: ${LDLIBS}")
# Link the Barvinok and NTL libraries
target_link_libraries(trahrhe PUBLIC ${LDLIBS})
