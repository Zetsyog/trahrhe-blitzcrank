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
    ${BISON_Dom2CondParser_OUTPUTS}
    ${FLEX_Dom2CondLexer_OUTPUTS}
    ${BISON_Maxima2CfloatParser_OUTPUTS}
    ${FLEX_Maxima2CfloatLexer_OUTPUTS}
    ${BISON_Maxima2CintParser_OUTPUTS}
    ${FLEX_Maxima2CintLexer_OUTPUTS})

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_SOURCES})
target_compile_features(trahrhe PUBLIC c_std_23)

# Ensure include directories are set correctly
target_include_directories(
  trahrhe PUBLIC $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include>
                 $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_include_directories(trahrhe PUBLIC ${BARVINOK_INCLUDE_DIRS}
                                          ${NTL_INCLUDE_DIR})

# Link the Barvinok and NTL libraries
target_link_libraries(trahrhe PUBLIC stdc++ m ${BARVINOK_LIBRARIES}
                                     ${NTL_LIBRARIES})
target_compile_options(trahrhe PRIVATE ${BARVINOK_CFLAGS})

# Debug messages to verify include paths
message(STATUS "BARVINOK_INCLUDE_DIRS: ${BARVINOK_CFLAGS}")
message(STATUS "NTL_INCLUDE_DIR: ${NTL_INCLUDE_DIR}")

target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_BINARY_DIR})

# Install the library
install(
  TARGETS trahrhe
  EXPORT trahrheTargets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(
  DIRECTORY ${CMAKE_SOURCE_DIR}/include/
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  FILES_MATCHING
  PATTERN "*.h")

install(
  EXPORT trahrheTargets
  FILE trahrheTargets.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/trahrheTargets)

export(EXPORT trahrheTargets
       FILE "${CMAKE_CURRENT_BINARY_DIR}/cmake/trahrheTargets.cmake")
