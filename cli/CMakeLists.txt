set(TRAHRHE_CLI_SOURCES trahrhe/options.c main.c)

# Create the CLI executable
add_executable(trahrhe-cli ${TRAHRHE_CLI_SOURCES})
add_dependencies(trahrhe-cli trahrhe)
set_property(TARGET trahrhe-cli PROPERTY OUTPUT_NAME trahrhe)

target_include_directories(
  trahrhe-cli PUBLIC $<BUILD_INTERFACE:${TRAHRHE_INCLUDE_DIR}>
                     $<INSTALL_INTERFACE:include>)
target_include_directories(trahrhe-cli PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/
                                               ${BARVINOK_INCLUDE_DIRS})
# Link the library to the CLI
target_link_libraries(trahrhe-cli trahrhe ${BARVINOK_LIBRARIES})
target_compile_options(trahrhe-cli PRIVATE ${BARVINOK_CFLAGS})
