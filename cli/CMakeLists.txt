set(TRAHRHE_CLI_SOURCES trahrhe/options.c main.c)

# Create the CLI executable
add_executable(trahrhe-cli ${TRAHRHE_CLI_SOURCES})
add_dependencies(trahrhe-cli trahrhe)
set_property(TARGET trahrhe-cli PROPERTY OUTPUT_NAME trahrhe)

target_include_directories(trahrhe-cli PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/)
target_include_directories(trahrhe-cli PUBLIC ${CMAKE_SOURCE_DIR}/include)

# Link the library to the CLI
target_link_libraries(trahrhe-cli trahrhe ${BARVINOK_LIBRARIES} stdc++ m)
target_compile_options(trahrhe-cli PRIVATE ${BARVINOK_CFLAGS})

# Install the CLI executable
install(TARGETS trahrhe-cli RUNTIME DESTINATION bin)
