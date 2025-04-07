set(TRAHRHE_CLI_SOURCES trahrhe/Options.cpp main.cpp)

# Create the CLI executable
add_executable(trahrhe-cli ${TRAHRHE_CLI_SOURCES})

# Link the library to the CLI
target_link_libraries(trahrhe-cli trahrhe)
target_include_directories(trahrhe-cli PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/)
target_include_directories(trahrhe-cli PUBLIC ${CMAKE_SOURCE_DIR}/include)

message(STATUS "BARVINOK: ${BARVINOK_INSTALL_DIR}")
