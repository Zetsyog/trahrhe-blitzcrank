# Minimum CMake version required
cmake_minimum_required(VERSION 3.10)

# Project name and language
project(trahrhe)

# Set the C++ standard
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# Set the CXXFLAGS
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra")

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# Add the library
add_subdirectory(lib)

# Add the CLI program add_subdirectory(cli)
add_subdirectory(cli)
