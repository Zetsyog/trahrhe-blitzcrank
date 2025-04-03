# Minimum CMake version required
cmake_minimum_required(VERSION 3.10)

# Project name and language
project(trahrhe LANGUAGES C)

# Set the C standard
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

# Add the source files
add_executable(trahrhe src/main.c)

# Include directories (if needed)
# target_include_directories(trahrhe PRIVATE include)