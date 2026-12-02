# A project using an installed trahrhe, as an external user would
cmake_minimum_required(VERSION 3.21)
project(trahrhe_consumer C)

find_package(trahrhe 7 REQUIRED)

add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE trahrhe::trahrhe)
