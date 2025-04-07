include(barvinok)

set(TRAHRHE_SOURCES trahrhe.cpp trahrhe/legacy/math.cpp)
set_source_files_properties(${TRAHRHE_SOURCES} PROPERTIES LANGUAGE CXX)

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_SOURCES})
add_dependencies(trahrhe barvinok-src)
target_include_directories(trahrhe PUBLIC ${CMAKE_SOURCE_DIR}/include)

# Link trahrhe with gmp
target_link_libraries(trahrhe ${GMP_LIBRARIES})

target_link_libraries(trahrhe)

if(BARVINOK_LIBRARY)
  target_include_directories(trahrhe PUBLIC ${BARVINOK_INCLUDE_DIR}
                                            ${NTL_INCLUDE_DIR})
  target_link_libraries(trahrhe ${BARVINOK_LIBRARIES})
else()
  message(FATAL_ERROR "Barvinok library not found")
endif()

target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
