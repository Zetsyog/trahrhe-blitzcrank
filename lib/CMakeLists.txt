include(barvinok)

set(TRAHRHE_SOURCES trahrhe.c trahrhe/legacy/math.c trahrhe/legacy/codegen.c
                    trahrhe/internal.c)

# Create the library
add_library(trahrhe STATIC ${TRAHRHE_SOURCES})
add_dependencies(trahrhe barvinok-src)
target_compile_features(trahrhe PUBLIC c_std_23)

target_include_directories(trahrhe PUBLIC ${CMAKE_SOURCE_DIR}/include)

# Link trahrhe with gmp
target_link_libraries(trahrhe ${GMP_LIBRARIES})

target_link_libraries(trahrhe)

if(BARVINOK_LIBRARY)
  target_include_directories(trahrhe PUBLIC ${BARVINOK_INCLUDE_DIR}
                                            ${NTL_INCLUDE_DIR})
  target_link_libraries(trahrhe ${BARVINOK_LIBRARIES} c++ m)
else()
  message(FATAL_ERROR "Barvinok library not found")
endif()

target_include_directories(trahrhe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

