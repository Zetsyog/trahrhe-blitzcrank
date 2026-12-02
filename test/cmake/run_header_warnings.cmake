# Compiles a generated header with every warning enabled, as errors.
#
# Inputs: CC HEADER WORK_DIR
get_filename_component(name "${HEADER}" NAME_WE)
file(MAKE_DIRECTORY "${WORK_DIR}")
set(stub "${WORK_DIR}/${name}.c")
file(WRITE "${stub}" "#include \"${HEADER}\"\n")
execute_process(
  COMMAND "${CC}" -std=gnu17 -fsyntax-only -Wall -Wextra -Werror "${stub}"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "${HEADER} does not compile cleanly:\n${out}\n${err}")
endif()
