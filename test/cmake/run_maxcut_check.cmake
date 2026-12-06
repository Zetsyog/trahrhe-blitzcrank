# Generates a maxcut header and its brute-force driver with maxcut_check,
# then compiles and runs the driver (see test/maxcut/maxcut_check.c).
#
# Inputs: CHECK DOMAIN WORK_DIR CC
file(MAKE_DIRECTORY "${WORK_DIR}")
set(header "${WORK_DIR}/maxcut.h")
set(driver "${WORK_DIR}/maxcut_driver.c")
file(REMOVE "${header}" "${driver}" "${WORK_DIR}/maxcut_driver")

execute_process(
  COMMAND "${CHECK}" "${DOMAIN}" "${header}" "${driver}"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "maxcut_check exited with '${rc}'\n${out}\n${err}")
endif()

execute_process(
  COMMAND "${CC}" -std=gnu17 -O1 -Wall -Wextra -Werror -Wno-unused-function
          -Wno-unused-parameter "${driver}" -o "${WORK_DIR}/maxcut_driver"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "failed to compile the maxcut header (${header}):\n${out}\n${err}")
endif()

execute_process(
  COMMAND "${WORK_DIR}/maxcut_driver"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
message("${out}")
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "maxcut check failed ('${rc}'), header: ${header}\n${err}")
endif()
