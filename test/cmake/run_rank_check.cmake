# Generates a header with the CLI, compiles the domain loop nest test against
# it and runs it (see test/rank/rank_check.h).
#
# Inputs: CLI DOMAIN FLAGS TILE SOURCE RANK_DIR WORK_DIR CC CFLAGS
separate_arguments(flags UNIX_COMMAND "${FLAGS}")
separate_arguments(cflags UNIX_COMMAND "${CFLAGS}")
file(MAKE_DIRECTORY "${WORK_DIR}")
set(header "${WORK_DIR}/trahrhe_generated.h")
file(REMOVE "${header}" "${WORK_DIR}/rank_check")

execute_process(
  COMMAND "${CLI}" -q -g -o "${header}" --domain "${DOMAIN}" ${flags}
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "trahrhe exited with '${rc}'\n${out}\n${err}")
endif()

execute_process(
  COMMAND "${CC}" -std=gnu17 -O1 -w ${cflags} -DTRAHRHE_TILE=${TILE}
          -I "${WORK_DIR}" -I "${RANK_DIR}" "${SOURCE}"
          -o "${WORK_DIR}/rank_check" -lm
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "failed to compile the generated header (${header}):\n${out}\n${err}")
endif()

execute_process(
  COMMAND "${WORK_DIR}/rank_check"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
message("${out}")
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "rank check failed ('${rc}'), header: ${header}\n${err}")
endif()
