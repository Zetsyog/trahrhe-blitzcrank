# Generates a header with the CLI, compiles the domain loop nest test against
# it and runs it (see test/rank/rank_check.h).
#
# Inputs: CLI DOMAIN FLAGS TILE SOURCE RANK_DIR WORK_DIR CC CFLAGS
#         [SPLIT_LEVELS]: generate one header per level (--gen-header-level L
#         for L < SPLIT_LEVELS) and include them all in trahrhe_generated.h
separate_arguments(flags UNIX_COMMAND "${FLAGS}")
separate_arguments(cflags UNIX_COMMAND "${CFLAGS}")
file(MAKE_DIRECTORY "${WORK_DIR}")
set(header "${WORK_DIR}/trahrhe_generated.h")
file(GLOB old_level_headers "${WORK_DIR}/trahrhe_level_*.h")
file(REMOVE "${header}" "${WORK_DIR}/rank_check" ${old_level_headers})

function(generate out)
  execute_process(
    COMMAND "${CLI}" -q -g -o "${out}" --domain "${DOMAIN}" ${flags} ${ARGN}
    RESULT_VARIABLE rc
    OUTPUT_VARIABLE out
    ERROR_VARIABLE err)
  if(NOT rc EQUAL 0)
    message(FATAL_ERROR "trahrhe exited with '${rc}'\n${out}\n${err}")
  endif()
endfunction()

if(DEFINED SPLIT_LEVELS)
  set(includes "")
  math(EXPR last "${SPLIT_LEVELS} - 1")
  foreach(level RANGE 0 ${last})
    generate("${WORK_DIR}/trahrhe_level_${level}.h" --gen-header-level ${level})
    string(APPEND includes "#include \"trahrhe_level_${level}.h\"\n")
  endforeach()
  file(WRITE "${header}" "${includes}")
else()
  generate("${header}")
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
