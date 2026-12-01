# Runs the CLI with `-p -g` and compares both the printed results and the
# generated header with the reference files in test/golden/.
#
# Inputs: CLI DOMAIN FLAGS NAME GOLDEN_DIR WORK_DIR
# Set the environment variable TRAHRHE_UPDATE_GOLDEN=1 to (re)write the
# reference files instead of comparing against them.
separate_arguments(flags UNIX_COMMAND "${FLAGS}")
file(MAKE_DIRECTORY "${WORK_DIR}")
set(header "${WORK_DIR}/${NAME}.h")
set(output "${WORK_DIR}/${NAME}.out")
file(REMOVE "${header}" "${output}")

execute_process(
  COMMAND "${CLI}" -q -p -g -o "${header}" --domain "${DOMAIN}" ${flags}
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "trahrhe exited with '${rc}'\nstdout:\n${out}\nstderr:\n${err}")
endif()
# results are printed on stderr
file(WRITE "${output}" "${out}${err}")

foreach(kind IN ITEMS h out)
  set(actual "${WORK_DIR}/${NAME}.${kind}")
  set(expected "${GOLDEN_DIR}/${NAME}.${kind}")
  if("$ENV{TRAHRHE_UPDATE_GOLDEN}")
    file(COPY_FILE "${actual}" "${expected}")
    message(STATUS "updated ${expected}")
    continue()
  endif()
  if(NOT EXISTS "${expected}")
    message(FATAL_ERROR "missing golden file ${expected}\n"
                        "run with TRAHRHE_UPDATE_GOLDEN=1 to create it")
  endif()
  execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files "${expected}" "${actual}"
                  RESULT_VARIABLE differ)
  if(differ)
    find_program(DIFF diff)
    if(DIFF)
      execute_process(COMMAND "${DIFF}" -u "${expected}" "${actual}"
                      OUTPUT_VARIABLE d)
      string(SUBSTRING "${d}" 0 20000 d)
    endif()
    message(FATAL_ERROR "${NAME}.${kind} differs from golden file:\n${d}\n"
                        "If this change is intended, re-run with TRAHRHE_UPDATE_GOLDEN=1")
  endif()
endforeach()
