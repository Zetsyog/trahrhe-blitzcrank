# Runs the CLI to generate a header and checks its content.
#
# Inputs: CLI ARGS (shell-like string, without -o) WORK_DIR NAME
#         [EXPECT_REGEX] [REJECT_REGEX] [CC]
separate_arguments(args UNIX_COMMAND "${ARGS}")
file(MAKE_DIRECTORY "${WORK_DIR}")
set(header "${WORK_DIR}/${NAME}.h")
file(REMOVE "${header}")
execute_process(
  COMMAND "${CLI}" ${args} -g -o "${header}"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "trahrhe exited with '${rc}'\n${out}\n${err}")
endif()
file(READ "${header}" content)
if(DEFINED EXPECT_REGEX AND NOT content MATCHES "${EXPECT_REGEX}")
  message(FATAL_ERROR "${header} does not match '${EXPECT_REGEX}'")
endif()
if(DEFINED REJECT_REGEX AND content MATCHES "${REJECT_REGEX}")
  message(FATAL_ERROR "${header} unexpectedly matches '${REJECT_REGEX}'")
endif()
# With CC: the header must also compile with every warning enabled, as errors
# (as in run_header_warnings.cmake)
if(DEFINED CC)
  set(stub "${WORK_DIR}/${NAME}.c")
  file(WRITE "${stub}" "#include \"${header}\"\n")
  execute_process(
    COMMAND "${CC}" -std=gnu17 -fsyntax-only -Wall -Wextra -Werror "${stub}"
    RESULT_VARIABLE rc
    OUTPUT_VARIABLE out
    ERROR_VARIABLE err)
  if(NOT rc EQUAL 0)
    message(FATAL_ERROR "${header} does not compile cleanly:\n${out}\n${err}")
  endif()
endif()
