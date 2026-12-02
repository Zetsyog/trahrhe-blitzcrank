# Runs the CLI and expects a clean failure: a non-zero exit code (not a
# crash / signal) and, optionally, a message matching EXPECT_REGEX.
#
# Inputs: CLI ARGS (a ;-free, shell-like argument string) [EXPECT_REGEX]
separate_arguments(args UNIX_COMMAND "${ARGS}")
execute_process(
  COMMAND "${CLI}" ${args}
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err)
if(NOT rc MATCHES "^[0-9]+$")
  message(FATAL_ERROR "trahrhe crashed ('${rc}') instead of failing cleanly\n${out}\n${err}")
endif()
if(rc EQUAL 0)
  message(FATAL_ERROR "trahrhe succeeded but an error was expected\n${out}\n${err}")
endif()
if(DEFINED EXPECT_REGEX AND NOT "${out}${err}" MATCHES "${EXPECT_REGEX}")
  message(FATAL_ERROR "error message does not match '${EXPECT_REGEX}':\n${out}\n${err}")
endif()
