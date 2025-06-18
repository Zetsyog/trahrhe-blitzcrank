# List of CLI argument sets to test
set(VALID_ISL_DOMAINS
    "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}"
    "[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j < M and j < k < N }"
    "{[x,y,z]: 0<=x<=2*1000-1 and floord(x+1,2)<=y<=floord(x+2*2600-2,2) and floord(x+1,2)<=z<=floord(x+2*2000-2,2)}"
    "{[x,y,z]: 0<=x<=floord(3*1000+2600-3,2) and max(ceild(2*x,3),2*x-2*1000+1)<=y<=min(floord(2*x+2*2600-1,3),2*x+1) and ceild(2*x-y,2)<=z<=min(floord(2*x-y+2*2000-1,2),1000+2000-2)}"
    "[_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }"
    "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}")

set(INVALID_ISL_DOMAINS
    "[_PB_TSTEPS,_PB_N]->{[x,y]: 0<=x<=4*_PB_TSTEPS-2 and ceild(x+2,2)<=y<=floord(x+2*_PB_N-4,2) and x%2=0}"
)
set(VALID_DOMAINS_NO_DICHO
    "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}"
    "[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j < M and j < k < N }"
    "[_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }"
    "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}")

set(INVALID_DOMAINS_NO_DICHO
    "{[x,y,z]: 0<=x<=2*1000-1 and floord(x+1,2)<=y<=floord(x+2*2600-2,2) and floord(x+1,2)<=z<=floord(x+2*2000-2,2)}"
    "{[x,y,z]: 0<=x<=floord(3*1000+2600-3,2) and max(ceild(2*x,3),2*x-2*1000+1)<=y<=min(floord(2*x+2*2600-1,3),2*x+1) and ceild(2*x-y,2)<=z<=min(floord(2*x-y+2*2000-1,2),1000+2000-2)}"
)

function(add_trahrhe_test_with_memcheck base_name)
  # All arguments after base_name are the command and its arguments
  set(options WILL_FAIL)
  set(oneValueArgs base_name)
  set(multiValueArgs ARGS)
  cmake_parse_arguments(TEST "${options}" "${oneValueArgs}" "${multiValueArgs}"
                        ${ARGN})

  add_test(NAME "${base_name}" COMMAND $<TARGET_FILE:trahrhe-cli> ${TEST_ARGS})
  if(TEST_WILL_FAIL)
    set_tests_properties("${base_name}" PROPERTIES WILL_FAIL TRUE)
  endif()

  add_test(NAME "memcheck-${base_name}"
           COMMAND ${MEMCHECK_COMMAND} ${MEMCHECK_COMMAND_OPTIONS}
                   $<TARGET_FILE:trahrhe-cli> ${TEST_ARGS})
  set_property(
    TEST "memcheck-${base_name}"
    PROPERTY PASS_REGULAR_EXPRESSION "ERROR SUMMARY: 0 errors from 0 contexts")

endfunction()

find_program(MEMCHECK_COMMAND valgrind)
set(MEMCHECK_COMMAND_OPTIONS "--leak-check=full" "--error-exitcode=42")

set(index 0)
foreach(domain IN LISTS VALID_ISL_DOMAINS)
  # Test valid domains
  add_trahrhe_test_with_memcheck("domain${index}" ARGS --domain ${domain} -q)

  add_trahrhe_test_with_memcheck("domain${index}-t2" ARGS --domain ${domain} -q
                                 -t2)
  add_trahrhe_test_with_memcheck("domain${index}-gen" ARGS --domain ${domain}
                                 -q -g)
  add_trahrhe_test_with_memcheck(
    "domain${index}-gen-t2"
    ARGS
    --domain
    ${domain}
    -q
    -t2
    -g)

  math(EXPR index "${index} + 1")
endforeach()

set(index 0)
foreach(domain IN LISTS VALID_DOMAINS_NO_DICHO)
  # Test valid domains
  add_trahrhe_test_with_memcheck(
    "domain${index}-nodicho"
    ARGS
    --domain
    ${domain}
    -q
    -n
    -g)

  add_trahrhe_test_with_memcheck(
    "domain${index}-nodicho-t2"
    ARGS
    --domain
    ${domain}
    -q
    -t2
    -n
    -g)

  math(EXPR index "${index} + 1")
endforeach()

set(index 0)
foreach(domain IN LISTS INVALID_DOMAINS_NO_DICHO)
  # Test valid domains
  add_trahrhe_test_with_memcheck(
    "invalid-domain${index}-nodicho"
    WILL_FAIL
    ARGS
    --domain
    ${domain}
    -q
    -n
    -g)

  add_trahrhe_test_with_memcheck(
    "invalid-domain${index}-nodicho-t2"
    WILL_FAIL
    ARGS
    --domain
    ${domain}
    -q
    -t2
    -n
    -g)

  math(EXPR index "${index} + 1")
endforeach()
