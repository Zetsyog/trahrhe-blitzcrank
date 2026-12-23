# ##############################################################################
# trahrhe test suite
#
# Every domain is declared once with trahrhe_test_domain(). For each of its
# modes (tN = `-tN`, a trailing `n` adds `-n`, i.e. closed forms):
#
#   golden-<domain>-<mode>  : `-p` output and generated header are compared to
#                             the reference files in test/golden/ (regenerate
#                             with TRAHRHE_UPDATE_GOLDEN=1 ctest -R golden)
#   rank-<domain>-<mode>    : the generated header is compiled with the real
#                             loop nest of the domain (test/rank/<domain>.c)
#                             and every iteration is checked: Ranking ==
#                             loop counter, trahrhe(counter) == loop indices,
#                             Ehrhart == number of iterations, plus every
#                             tiling level (see test/rank/rank_check.h)
#   tiled-<domain>-<mode>   : (tiled modes) the domain is tiled with the
#                             generated functions as a user program does, with
#                             several tile volumes: every point is visited
#                             exactly once, tiles are contiguous and balanced
#   memcheck-<domain>-<mode>: CLI run under valgrind (when available)
#
# Other per-domain lists:
#   FAIL_MODES      : modes the CLI must reject with a clean error
#   ROUNDTRIP_MODES : roundtrip-<domain>-<mode>, untiled modes checked with
#                     large parameters (LARGE_PARAM_SETS) without enumerating
#                     the domain: Ranking(trahrhe(pc)) == pc, in the domain
#   SPLIT_MODES     : split-<domain>-<mode>, the rank check against one header
#                     per level (--gen-header-level), included together
#   RANK_KNOWN_BUGS, TILED_KNOWN_BUGS: expected failures (WILL_FAIL)
#
# Labels: golden, rank, tiled, roundtrip, split, memcheck, error, api, unit,
# cli. e.g. `ctest -LE memcheck`.
# ##############################################################################

set(TRAHRHE_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(TRAHRHE_GOLDEN_DIR ${TRAHRHE_TEST_DIR}/golden)
set(TRAHRHE_TEST_WORK_DIR ${CMAKE_CURRENT_BINARY_DIR}/work)

find_program(MEMCHECK_COMMAND valgrind)
option(TRAHRHE_TEST_MEMCHECK "Add valgrind memcheck tests (needs valgrind)" ON)
set(MEMCHECK_COMMAND_OPTIONS --leak-check=full --errors-for-leak-kinds=definite,indirect
                             --error-exitcode=42)

# Extra flags used to compile the rank-check programs (e.g. sanitizers)
set(TRAHRHE_RANK_CFLAGS
    ""
    CACHE STRING "Extra C flags for the rank-check programs")
set(_rank_cflags "${TRAHRHE_RANK_CFLAGS}")
if(TRAHRHE_SANITIZE)
  list(JOIN TRAHRHE_SANITIZE_FLAGS " " _san)
  string(APPEND _rank_cflags " ${_san}")
endif()

# The counter of the build against barvinok (count-<domain>), on every set
# trahrhe counts for a domain: with the interp or polylib backend, when
# barvinok is linked too
if(TRAHRHE_WITH_BARVINOK AND NOT TRAHRHE_COUNT_BACKEND STREQUAL "barvinok")
  add_executable(trahrhe-test-count count/test_count.c)
  target_include_directories(trahrhe-test-count
                             PRIVATE ${PROJECT_SOURCE_DIR}/lib)
  target_compile_options(trahrhe-test-count PRIVATE ${TRAHRHE_WARNING_FLAGS})
  target_link_libraries(trahrhe-test-count trahrhe::trahrhe)
endif()

function(trahrhe_test_count name domain)
  if(TARGET trahrhe-test-count AND NOT TEST count-${name})
    add_test(NAME count-${name} COMMAND trahrhe-test-count "${domain}")
    # slow domains fail instead of holding the suite
    set_tests_properties(count-${name} PROPERTIES LABELS count TIMEOUT 600)
  endif()
endfunction()

# mode string "t2n" -> flags "-t2 -n", tile 2
function(_trahrhe_mode mode out_flags out_tile)
  if(NOT mode MATCHES "^t([0-9]+)(n?)$")
    message(FATAL_ERROR "invalid trahrhe test mode '${mode}'")
  endif()
  set(flags "-t${CMAKE_MATCH_1}")
  if(CMAKE_MATCH_2 STREQUAL "n")
    string(APPEND flags " -n")
  endif()
  set(${out_flags}
      "${flags}"
      PARENT_SCOPE)
  set(${out_tile}
      "${CMAKE_MATCH_1}"
      PARENT_SCOPE)
endfunction()

# One compiled check of a generated header against test/rank/<RANK> (see
# test/rank/rank_check.h): kind is rank, tiled, roundtrip or split, and is
# also the test label. Uses the variables of trahrhe_test_domain.
function(_trahrhe_rank_test kind name mode flags tile extra_cflags known_bugs)
  set(cflags "${_rank_cflags} ${extra_cflags}")
  if(mode IN_LIST T_EXACT_CLOSED_FORM)
    # the closed forms (-n) of this mode are known to be exact: any
    # fallback to the dichotomic search is a regression
    string(APPEND cflags " -DRC_EXPECT_NO_FALLBACK")
  endif()
  set(split)
  if(kind STREQUAL "split")
    set(split -DSPLIT_LEVELS=${tile})
  endif()
  set(test ${kind}-${name}-${mode})
  add_test(
    NAME ${test}
    COMMAND
      ${CMAKE_COMMAND} -DCLI=$<TARGET_FILE:trahrhe-cli> "-DDOMAIN=${T_DOMAIN}"
      "-DFLAGS=${flags}" -DTILE=${tile} ${split}
      -DSOURCE=${TRAHRHE_TEST_DIR}/rank/${T_RANK}
      -DRANK_DIR=${TRAHRHE_TEST_DIR}/rank
      -DWORK_DIR=${TRAHRHE_TEST_WORK_DIR}/${test} -DCC=${CMAKE_C_COMPILER}
      "-DCFLAGS=${cflags}" -P ${TRAHRHE_TEST_DIR}/cmake/run_rank_check.cmake)
  if(mode IN_LIST known_bugs)
    # Known wrong results: expected to fail until fixed. When it starts
    # passing, ctest reports it as failed: remove it from the list.
    set_tests_properties(${test} PROPERTIES LABELS "${kind};known-bug"
                                            WILL_FAIL TRUE)
  else()
    set_tests_properties(${test} PROPERTIES LABELS ${kind})
  endif()
endfunction()

function(trahrhe_test_domain name)
  cmake_parse_arguments(
    T "" "DOMAIN;RANK"
    "MODES;FAIL_MODES;MEMCHECK_MODES;RANK_KNOWN_BUGS;TILED_KNOWN_BUGS;EXACT_CLOSED_FORM;ROUNDTRIP_MODES;SPLIT_MODES"
    ${ARGN})

  trahrhe_test_count(${name} "${T_DOMAIN}")

  foreach(mode IN LISTS T_MODES)
    _trahrhe_mode(${mode} flags tile)

    # the goldens are barvinok's output: the interpolation counter gives
    # other (equivalent) pieces, checked by the semantic tests below
    if(TRAHRHE_COUNT_BACKEND STREQUAL "barvinok")
      add_test(
        NAME golden-${name}-${mode}
        COMMAND
          ${CMAKE_COMMAND} -DCLI=$<TARGET_FILE:trahrhe-cli>
          "-DDOMAIN=${T_DOMAIN}" "-DFLAGS=${flags}" -DNAME=${name}-${mode}
          -DGOLDEN_DIR=${TRAHRHE_GOLDEN_DIR}
          -DWORK_DIR=${TRAHRHE_TEST_WORK_DIR}/golden -P
          ${TRAHRHE_TEST_DIR}/cmake/run_golden.cmake)
      set_tests_properties(golden-${name}-${mode} PROPERTIES LABELS golden)
    endif()

    if(T_RANK)
      _trahrhe_rank_test(rank ${name} ${mode} "${flags}" ${tile} ""
                         "${T_RANK_KNOWN_BUGS}")
      if(tile GREATER_EQUAL 1)
        _trahrhe_rank_test(tiled ${name} ${mode} "${flags}" ${tile}
                           "-DRC_TILED_EXECUTION" "${T_TILED_KNOWN_BUGS}")
      endif()
    endif()
  endforeach()

  # large parameters, without enumerating the domain (needs
  # LARGE_PARAM_SETS and in_domain() in test/rank/<RANK>)
  foreach(mode IN LISTS T_ROUNDTRIP_MODES)
    _trahrhe_mode(${mode} flags tile)
    if(NOT tile EQUAL 0)
      message(FATAL_ERROR "${name}: ROUNDTRIP_MODES must be untiled (t0, t0n)")
    endif()
    _trahrhe_rank_test(roundtrip ${name} ${mode} "${flags}" ${tile}
                       "-DRC_ROUNDTRIP" "")
  endforeach()

  # rank check against one header per level (--gen-header-level), all
  # included together
  foreach(mode IN LISTS T_SPLIT_MODES)
    _trahrhe_mode(${mode} flags tile)
    if(tile LESS 2)
      message(FATAL_ERROR "${name}: SPLIT_MODES need at least 2 levels")
    endif()
    _trahrhe_rank_test(split ${name} ${mode} "${flags}" ${tile} "" "")
  endforeach()

  # valgrind takes minutes per run on barvinok computations: only the modes
  # listed in MEMCHECK_MODES are run under it. For broad coverage, configure
  # with -DTRAHRHE_SANITIZE=ON and run the whole suite.
  if(TRAHRHE_TEST_MEMCHECK AND MEMCHECK_COMMAND)
    foreach(mode IN LISTS T_MEMCHECK_MODES)
      _trahrhe_mode(${mode} flags tile)
      separate_arguments(flag_list UNIX_COMMAND "${flags}")
      add_test(
        NAME memcheck-${name}-${mode}
        COMMAND ${MEMCHECK_COMMAND} ${MEMCHECK_COMMAND_OPTIONS}
                $<TARGET_FILE:trahrhe-cli> -q -p -g -o /dev/null --domain
                ${T_DOMAIN} ${flag_list})
      set_tests_properties(memcheck-${name}-${mode} PROPERTIES LABELS memcheck)
    endforeach()
  endif()

  foreach(mode IN LISTS T_FAIL_MODES)
    _trahrhe_mode(${mode} flags tile)
    trahrhe_test_error(${name}-${mode} ARGS "-q -g -o /dev/null --domain '${T_DOMAIN}' ${flags}")
  endforeach()
endfunction()

# The CLI must exit with an error code (not crash) and optionally print a
# message matching REGEX
function(trahrhe_test_error name)
  cmake_parse_arguments(T "" "ARGS;REGEX" "" ${ARGN})
  set(regex_arg)
  if(T_REGEX)
    set(regex_arg "-DEXPECT_REGEX=${T_REGEX}")
  endif()
  add_test(
    NAME error-${name}
    COMMAND ${CMAKE_COMMAND} -DCLI=$<TARGET_FILE:trahrhe-cli> "-DARGS=${T_ARGS}"
            ${regex_arg} -P ${TRAHRHE_TEST_DIR}/cmake/run_expect_error.cmake)
  set_tests_properties(error-${name} PROPERTIES LABELS error)
endfunction()

# ##############################################################################
# Domains
# ##############################################################################

trahrhe_test_domain(
  tri3
  DOMAIN "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}"
  RANK tri3.c
  MODES t0 t0n t1 t1n t2 t2n t3 t3n
  SPLIT_MODES t3 t3n
  ROUNDTRIP_MODES t0 t0n
  MEMCHECK_MODES t0 t0n t2 t2n)

trahrhe_test_domain(
  nmax3
  DOMAIN
    "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}"
  RANK nmax3.c
  MODES t0 t0n t1 t2 t2n t3 t3n
  ROUNDTRIP_MODES t0 t0n)

trahrhe_test_domain(
  nm3
  DOMAIN
    "[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j < M and j < k < N }"
  RANK nm3.c
  MODES t0 t0n t1 t2 t2n t3 t3n
  SPLIT_MODES t2n
  ROUNDTRIP_MODES t0 t0n)

trahrhe_test_domain(
  syr2k
  DOMAIN "[_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }"
  RANK syr2k.c
  MODES t0 t0n t1 t2 t2n
  SPLIT_MODES t2n
  ROUNDTRIP_MODES t0 t0n
  EXACT_CLOSED_FORM t0n t2n
  MEMCHECK_MODES t0 t2)

trahrhe_test_domain(
  rect2
  DOMAIN "[N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }"
  RANK rect2.c
  MODES t0 t0n t1 t2 t2n
  ROUNDTRIP_MODES t0 t0n
  EXACT_CLOSED_FORM t0n t2n)

trahrhe_test_domain(
  tri3m
  DOMAIN "[N, M] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= M }"
  RANK tri3m.c
  MODES t0 t0n t2 t2n t3 t3n
  ROUNDTRIP_MODES t0 t0n)

trahrhe_test_domain(
  stencil4
  DOMAIN
    "[_PB_TSTEPS, _PB_N] -> { [t0, t1, t2, t3] : 0 < t0 <= _PB_TSTEPS and 2 + 2t0 <= t1 < _PB_N + 2t0 and 2 + 2t0 <= t2 < _PB_N + 2t0 and 2 + 2t0 <= t3 < _PB_N + 2t0 }"
  RANK stencil4.c
  # t4 takes more than 10 minutes to generate
  MODES t0 t2 t3
  ROUNDTRIP_MODES t0)

trahrhe_test_domain(
  line1
  DOMAIN "[N] -> { [i] : 3 <= i <= N + 2 }"
  RANK line1.c
  MODES t0 t0n t1 t1n
  EXACT_CLOSED_FORM t0n t1n
  ROUNDTRIP_MODES t0 t0n
  MEMCHECK_MODES t0)

trahrhe_test_domain(
  longnames
  DOMAIN
    "[LONG_PARAMETER_NAME] -> { [very_long_iterator_a, very_long_iterator_b] : 0 <= very_long_iterator_a < LONG_PARAMETER_NAME and 0 <= very_long_iterator_b <= very_long_iterator_a }"
  RANK longnames.c
  MODES t0 t0n t2 t2n
  ROUNDTRIP_MODES t0 t0n
  EXACT_CLOSED_FORM t0n t2n
  MEMCHECK_MODES t0 t2n)

# Skewed domains: scaled-down copies are fully checked, the original (large)
# ones only through golden files. Exact inversion (-n) is not supported.
trahrhe_test_domain(
  skew3
  DOMAIN
    "{[x,y,z]: 0<=x<=2*10-1 and floord(x+1,2)<=y<=floord(x+2*26-2,2) and floord(x+1,2)<=z<=floord(x+2*20-2,2)}"
  RANK skew3.c
  MODES t0 t1 t2 t3)

trahrhe_test_domain(
  skew3b
  DOMAIN
    "{[x,y,z]: 0<=x<=floord(3*10+26-3,2) and max(ceild(2*x,3),2*x-2*10+1)<=y<=min(floord(2*x+2*26-1,3),2*x+1) and ceild(2*x-y,2)<=z<=min(floord(2*x-y+2*20-1,2),10+20-2)}"
  RANK skew3b.c
  MODES t0 t1 t2)

trahrhe_test_domain(
  skew3-large
  DOMAIN
    "{[x,y,z]: 0<=x<=2*1000-1 and floord(x+1,2)<=y<=floord(x+2*2600-2,2) and floord(x+1,2)<=z<=floord(x+2*2000-2,2)}"
  MODES t0 t2
  FAIL_MODES t0n t2n)

trahrhe_test_domain(
  skew3b-large
  DOMAIN
    "{[x,y,z]: 0<=x<=floord(3*1000+2600-3,2) and max(ceild(2*x,3),2*x-2*1000+1)<=y<=min(floord(2*x+2*2600-1,3),2*x+1) and ceild(2*x-y,2)<=z<=min(floord(2*x-y+2*2000-1,2),1000+2000-2)}"
  MODES t0 t2
  FAIL_MODES t0n t2n)

# ##############################################################################
# CLI error handling
# ##############################################################################
trahrhe_test_error(no-domain ARGS "-q -g" REGEX "Domain is required")
trahrhe_test_error(invalid-domain ARGS "-q -g -o /dev/null --domain 'this is not a domain'")
trahrhe_test_error(bad-tile ARGS "-q --domain '[N]->{[i]: 0<=i<N}' -t abc" REGEX "not a valid number")
trahrhe_test_error(negative-tile ARGS "-q --domain '[N]->{[i]: 0<=i<N}' -t -1" REGEX "non-negative")
trahrhe_test_error(tile-too-deep ARGS "-q -g -o /dev/null --domain '[N]->{[i,j]: 0<=i<N and 0<=j<N}' -t5")
trahrhe_test_error(extra-args ARGS "-q --domain '[N]->{[i]: 0<=i<N}' extra" REGEX "Extra arguments")
trahrhe_test_error(unknown-option ARGS "-q --domain '[N]->{[i]: 0<=i<N}' --nope")
trahrhe_test_error(
  modulo
  ARGS
  "-q -g -o /dev/null --domain '[_PB_TSTEPS,_PB_N]->{[x,y]: 0<=x<=4*_PB_TSTEPS-2 and ceild(x+2,2)<=y<=floord(x+2*_PB_N-4,2) and x%2=0}'"
  REGEX "modulo")
trahrhe_test_error(unwritable-header ARGS "-g -o /nonexistent-dir/h.h --domain '[N]->{[i]: 0<=i<N}'" REGEX "[Ff]ailed to open")

# ##############################################################################
# Library API
# ##############################################################################
add_executable(trahrhe-test-api api/test_api.c)
target_link_libraries(trahrhe-test-api trahrhe::trahrhe)
add_test(NAME api COMMAND trahrhe-test-api)
set_tests_properties(api PROPERTIES LABELS api)
if(TRAHRHE_TEST_MEMCHECK AND MEMCHECK_COMMAND)
  add_test(NAME memcheck-api COMMAND ${MEMCHECK_COMMAND}
                                     ${MEMCHECK_COMMAND_OPTIONS} $<TARGET_FILE:trahrhe-test-api>)
  set_tests_properties(memcheck-api PROPERTIES LABELS "memcheck;api")
endif()

# ##############################################################################
# Maxcut header (trahrhe_generate_maxcut_header), against enumeration
# ##############################################################################
add_executable(trahrhe-test-maxcut maxcut/maxcut_check.c)
target_compile_options(trahrhe-test-maxcut PRIVATE ${TRAHRHE_WARNING_FLAGS})
target_link_libraries(trahrhe-test-maxcut trahrhe::trahrhe)

function(trahrhe_test_maxcut name domain)
  trahrhe_test_count(maxcut-${name} "${domain}")
  add_test(
    NAME maxcut-${name}
    COMMAND
      ${CMAKE_COMMAND} -DCHECK=$<TARGET_FILE:trahrhe-test-maxcut>
      "-DDOMAIN=${domain}" -DWORK_DIR=${TRAHRHE_TEST_WORK_DIR}/maxcut-${name}
      -DCC=${CMAKE_C_COMPILER} -P ${TRAHRHE_TEST_DIR}/cmake/run_maxcut_check.cmake)
  set_tests_properties(maxcut-${name} PROPERTIES LABELS maxcut)
endfunction()

trahrhe_test_maxcut(tri "[N]->{[i,j]: 0<=i<N and 0<=j<=i}")
# min(x1) = 2, printed by isl with a ">=" condition
trahrhe_test_maxcut(offset "[N]->{[i,j]: 2<=i<N and 0<=j<N}")
# negative x2
trahrhe_test_maxcut(negative "[N]->{[i,j]: 0<=i<N and -N<=j<0}")
# parity: barvinok's upper bound is below the maximum here
trahrhe_test_maxcut(parity "[N]->{[i,j]: 0<=i<N and 0<=j<=i and j mod 2 = 0}")
trahrhe_test_maxcut(
  mod3 "[N]->{[i,j,k]: 0<=i<N and -i<=j<=i and 0<=k<=j+i and (i+j) mod 3 = 1}")
trahrhe_test_maxcut(noparam "{[i,j]: 0<=i<10 and 0<=j<=i}")
# piecewise min(x1)
trahrhe_test_maxcut(piecewise "[N]->{[i,j]: N-5<=i<N and i>=0 and 0<=j<N}")
# skewed stencil (diamond tiling of jacobi-1d)
trahrhe_test_maxcut(
  diamond
  "[T, N] -> { [t1, t2] : T > 0 and 0 <= t1 <= -2 + 4T and 2 + t1 <= 2t2 <= -2 + N + t1 and t2 >= 1 + t1 - 2T }")
trahrhe_test_maxcut(
  stencil4
  "[T, N] -> { [t1, t2, t3, t4] : T > 0 and 4 <= t1 <= 2 + 4T and 2 + t1 <= 2t2 <= -4 + N + t1 and 1 <= t3 < N - 1 and 1 <= t4 < N - 1 }")
trahrhe_test_maxcut(
  rect2 "[N, M] -> { [i, j, k] : 0 <= i < M and 0 <= j < N and 0 <= k <= i }")

# ##############################################################################
# Unit tests of internal code
# ##############################################################################
# root finder copied into the generated headers (closed forms, -n)
add_executable(trahrhe-test-real-roots solver/test_real_roots.c)
target_include_directories(trahrhe-test-real-roots
                           PRIVATE ${PROJECT_SOURCE_DIR}/lib)
target_compile_options(trahrhe-test-real-roots PRIVATE ${TRAHRHE_WARNING_FLAGS})
target_link_libraries(trahrhe-test-real-roots m)
add_test(NAME unit-real-roots COMMAND trahrhe-test-real-roots)
set_tests_properties(unit-real-roots PROPERTIES LABELS unit)

# C and isl text of the pieces of isl objects (lib/trahrhe/codegen/)
add_executable(trahrhe-test-codegen codegen/test_codegen.c)
target_include_directories(trahrhe-test-codegen
                           PRIVATE ${PROJECT_SOURCE_DIR}/lib)
target_compile_options(trahrhe-test-codegen PRIVATE ${TRAHRHE_WARNING_FLAGS})
target_link_libraries(trahrhe-test-codegen trahrhe::trahrhe)
add_test(NAME unit-codegen COMMAND trahrhe-test-codegen)
set_tests_properties(unit-codegen PROPERTIES LABELS unit)
if(TRAHRHE_TEST_MEMCHECK AND MEMCHECK_COMMAND)
  add_test(NAME memcheck-unit-codegen
           COMMAND ${MEMCHECK_COMMAND} ${MEMCHECK_COMMAND_OPTIONS}
                   $<TARGET_FILE:trahrhe-test-codegen>)
  set_tests_properties(memcheck-unit-codegen PROPERTIES LABELS "memcheck;unit")
endif()

# domain transformations (lib/trahrhe/domain/)
add_executable(trahrhe-test-domain domain/test_domain.c)
target_include_directories(trahrhe-test-domain
                           PRIVATE ${PROJECT_SOURCE_DIR}/lib)
target_compile_options(trahrhe-test-domain PRIVATE ${TRAHRHE_WARNING_FLAGS})
target_link_libraries(trahrhe-test-domain trahrhe::trahrhe)
add_test(NAME unit-domain COMMAND trahrhe-test-domain)
set_tests_properties(unit-domain PROPERTIES LABELS unit)
if(TRAHRHE_TEST_MEMCHECK AND MEMCHECK_COMMAND)
  add_test(NAME memcheck-unit-domain
           COMMAND ${MEMCHECK_COMMAND} ${MEMCHECK_COMMAND_OPTIONS}
                   $<TARGET_FILE:trahrhe-test-domain>)
  set_tests_properties(memcheck-unit-domain PROPERTIES LABELS "memcheck;unit")
endif()

# ##############################################################################
# Generated headers compile without warnings
# ##############################################################################
# The rank checks compile the generated headers with -w; these compile every
# golden header with -Wall -Wextra -Werror, so invalid or sloppy generated C is
# caught even for code paths the rank checks do not run.
file(GLOB _golden_headers CONFIGURE_DEPENDS ${TRAHRHE_GOLDEN_DIR}/*.h)
foreach(_header ${_golden_headers})
  get_filename_component(_name ${_header} NAME_WE)
  add_test(
    NAME header-warnings-${_name}
    COMMAND
      ${CMAKE_COMMAND} -DCC=${CMAKE_C_COMPILER} -DHEADER=${_header}
      -DWORK_DIR=${TRAHRHE_TEST_WORK_DIR}/header-warnings -P
      ${TRAHRHE_TEST_DIR}/cmake/run_header_warnings.cmake)
  set_tests_properties(header-warnings-${_name} PROPERTIES LABELS golden)
endforeach()

# ##############################################################################
# CLI options
# ##############################################################################
function(trahrhe_test_header name)
  cmake_parse_arguments(T "" "ARGS;EXPECT;REJECT" "" ${ARGN})
  set(extra)
  if(T_EXPECT)
    list(APPEND extra "-DEXPECT_REGEX=${T_EXPECT}")
  endif()
  if(T_REJECT)
    list(APPEND extra "-DREJECT_REGEX=${T_REJECT}")
  endif()
  add_test(
    NAME cli-${name}
    COMMAND ${CMAKE_COMMAND} -DCLI=$<TARGET_FILE:trahrhe-cli> "-DARGS=${T_ARGS}"
            -DNAME=${name} -DWORK_DIR=${TRAHRHE_TEST_WORK_DIR}/cli
            -DCC=${CMAKE_C_COMPILER} ${extra} -P
            ${TRAHRHE_TEST_DIR}/cmake/run_header_check.cmake)
  set_tests_properties(cli-${name} PROPERTIES LABELS cli)
endfunction()

set(_tri3 "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}")
trahrhe_test_header(gen-header-level-all ARGS "-q -t3 --domain '${_tri3}'"
                    EXPECT "i_Ranking.*j_Ranking.*k_Ranking")
trahrhe_test_header(
  gen-header-level-2
  ARGS "-q -t3 --gen-header-level 2 --domain '${_tri3}'"
  EXPECT "k_Ranking"
  REJECT "i_Ranking|j_Ranking")
trahrhe_test_header(
  gen-header-level-0
  ARGS "-q -t3 --gen-header-level 0 --domain '${_tri3}'"
  EXPECT "i_Ranking"
  REJECT "j_Ranking|k_Ranking")
# with exact closed forms (-n): each level header has its own closed form,
# dichotomy and the root finder, and none of the other levels' functions.
# They are used together in split-* (SPLIT_MODES).
trahrhe_test_header(
  gen-header-level-0-n
  ARGS "-q -t3 -n --gen-header-level 0 --domain '${_tri3}'"
  EXPECT "trahrhe_real_roots.*i_trahrhe_i_closed_form.*i_trahrhe_i_dichotomy"
  REJECT "j_Ranking|k_Ranking|j_trahrhe_j|k_trahrhe_k")
trahrhe_test_header(
  gen-header-level-1-n
  ARGS "-q -t3 -n --gen-header-level 1 --domain '${_tri3}'"
  EXPECT "trahrhe_real_roots.*j_trahrhe_j_closed_form.*j_trahrhe_j_dichotomy"
  REJECT "i_Ranking|k_Ranking|i_trahrhe_i|k_trahrhe_k")
trahrhe_test_header(
  gen-header-level-2-n
  ARGS "-q -t3 -n --gen-header-level 2 --domain '${_tri3}'"
  EXPECT "trahrhe_real_roots.*k_trahrhe_k_closed_form.*k_trahrhe_k_dichotomy"
  REJECT "i_Ranking|j_Ranking|i_trahrhe_i|j_trahrhe_j")
trahrhe_test_error(gen-header-level-nan ARGS "-q --domain '${_tri3}' --gen-header-level x"
                   REGEX "not a valid number")
trahrhe_test_error(gen-header-level-too-low ARGS "-q --domain '${_tri3}' --gen-header-level -2"
                   REGEX "not a valid number")
trahrhe_test_error(gen-header-level-too-deep ARGS "-q -g -o /dev/null -t3 --gen-header-level 7 --domain '${_tri3}'")
trahrhe_test_error(empty-tile ARGS "-q --domain '${_tri3}' --tile=" REGEX "not a valid number")

# ##############################################################################
# CMake package: install and use it from another project
# ##############################################################################
# Needs relocatable install directories (Nix passes absolute ones: there the
# installed package is checked by the "consumer" flake check instead)
if(NOT IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}"
   AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
add_test(
  NAME package-consumer
  COMMAND
    ${CMAKE_COMMAND} -DBUILD_DIR=${PROJECT_BINARY_DIR}
    -DSOURCE_DIR=${TRAHRHE_TEST_DIR}/package
    -DWORK_DIR=${TRAHRHE_TEST_WORK_DIR}/package
    -DC_COMPILER=${CMAKE_C_COMPILER} "-DC_FLAGS=${_rank_cflags}" -P
    ${TRAHRHE_TEST_DIR}/cmake/run_package_test.cmake)
set_tests_properties(package-consumer PROPERTIES LABELS package)
endif()

# --version prints the version of the project and exits successfully
add_test(NAME cli-version COMMAND $<TARGET_FILE:trahrhe-cli> --version)
set_tests_properties(
  cli-version PROPERTIES LABELS cli PASS_REGULAR_EXPRESSION
                         "^trahrhe ${TRAHRHE_VERSION}\n$")
# the library is quiet by default, -v shows its debug messages
add_test(NAME cli-default-quiet-library
         COMMAND $<TARGET_FILE:trahrhe-cli> -g -o /dev/null --domain
                 "[N]->{[i,j]: 0<=i<N and 0<=j<=i}" -t2)
set_tests_properties(cli-default-quiet-library
                     PROPERTIES LABELS cli FAIL_REGULAR_EXPRESSION "DEBUG")
add_test(NAME cli-verbose
         COMMAND $<TARGET_FILE:trahrhe-cli> -v -g -o /dev/null --domain
                 "[N]->{[i,j]: 0<=i<N and 0<=j<=i}" -t2)
set_tests_properties(cli-verbose PROPERTIES LABELS cli PASS_REGULAR_EXPRESSION
                                            "\\[trahrhe\\] DEBUG")
