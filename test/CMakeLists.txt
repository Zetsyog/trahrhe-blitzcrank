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

set(index 0)
foreach(domain IN LISTS VALID_ISL_DOMAINS)
  # Test valid domains
  add_test(NAME "domain${index}" COMMAND trahrhe-cli --domain ${domain} -q)
  add_test(NAME "domain${index}-t2" COMMAND trahrhe-cli --domain ${domain} -q
                                            -t2)
  add_test(NAME "domain${index}-gen" COMMAND trahrhe-cli --domain ${domain} -q
                                             -g)
  add_test(NAME "domain${index}-gen-t2" COMMAND trahrhe-cli --domain ${domain}
                                                -q -t2 -g)
  add_test(NAME "domain${index}-nodicho" COMMAND trahrhe-cli --domain ${domain}
                                                 -q -n -g)
  add_test(NAME "domain${index}-nodicho-t2" COMMAND trahrhe-cli --domain
                                                    ${domain} -q -t2 -n -g)

  add_test(NAME "memcheck-domain${index}"
           COMMAND valgrind --leak-check=full --error-exitcode=1
                   $<TARGET_FILE:trahrhe-cli> --domain ${domain} -q)
  add_test(NAME "memcheck-domain${index}-t2"
           COMMAND valgrind --leak-check=full --error-exitcode=1
                   $<TARGET_FILE:trahrhe-cli> --domain ${domain} -q -t2)
  add_test(NAME "memcheck-domain${index}-gen"
           COMMAND valgrind --leak-check=full --error-exitcode=1
                   $<TARGET_FILE:trahrhe-cli> --domain ${domain} -q -g)
  add_test(NAME "memcheck-domain${index}-gen-t2"
           COMMAND valgrind --leak-check=full --error-exitcode=1
                   $<TARGET_FILE:trahrhe-cli> --domain ${domain} -q -t2 -g)
  add_test(NAME "memcheck-domain${index}-nodicho"
           COMMAND valgrind --leak-check=full --error-exitcode=1
                   $<TARGET_FILE:trahrhe-cli> --domain ${domain} -q -n -g)
  add_test(NAME "memcheck-domain${index}-nodicho-t2"
           COMMAND valgrind --leak-check=full --error-exitcode=1
                   $<TARGET_FILE:trahrhe-cli> --domain ${domain} -q -t2 -n -g)

  math(EXPR index "${index} + 1")
endforeach()
