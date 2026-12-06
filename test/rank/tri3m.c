/**
 * @file
 * [N, M] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= M }
 */
#define NDIM 3
#define NPARAM 2
#define D0 i
#define D1 j
#define D2 k
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1, 0}, {3, 2}, {6, 4}, {1, 5}, {5, 0}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0], M = p[1];
	for (long i = 0; i < N; i++)
		for (long j = 0; j <= i; j++)
			for (long k = 0; k <= M; k++)
				VISIT(out, i, j, k);
}

/** @brief large parameters (roundtrip-*, without enumeration) */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{20000, 3000}, {3, 1000000000}};

static int in_domain(const long *x, const long *p) {
	const long N = p[0], M = p[1], i = x[0], j = x[1], k = x[2];
	return 0 <= i && i < N && 0 <= j && j <= i && 0 <= k && k <= M;
}

RC_MAIN()
