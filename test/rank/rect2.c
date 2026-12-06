/**
 * @file
 * [N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }
 */
#define NDIM 2
#define NPARAM 2
#define D0 i
#define D1 j
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{1, 1}, {3, 5}, {6, 2}, {7, 7}, {1, 7}, {7, 1}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0], M = p[1];
	for (long i = 0; i < N; i++)
		for (long j = 0; j < M; j++)
			VISIT(out, i, j);
}

/** @brief large parameters (roundtrip-*, without enumeration) */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{1000000, 999999}, {1000000000, 3}, {3, 1000000000}};

static int in_domain(const long *x, const long *p) {
	const long N = p[0], M = p[1], i = x[0], j = x[1];
	return 0 <= i && i < N && 0 <= j && j < M;
}

RC_MAIN()
