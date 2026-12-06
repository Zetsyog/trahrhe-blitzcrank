/**
 * @file
 * [N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N
 *                         and i <= j < M and j < k < N }
 */
#define NDIM 3
#define NPARAM 2
#define D0 i
#define D1 j
#define D2 k
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{11, 101}, {12, 101}, {14, 150}, {11, 150},
	/* N > M: j < M becomes the active bound of j */
	{102, 101}};

static void enumerate(const long *p, rc_points *out) {
	const long N = p[0], M = p[1];
	for (long i = 0; i < N; i++)
		for (long j = i; j < M; j++)
			for (long k = j + 1; k < N; k++)
				VISIT(out, i, j, k);
}

/**
 * @brief large parameters (roundtrip-*, without enumeration), N < M and N > M
 */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {
	{1000, 5000}, {15000, 20000}, {20000, 15000}};

static int in_domain(const long *x, const long *p) {
	const long N = p[0], M = p[1], i = x[0], j = x[1], k = x[2];
	return 0 <= i && i < N && i <= j && j < M && j < k && k < N;
}

RC_MAIN()
