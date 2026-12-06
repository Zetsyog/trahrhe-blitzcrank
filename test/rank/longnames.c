/**
 * @file
 * Long identifiers: exercises name buffers in the code generator.
 * [LONG_PARAMETER_NAME] -> { [very_long_iterator_a, very_long_iterator_b] :
 *     0 <= very_long_iterator_a < LONG_PARAMETER_NAME
 *     and 0 <= very_long_iterator_b <= very_long_iterator_a }
 */
#define NDIM 2
#define NPARAM 1
#define D0 very_long_iterator_a
#define D1 very_long_iterator_b
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1}, {4}, {8}};

static void enumerate(const long *p, rc_points *out) {
	const long n = p[0];
	for (long a = 0; a < n; a++)
		for (long b = 0; b <= a; b++)
			VISIT(out, a, b);
}

/** @brief large parameters (roundtrip-*, without enumeration) */
static const long LARGE_PARAM_SETS[][RC_NPARAM_ALLOC] = {{1000000}, {10000000}};

static int in_domain(const long *x, const long *p) {
	const long n = p[0], a = x[0], b = x[1];
	return 0 <= a && a < n && 0 <= b && b <= a;
}

RC_MAIN()
