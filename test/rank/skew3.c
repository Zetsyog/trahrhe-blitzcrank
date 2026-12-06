/**
 * @file
 * Scaled-down version of the README skewed domain (1000 -> 10, 2600 -> 26,
 * 2000 -> 20) so it can be fully enumerated:
 * { [x,y,z] : 0 <= x <= 2*10-1
 *             and floord(x+1,2) <= y <= floord(x+2*26-2,2)
 *             and floord(x+1,2) <= z <= floord(x+2*20-2,2) }
 */
#define NDIM 3
#define NPARAM 0
#define D0 x
#define D1 y
#define D2 z
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{0}};

static void enumerate(const long *p, rc_points *out) {
	(void)p;
	for (long x = 0; x <= 2 * 10 - 1; x++)
		for (long y = floord(x + 1, 2); y <= floord(x + 2 * 26 - 2, 2); y++)
			for (long z = floord(x + 1, 2); z <= floord(x + 2 * 20 - 2, 2); z++)
				VISIT(out, x, y, z);
}

RC_MAIN()
