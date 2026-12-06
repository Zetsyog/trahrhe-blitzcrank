/**
 * @file
 * Scaled-down version of the README skewed domain with min/max bounds
 * (1000 -> 10, 2600 -> 26, 2000 -> 20):
 * { [x,y,z] : 0 <= x <= floord(3*10+26-3,2)
 *     and max(ceild(2*x,3),2*x-2*10+1) <= y <= min(floord(2*x+2*26-1,3),2*x+1)
 *     and ceild(2*x-y,2) <= z <= min(floord(2*x-y+2*20-1,2),10+20-2) }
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
	for (long x = 0; x <= floord(3 * 10 + 26 - 3, 2); x++)
		for (long y = max(ceild(2 * x, 3), 2 * x - 2 * 10 + 1);
			 y <= min(floord(2 * x + 2 * 26 - 1, 3), 2 * x + 1); y++)
			for (long z = ceild(2 * x - y, 2);
				 z <= min(floord(2 * x - y + 2 * 20 - 1, 2), 10 + 20 - 2); z++)
				VISIT(out, x, y, z);
}

RC_MAIN()
