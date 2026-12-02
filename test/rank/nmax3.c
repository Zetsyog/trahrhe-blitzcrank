/* [NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1
 *                          and t1 <= t3 <= NMAX-1 and NMAX >= 1 } */
#define NDIM 3
#define NPARAM 1
#define D0 t1
#define D1 t2
#define D2 t3
#include "rank_check.h"

static const long PARAM_SETS[][RC_NPARAM_ALLOC] = {{1}, {2}, {4}, {7}};

static void enumerate(const long *p, rc_points *out) {
	const long NMAX = p[0];
	for (long t1 = 0; t1 <= NMAX - 1; t1++)
		for (long t2 = 0; t2 <= NMAX - 1; t2++)
			for (long t3 = t1; t3 <= NMAX - 1; t3++)
				VISIT(out, t1, t2, t3);
}

RC_MAIN()
