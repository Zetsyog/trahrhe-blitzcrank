#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#ifndef ceild
#define ceild(n, d) (((n) < 0) ? -((-(n)) / (d)) : ((n) + (d) - 1) / (d))
#endif
#ifndef floord
#define floord(n, d) (((n) < 0) ? -((-(n) + (d) - 1) / (d)) : (n) / (d))
#endif
#ifndef max
#define max(x, y) ((x) > (y) ? (x) : (y))
#endif
#ifndef min
#define min(x, y) ((x) < (y) ? (x) : (y))
#endif

/******************************** i_Ehrhart Polynomials ********************************/
static inline long int i_Ehrhart(long int N)
{
	if (-1 + N >= 0)
		return N;
	fprintf(stderr, "Error i_Ehrhart: no corresponding domain: (N) = (%ld)\n", N);
	exit(1);
}

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i, long int N)
{
	if (2 + N - i >= 0 && -3 + i >= 0)
		return (-2 + i);
	fprintf(stderr, "Error i_Ranking: no corresponding domain: (i, N) = (%ld, %ld)\n", i, N);
	exit(1);
}

/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc, long int N)
{
	long int i;
	long int upper_bound, fixed_upper_bound;
	long int m, rank;

	i = 3;
	upper_bound = N + 2;
	fixed_upper_bound = N + 2;

	while (i + 1 < upper_bound) {
		m = (i + upper_bound) / 2;
		rank = i_Ranking(m, N);
		if (rank <= pc)
			i = m;
		else
			upper_bound = m;
	}
	if (i + 1 == fixed_upper_bound) {
		m = i + 1;
		rank = i_Ranking(m, N);
		if (rank <= pc)
			i++;
	}
	return i;
}

