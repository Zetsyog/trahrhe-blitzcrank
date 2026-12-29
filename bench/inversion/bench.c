/**
 * @file
 * Run time of the inversion of a ranking polynomial, for bench/inversion/run.py.
 *
 * Compiled once per domain and form (dichotomy or closed form) with
 *   -DHEADER="<generated header>"  untiled header (-t0)
 *   -DNDIM=2|3 -DINV0=trahrhe_i -DINV1=trahrhe_j [-DINV2=trahrhe_k]
 *   -DPARAMS=<list>                last arguments of the functions: ",N" or
 *                                  ",T,N" (T = N/4), nothing when the header
 *                                  is instantiated for one size
 *   -DCHECK                        correctness instead of time
 *
 * usage: prog N
 *
 * One inversion recovers every index of a random rank, outermost first. The
 * ranks only depend on the number of points: both forms get the same ones.
 *
 * Time:  "N points ns", best of REPS passes over RANKS ranks.
 * Check: "N points failures fallbacks hash". A failure is a point whose
 * Ranking() is not the rank it comes from; fallbacks are the closed forms
 * that gave up and called the dichotomic search; the hash is that of the
 * points, equal for both forms.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#ifdef CHECK
static long fallbacks;
#define TRAHRHE_FALLBACK(name) (fallbacks++)
#endif
#include HEADER

#define RANKS 20000
#define REPS 3

/* PARAMS starts with a comma, which Ehrhart(), without other argument, drops */
#define DROP_(first, ...) __VA_ARGS__
#define DROP(...) DROP_(__VA_ARGS__)
#define EHRHART() Ehrhart(DROP(0 PARAMS))

/* noinline: no computation on the parameters is moved out of the loop */
static __attribute__((noinline)) void invert(long pc, long T, long N, long *x) {
	(void)T, (void)N;
	x[0] = INV0(pc PARAMS);
	x[1] = INV1(pc, x[0] PARAMS);
#if NDIM == 3
	x[2] = INV2(pc, x[0], x[1] PARAMS);
#endif
}

static unsigned long long rng_state;

/* splitmix64 */
static unsigned long long rng(void) {
	unsigned long long z = (rng_state += 0x9E3779B97F4A7C15ULL);
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
	return z ^ (z >> 31);
}

int main(int argc, char **argv) {
	static long pcs[RANKS];
	if (argc != 2) {
		fprintf(stderr, "usage: %s N\n", argv[0]);
		return 2;
	}
	long N = atol(argv[1]), T = N / 4, x[3] = {0};
	long points = EHRHART();
	rng_state = 42;
	for (int i = 0; i < RANKS; i++)
		pcs[i] = 1 + (long)(rng() % (unsigned long long)points);
#ifdef CHECK
	pcs[0] = 1;
	pcs[1] = points;
	long failures = 0;
	unsigned long long hash = 1469598103934665603ULL;
	fallbacks = 0;
	for (int i = 0; i < RANKS; i++) {
		invert(pcs[i], T, N, x);
#if NDIM == 3
		failures += Ranking(x[0], x[1], x[2] PARAMS) != pcs[i];
#else
		failures += Ranking(x[0], x[1] PARAMS) != pcs[i];
#endif
		for (int d = 0; d < NDIM; d++)
			hash = (hash ^ (unsigned long long)x[d]) * 1099511628211ULL;
	}
	printf("%ld %ld %ld %ld %016llx\n", N, points, failures, fallbacks, hash);
#else
	volatile long sink = 0;
	double best = 1e30;
	for (int rep = 0; rep < REPS; rep++) {
		struct timespec t0, t1;
		clock_gettime(CLOCK_MONOTONIC, &t0);
		for (int i = 0; i < RANKS; i++) {
			invert(pcs[i], T, N, x);
			sink += x[NDIM - 1];
		}
		clock_gettime(CLOCK_MONOTONIC, &t1);
		double t = (double)(t1.tv_sec - t0.tv_sec) * 1e9 +
				   (double)(t1.tv_nsec - t0.tv_nsec);
		best = t < best ? t : best;
	}
	printf("%ld %ld %.3f\n", N, points, best / RANKS);
#endif
	return 0;
}
