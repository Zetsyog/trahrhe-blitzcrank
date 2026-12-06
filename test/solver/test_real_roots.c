/**
 * @file
 * Tests of the root finder copied into the generated headers
 * (lib/trahrhe/solver/real_roots.h).
 */
#include <stdbool.h>
#include <stdio.h>

#include <trahrhe/solver/real_roots.h>

static int failures = 0;

#define CHECK(cond)                                                            \
	do {                                                                       \
		if (!(cond)) {                                                         \
			fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__,   \
					#cond);                                                    \
			failures++;                                                        \
		}                                                                      \
	} while (0)

/**
 * @brief c = scale * prod (x - roots[i])
 * @param n Number of roots.
 * @param roots The roots.
 * @param scale The leading coefficient.
 * @param c Filled with the TRAHRHE_MAX_DEGREE + 1 coefficients, lowest first.
 */
static void expand(int n, const long double *roots, long double scale,
				   long double *c) {
	c[0] = 1.0L;
	for (int k = 1; k <= TRAHRHE_MAX_DEGREE; k++) {
		c[k] = 0.0L;
	}
	for (int i = 0; i < n; i++) {
		for (int k = i + 1; k > 0; k--) {
			c[k] = c[k - 1] - roots[i] * c[k];
		}
		c[0] = -roots[i] * c[0];
	}
	for (int k = 0; k <= n; k++) {
		c[k] *= scale;
	}
}

static bool has_root(int n, const long double *r, long double x) {
	for (int k = 0; k < n; k++) {
		if (fabsl(r[k] - x) <= 1e-6L * (1.0L + fabsl(x))) {
			return true;
		}
	}
	return false;
}

/**
 * @brief every given root is found, whatever the scaling
 * @param deg Degree of the polynomial.
 * @param roots Its deg roots.
 */
static void check_roots(int deg, const long double *roots) {
	const long double scales[] = {1.0L, 1.0L / 6.0L, -3.0L};
	for (size_t s = 0; s < sizeof(scales) / sizeof(scales[0]); s++) {
		long double c[TRAHRHE_MAX_DEGREE + 1], r[TRAHRHE_MAX_DEGREE];
		expand(deg, roots, scales[s], c);
		int n = trahrhe_real_roots(deg, c, r);
		for (int i = 0; i < deg; i++) {
			if (!has_root(n, r, roots[i])) {
				fprintf(stderr, "degree %d, scale %Lg: root %Lg not found\n",
						deg, scales[s], roots[i]);
				failures++;
			}
		}
	}
}

int main(void) {
	check_roots(1, (long double[]){3});
	check_roots(2, (long double[]){-2, 5});
	check_roots(2, (long double[]){7, 7});		 /* double root */
	check_roots(2, (long double[]){0, 1e6});	 /* cancellation */
	check_roots(3, (long double[]){1, 2, 3});	 /* three real roots */
	check_roots(3, (long double[]){-1, 0, 1e5}); /* spread */
	check_roots(3, (long double[]){2, 2, 9});	 /* double root */
	check_roots(3, (long double[]){4, 4, 4});	 /* triple root */
	check_roots(4, (long double[]){1, 2, 3, 4});
	check_roots(4, (long double[]){0, 0, 1, 1});
	check_roots(4, (long double[]){-5, 1e3, 2e3, 7});
	check_roots(4, (long double[]){-2, -1, 1, 2}); /* biquadratic */

	long double c[TRAHRHE_MAX_DEGREE + 1], r[TRAHRHE_MAX_DEGREE];

	/* (x - 2)(x^2 + 1): one real root */
	c[0] = -2, c[1] = 1, c[2] = -2, c[3] = 1;
	CHECK(trahrhe_real_roots(3, c, r) == 1 && fabsl(r[0] - 2) < 1e-12L);

	/* x^2 + 1: none */
	c[0] = 1, c[1] = 0, c[2] = 1;
	CHECK(trahrhe_real_roots(2, c, r) == 0);

	/* zero leading coefficients lower the degree */
	c[0] = -6, c[1] = 2, c[2] = 0, c[3] = 0, c[4] = 0;
	CHECK(trahrhe_real_roots(4, c, r) == 1 && r[0] == 3);

	/* constant: no root */
	c[0] = 5, c[1] = 0, c[2] = 0;
	CHECK(trahrhe_real_roots(2, c, r) == 0);

	/*
	 * As in a generated closed form: the first rank of i in a tetrahedron is
	 * i^3/6 + i^2/2 + i/3 + 1. Every rank between it and the next one must
	 * give back i.
	 */
	for (long i = 1; i < 300000; i += 997) {
		long double li = i;
		long double first = li * li * li / 6 + li * li / 2 + li / 3 + 1;
		long double next = (li + 1) * (li + 1) * (li + 1) / 6 +
						   (li + 1) * (li + 1) / 2 + (li + 1) / 3 + 1;
		const long double pcs[] = {first, first + 1, next - 1};
		for (size_t p = 0; p < 3; p++) {
			long double poly[4] = {1 - pcs[p], 1.0L / 3, 1.0L / 2, 1.0L / 6};
			int n = trahrhe_real_roots(3, poly, r);
			bool found = false;
			for (int k = 0; k < n; k++) {
				found = found || trahrhe_root_floor(3, poly, r[k]) == li;
			}
			if (!found) {
				fprintf(stderr, "tetrahedron: i = %ld, pc = %.0Lf not found\n",
						i, pcs[p]);
				failures++;
			}
		}
	}

	if (failures > 0) {
		fprintf(stderr, "%d check(s) failed\n", failures);
		return 1;
	}
	return 0;
}
