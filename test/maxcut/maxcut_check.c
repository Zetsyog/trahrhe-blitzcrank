/**
 * @file
 * maxcut_check DOMAIN HEADER DRIVER
 *
 * Writes HEADER with trahrhe_generate_maxcut_header() (function
 * max_cut_volume), and DRIVER, a C program that includes HEADER and checks
 * max_cut_volume(params..., b, t) against the values enumerated here with
 * isl, for every slice b, for parameters in PARAM_VALUES and t in T_VALUES.
 * The driver prints the mismatches and exits with 1 if there is one.
 */
#include <stdio.h>
#include <stdlib.h>

#include <isl/ctx.h>
#include <isl/point.h>
#include <isl/set.h>
#include <isl/val.h>

#include <trahrhe/trahrhe.h>

static const long PARAM_VALUES[] = {1, 2, 3, 5, 8};
static const long T_VALUES[] = {1, 2, 3, 5};
#define NB_PARAM_VALUES (sizeof(PARAM_VALUES) / sizeof(PARAM_VALUES[0]))
#define NB_T_VALUES (sizeof(T_VALUES) / sizeof(T_VALUES[0]))

typedef struct {
	long *x1, *x2;
	size_t n, cap;
} points_t;

static isl_stat visit(__isl_take isl_point *pt, void *user) {
	points_t *p = user;
	if (p->n == p->cap) {
		p->cap = p->cap > 0 ? 2 * p->cap : 256;
		p->x1 = realloc(p->x1, p->cap * sizeof(long));
		p->x2 = realloc(p->x2, p->cap * sizeof(long));
		if (p->x1 == NULL || p->x2 == NULL) {
			isl_point_free(pt);
			return isl_stat_error;
		}
	}
	isl_val *a = isl_point_get_coordinate_val(pt, isl_dim_set, 0);
	isl_val *b = isl_point_get_coordinate_val(pt, isl_dim_set, 1);
	p->x1[p->n] = isl_val_get_num_si(a);
	p->x2[p->n] = isl_val_get_num_si(b);
	p->n++;
	isl_val_free(a);
	isl_val_free(b);
	isl_point_free(pt);
	return isl_stat_ok;
}

/**
 * @brief One "check(...)" line per slice of the domain at these parameters
 * @param f Stream the lines are written to.
 * @param dom The domain.
 * @param param Values of the parameters.
 * @param np Number of parameters.
 * @return 0 on success, -1 on error.
 */
static int write_checks(FILE *f, __isl_keep isl_set *dom, const long *param,
						int np) {
	isl_set *s = isl_set_copy(dom);
	for (int i = 0; i < np; i++) {
		s = isl_set_fix_si(s, isl_dim_param, i, param[i]);
	}
	points_t p = {0};
	isl_stat st = isl_set_foreach_point(s, &visit, &p);
	isl_set_free(s);
	if (st < 0) {
		free(p.x1);
		free(p.x2);
		return -1;
	}
	if (p.n == 0) {
		return 0;
	}
	long x1min = p.x1[0], x1max = p.x1[0], x2min = p.x2[0], x2max = p.x2[0];
	for (size_t k = 1; k < p.n; k++) {
		x1min = p.x1[k] < x1min ? p.x1[k] : x1min;
		x1max = p.x1[k] > x1max ? p.x1[k] : x1max;
		x2min = p.x2[k] < x2min ? p.x2[k] : x2min;
		x2max = p.x2[k] > x2max ? p.x2[k] : x2max;
	}
	long width = x2max - x2min + 1;
	long *col = calloc((size_t)width, sizeof(long));
	for (size_t it = 0; it < NB_T_VALUES; it++) {
		long t = T_VALUES[it];
		for (long b = 0; x1min + b * t <= x1max; b++) {
			long lo = x1min + b * t;
			for (long k = 0; k < width; k++) {
				col[k] = 0;
			}
			for (size_t k = 0; k < p.n; k++) {
				if (p.x1[k] >= lo && p.x1[k] < lo + t) {
					col[p.x2[k] - x2min]++;
				}
			}
			/* largest sum of t consecutive columns */
			long best = 0, run = 0;
			for (long k = 0; k < width; k++) {
				run += col[k] - (k >= t ? col[k - t] : 0);
				best = run > best ? run : best;
			}
			fprintf(f, "\tcheck(max_cut_volume(");
			for (int i = 0; i < np; i++) {
				fprintf(f, "%ldL, ", param[i]);
			}
			fprintf(f, "%ldL, %ldL), %ldL, \"", b, t, best);
			for (int i = 0; i < np; i++) {
				fprintf(f, "%s%ld", i > 0 ? "," : "", param[i]);
			}
			fprintf(f, " b=%ld t=%ld\");\n", b, t);
		}
	}
	free(col);
	free(p.x1);
	free(p.x2);
	return 0;
}

int main(int argc, char **argv) {
	if (argc != 4) {
		fprintf(stderr, "usage: %s DOMAIN HEADER DRIVER\n", argv[0]);
		return 2;
	}
	trahrhe_context_t *ctx = trahrhe_context_alloc();
	trahrhe_context_set_verbosity(ctx, TRAHRHE_VERBOSITY_ERROR);
	if (trahrhe_context_parse_input_domain(ctx, argv[1]) != 0) {
		trahrhe_context_free(ctx);
		return 1;
	}
	FILE *h = fopen(argv[2], "w");
	int rc = h != NULL
				 ? trahrhe_generate_maxcut_header(ctx, h, "max_cut_volume")
				 : -1;
	if (h != NULL && fclose(h) != 0) {
		rc = -1;
	}
	if (rc != 0) {
		fprintf(stderr, "failed to generate %s\n", argv[2]);
		trahrhe_context_free(ctx);
		return 1;
	}

	isl_set *dom = trahrhe_context_get_input_domain(ctx);
	int np = isl_set_dim(dom, isl_dim_param);
	FILE *f = fopen(argv[3], "w");
	if (f == NULL) {
		isl_set_free(dom);
		trahrhe_context_free(ctx);
		return 1;
	}
	fprintf(f,
			"#include <stdio.h>\n"
			"#include \"%s\"\n"
			"static int failures = 0, checks = 0;\n"
			"static void check(long got, long want, const char *what) {\n"
			"\tchecks++;\n"
			"\tif (got != want) {\n"
			"\t\tif (failures++ < 20)\n"
			"\t\t\tprintf(\"mismatch at %%s: got %%ld, want %%ld\\n\", what, "
			"got, want);\n"
			"\t}\n"
			"}\n"
			"int main(void) {\n",
			argv[2]);

	/* every combination of PARAM_VALUES for the np parameters */
	long *param = calloc((size_t)np + 1, sizeof(long));
	size_t *idx = calloc((size_t)np + 1, sizeof(size_t));
	rc = 0;
	for (;;) {
		for (int i = 0; i < np; i++) {
			param[i] = PARAM_VALUES[idx[i]];
		}
		if (write_checks(f, dom, param, np) != 0) {
			rc = 1;
			break;
		}
		int i = 0;
		while (i < np && ++idx[i] == NB_PARAM_VALUES) {
			idx[i++] = 0;
		}
		if (i == np) {
			break;
		}
	}
	fprintf(f, "\tprintf(\"%%d checks, %%d mismatches\\n\", checks, "
			   "failures);\n"
			   "\treturn failures != 0 || checks == 0;\n"
			   "}\n");
	free(param);
	free(idx);
	isl_set_free(dom);
	if (fclose(f) != 0) {
		rc = 1;
	}
	trahrhe_context_free(ctx);
	return rc;
}
