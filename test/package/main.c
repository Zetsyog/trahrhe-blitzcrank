#include <stdio.h>
#include <stdlib.h>

#include <trahrhe/trahrhe.h>

int main(void) {
	trahrhe_context_t *ctx = trahrhe_context_alloc();
	if (ctx == NULL) {
		return EXIT_FAILURE;
	}
	trahrhe_context_set_verbosity(ctx, TRAHRHE_VERBOSITY_NONE);
	if (trahrhe_context_parse_input_domain(
			ctx, "[N] -> { [i, j] : 0 <= i < N and 0 <= j <= i }") != 0) {
		return EXIT_FAILURE;
	}
	size_t n = 0;
	isl_pw_qpolynomial **ehrhart = trahrhe_get_ehrhart_polynomials(ctx, &n);
	int ok = ehrhart != NULL && n == 1;
	printf("trahrhe %s: Ehrhart polynomial %s\n", TRAHRHE_VERSION_STR,
		   ok ? "computed" : "FAILED");
	trahrhe_context_free(ctx);
	return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
