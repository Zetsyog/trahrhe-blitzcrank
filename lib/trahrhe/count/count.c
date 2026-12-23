/**
 * @file
 * The counter selected at build time (see count.h)
 */
#include <trahrhe/count/count.h>

__isl_give isl_pw_qpolynomial *trahrhe_set_card(__isl_take isl_set *set) {
#if defined(TRAHRHE_COUNT_INTERP)
	return trahrhe_set_card_interp(set);
#elif defined(TRAHRHE_COUNT_POLYLIB)
	return trahrhe_set_card_polylib(set);
#else
	return trahrhe_set_card_barvinok(set);
#endif
}
