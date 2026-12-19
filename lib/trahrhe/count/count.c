/**
 * @file
 * The counter selected at build time (see count.h)
 */
#include <trahrhe/count/count.h>

__isl_give isl_pw_qpolynomial *trahrhe_set_card(__isl_take isl_set *set) {
#ifdef TRAHRHE_COUNT_INTERP
	return trahrhe_set_card_interp(set);
#else
	return trahrhe_set_card_barvinok(set);
#endif
}
