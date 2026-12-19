/**
 * @file
 * The barvinok counter (see count.h)
 */
#include <barvinok/isl.h>

#include <trahrhe/count/count.h>

__isl_give isl_pw_qpolynomial *
trahrhe_set_card_barvinok(__isl_take isl_set *set) {
	return isl_set_card(set);
}
