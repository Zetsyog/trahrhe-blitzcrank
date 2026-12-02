#ifndef TRAHRHE_MATH_H
#define TRAHRHE_MATH_H

#include <barvinok/barvinok.h> // For Barvinok functions and types
#include <barvinok/isl.h>
#include <isl/aff.h>
#include <isl/constraint.h>
#include <isl/ctx.h> // For ISL context
#include <isl/id.h>
#include <isl/map.h>
#include <isl/obj.h>
#include <isl/set.h>
#include <isl/space.h>
#include <isl/union_set.h>
#include <isl/val.h>
#include <stdbool.h>
#include <sys/types.h>
#include <unistd.h>

#include <trahrhe/trahrhe.h>

#ifdef __cplusplus
extern "C" {
#endif

int trahrhe_count_chars(char *s, char c);

// Cardinality - iscc card equivalent, returns Ehrhart polynomials
isl_pw_qpolynomial *card(isl_set *input_set);

isl_stat rename_constraint_var(__isl_take isl_constraint *c, void *user);

isl_stat rename_constraint_var_set(__isl_take isl_basic_set *bset, void *user);

// Transform isl_set to get ranking polynomials from card
__isl_give isl_set *
transform_domain_for_ranking_polynomials(__isl_take isl_set *input_set);

// Duplicate every constraint involving isl_dim_set[user->out_pos] for the lbx
// and ubx (meant to be used in isl_set_foreach_constraint)
isl_stat process_constraint_for_bound(__isl_take isl_constraint *c, void *user);

isl_stat process_constraint_for_bound_set(__isl_take isl_basic_set *bset,
										  void *user);

// Duplicate every constraint for the new displaced variable (meant to be used
// in isl_set_foreach_constraint)
isl_stat duplicate_moved_var_constraint(__isl_take isl_constraint *c,
										void *user);

isl_stat duplicate_moved_var_constraint_set(__isl_take isl_basic_set *bset,
											void *user);

isl_stat add_bound_constraint(__isl_take isl_basic_set *bset, void *user);

// Transform isl_set to get the computation done on another dimension
__isl_give isl_set *
transform_domain_for_tiling_level(__isl_take isl_set *input_set,
								  int tiling_level);

isl_stat test_piece(__isl_take isl_set *set, __isl_take isl_qpolynomial *qp,
					void *user);

isl_pw_qpolynomial *transform_ranking_polynomials_for_pc_minmax(
	__isl_take isl_set *input_set,
	__isl_take isl_pw_qpolynomial *ranking_pw_qpolynomial, int mode);

isl_stat solve_qpolynomial(__isl_take isl_set *set,
						   __isl_take isl_qpolynomial *qp, void *user);

trahrhe_expr_t *transform_ranking_polynomials_into_trahrhe_expressions(
	__isl_take isl_set *input_set,
	__isl_keep isl_pw_qpolynomial *ranking_pw_qpolynomial, int dimension,
	size_t tiling_level, bool *error);

typedef struct {
	int out_pos; // Position of the isl_dim_out
	int nb_param;
	isl_set *input_set;
} constraint_data_set;

typedef struct {
	int out_pos; // Position of the isl_dim_out
	int nb_param;
	isl_basic_set *input_basic_set;
} constraint_data_basic_set;

typedef struct {
	int orig_nb_param;
	int nb_var;
	isl_set *input_set;
} rename_data_set;

typedef struct {
	int orig_nb_param;
	int nb_var;
	isl_basic_set *input_basic_set;
} rename_data_basic_set;

typedef struct {
	int tiling_level;
	int nb_param;
	isl_set *input_set;
	isl_set *orig_set;
} bound_data;

typedef struct {
	char *dim_declare_list;
	char *dim_set_list;
	char *main_var;
	char *main_vars;
	int orig_nb_set;
	int orig_nb_param;
	int dimension;
	size_t tile_level;
	/* pieces computed so far */
	trahrhe_expr_t *expr;
	/* set when an expression could not be computed */
	bool error;
} trahrhe_solve_data;

typedef struct {
	size_t tiling_level;
	isl_size orig_nb_param;
	isl_pw_qpolynomial *decomposed_qp;
} DataForRankingPolOnChambers;

typedef struct {
	isl_set *domain;
	isl_qpolynomial *original_qp;
	isl_pw_qpolynomial *result;
} DataForChamberDecomposition;

typedef struct {
	char MODE; // 0=min, 1=max
	char const *param;
	isl_set *input_set;
	isl_set *output_set;
} DataForUnion;

#ifdef __cplusplus
} // extern "C"
#endif

#endif // TRAHRHE_MATH_H
