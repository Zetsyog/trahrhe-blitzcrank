#ifndef TRAHRHE_GENERATE_HEADER_H
#define TRAHRHE_GENERATE_HEADER_H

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

#include <trahrhe/trahrhe.h>

#define TRAHRHE_FUN_TYPE_EHRHART 0
#define TRAHRHE_FUN_TYPE_RANKING 1
#define TRAHRHE_FUN_TYPE_TILING_EHRHART 2
#define TRAHRHE_FUN_TYPE_TILING_RANKING 3

#ifdef __cplusplus
extern "C" {
#endif

// Convert an isl_pw_qpolynomial into a string C function
int isl_pw_qpolynomial_to_c_function_str(
	__isl_keep isl_pw_qpolynomial *input_pw_qpolynomial,
	__isl_keep isl_set *input_set, int function_type, FILE *input_header_file);

// Convert the MAXIMUM of a tiling Ehrhart pw_qpolynomial over width-1 bands
// (lb<dim> == ub<dim>) into a C function string, using barvinok's `ub`.
int isl_pw_qpolynomial_max_to_c_function_str(
	__isl_keep isl_pw_qpolynomial *input_pw_qpolynomial,
	__isl_keep isl_set *input_set, int nb_prog_param, FILE *input_header_file);

// Convert a isl_pw_multi_aff into a string C function that returns the
// lexicographical min or max
int isl_lex_pw_multi_aff_to_c_function_str(
	__isl_keep isl_set *input_set,
	__isl_keep isl_pw_multi_aff *input_pw_multi_aff, char *function_name,
	FILE *input_header_file);

int isl_pw_aff_to_c_if_statement(__isl_keep isl_pw_aff *input_pw_aff,
								 FILE *input_header_file, const char *var_name);

int isl_set_to_c_dichotomic_function_str(__isl_keep isl_set *input_set,
										 FILE *input_header_file,
										 unsigned mode);

int isl_set_and_trahrhe_expressions_to_c_function_str(
	__isl_keep isl_set *input_set, const trahrhe_expr_t *expr,
	FILE *input_header_file, unsigned mode);

// Generate the trahrhe_header.h file from the domaine, Ehrhart polynomial and
// ranking polynomial
int generate_header(isl_set *input_set, isl_pw_qpolynomial *input_ehrhart,
					isl_pw_qpolynomial *input_ranking,
					const trahrhe_expr_list_t *trahrhe_expressions,
					FILE *output_file);

// Generate the trahrhe_tiling_header.h file from the domains, Ehrhart
// polynomials and ranking polynomials
int generate_tiling_header(isl_set *input_set,
						   isl_pw_qpolynomial *input_ehrhart,
						   isl_pw_qpolynomial *input_ranking,
						   isl_set **input_tiling_set,
						   isl_pw_qpolynomial **input_tiling_ehrhart,
						   isl_pw_qpolynomial **input_tiling_ranking,
						   int input_tiling_level,
						   const trahrhe_expr_list_t *trahrhe_expressions,
						   FILE *output_file, int gen_header_level);

// Proper print to display every isl_pw_qpolynomial case
void print_pw_qpolynomial(FILE *fd, isl_pw_qpolynomial *input_pw_qpolynomial,
						  int polynomial_type);

// Proper print to display the Trahrhe expressions
void print_trahrhe_expressions(FILE *fd,
							   const trahrhe_expr_list_t *trahrhe_expressions,
							   __isl_keep isl_set *set, int nb_var);

typedef struct {
	unsigned mode; // min or max
	unsigned tiling_level;
	int count;
	FILE *input_header_file;
} pcminmax_function_data;

typedef struct {
	isl_qpolynomial *qp;
	FILE *input_header_file;
} pcminmax_or_data;

#ifdef __cplusplus
} // extern "C"
#endif

#endif
