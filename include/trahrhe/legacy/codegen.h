#ifndef TRAHRHE_GENERATE_HEADER_H
#define TRAHRHE_GENERATE_HEADER_H

#include "math.h"

#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <isl/printer.h>

#define TRAHRHE_POLYNOMIAL_TYPE_EHRHART 0
#define TRAHRHE_POLYNOMIAL_TYPE_RANKING 1

// Replace "rep" substring from "orig" string with "with" substring
char *str_replace(char *orig, const char *rep, const char *with);

// Convert the ISL string format into a valid C condition
char *isl_str_condition_to_c_str_condition(char *input_isl_str_condition);

// Convert the ISL string format into a valid long int C calculation
char *isl_str_qpolynomial_to_c_str_calculation(char *input_isl_str_qpolynomial);

char *isl_str_to_c_str_calculation(char *input_isl_str);

// Convert an isl_pw_qpolynomial into a string C function
int isl_pw_qpolynomial_to_c_function_str(
	isl_pw_qpolynomial *input_pw_qpolynomial, isl_set *input_set,
	int function_type, FILE *input_header_file);

// Convert a isl_pw_multi_aff into a string C function that returns the
// lexicographical min or max
int isl_lex_pw_multi_aff_to_c_function_str(isl_set *input_set,
										   isl_pw_multi_aff *input_pw_multi_aff,
										   char *function_name,
										   FILE *input_header_file);

int isl_pw_aff_to_c_if_statement(isl_pw_aff *input_pw_aff,
								 FILE *input_header_file, const char *var_name);

int isl_set_to_c_dichotomic_function_str(isl_set *input_set,
										 FILE *input_header_file,
										 unsigned mode);

isl_stat printfbs(__isl_take isl_basic_set *bset, void *user);

isl_stat pw_qpolynomial_piece_pcminmax(__isl_take isl_set *set,
									   __isl_take isl_qpolynomial *qp,
									   void *user);

int isl_pw_qpolynomial_to_c_pcminmax_functions_str(
	isl_pw_qpolynomial *input_pw_qpolynomial, FILE *input_header_file,
	unsigned input_tiling_level, unsigned mode);

int isl_set_and_trahrhe_expressions_to_c_function_str(isl_set *input_set,
													  char *trahrhe_expressions,
													  FILE *input_header_file,
													  unsigned mode);

// Generate the trahrhe_header.h file from the domaine, Ehrhart polynomial and
// ranking polynomial
int generate_header(isl_set *input_set, isl_pw_qpolynomial *input_ehrhart,
					isl_pw_qpolynomial *input_ranking,
					isl_pw_qpolynomial *input_pcmin,
					isl_pw_qpolynomial *input_pcmax, char **trahrhe_expressions,
					char *output_file);

// Generate the trahrhe_tiling_header.h file from the domains, Ehrhart
// polynomials and ranking polynomials
int generate_tiling_header(
	isl_set *input_set, isl_pw_qpolynomial *input_ehrhart,
	isl_pw_qpolynomial *input_ranking, isl_pw_qpolynomial *input_pcmin,
	isl_pw_qpolynomial *input_pcmax, isl_set **input_tiling_set,
	isl_pw_qpolynomial **input_tiling_ehrhart,
	isl_pw_qpolynomial **input_tiling_ranking,
	isl_pw_qpolynomial **input_tiling_pcmin,
	isl_pw_qpolynomial **input_tiling_pcmax, int input_tiling_level,
	char **trahrhe_expressions, char *output_file);

// Proper print to display every isl_pw_qpolynomial case
void print_pw_qpolynomial(isl_pw_qpolynomial *input_pw_qpolynomial,
						  int polynomial_type);

// Proper print to display the Trahrhe expressions
void print_trahrhe_expressions(char **trahrhe_expressions, isl_set *set,
							   int nb_var);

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

#endif
