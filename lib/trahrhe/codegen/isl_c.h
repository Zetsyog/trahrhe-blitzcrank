#ifndef TRAHRHE_CODEGEN_ISL_C_H
#define TRAHRHE_CODEGEN_ISL_C_H

/*
 * isl objects printed as C, one piece at a time.
 *
 * isl has no public C printer for sets: their C text is only produced inside
 * a piecewise object ("(set) ? (value) : ... 0"). trahrhe_set_to_c() prints a
 * single-piece wrapper and removes the known prefix and suffix, checking
 * them, so the text of every condition is exactly the one isl prints inline.
 */

#include <stdbool.h>
#include <stddef.h>

#include <isl/aff.h>
#include <isl/ast.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * All strings are malloc'd (free()), NULL on error after a message.
 */

/**
 * @brief A quasi-polynomial as C.
 * @param qp The quasi-polynomial.
 * @return The C expression.
 */
char *trahrhe_qp_to_c(__isl_keep isl_qpolynomial *qp);

/**
 * @brief A fold (min or max of quasi-polynomials) as C.
 * @param fold The fold.
 * @return The C expression.
 */
char *trahrhe_fold_to_c(__isl_keep isl_qpolynomial_fold *fold);

/**
 * @brief Condition of a piece, as printed by isl inside "(...) ? "
 * @param set Domain of the piece.
 * @return The C condition, "" for the universe.
 */
char *trahrhe_set_to_c(__isl_keep isl_set *set);

/** @brief One piece of a piecewise object, printed as C. */
typedef struct {
	char *cond; /**< NULL when the value holds on the whole domain */
	char *value;
} trahrhe_c_piece_t;

typedef struct {
	size_t n;
	trahrhe_c_piece_t *p;
} trahrhe_c_pieces_t;

/**
 * @brief Pieces of a pw_qpolynomial (or fold) as C. As isl prints it, a
 * pw object with no piece is a single unconditional "0", and a single piece
 * on the universe is a single unconditional value.
 * @param pwqp The piecewise quasi-polynomial.
 * @param out Filled with the pieces, to be cleared with
 * trahrhe_c_pieces_clear().
 * @return 0 on success, -1 on error (and *out is empty).
 */
int trahrhe_pw_qp_to_c_pieces(__isl_keep isl_pw_qpolynomial *pwqp,
							  trahrhe_c_pieces_t *out);

/**
 * @brief Pieces of a pw_qpolynomial_fold as C, as trahrhe_pw_qp_to_c_pieces().
 * @param pwf The piecewise fold.
 * @param out Filled with the pieces, to be cleared with
 * trahrhe_c_pieces_clear().
 * @return 0 on success, -1 on error (and *out is empty).
 */
int trahrhe_pw_fold_to_c_pieces(__isl_keep isl_pw_qpolynomial_fold *pwf,
								trahrhe_c_pieces_t *out);

/**
 * @brief Free the strings of the pieces and empty the list.
 * @param pieces The pieces.
 */
void trahrhe_c_pieces_clear(trahrhe_c_pieces_t *pieces);

/**
 * @brief The same in isl's own format (as in isl_pw_qpolynomial_to_str): value
 * ("[i, j] -> " included when the domain has dimensions) and condition of
 * each piece. The parameters, braces and separators are not included.
 * @param pwqp The piecewise quasi-polynomial.
 * @param out Filled with the pieces, to be cleared with
 * trahrhe_c_pieces_clear().
 * @return 0 on success, -1 on error (and *out is empty).
 */
int trahrhe_pw_qp_to_isl_pieces(__isl_keep isl_pw_qpolynomial *pwqp,
								trahrhe_c_pieces_t *out);

/**
 * @brief The C expression isl prints for pa (built as isl_printer_print_pw_aff
 * does in C format).
 * @param pa The piecewise affine expression.
 * @return The AST expression, NULL on error.
 */
__isl_give isl_ast_expr *trahrhe_pw_aff_to_ast(__isl_keep isl_pw_aff *pa);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* TRAHRHE_CODEGEN_ISL_C_H */
