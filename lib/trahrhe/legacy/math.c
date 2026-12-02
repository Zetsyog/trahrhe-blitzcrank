#if (defined(__cplusplus) && __cplusplus >= 201103L)
#include <cstddef>
/* C2x/C23 or later? */
#elif (defined(__STDC__) && defined(__STDC_VERSION__) &&                       \
	   (__STDC_VERSION__ >= 202300L))
#include <stddef.h> /* nullptr_t */
/* pre C23, pre C++11 or non-standard */
#else
#ifndef nullptr
#define nullptr NULL
#endif // nullptr
#endif // __STDC_VERSION__

#include <assert.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/aff.h>
#include <isl/constraint.h>
#include <isl/ctx.h>
#include <isl/ilp.h>
#include <isl/local_space.h>
#include <isl/map_type.h>
#include <isl/polynomial.h>
#include <isl/polynomial_type.h>
#include <isl/printer.h>
#include <isl/printer_type.h>
#include <isl/set.h>
#include <isl/space_type.h>
#include <isl/val.h>
#include <isl/val_type.h>
#include <isl/vertices.h>

#include <trahrhe/expr.h>
#include <trahrhe/internal.h>
#include <trahrhe/legacy/math.h>
#include <trahrhe/util.h>

// Duplicate all constraints for the new prime dims except modulo constraints
// (meant to be used in isl_basic_set_foreach_constraint)
isl_stat rename_constraint_var(__isl_take isl_constraint *c, void *user) {
	rename_data_basic_set *data = (rename_data_basic_set *)user;

	isl_val *c_dim_out_val;
	bool is_modified = false;
	int nb_involved_dim = 0;
	int pos_dim_out_mod = -1;
	isl_ctx *ctx = isl_constraint_get_ctx(c);

	if (isl_constraint_involves_dims(c, isl_dim_param, 0,
									 data->orig_nb_param)) {
		nb_involved_dim += 1;
	}

	// Copy each constraint that uses at least one var and switch those var for
	// their prime version
	for (int i = 0; i < data->nb_var; i++) {
		// The equality check is to avoid copying the modulo
		// constraint that would create incorrect equalities
		if (isl_constraint_involves_dims(c, isl_dim_out, i, 1)) {
			c_dim_out_val =
				isl_constraint_get_coefficient_val(c, isl_dim_out, i);
			c = isl_constraint_set_coefficient_val(
				c, isl_dim_param, data->orig_nb_param + i, c_dim_out_val);
			c = isl_constraint_set_coefficient_si(c, isl_dim_out, i, 0);
		}

		if (!isl_constraint_is_equality(c)) {
			is_modified = true;
		} else {
			nb_involved_dim += 1;
			pos_dim_out_mod = i;
		}

		if (nb_involved_dim > 1) {
			is_modified = true;
		}
	}

	if (is_modified) {
		data->input_basic_set = isl_basic_set_add_constraint(
			data->input_basic_set, isl_constraint_copy(c));
	} else {
		if (nb_involved_dim == 1) {
			isl_val *mod;
			isl_val *res;
			isl_set *set =
				isl_set_from_basic_set(isl_basic_set_copy(data->input_basic_set));
			isl_stat is_ok =
				isl_set_dim_residue_class_val(set, pos_dim_out_mod, &mod, &res);
			isl_set_free(set);
			if (is_ok == isl_stat_ok && isl_val_gt_si(mod, 1) &&
				isl_constraint_is_equality(c)) {
				char *bset_str = isl_basic_set_to_str(data->input_basic_set);
				char *mod_str = isl_val_to_str(mod);
				char *res_str = isl_val_to_str(res);
				const char *dim_name_str = isl_basic_set_get_dim_name(
					data->input_basic_set, isl_dim_param,
					data->orig_nb_param + pos_dim_out_mod);

				size_t addmod_len = strlen(bset_str) + strlen(mod_str) +
									strlen(res_str) + strlen(dim_name_str) + 32;
				char *addmodstr = calloc(addmod_len, sizeof(char));
				if (addmodstr == nullptr) {
					fprintf(stderr, "Error: Failed to allocate memory\n");
					exit(EXIT_FAILURE);
				}
				// remove the last '}' of the string
				bset_str[strlen(bset_str) - 1] = '\0';

				snprintf(addmodstr, addmod_len, "%s and ((%s) mod %s=%s)}",
						 bset_str, dim_name_str, mod_str, res_str);

				if (data->input_basic_set) {
					isl_basic_set_free(data->input_basic_set);
				}
				data->input_basic_set =
					isl_basic_set_read_from_str(ctx, addmodstr);

				isl_val_free(mod);
				isl_val_free(res);
				free(bset_str);
				free(mod_str);
				free(res_str);
				free(addmodstr);
			}
		}
	}

	isl_constraint_free(c);

	return isl_stat_ok;
}

// Duplicate modulo constraints for the new prime dims and call
// rename_constraint_var (meant to be used in isl_set_foreach_basic_set)
isl_stat rename_constraint_var_set(__isl_take isl_basic_set *bset, void *user) {
	rename_data_set *data_set = (rename_data_set *)user;

	rename_data_basic_set data_basic_set = {
		data_set->orig_nb_param, data_set->nb_var, isl_basic_set_copy(bset)};

	isl_basic_set_foreach_constraint(bset, rename_constraint_var,
									 &data_basic_set);

	isl_set *set = isl_set_from_basic_set(data_basic_set.input_basic_set);

	data_set->input_set = isl_set_union(data_set->input_set, set);

	isl_basic_set_free(bset);

	return isl_stat_ok;
}

// Transform isl_set to get ranking polynomials from card
__isl_give isl_set *
transform_domain_for_ranking_polynomials(__isl_take isl_set *input_set) {

	isl_set *transformed_set = isl_set_copy(input_set);

	isl_size nb_var = isl_set_dim(transformed_set, isl_dim_out);
	isl_size nb_param = isl_set_dim(transformed_set, isl_dim_param);

	if (nb_var <= 0) {
		isl_set_free(transformed_set);
		isl_set_free(input_set);
		return nullptr;
	}

	// Add the dim var to the dim param (automatically transform the dim var
	// into their prime version)
	transformed_set = isl_set_add_dims(transformed_set, isl_dim_param, nb_var);

	for (int i = 0; i < nb_var; i++) {
		transformed_set = isl_set_set_dim_name(
			transformed_set, isl_dim_param, (i + nb_param),
			isl_set_get_dim_name(transformed_set, isl_dim_out, i));
	}

	// --- CORRECTIF : decouplage des facettes ---
	// L'ancienne version dupliquait les contraintes par basic set
	// (isl_set_foreach_basic_set + rename_constraint_var_set), ce qui
	// couplait le point prime (x',y',z') a la facette du point de
	// reference (x,y,z) pour les domaines non convexes (bornes max/min).
	// On construit ici le domaine prime D' COMPLET (toutes facettes) et on
	// l'intersecte avec D, sans boucle par basic set.

	int np0 = isl_set_dim(input_set, isl_dim_param); // nb params originaux
	int nv0 = isl_set_dim(input_set, isl_dim_out);	 // nb variables (nb_var)

	// D_prime : copie de input_set dont les variables (out) sont deplacees
	// vers les params, aux positions np0 .. np0+nv0-1 (= positions des
	// params primes ajoutes lignes 184-190, meme ordre).
	isl_set *D_prime = isl_set_copy(input_set);
	D_prime =
		isl_set_move_dims(D_prime, isl_dim_param, np0, isl_dim_out, 0, nv0);
	// D_prime n'a plus de dim out ; ses contraintes portent sur les params
	// primes, sur tout le domaine (toutes facettes).

	// according to __isl_take indication
	isl_set_free(input_set);

	// Intersecte : transformed_set porte D sur les out dims (x,y,z) ;
	// D_prime porte D sur les params primes. Le resultat est D x D',
	// sans couplage de facette.
	transformed_set = isl_set_intersect_params(transformed_set, D_prime);

	// Add lexicographical constraints
	// Create a list of set to later union them (to have an OR operator)
	isl_set *new_transformed_set[nb_var];
	for (int i = 0; i < nb_var; i++) {
		new_transformed_set[i] = isl_set_copy(transformed_set);
	}

	// transformed_set no longer needed
	isl_set_free(transformed_set);

	isl_local_space *ls =
		isl_local_space_from_space(isl_set_get_space(new_transformed_set[0]));

	// Iterate over variables to add lexicographical constraints to each
	// basic of the list
	for (int i = 0; i < nb_var; i++) {
		// Create constraints for vars[i] and vars[i]' (e.g., i and i')
		for (int j = 0; j <= i; j++) {
			isl_constraint *c;

			if (j < i) {
				// Add equality constraint: vars[j]' ==
				// vars[j]
				c = isl_constraint_alloc_equality(isl_local_space_copy(ls));
				c = isl_constraint_set_coefficient_si(c, isl_dim_out, j,
													  -1); // vars[j]'
				c = isl_constraint_set_coefficient_si(c, isl_dim_param,
													  nb_param + j,
													  1); // vars[j]
				new_transformed_set[i] =
					isl_set_add_constraint(new_transformed_set[i], c);
			} else {
				if (i == (nb_var - 1)) {
					// Add inequality constraint:
					// vars[i]' <= vars[i] for the last one
					c = isl_constraint_alloc_inequality(
						isl_local_space_copy(ls));
					c = isl_constraint_set_coefficient_si(c, isl_dim_out, j,
														  -1); // vars[i]'
					c = isl_constraint_set_coefficient_si(c, isl_dim_param,
														  nb_param + j,
														  1); // vars[i]
					new_transformed_set[i] =
						isl_set_add_constraint(new_transformed_set[i], c);
				} else {
					// Add inequality constraint:
					// vars[i]' < vars[i]
					c = isl_constraint_alloc_inequality(
						isl_local_space_copy(ls));
					c = isl_constraint_set_coefficient_si(c, isl_dim_out, j,
														  -1); // vars[i]'
					c = isl_constraint_set_coefficient_si(c, isl_dim_param,
														  nb_param + j,
														  1); // vars[i]
					c = isl_constraint_set_constant_si(
						c,
						-1); // Offset by -1 to achieve
							 // strict < (i0 <= i - 1)
					new_transformed_set[i] =
						isl_set_add_constraint(new_transformed_set[i], c);
				}
			}
		}
	}

	isl_local_space_free(ls);

	// Union set into one set to assemble the lexicographic constraints
	isl_set *return_set = new_transformed_set[0];

	for (int i = 1; i < nb_var; i++) {
		return_set = isl_set_union(return_set, new_transformed_set[i]);
	}

	return return_set;
}

// Duplicate every constraint involving isl_dim_set[user->out_pos] for the lbx
// and ubx (meant to be used in isl_set_foreach_constraint)
isl_stat process_constraint_for_bound(__isl_take isl_constraint *c,
									  void *user) {
	constraint_data_basic_set *data = (constraint_data_basic_set *)user;

	bool involves_other_vars = false;

	involves_other_vars =
		isl_constraint_involves_dims(c, isl_dim_set, 0, data->out_pos) ||
		isl_constraint_involves_dims(c, isl_dim_set, data->out_pos + 1,
									 isl_constraint_dim(c, isl_dim_set) -
										 data->out_pos - 1);

	for (int i = 0; i < data->out_pos + 1; i++) {
		if (isl_constraint_is_lower_bound(c, isl_dim_set, i) &&
			!isl_constraint_is_equality(c) && !involves_other_vars) {
			struct isl_constraint *c_lb = isl_constraint_copy(c);

			isl_val *c_dim_set_val1 =
				isl_constraint_get_coefficient_val(c, isl_dim_set, i);
			c_lb = isl_constraint_set_coefficient_val(
				c_lb, isl_dim_param, (data->nb_param + (i)*2), c_dim_set_val1);
			c_lb = isl_constraint_set_coefficient_si(c_lb, isl_dim_set, i, 0);

			data->input_basic_set =
				isl_basic_set_add_constraint(data->input_basic_set, c_lb);
		} else {
			if (isl_constraint_is_upper_bound(c, isl_dim_set, i) &&
				!isl_constraint_is_equality(c) && !involves_other_vars) {
				struct isl_constraint *c_ub = isl_constraint_copy(c);

				isl_val *c_dim_set_val2 =
					isl_constraint_get_coefficient_val(c, isl_dim_set, i);
				c_ub = isl_constraint_set_coefficient_val(
					c_ub, isl_dim_param, (1 + data->nb_param + (i)*2),
					c_dim_set_val2);
				c_ub =
					isl_constraint_set_coefficient_si(c_ub, isl_dim_set, i, 0);

				data->input_basic_set =
					isl_basic_set_add_constraint(data->input_basic_set, c_ub);
			}
		}
	}

	isl_constraint_free(c);

	return isl_stat_ok;
}

isl_stat process_constraint_for_bound_set(__isl_take isl_basic_set *bset,
										  void *user) {
	constraint_data_set *data_set = (constraint_data_set *)user;

	constraint_data_basic_set data_basic_set = {
		data_set->out_pos, data_set->nb_param, isl_basic_set_copy(bset)};

	isl_basic_set_foreach_constraint(bset, process_constraint_for_bound,
									 &data_basic_set);

	data_set->input_set =
		isl_set_union(data_set->input_set,
					  isl_set_from_basic_set(data_basic_set.input_basic_set));

	isl_basic_set_free(bset);

	return isl_stat_ok;
}

// Duplicate every constraint for the new displaced variable (meant to be used
// in isl_set_foreach_constraint)
isl_stat duplicate_moved_var_constraint(__isl_take isl_constraint *c,
										void *user) {
	constraint_data_basic_set *data = (constraint_data_basic_set *)user;

	if (isl_constraint_involves_dims(c, isl_dim_set, data->out_pos + 2, 1)) {
		isl_constraint *c_copy = isl_constraint_copy(c);
		isl_val *c_dim_set_val = isl_constraint_get_coefficient_val(
			c_copy, isl_dim_set, data->out_pos + 2);

		c_copy = isl_constraint_set_coefficient_val(c_copy, isl_dim_set, 0,
													c_dim_set_val);
		c_copy = isl_constraint_set_coefficient_si(c_copy, isl_dim_set,
												   data->out_pos + 2, 0);

		data->input_basic_set =
			isl_basic_set_add_constraint(data->input_basic_set, c_copy);
	}

	isl_constraint_free(c);

	return isl_stat_ok;
}

isl_stat duplicate_moved_var_constraint_set(__isl_take isl_basic_set *bset,
											void *user) {
	constraint_data_set *data = (constraint_data_set *)user;

	constraint_data_basic_set data_basic_set = {data->out_pos, data->nb_param,
												isl_basic_set_copy(bset)};

	isl_basic_set_foreach_constraint(bset, duplicate_moved_var_constraint,
									 &data_basic_set);

	data->input_set = isl_set_union(
		data->input_set, isl_set_from_basic_set(data_basic_set.input_basic_set));

	isl_basic_set_free(bset);

	return isl_stat_ok;
}

isl_stat add_union(isl_set *set, isl_aff *aff, void *user) {
	DataForUnion *data = user;
	isl_ctx *ctx = isl_set_get_ctx(data->input_set);

	char *input_set_str = isl_set_to_str(data->input_set);

	char *aff_str = isl_aff_to_str(aff);
	char *aff_str_tok = aff_str;

	char *aff_str_ctx = nullptr;
	strtok_r(aff_str_tok, "[", &aff_str_ctx);
	aff_str_tok = strtok_r(nullptr, "[", &aff_str_ctx);
	aff_str_tok = strtok_r(aff_str_tok, "]", &aff_str_ctx);

	size_t set_str_len =
		strlen(input_set_str) + strlen(data->param) + strlen(aff_str_tok) + 64;
	char *set_str = calloc(set_str_len, sizeof(char));

	char *brace = strchr(input_set_str, '}');
	*brace = 0; // remove the last '}' of the string
	if (data->MODE == 0) {
		snprintf(set_str, set_str_len, "%s and %s >= %s", input_set_str,
				 data->param, aff_str_tok);
	} else {
		snprintf(set_str, set_str_len, "%s and %s <= %s", input_set_str,
				 data->param, aff_str_tok);
	}

	free(aff_str);
	free(input_set_str);

	isl_set *universal_set_ref = isl_set_read_from_str(ctx, "{  :  }");

	int is_empty_universal = isl_set_is_equal(set, universal_set_ref);
	isl_set_free(universal_set_ref);

	char *set_str_final;

	if (is_empty_universal) {
		set_str_len = strlen(set_str) + 64;
		set_str_final = calloc(set_str_len, sizeof(char));
		snprintf(set_str_final, set_str_len, "%s }", set_str);
	} else {
		// Everything after the first ':' (constraints and the closing '}'):
		// the constraints may contain ':' themselves, e.g. exists (e0 : ...),
		// so splitting on every ':' truncated them.
		char *tmp_set_str = isl_set_to_str(set);
		char *add_constraints = strchr(tmp_set_str, ':');
		add_constraints = add_constraints ? add_constraints + 1 : tmp_set_str + strlen(tmp_set_str);
		set_str_len = strlen(set_str) + strlen(add_constraints) + 64;
		set_str_final = calloc(set_str_len, sizeof(char));
		snprintf(set_str_final, set_str_len, "%s and %s", set_str,
				 add_constraints);
		free(tmp_set_str);
	}

	free(set_str);

	if (data->output_set == nullptr) {
		data->output_set = isl_set_read_from_str(ctx, set_str_final);
	} else {
		data->output_set = isl_set_union(
			data->output_set, isl_set_read_from_str(ctx, set_str_final));
	}

	free(set_str_final);
	isl_set_free(set);
	isl_aff_free(aff);
	return isl_stat_ok;
}

isl_stat add_bound_constraint(__isl_take isl_basic_set *bset, void *user) {

	bound_data *data = (bound_data *)user;

	isl_local_space *ls;

	isl_ctx *ctx = isl_set_get_ctx(data->input_set);
	isl_printer *p = isl_printer_to_str(ctx);
	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	for (int i = 0; i < data->tiling_level; i++) {
		isl_constraint *c;

		ls = isl_local_space_from_space(isl_set_get_space(data->input_set));

		// x >= lbx
		c = isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		c = isl_constraint_set_coefficient_si(c, isl_dim_param,
											  data->nb_param + i * 2, -1);
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, i, 1);
		data->input_set = isl_set_add_constraint(data->input_set, c);

		// x <= ubx
		c = isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, i, -1);
		c = isl_constraint_set_coefficient_si(c, isl_dim_param,
											  data->nb_param + 1 + i * 2, 1);
		data->input_set = isl_set_add_constraint(data->input_set, c);

		// lbx <= ubx
		c = isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		c = isl_constraint_set_coefficient_si(c, isl_dim_param,
											  data->nb_param + i * 2, -1);
		c = isl_constraint_set_coefficient_si(c, isl_dim_param,
											  data->nb_param + 1 + i * 2, 1);
		data->input_set = isl_set_add_constraint(data->input_set, c);

		isl_local_space_free(ls);

		// add min and max bounds in the input set

		// retrieve min bound
		isl_pw_aff *_dimmin = isl_set_dim_min(isl_set_copy(data->orig_set), i);

		// retrieve max bound
		isl_pw_aff *_dimmax = isl_set_dim_max(isl_set_copy(data->orig_set), i);

		char const *lbx_str = isl_set_get_dim_name(
			data->input_set, isl_dim_param, data->nb_param + i * 2);
		char const *ubx_str = isl_set_get_dim_name(
			data->input_set, isl_dim_param, data->nb_param + i * 2 + 1);

		DataForUnion data_for_union = {0, lbx_str, data->input_set, nullptr};
		isl_pw_aff_foreach_piece(_dimmin, add_union, &data_for_union);
		data->input_set = isl_set_copy(data_for_union.output_set);
		isl_set_free(data_for_union.output_set);
		isl_set_free(data_for_union.input_set);
		isl_pw_aff_free(_dimmin);

		DataForUnion data_for_union2 = {1, ubx_str, data->input_set, nullptr};
		isl_pw_aff_foreach_piece(_dimmax, add_union, &data_for_union2);
		data->input_set = isl_set_copy(data_for_union2.output_set);
		isl_set_free(data_for_union2.output_set);
		isl_set_free(data_for_union2.input_set);
		isl_pw_aff_free(_dimmax);
	}

	isl_printer_free(p);
	isl_basic_set_free(bset);

	return isl_stat_ok;
}

// Transform isl_set to get the computation done on another dimension
__isl_give isl_set *
transform_domain_for_tiling_level(__isl_take isl_set *input_set,
								  int tiling_level) {

	// TODO: should return transform_domain_for_ranking_polynomials
	if (tiling_level == 0) {
		return nullptr;
	}

	[[maybe_unused]] isl_ctx *input_ctx = isl_set_get_ctx(input_set);

	isl_set *transformed_set = isl_set_copy(input_set);
	isl_set_free(input_set);

	[[maybe_unused]] int nb_var = isl_set_dim(transformed_set, isl_dim_out);
	[[maybe_unused]] int nb_param = isl_set_dim(transformed_set, isl_dim_param);

	// Add the new bounding params
	transformed_set =
		isl_set_add_dims(transformed_set, isl_dim_param, (2 * tiling_level));

	// Name the added bounding params
	for (int i = 0; i < tiling_level; i++) {
		const char *dim_name =
			isl_set_get_dim_name(transformed_set, isl_dim_out, i);
		char *lbx_str = calloc(4 + strlen(dim_name), sizeof(char));
		char *ubx_str = calloc(4 + strlen(dim_name), sizeof(char));

		sprintf(lbx_str, "lb%s", dim_name);
		sprintf(ubx_str, "ub%s", dim_name);

		transformed_set = isl_set_set_dim_name(transformed_set, isl_dim_param,
											   (i * 2 + nb_param), lbx_str);

		transformed_set = isl_set_set_dim_name(transformed_set, isl_dim_param,
											   (i * 2 + 1 + nb_param), ubx_str);
		free(lbx_str);
		free(ubx_str);
	}

	//  Bound the isl_dim_out variables and add lbx <= ubx and min <=
	//  lbx <= max and min <= ubx <= max
	bound_data data3 = {tiling_level, nb_param, isl_set_copy(transformed_set),
						isl_set_copy(input_set)};

	isl_set_foreach_basic_set(transformed_set, add_bound_constraint,
							  &data3); // loop through the bounded var
	isl_set_free(transformed_set);
	isl_set_free(data3.orig_set);
	transformed_set = data3.input_set;

	// Change the position of the wanted dimension
	transformed_set = isl_set_insert_dims(transformed_set, isl_dim_set, 0, 1);

	transformed_set = isl_set_set_dim_name(
		transformed_set, isl_dim_set, 0,
		isl_set_get_dim_name(transformed_set, isl_dim_out, tiling_level + 1));

	constraint_data_set data2 = {
		tiling_level - 1, nb_param,
		isl_set_empty(isl_set_get_space(transformed_set))};

	isl_set_foreach_basic_set(transformed_set,
							  duplicate_moved_var_constraint_set, &data2);
	isl_set_free(transformed_set);

	transformed_set = data2.input_set;

	// transformed_set = isl_set_project_out(transformed_set, isl_dim_set,
	// tiling_level+1, 1);
	transformed_set =
		isl_set_remove_dims(transformed_set, isl_dim_set, tiling_level + 1, 1);

	return transformed_set;
}
