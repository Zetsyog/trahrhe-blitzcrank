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

#include <trahrhe/internal.h>
#include <trahrhe/legacy/math.h>
#include <trahrhe/util.h>

int trahrhe_count_chars(char *s, char c) {
	size_t len = strlen(s);
	int count = 0;
	for (size_t i = 0; i < len; i++) {
		if (s[i] == c) {
			count++;
		}
	}
	return count;
}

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

/* TODO: bug in this function with
trahrhe -d "[_PB_TSTEPS, _PB_N] -> { [t0, t1, t2] : 0 <= t0 <= 1000 and t0 < t1
<= -2 + 4000 + t0 and t0 + t1 < t2 <= -2 + 4000 + t0 + t1 }" -n -t2 -g
*/

isl_stat solve_qpolynomial(__isl_take isl_set *set,
						   __isl_take isl_qpolynomial *qp, void *user) {
	trahrhe_solve_data *data = user;
	isl_ctx *printer_ctx = isl_set_get_ctx(set);

	/* Released at `fail:` when the expression cannot be computed: errors
	 * are reported to the caller (data->error), never by exiting. */
	maxima_ctx_t *maxima_ctx = nullptr;
	char *root_list = nullptr;

	_IF_DEBUG(fprintf(stderr, "\n\nDEBUG: solve_qpolynomial\n"));

	// if for this Ranking domain the vars we are trying to find is fixed
	// then ignore this Ranking polynomial
	int rank_main_var_has_param;
	if (data->dimension == 0) {
		rank_main_var_has_param = data->orig_nb_param;
	} else {
		rank_main_var_has_param = data->orig_nb_param + data->dimension;
	}

	isl_qpolynomial *qp_moved = isl_qpolynomial_move_dims(
		isl_qpolynomial_copy(qp), isl_dim_in, 0, isl_dim_param,
		data->orig_nb_param,
		isl_set_dim(set, isl_dim_param) - data->orig_nb_param);

	// intersect the current Ranking domain with the pcmin piecewise
	// polynomials to get the adequate pcmin polynomial
	isl_set *trans_set = isl_set_move_dims(
		isl_set_copy(set), isl_dim_set, isl_set_dim(set, isl_dim_set),
		isl_dim_param, data->orig_nb_param,
		isl_set_dim(set, isl_dim_param) - data->orig_nb_param);

	isl_printer *p = isl_printer_to_str(printer_ctx);
	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	isl_pw_qpolynomial *_pcmin = isl_pw_qpolynomial_intersect_domain(
		isl_pw_qpolynomial_alloc(isl_set_copy(trans_set),
								 isl_qpolynomial_copy(qp_moved)),
		isl_set_lexmin(isl_set_copy(trans_set)));

	p = isl_printer_print_pw_qpolynomial(p, _pcmin);
	char *local_pcmin_str = isl_printer_get_str(p);
	char *local_pcmin_str_ptr = local_pcmin_str;
	p = isl_printer_flush(p);
	isl_pw_qpolynomial_free(_pcmin);

	char *local_pcmin_ctx = nullptr;
	local_pcmin_str = strtok_r(local_pcmin_str, ":", &local_pcmin_ctx);
	local_pcmin_ctx = nullptr;
	strtok_r(local_pcmin_str, "?", &local_pcmin_ctx);
	local_pcmin_str = strtok_r(nullptr, "?", &local_pcmin_ctx);
	_IF_DEBUG(fprintf(stderr, "local_pcmin_str: %s\n", local_pcmin_str));

	// pcmax
	isl_pw_qpolynomial *_pcmax = isl_pw_qpolynomial_intersect_domain(
		isl_pw_qpolynomial_alloc(isl_set_copy(trans_set),
								 isl_qpolynomial_copy(qp_moved)),
		isl_set_lexmax(isl_set_copy(trans_set)));

	isl_qpolynomial_free(qp_moved);

	p = isl_printer_print_pw_qpolynomial(p, _pcmax);
	char *local_pcmax_str = isl_printer_get_str(p);
	p = isl_printer_flush(p);
	char *local_pcmax_str_ptr = local_pcmax_str;
	isl_pw_qpolynomial_free(_pcmax);

	isl_set_free(trans_set);

	char *local_pcmax_ctx = nullptr;
	local_pcmax_str =
		strtok_r(local_pcmax_str, ":",
				 &local_pcmax_ctx); // --> si plusieurs pcmax valid ?
	local_pcmax_ctx = nullptr;
	strtok_r(local_pcmax_str, "?", &local_pcmax_ctx);
	local_pcmax_str = strtok_r(nullptr, "?", &local_pcmax_ctx);
	_IF_DEBUG(fprintf(stderr, "local_pcmax_str: %s\n", local_pcmax_str));

	// Extract the parameter constraints from the set of the ranking
	// polynomial in order to add them to the guards of the trahrhe
	// expression
	isl_set *param_set, *param_set_with_main_var;

	if (data->dimension == 0) {
		param_set = isl_set_project_out(
			isl_set_copy(set), isl_dim_param, data->orig_nb_param,
			isl_set_dim(set, isl_dim_param) - data->orig_nb_param);
		param_set_with_main_var = isl_set_project_out(
			isl_set_copy(set), isl_dim_param, data->orig_nb_param + 1,
			isl_set_dim(set, isl_dim_param) - data->orig_nb_param - 1);
	} else {
		param_set =
			isl_set_project_out(isl_set_copy(set), isl_dim_param,
								data->orig_nb_param + data->dimension,
								isl_set_dim(set, isl_dim_param) -
									data->orig_nb_param - data->dimension);
		param_set_with_main_var =
			isl_set_project_out(isl_set_copy(set), isl_dim_param,
								data->orig_nb_param + data->dimension + 1,
								isl_set_dim(set, isl_dim_param) -
									data->orig_nb_param - data->dimension - 1);
	}

	// transform the set as a fake piecewise polynomial (=1) in order to
	// transform the constraints in C syntax
	isl_pw_qpolynomial *param_set_card = isl_set_card(param_set);
	isl_pw_qpolynomial *param_set_card_with_main_var =
		isl_set_card(param_set_with_main_var);
	p = isl_printer_print_pw_qpolynomial(p, param_set_card);
	char *param_set_str = isl_printer_get_str(p);
	p = isl_printer_flush(p);
	p = isl_printer_print_pw_qpolynomial(p, param_set_card_with_main_var);
	char *param_set_str_with_main_var = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	isl_pw_qpolynomial_free(param_set_card);
	isl_pw_qpolynomial_free(param_set_card_with_main_var);

	char *param_set_ctx = nullptr;
	char *param_set_tok = strtok_r(param_set_str, "?", &param_set_ctx);
	param_set_ctx = nullptr;
	char *param_set_tok_with_main_var =
		strtok_r(param_set_str_with_main_var, "?", &param_set_ctx);

	// if the main_var is fixed for this ranking domain then just return its
	// value
	isl_val *main_var_val = isl_set_plain_get_val_if_fixed(
		set, isl_dim_param, rank_main_var_has_param);
	if (isl_val_is_nan(main_var_val) == isl_bool_false) {
		char *main_var_val_str = isl_val_to_str(main_var_val);

		size_t trahrhe_expr_len =
			(strlen(local_pcmin_str) + strlen(local_pcmax_str) +
			 strlen(main_var_val_str) + strlen(param_set_tok) +
			 strlen(param_set_tok_with_main_var) +
			 64); // (%s <= pc) && (pc <= %s) ? %s; is 30 chars long
		size_t data_trahrhe_expressions_len =
			(data->trahrhe_expressions != nullptr
				 ? strlen(data->trahrhe_expressions)
				 : 0);
		data->trahrhe_expressions =
			realloc(data->trahrhe_expressions,
					data_trahrhe_expressions_len + trahrhe_expr_len + 1);

		snprintf(data->trahrhe_expressions + data_trahrhe_expressions_len,
				 trahrhe_expr_len,
				 "(%s <= pc) && (pc <= %s) && (%s) ? %s ! %s;", local_pcmin_str,
				 local_pcmax_str, param_set_tok, param_set_tok_with_main_var,
				 main_var_val_str);

		free(main_var_val_str);

		free(local_pcmin_str_ptr);
		free(local_pcmax_str_ptr);

		free(param_set_str);
		free(param_set_str_with_main_var);

		isl_val_free(main_var_val);
		isl_set_free(set);
		isl_qpolynomial_free(qp);
		isl_printer_free(p);

		return isl_stat_ok;
	}
	isl_val_free(main_var_val);

	p = isl_printer_print_qpolynomial(p, qp);
	char *ranking_polynomial = isl_printer_get_str(p);

	p = isl_printer_flush(p);

	// get the local lexmin
	char *dim_set_values = strdup(data->main_vars);

	isl_set *lexmin_set;

	if (data->dimension == 0) {
		lexmin_set = isl_set_move_dims(
			isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
			rank_main_var_has_param + 1,
			isl_set_dim(set, isl_dim_param) - rank_main_var_has_param - 1);
	} else {
		lexmin_set =
			isl_set_move_dims(isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
							  data->orig_nb_param + data->dimension + 1,
							  isl_set_dim(set, isl_dim_param) -
								  data->orig_nb_param - data->dimension - 1);
	}

	lexmin_set = isl_set_lexmin(lexmin_set);

	for (int i = 0; i < isl_set_dim(lexmin_set, isl_dim_set); i++) {
		isl_pw_aff *min_pw_aff = isl_set_dim_min(isl_set_copy(lexmin_set), i);
		p = isl_printer_print_pw_aff(p, min_pw_aff);
		char *str_pw_aff = isl_printer_get_str(p);
		p = isl_printer_flush(p);
		isl_pw_aff_free(min_pw_aff);
		char *str_pw_aff_ptr = str_pw_aff;
		// printf("==oui==> %s\n", str_pw_aff);
		if (strstr(str_pw_aff, "?") != nullptr) // if multiple min take the last
		{
			// printf("=1=> %s\n", str_pw_aff);
			char *last_min = nullptr; // For strtok_r

			strtok_r(str_pw_aff, ":", &last_min);
			str_pw_aff = last_min;
		}

		dim_set_values = realloc(dim_set_values, strlen(dim_set_values) +
													 strlen(str_pw_aff) + 8);
		snprintf(dim_set_values + strlen(dim_set_values),
				 strlen(str_pw_aff) + 2, ",%s", str_pw_aff);

		free(str_pw_aff_ptr);
	}
	isl_set_free(lexmin_set);

	_IF_DEBUG(fprintf(stderr, "dim_set_values: %s\n", dim_set_values));

	if ((strstr(ranking_polynomial, "floord") != nullptr) ||
		(strstr(ranking_polynomial, "ceild") != nullptr) ||
		(strstr(ranking_polynomial, "%") != nullptr)) {
		fprintf(stderr, "Warning: Trahrhe expressions cannot be computed with "
						"periodic coefficients in ranking polynomials (not yet "
						"implemented). Please relaunch with dichotomous search "
						"instead of trahrhe expressions.\n");
		goto fail;
	}

	maxima_ctx = maxima_ctx_alloc(); /* exits on out of memory only */

	maxima_add_input_expr(maxima_ctx, "linel:4096$");
	maxima_add_input_expr(maxima_ctx, "display2d:false$");
	maxima_add_input_expr(maxima_ctx, "solveradcan:true$");
	maxima_add_input_expr(maxima_ctx, "declare(%s, pc, integer)$",
						  data->dim_declare_list);
	maxima_add_input_expr(maxima_ctx, "r(%s):=%s$", data->dim_set_list,
						  ranking_polynomial);
	maxima_add_input_expr(maxima_ctx, "sols:solve(r(%s)-pc,%s);",
						  dim_set_values, data->main_var);

	maxima_run(maxima_ctx);

	root_list = maxima_get_output(maxima_ctx);

	if (root_list == nullptr || maxima_get_status(maxima_ctx) != MAXIMA_STATUS_OK) {
		fprintf(stderr, "Error: Maxima command failed with exitcode %d\n",
				maxima_get_exitcode(maxima_ctx));
		fprintf(stderr, "Output: %s\n", root_list ? root_list : "");
		goto fail;
	}

	// clean the output
	if (root_list[strlen(root_list) - 1] == '\n') {
		root_list[strlen(root_list) - 1] = '\0'; // remove the \n
	}

	_IF_DEBUG(fprintf(stderr, "root_list: %s\n", root_list));

	int nb_root = trahrhe_count_chars(root_list, ',') + 1;

	_IF_DEBUG(fprintf(stderr, "nb_root: %d\n", nb_root));

	if (strstr(root_list, "incorrect syntax")) {
		fprintf(stderr, "Error: could not solve ranking polynomial.\n%s. ",
				root_list);
		goto fail;
	}

	if (strstr(root_list, "[]") !=
		nullptr) // if they are no roots then evaluate the value of the targer
				 // var in the input set: there should be an equality
	{
		isl_set *trans_set =
			isl_set_move_dims(isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
							  data->orig_nb_param + data->dimension, 1);

		// for trahrhe expressions in the case of tiling (level>0), equalities
		// must not involve variables, but only lbx, ubx bounds thus the set is
		// projected such as variables, excepting the target variable, are
		// eliminated from the set
		if (data->tile_level > 0) {
			isl_set *trans_set2 =
				isl_set_project_out(isl_set_copy(trans_set), isl_dim_param,
									data->orig_nb_param, data->orig_nb_set - 1);
			isl_set_free(trans_set);
			trans_set = trans_set2;
		}

		isl_pw_aff *fixval = isl_set_dim_min(isl_set_copy(trans_set), 0);
		char *fixval_set_str = isl_pw_aff_to_str(fixval);

		char *fixval_ctx = nullptr;
		strtok_r(fixval_set_str, "[", &fixval_ctx);
		char *fixval_str = strtok_r(nullptr, "]", &fixval_ctx);
		isl_pw_aff_free(fixval);

		fixval = isl_set_dim_max(isl_set_copy(trans_set), 0);
		/* fixval_str points into fixval_set_str: keep both strings alive */
		char *fixval_set_str_max = isl_pw_aff_to_str(fixval);

		fixval_ctx = nullptr;
		strtok_r(fixval_set_str_max, "[", &fixval_ctx);
		char *fixval_str_max = strtok_r(nullptr, "]", &fixval_ctx);
		isl_pw_aff_free(fixval);

		if (fixval_str == nullptr || fixval_str_max == nullptr ||
			strcmp(fixval_str, fixval_str_max) != 0) {
			fprintf(stderr, "Error: Failed to find a constant value to return "
							"for the trahrhe expression (case with no root)\n");
			fprintf(stderr, "Alternative: Use dichotomy\n");
			free(fixval_set_str);
			free(fixval_set_str_max);
			isl_set_free(trans_set);
			goto fail;
		}

		size_t trahrhe_piece_len =
			(data->trahrhe_expressions != nullptr
				 ? strlen(data->trahrhe_expressions)
				 : 0) +
			strlen(local_pcmin_str) + strlen(local_pcmax_str) +
			strlen(param_set_tok) + strlen(param_set_tok_with_main_var) +
			strlen(fixval_str) + 64;
		char *trahrhe_piece = calloc(trahrhe_piece_len, sizeof(char));
		if (trahrhe_piece == nullptr) {
			fprintf(stderr, "Error: Failed to allocate memory for "
							"trahrhe_piece\n");
			exit(EXIT_FAILURE);
		}
		snprintf(trahrhe_piece, trahrhe_piece_len,
				 "%s (%s <= pc) && (pc <= %s) && (%s) ? %s ! %s;",
				 data->trahrhe_expressions != nullptr
					 ? data->trahrhe_expressions
					 : "",
				 local_pcmin_str, local_pcmax_str, param_set_tok,
				 param_set_tok_with_main_var, fixval_str);

		if (data->trahrhe_expressions != nullptr) {
			free(data->trahrhe_expressions);
		}
		data->trahrhe_expressions = trahrhe_piece;

		free(fixval_set_str);
		free(fixval_set_str_max);
		free(dim_set_values);
		free(param_set_str);
		free(param_set_str_with_main_var);

		free(ranking_polynomial);
		free(root_list);
		free(local_pcmax_str_ptr);
		free(local_pcmin_str_ptr);

		isl_set_free(set);
		isl_set_free(trans_set);
		isl_printer_free(p);
		isl_qpolynomial_free(qp);

		maxima_ctx_free(maxima_ctx);

		return isl_stat_ok;
	}
	free(dim_set_values);
	dim_set_values = nullptr;

	// evaluate the roots to determine the correct one
	// find valid values for the parameters

	int correct_root_rank = 1;

	if (nb_root > 1) {
		correct_root_rank = 0;
		isl_set *moved_dim_set = isl_set_move_dims(
			isl_set_copy(set), isl_dim_set, isl_set_dim(set, isl_dim_set),
			isl_dim_param, 0, isl_set_dim(set, isl_dim_param));

		/* always heap allocated, so it can always be freed */
		char *dim_param_fixed_value = trahrhe_asprintf("%s", "");
		char *min;
		if (data->orig_nb_param + data->dimension > 0) {

			isl_pw_aff *_dimmin =
				isl_set_dim_min(isl_set_copy(moved_dim_set), 0);
			p = isl_printer_print_pw_aff(p, _dimmin);
			min = isl_printer_get_str(p);

			p = isl_printer_flush(p);
			isl_pw_aff_free(_dimmin);

			const char *_dim_name =
				isl_set_get_dim_name(moved_dim_set, isl_dim_set, 0);
			size_t dim_param_fixed_value_len =
				strlen(min) + strlen(_dim_name) + 16;
			free(dim_param_fixed_value);
			dim_param_fixed_value =
				calloc(dim_param_fixed_value_len, sizeof(char));
			sprintf(dim_param_fixed_value, ", %s = %s", _dim_name, min);
			free(min);
		}

		for (int i = 1; i < data->orig_nb_param + data->dimension; i++) {
			if (isl_set_dim_has_lower_bound(moved_dim_set, isl_dim_set, i)) {
				isl_pw_aff *min_pw_aff =
					isl_set_dim_min(isl_set_copy(moved_dim_set), i);
				p = isl_printer_print_pw_aff(p, min_pw_aff);
				min = isl_printer_get_str(p);
				isl_pw_aff_free(min_pw_aff);
				p = isl_printer_flush(p);

				const char *dim_name =
					isl_set_get_dim_name(moved_dim_set, isl_dim_set, i);
				size_t dim_min_len = strlen(min) + 16 + strlen(dim_name) +
									 strlen(dim_param_fixed_value);
				char *dim_min = calloc(dim_min_len, sizeof(char));

				sprintf(dim_min, "%s, %s = %s", dim_param_fixed_value,
						isl_set_get_dim_name(moved_dim_set, isl_dim_set, i),
						min);
				free(min);
				free(dim_param_fixed_value);
				dim_param_fixed_value = dim_min;
			} else {
				const char *dim_name =
					isl_set_get_dim_name(moved_dim_set, isl_dim_set, i);
				size_t dim_min_len =
					16 + strlen(dim_name) + strlen(dim_param_fixed_value);
				char *dim_min = calloc(dim_min_len, sizeof(char));
				sprintf(dim_min, "%s,%s = 0", dim_param_fixed_value,
						isl_set_get_dim_name(moved_dim_set, isl_dim_set, i));

				free(dim_param_fixed_value);
				dim_param_fixed_value = dim_min;
			}
		}
		isl_set_free(moved_dim_set);

		_IF_DEBUG(fprintf(stderr, "dim_param_fixed_value: %s\n",
						  dim_param_fixed_value));

		maxima_ctx_reset(maxima_ctx);
		maxima_add_input_expr(maxima_ctx, "linel:4096$");
		maxima_add_input_expr(maxima_ctx, "display2d:false$");
		maxima_add_input_expr(maxima_ctx, "declare(%s, pc, integer)$",
							  data->dim_declare_list);
		if (strcmp(dim_param_fixed_value, "") != 0)
			maxima_add_input_expr(maxima_ctx, "ev(%s, eval, pc = %s %s, eval);",
								  root_list, local_pcmin_str,
								  dim_param_fixed_value);
		else
			maxima_add_input_expr(maxima_ctx, "ev(%s, eval, pc = %s, eval);",
								  root_list, local_pcmin_str);

		maxima_run(maxima_ctx);

		char *val_list = maxima_get_output(maxima_ctx);

		if (val_list == nullptr ||
			maxima_get_status(maxima_ctx) != MAXIMA_STATUS_OK ||
			strstr(val_list, "expt: undefined: 0 to a negative exponent.") !=
				nullptr) {
			fprintf(stderr, "Error: Maxima could not evaluate the roots "
							"(exitcode %d)\n",
					maxima_get_exitcode(maxima_ctx));
			fprintf(stderr, "Output: %s\n", val_list ? val_list : "");
			free(val_list);
			free(dim_param_fixed_value);
			goto fail;
		}

		size_t val_list_len = strlen(val_list);
		if (val_list[val_list_len - 2] == '\n') {
			val_list[val_list_len - 2] = '\0'; // remove the \n
		}
		_IF_DEBUG(fprintf(stderr, "val_list: %s\n", val_list));

		// check wich root gave the correct result

		// get the main var back as a isl_dim_set to get its min value
		isl_set *main_var_min = isl_set_move_dims(
			isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
			data->orig_nb_param,
			isl_set_dim(set, isl_dim_param) - data->orig_nb_param);

		isl_pw_aff *main_var_min_pw_aff =
			isl_set_dim_min(main_var_min, data->dimension);
		p = isl_printer_print_pw_aff(p, main_var_min_pw_aff);
		char *var_min = isl_printer_get_str(p);
		p = isl_printer_flush(p);
		isl_pw_aff_free(main_var_min_pw_aff);

		maxima_ctx_reset(maxima_ctx);
		maxima_add_input_expr(maxima_ctx, "linel:4096$");
		maxima_add_input_expr(maxima_ctx, "display2d:false$");
		maxima_add_input_expr(maxima_ctx, "ev(%s, eval %s, eval);", var_min,
							  dim_param_fixed_value);

		free(dim_param_fixed_value);
		free(var_min);

		maxima_run(maxima_ctx);

		var_min = maxima_get_output(maxima_ctx);

		if (var_min == nullptr ||
			maxima_get_status(maxima_ctx) != MAXIMA_STATUS_OK ||
			strstr(var_min, "expt: undefined: 0 to a negative exponent.") !=
				nullptr) {
			fprintf(stderr, "Error: Maxima could not evaluate the minimum of "
							"the main variable (exitcode %d)\n",
					maxima_get_exitcode(maxima_ctx));
			fprintf(stderr, "Output: %s\n", var_min ? var_min : "");
			free(var_min);
			free(val_list);
			goto fail;
		}

		maxima_ctx_reset(maxima_ctx);

		// extract evaluations of the roots' realparts :
		// float(realpart(val_list))
		maxima_ctx_reset(maxima_ctx);
		maxima_add_input_expr(maxima_ctx, "linel:4096$");
		maxima_add_input_expr(maxima_ctx, "display2d:false$");
		maxima_add_input_expr(maxima_ctx, "fpprintprec:3$");
		maxima_add_input_expr(maxima_ctx, "float(realpart(%s));", val_list);

		maxima_run(maxima_ctx);

		char *real_val_list = maxima_get_output(maxima_ctx);

		// maxima list start at rank 1
		for (int i = 1; i < nb_root + 1; i++) {
			maxima_ctx_reset(maxima_ctx);
			maxima_add_input_expr(maxima_ctx, "linel:4096$");
			maxima_add_input_expr(maxima_ctx, "display2d:false$");
			maxima_add_input_expr(maxima_ctx, "is (equal(%s[%d], %s=%s));",
								  real_val_list, i, data->main_var, var_min);

			maxima_run(maxima_ctx);

			char *command_output = maxima_get_output(maxima_ctx);

			if (strstr(command_output, "true") != nullptr) {
				correct_root_rank = i;
				free(command_output);
				break;
			}
			free(command_output);
		}
		free(val_list);
		free(var_min);
		free(real_val_list);
		if (correct_root_rank == 0) {
			fprintf(stderr, "The trahrhe expression could not be found\n");
			fprintf(stderr, "possible trahrhe expressions: %s\n", root_list);
			goto fail;
		}
	}


	/* root_list is a string with the following format:
			[val0=expr0,val1=expr1,...,valn=exprn]
			we need want the expression at correct_root_rank and append it
	   to the previously computed trahrhe expressions in
	   data->trahrhe_expressions
	*/
	root_list[strlen(root_list) - 1] = '\0'; // remove the ]
	_IF_DEBUG(fprintf(stderr, "correct_root_rank: %d\n", correct_root_rank));
	char *root_list_ctx = nullptr;
	char *trahrhe_expression = strtok_r(root_list, ",", &root_list_ctx);

	for (int i = 1; i < correct_root_rank; i++) {
		trahrhe_expression = strtok_r(nullptr, ",", &root_list_ctx);
	}

	char *trahrhe_expression_rval_ctx;
	strtok_r(trahrhe_expression, "=", &trahrhe_expression_rval_ctx);
	char *trahrhe_expression_rval =
		strtok_r(nullptr, "=", &trahrhe_expression_rval_ctx);

	_IF_DEBUG(
		fprintf(stderr, "trahrhe_expression: %s\n", trahrhe_expression_rval));

	if (data->trahrhe_expressions == nullptr) {
		size_t trahrhe_expression_len =
			strlen(local_pcmin_str) + strlen(local_pcmax_str) +
			strlen(param_set_tok) + strlen(param_set_tok_with_main_var) +
			strlen(trahrhe_expression_rval) + 64;
		data->trahrhe_expressions =
			calloc(trahrhe_expression_len, sizeof(char));
		snprintf(data->trahrhe_expressions, trahrhe_expression_len,
				 "(%s <= pc) && (pc <= %s) && (%s) ? %s ! %s;", local_pcmin_str,
				 local_pcmax_str, param_set_tok, param_set_tok_with_main_var,
				 trahrhe_expression_rval);
	} else {
		size_t trahrhe_piece_len =
			strlen(data->trahrhe_expressions) + strlen(local_pcmin_str) +
			strlen(local_pcmax_str) + strlen(param_set_tok) +
			strlen(param_set_tok_with_main_var) +
			strlen(trahrhe_expression_rval) + 64;
		char *trahrhe_piece = calloc(trahrhe_piece_len, sizeof(char));
		snprintf(trahrhe_piece, trahrhe_piece_len,
				 "%s(%s <= pc) && (pc <= %s)  && (%s) ? %s ! %s;",
				 data->trahrhe_expressions, local_pcmin_str, local_pcmax_str,
				 param_set_tok, param_set_tok_with_main_var,
				 trahrhe_expression_rval);

		free(data->trahrhe_expressions);
		data->trahrhe_expressions = trahrhe_piece;
	}

	isl_set_free(set);
	isl_printer_free(p);
	isl_qpolynomial_free(qp);

	free(param_set_str);
	free(param_set_str_with_main_var);
	free(local_pcmax_str_ptr);
	free(local_pcmin_str_ptr);
	free(ranking_polynomial);
	free(root_list);
	maxima_ctx_free(maxima_ctx);

	return isl_stat_ok;

fail:
	data->error = true;
	free(param_set_str);
	free(param_set_str_with_main_var);
	free(local_pcmax_str_ptr);
	free(local_pcmin_str_ptr);
	free(ranking_polynomial);
	free(dim_set_values);
	free(root_list);
	maxima_ctx_free(maxima_ctx);
	isl_printer_free(p);
	isl_set_free(set);
	isl_qpolynomial_free(qp);
	return isl_stat_error;
}

// Get the Trahrhe expressions by using Maxima solver on ranking polynomials
char *transform_ranking_polynomials_into_trahrhe_expressions(
	__isl_take isl_set *input_set,
	__isl_keep isl_pw_qpolynomial *ranking_pw_qpolynomial, int dimension,
	size_t tile_level, bool *error) {

	isl_set *coalesced_set = isl_set_coalesce(input_set);
	isl_size nb_dim_set = isl_set_dim(coalesced_set, isl_dim_set);
	isl_size nb_dim_param = isl_set_dim(coalesced_set, isl_dim_param);

	char *main_vars = nullptr;
	char *main_var = nullptr;
	char *tmp = nullptr;

	// list of variables to declare: "d0, integer, d1, integer, ..., p0, integer"
	char *dim_declare_list = trahrhe_asprintf(
		"%s, integer", isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	for (isl_size i = 1; i < nb_dim_set; i++) {
		tmp = dim_declare_list;
		dim_declare_list = trahrhe_asprintf(
			"%s, %s, integer", tmp,
			isl_set_get_dim_name(coalesced_set, isl_dim_set, i));
		free(tmp);
	}
	for (isl_size i = 0; i < nb_dim_param; i++) {
		tmp = dim_declare_list;
		dim_declare_list = trahrhe_asprintf(
			"%s, %s, integer", tmp,
			isl_set_get_dim_name(coalesced_set, isl_dim_param, i));
		free(tmp);
	}

	// list of variables for the function: "d0, d1, ..."
	char *dim_set_list = trahrhe_asprintf(
		"%s", isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	for (isl_size i = 1; i < nb_dim_set; i++) {
		tmp = dim_set_list;
		dim_set_list = trahrhe_asprintf(
			"%s, %s", tmp, isl_set_get_dim_name(coalesced_set, isl_dim_set, i));
		free(tmp);
	}

	// main vars
	if (dimension > 0) {
		main_var =
			strdup(isl_set_get_dim_name(coalesced_set, isl_dim_set, dimension));
		size_t main_vars_len = 0;
		for (int i = 0; i <= dimension; i++) {
			main_vars_len +=
				strlen(isl_set_get_dim_name(coalesced_set, isl_dim_set, i)) + 1;
			if (i != 0) {
				main_vars_len++; // for the comma
			}
		}
		main_vars = calloc(main_vars_len, sizeof(char));
		for (int i = 0; i <= dimension; i++) {
			if (i != 0) {
				trahrhe_safe_strcat(main_vars, ",", main_vars_len);
			}
			trahrhe_safe_strcat(
				main_vars, isl_set_get_dim_name(coalesced_set, isl_dim_set, i),
				main_vars_len);
		}
	} else {
		main_var = strdup(isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
		main_vars = strdup(isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	}

	char *trahrhe_expressions = nullptr;

	trahrhe_solve_data data = {
		dim_declare_list, dim_set_list, main_var,
		main_vars,		  nb_dim_set,	nb_dim_param,
		dimension,		  tile_level,	trahrhe_expressions,
		false};

	isl_stat status = isl_pw_qpolynomial_foreach_piece(
		ranking_pw_qpolynomial, solve_qpolynomial, &data);
	if (status != isl_stat_ok || data.error) {
		free(data.trahrhe_expressions);
		data.trahrhe_expressions = nullptr;
		if (error != nullptr) {
			*error = true;
		}
	}

	free(dim_declare_list);
	free(dim_set_list);
	free(main_vars);
	free(main_var);

	// printf("====> %s\n", return_trahrhe_expressions);

	isl_set_free(coalesced_set);

	return data.trahrhe_expressions;
}
