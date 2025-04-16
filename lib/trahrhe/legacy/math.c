// g++ -o test trahrhe_math.c -I/usr/local/include -L/usr/local/lib -lbarvinok
// -lisl -lgmp -lpolylibgmp -lntl -lpthread

// g++ -g -O0 -o test trahrhe_math.c -I/usr/local/include -L/usr/local/lib
// -lbarvinok -lisl -lgmp -lpolylibgmp -lntl -lpthread

//./test "[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j
//< M and 0 < k < N }"

// valgrind --leak-check=yes test "[N, M] -> { [i, j, k] : N >= 11 and M >= 101
// and 0 <= i < N and i <= j < M and 0 < k < N }"

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <isl/constraint.h>
#include <isl/ctx.h>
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

#include <trahrhe/legacy/math.h>

int count_chars(char *s, char c) {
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
	for (int i = 0; i < data->nb_var;
		 i++) { // The equality check is to avoid copying the modulo constraint
				// that would create incorrect equalities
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
				isl_basic_set_to_set(isl_basic_set_copy(data->input_basic_set));
			isl_stat is_ok =
				isl_set_dim_residue_class_val(set, pos_dim_out_mod, &mod, &res);
			isl_set_free(set);
			if (is_ok == isl_stat_ok && isl_val_gt_si(mod, 1) &&
				isl_constraint_is_equality(c)) {
				char addmodstr[4096];
				sprintf(addmodstr, "%s",
						isl_basic_set_to_str(data->input_basic_set));
				char modstr[32];
				sprintf(modstr, "and ((%s) mod %s=%s)}",
						isl_basic_set_get_dim_name(
							data->input_basic_set, isl_dim_param,
							data->orig_nb_param + pos_dim_out_mod),
						isl_val_to_str(mod), isl_val_to_str(res));
				addmodstr[strlen(addmodstr) - 1] = '\0';
				strcat(addmodstr, modstr);

				if (data->input_basic_set) {
					isl_basic_set_free(data->input_basic_set);
				}
				isl_val_free(mod);
				isl_val_free(res);
				data->input_basic_set =
					isl_basic_set_read_from_str(ctx, addmodstr);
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
	// Duplicate the constraint to have the original ones and the new prime
	// version
	rename_data_set data = {isl_set_dim(input_set, isl_dim_param),
							isl_set_dim(input_set, isl_dim_out),
							isl_set_empty(isl_set_get_space(transformed_set))};

	// according to __isl_take indication
	isl_set_free(input_set);

	isl_set_foreach_basic_set(transformed_set, rename_constraint_var_set,
							  &data);
	isl_set_free(transformed_set);
	transformed_set = data.input_set;

	// Add lexicographical constraints
	// // Create a list of set to later union them (to have an OR operator)
	isl_set *new_transformed_set[nb_var];
	for (int i = 0; i < nb_var; i++) {
		new_transformed_set[i] = isl_set_copy(transformed_set);
	}

	// transformed_set no longer needed
	isl_set_free(transformed_set);

	isl_local_space *ls =
		isl_local_space_from_space(isl_set_get_space(new_transformed_set[0]));

	// // Iterate over variables to add lexicographical constraints to each
	// basic of the list
	for (int i = 0; i < nb_var; i++) {
		// // Create constraints for vars[i] and vars[i]' (e.g., i and i')
		for (int j = 0; j <= i; j++) {
			isl_constraint *c;

			if (j < i) {
				// // Add equality constraint: vars[j]' == vars[j]
				c = isl_constraint_alloc_equality(isl_local_space_copy(ls));
				c = isl_constraint_set_coefficient_si(c, isl_dim_out, j,
													  -1); // vars[j]'
				c = isl_constraint_set_coefficient_si(
					c, isl_dim_param, nb_param + j, 1); // vars[j]
				new_transformed_set[i] =
					isl_set_add_constraint(new_transformed_set[i], c);
			} else {
				if (i == (nb_var - 1)) {
					// // Add inequality constraint: vars[i]' <= vars[i] for the
					// last one
					c = isl_constraint_alloc_inequality(
						isl_local_space_copy(ls));
					c = isl_constraint_set_coefficient_si(c, isl_dim_out, j,
														  -1); // vars[i]'
					c = isl_constraint_set_coefficient_si(
						c, isl_dim_param, nb_param + j, 1); // vars[i]
					new_transformed_set[i] =
						isl_set_add_constraint(new_transformed_set[i], c);
				} else {
					// // Add inequality constraint: vars[i]' < vars[i]
					c = isl_constraint_alloc_inequality(
						isl_local_space_copy(ls));
					c = isl_constraint_set_coefficient_si(c, isl_dim_out, j,
														  -1); // vars[i]'
					c = isl_constraint_set_coefficient_si(
						c, isl_dim_param, nb_param + j, 1); // vars[i]
					c = isl_constraint_set_constant_si(
						c,
						-1); // Offset by -1 to achieve strict < (i0 <= i - 1)
					new_transformed_set[i] =
						isl_set_add_constraint(new_transformed_set[i], c);
				}
			}
		}
	}

	isl_local_space_free(ls);

	// // Union set into one set to assemble the lexicographic constraints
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
				c_lb, isl_dim_param, (data->nb_param + (i) * 2),
				c_dim_set_val1);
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
					c_ub, isl_dim_param, (1 + data->nb_param + (i) * 2),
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
					  isl_basic_set_to_set(data_basic_set.input_basic_set));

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
		data->input_set, isl_basic_set_to_set(data_basic_set.input_basic_set));

	isl_basic_set_free(bset);

	return isl_stat_ok;
}

isl_stat add_bound_constraint(__isl_take isl_basic_set *bset, void *user) {
	bound_data *data = (bound_data *)user;

	isl_local_space *ls =
		isl_local_space_from_space(isl_set_get_space(data->input_set));

	for (int i = 0; i < data->tiling_level; i++) {
		isl_constraint *c, *c1, *c2;

		c = isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		c = isl_constraint_set_coefficient_si(c, isl_dim_param,
											  data->nb_param + i * 2, -1);
		c = isl_constraint_set_coefficient_si(c, isl_dim_out, i, 1);
		data->input_set = isl_set_add_constraint(data->input_set, c);

		c1 = isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		c1 = isl_constraint_set_coefficient_si(c1, isl_dim_out, i, -1);
		c1 = isl_constraint_set_coefficient_si(c1, isl_dim_param,
											   data->nb_param + 1 + i * 2, 1);
		data->input_set = isl_set_add_constraint(data->input_set, c1);

		c2 = isl_constraint_alloc_inequality(isl_local_space_copy(ls));
		c2 = isl_constraint_set_coefficient_si(c2, isl_dim_param,
											   data->nb_param + i * 2, -1);
		c2 = isl_constraint_set_coefficient_si(c2, isl_dim_param,
											   data->nb_param + 1 + i * 2, 1);
		data->input_set = isl_set_add_constraint(data->input_set, c2);
	}
	isl_local_space_free(ls);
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
		// TODO: do not use fixed size for lbx and ubx
		char lbx[16];
		char ubx[16];

		sprintf(lbx, "lb%s",
				isl_set_get_dim_name(transformed_set, isl_dim_out, i));
		sprintf(ubx, "ub%s",
				isl_set_get_dim_name(transformed_set, isl_dim_out, i));

		transformed_set = isl_set_set_dim_name(transformed_set, isl_dim_param,
											   (i * 2 + nb_param), lbx);

		transformed_set = isl_set_set_dim_name(transformed_set, isl_dim_param,
											   (i * 2 + 1 + nb_param), ubx);
	}

	// Duplicate the isl_dim_out constraints for lbx and ubx
	constraint_data_set data = {
		tiling_level - 1, nb_param,
		isl_set_empty(isl_set_get_space(transformed_set))};

	isl_set_foreach_basic_set(
		transformed_set, process_constraint_for_bound_set,
		&data); // add the modulo constraint and loop through the bounded var

	isl_set_free(transformed_set);
	transformed_set = data.input_set;

	// Bound the isl_dim_out variables and add lbx <= ubx
	bound_data data3 = {tiling_level, nb_param, isl_set_copy(transformed_set)};

	isl_set_foreach_basic_set(transformed_set, add_bound_constraint,
							  &data3); // loop through the bounded var
	isl_set_free(transformed_set);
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

isl_stat test_piece(__isl_take isl_set *set, __isl_take isl_qpolynomial *qp,
					void *user) {
	pcminmax_data *data = (pcminmax_data *)user;

	// printf("=== piece ===\n");
	// isl_pw_qpolynomial_dump(isl_pw_qpolynomial_intersect_domain(isl_pw_qpolynomial_alloc(isl_set_copy(set),
	// isl_qpolynomial_copy(qp)), isl_set_lexmin(isl_set_copy(set))));

	// pcmin
	if (data->mode == 0) {
		if (!data->qp_list) {
			data->qp_list = isl_pw_qpolynomial_intersect_domain(
				isl_pw_qpolynomial_alloc(isl_set_copy(set),
										 isl_qpolynomial_copy(qp)),
				isl_set_lexmin(isl_set_copy(set)));
		} else {
			data->qp_list = isl_pw_qpolynomial_add(
				data->qp_list,
				isl_pw_qpolynomial_intersect_domain(
					isl_pw_qpolynomial_alloc(isl_set_copy(set),
											 isl_qpolynomial_copy(qp)),
					isl_set_lexmin(isl_set_copy(set))));
		}
	} else // pcmax
	{
		if (!data->qp_list) {
			data->qp_list = isl_pw_qpolynomial_intersect_domain(
				isl_pw_qpolynomial_alloc(isl_set_copy(set),
										 isl_qpolynomial_copy(qp)),
				isl_set_lexmax(isl_set_copy(set)));
		} else {
			data->qp_list = isl_pw_qpolynomial_add(
				data->qp_list,
				isl_pw_qpolynomial_intersect_domain(
					isl_pw_qpolynomial_alloc(isl_set_copy(set),
											 isl_qpolynomial_copy(qp)),
					isl_set_lexmax(isl_set_copy(set))));
		}
	}

	return isl_stat_ok;
}

isl_pw_qpolynomial *transform_ranking_polynomials_for_pc_minmax(
	__isl_take isl_set *input_set, isl_pw_qpolynomial *ranking_pw_qpolynomial,
	int mode) {
	struct isl_pw_qpolynomial *pw_qp_c = isl_pw_qpolynomial_move_dims(
		ranking_pw_qpolynomial, isl_dim_in, 0, isl_dim_param,
		isl_set_dim(input_set, isl_dim_param),
		isl_set_dim(input_set, isl_dim_set));

	[[maybe_unused]] int nb_piece = isl_pw_qpolynomial_n_piece(pw_qp_c);

	struct isl_pw_qpolynomial *qp_list = nullptr;

	// isl_pw_qpolynomial_dump(isl_pw_qpolynomial_copy(qp_list));

	pcminmax_data data = {mode, qp_list};

	isl_pw_qpolynomial_foreach_piece(pw_qp_c, test_piece, &data);

	// printf("--- sizeis %d ---\n", isl_pw_qpolynomial_n_piece(data.qp_list));
	// isl_pw_qpolynomial_dump(isl_pw_qpolynomial_copy(data.qp_list));

	return data.qp_list;
}

isl_stat solve_qpolynomial(__isl_take isl_set *set,
						   __isl_take isl_qpolynomial *qp, void *user) {
	trahrhe_solve_data *data = user;

	// if for this Ranking domain the vars we are trying to find is fixed then
	// ignore this Ranking polynomial
	int rank_main_var_has_param;
	if (data->tiling_level == 0) {
		rank_main_var_has_param = data->orig_nb_param;
	} else {
		rank_main_var_has_param = data->orig_nb_param + data->tiling_level - 1;
	}
	// intersect the current Ranking domain with the pcmin piecewise polynomials
	// to get the adequate pcmin polynomial
	isl_set *trans_set = isl_set_move_dims(
		set, isl_dim_set, isl_set_dim(set, isl_dim_set), isl_dim_param,
		data->orig_nb_param,
		isl_set_dim(set, isl_dim_param) - data->orig_nb_param);

	isl_ctx *printer_ctx = isl_ctx_alloc();
	isl_printer *p = isl_printer_to_str(printer_ctx);

	p = isl_printer_set_output_format(p, ISL_FORMAT_C);

	p = isl_printer_print_pw_qpolynomial(
		p, isl_pw_qpolynomial_intersect_domain(
			   isl_pw_qpolynomial_copy(data->pcmin), isl_set_copy(trans_set)));
	char *local_pcmin_str = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	char *context = nullptr; // For strtok_r
	char *token;

	token = strtok_r(local_pcmin_str, ":",
					 &context); // --> si plusieurs pcmin valid ?
	strtok_r(token, "?", &context);
	local_pcmin_str = context;

	// pcmax
	p = isl_printer_print_pw_qpolynomial(
		p, isl_pw_qpolynomial_intersect_domain(
			   isl_pw_qpolynomial_copy(data->pcmax), isl_set_copy(trans_set)));
	char *local_pcmax_str = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	token = strtok_r(local_pcmax_str, ":",
					 &context); // --> si plusieurs pcmax valid ?
	strtok_r(token, "?", &context);
	local_pcmax_str = context;

	// if the main_var is fixed for this ranking domain then just return its
	// value
	if (!isl_val_is_nan(isl_set_plain_get_val_if_fixed(
			isl_set_copy(set), isl_dim_param, rank_main_var_has_param))) {
		isl_val *main_var_val = isl_set_plain_get_val_if_fixed(
			isl_set_copy(set), isl_dim_param, rank_main_var_has_param);
		char *main_var_val_str = isl_val_to_str(main_var_val);
		// ooooo
		if (data->trahrhe_expressions == nullptr) {
			data->trahrhe_expressions =
				malloc((strlen(local_pcmin_str) + strlen(local_pcmax_str) +
						strlen(main_var_val_str) + 32) *
					   sizeof(char));
			sprintf(data->trahrhe_expressions, "(%s <= pc) && (pc <= %s) ? %s;",
					local_pcmin_str, local_pcmax_str, main_var_val_str);
		} else {
			char *trahrhe_piece =
				malloc((strlen(local_pcmin_str) + strlen(local_pcmax_str) +
						strlen(main_var_val_str) + 32) *
					   sizeof(char));
			sprintf(trahrhe_piece, "(%s <= pc) && (pc <= %s) ? %s;",
					local_pcmin_str, local_pcmax_str, main_var_val_str);
			data->trahrhe_expressions =
				(char *)realloc(data->trahrhe_expressions,
								(strlen(trahrhe_piece) +
								 strlen(data->trahrhe_expressions) + 1) *
									sizeof(char));
			strcat(data->trahrhe_expressions, trahrhe_piece);

			free(trahrhe_piece);
		}
		return isl_stat_ok;
	}

	p = isl_printer_print_qpolynomial(p, qp);
	char *ranking_polynomial = isl_printer_get_str(p);

	p = isl_printer_flush(p);

	// get the local lexmin
	char *dim_set_values = calloc((strlen(data->main_vars) + 1), sizeof(char));
	strcpy(dim_set_values, data->main_vars);
	isl_set *lexmin_set = isl_set_move_dims(
		isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
		rank_main_var_has_param + 1,
		isl_set_dim(set, isl_dim_param) - rank_main_var_has_param - 1);
	lexmin_set = isl_set_lexmin(lexmin_set);

	// sprintf(dim_set_values, "%s", data->main_vars);
	for (int i = 0; i < isl_set_dim(lexmin_set, isl_dim_set); i++) {
		p = isl_printer_print_pw_aff(
			p, isl_set_dim_min(isl_set_copy(lexmin_set), i));
		char *str_pw_aff = isl_printer_get_str(p);
		char *str_temp = malloc((strlen(str_pw_aff) + 8) * sizeof(char));
		// printf("==oui==> %s\n", str_pw_aff);
		if (strstr(str_pw_aff, "?") != nullptr) // if multiple min take the last
		{
			// printf("=1=> %s\n", str_pw_aff);
			char *last_min = nullptr; // For strtok_r

			strtok_r(str_pw_aff, ":", &last_min);
			str_pw_aff = last_min;
		}

		sprintf(str_temp, ",%s", str_pw_aff);
		char *str = trahrhe_legacy_strcat(dim_set_values, str_temp);
		free(dim_set_values);
		dim_set_values = str;

		free(str_temp);

		p = isl_printer_flush(p);
	}

	// printf("=dim_set_values=> %s\n", dim_set_values);
	size_t buf_len;
	char buffer[4096] = {0};
	FILE *pipe;

	char *bash_full_maxima_cmd =
		malloc((256 + strlen(data->dim_declare_list) +
				strlen(data->dim_set_list) + strlen(ranking_polynomial) +
				strlen(dim_set_values) + strlen(data->main_var)) *
			   sizeof(char));

	sprintf(bash_full_maxima_cmd,
			"echo \"linel:4096\\$ display2d:false\\$ solveradcan:true\\$ "
			"declare(%s, pc, integer)\\$ r(%s):=%s\\$ "
			"sols:solve(r(%s)-pc,%s);\" | maxima --very-quiet",
			data->dim_declare_list, data->dim_set_list, ranking_polynomial,
			dim_set_values, data->main_var);

	// printf("==> %s\n\n", bash_full_maxima_cmd);
	pipe = popen(bash_full_maxima_cmd, "r");

	if (!pipe) {
		perror("pipe");
		exit(EXIT_FAILURE);
	}

	// TODO: better debug
	char *ret;
	ret = fgets(buffer, sizeof(buffer), pipe); // get the first \n
	if (ret == nullptr) {
		fprintf(stderr, "failed to read command output \n");
		fprintf(stderr, "command: %s\n", bash_full_maxima_cmd);
		fprintf(stderr, "output: %s\n", ret);
		exit(EXIT_FAILURE);
	}

	if (pclose(pipe) != 0)
		fprintf(stderr, " Error: Failed to close command stream \n");

	free(bash_full_maxima_cmd);

	buf_len = strlen(buffer) + 1;
	char *root_list = malloc(buf_len * sizeof(char));
	strncpy(root_list, buffer, buf_len);
	root_list[strlen(root_list) - 1] = '\0'; // remove the \n
	// printf("-- root_list -- %s\n", root_list);

	if (strstr(root_list, "incorrect syntax")) {
		fprintf(stderr, "Warning: Trahrhe expressions cannot be computed with "
						"periodic coefficients in ranking polynomials (not yet "
						"implemented). Please relaunch with dichotomous search "
						"instead of trahrhe expressions. Program exited.\n");
		exit(EXIT_FAILURE);
	}

	if (strstr(root_list, "[]") !=
		nullptr) // if they are no roots then just evaluate the function
	{
		char *bash_eval_maxima_cmd = malloc(
			(256 + strlen(data->dim_declare_list) + strlen(data->dim_set_list) +
			 strlen(ranking_polynomial) + strlen(dim_set_values)) *
			sizeof(char));

		sprintf(bash_eval_maxima_cmd,
				"echo \"linel:4096\\$ display2d:false\\$ solveradcan:true\\$ "
				"declare(%s, pc, integer)\\$ r(%s):=%s\\$ ev(r(%s), expand);\" "
				"| maxima --very-quiet",
				data->dim_declare_list, data->dim_set_list, ranking_polynomial,
				dim_set_values);

		// printf("==> %s\n\n", bash_eval_maxima_cmd);
		pipe = popen(bash_eval_maxima_cmd, "r");

		if (!pipe) {
			perror("pipe");
			exit(EXIT_FAILURE);
		}
		// TODO: better error handling
		ret = fgets(buffer, sizeof(buffer), pipe); // get the first \n
		if (ret == nullptr) {
			fprintf(stderr, "failed to read command output \n");
			fprintf(stderr, "command: %s\n", bash_eval_maxima_cmd);
			fprintf(stderr, "output: %s\n", ret);
			exit(EXIT_FAILURE);
		}

		if (pclose(pipe) != 0)
			fprintf(stderr, " Error: Failed to close command stream \n");

		free(bash_eval_maxima_cmd);

		buf_len = strlen(buffer) + 1;
		char *const_sol = malloc(buf_len * sizeof(char));
		strncpy(const_sol, buffer, buf_len);
		const_sol[strlen(const_sol) - 1] = '\0'; // remove the \n
		// printf("=const_sol=> %s\n", const_sol);

		if (!const_sol) {
			printf("osku\n");
		}

		if (data->trahrhe_expressions == nullptr) {
			data->trahrhe_expressions =
				malloc((strlen(local_pcmin_str) + strlen(local_pcmax_str) +
						strlen(const_sol) + 32) *
					   sizeof(char));
			sprintf(data->trahrhe_expressions, "(%s <= pc) && (pc <= %s) ? %s;",
					local_pcmin_str, local_pcmax_str, const_sol);
		} else {
			char *trahrhe_piece =
				malloc((strlen(local_pcmin_str) + strlen(local_pcmax_str) +
						strlen(const_sol) + 32) *
					   sizeof(char));
			sprintf(trahrhe_piece, "(%s <= pc) && (pc <= %s) ? %s;",
					local_pcmin_str, local_pcmax_str, const_sol);
			data->trahrhe_expressions =
				(char *)realloc(data->trahrhe_expressions,
								(strlen(trahrhe_piece) +
								 strlen(data->trahrhe_expressions) + 1) *
									sizeof(char));
			strcat(data->trahrhe_expressions, trahrhe_piece);

			free(trahrhe_piece);
		}

		return isl_stat_ok;
	}

	// evaluate the roots to determine the correct one
	// // find valid values for the parameters
	isl_set *moved_dim_set =
		isl_set_move_dims(set, isl_dim_set, isl_set_dim(set, isl_dim_set),
						  isl_dim_param, 0, isl_set_dim(set, isl_dim_param));

	p = isl_printer_print_pw_aff(
		p, isl_set_dim_min(isl_set_copy(moved_dim_set), 0));
	char *min = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	char *dim_param_fixed_value = malloc((strlen(min) + 64) * sizeof(char));
	sprintf(dim_param_fixed_value, ",%s = %s",
			isl_set_get_dim_name(isl_set_copy(moved_dim_set), isl_dim_set, 0),
			min);
	for (int i = 1; i < data->orig_nb_param; i++) {
		if (isl_set_dim_has_lower_bound(moved_dim_set, isl_dim_set, i)) {
			char *dim_min = malloc((strlen(min) + 64) * sizeof(char));
			p = isl_printer_print_pw_aff(
				p, isl_set_dim_min(isl_set_copy(moved_dim_set), i));
			min = isl_printer_get_str(p);
			p = isl_printer_flush(p);

			sprintf(dim_min, ",%s = %s",
					isl_set_get_dim_name(isl_set_copy(moved_dim_set),
										 isl_dim_set, i),
					min);
			strcat(dim_param_fixed_value, dim_min);

			free(dim_min);
		} else {
			char *dim_min = malloc(64 * sizeof(char));
			sprintf(dim_min, ",%s = 0",
					isl_set_get_dim_name(moved_dim_set, isl_dim_set, i));
			strcat(dim_param_fixed_value, dim_min);

			free(dim_min);
		}
	}

	char *bash_maxima_eval_cmd =
		malloc((128 + strlen(data->dim_declare_list) + strlen(root_list) +
				strlen(local_pcmin_str) + strlen(dim_param_fixed_value)) *
			   sizeof(char));

	sprintf(
		bash_maxima_eval_cmd,
		"echo \"linel:4096\\$ display2d:false\\$ declare(%s, pc, integer)\\$ "
		"ev(%s, eval, pc = %s %s, eval);\" | maxima --very-quiet",
		data->dim_declare_list, root_list, local_pcmin_str,
		dim_param_fixed_value);

	free(dim_param_fixed_value);

	// printf("=cmd=> %s\n", bash_maxima_eval_cmd);
	pipe = popen(bash_maxima_eval_cmd, "r");

	if (!pipe) {
		perror("pipe");
		exit(EXIT_FAILURE);
	}
	// TODO: better error handling
	ret = fgets(buffer, sizeof(buffer), pipe); // get the first \n
	if (ret == nullptr) {
		fprintf(stderr, "failed to read command output \n");
		fprintf(stderr, "command: %s\n", bash_maxima_eval_cmd);
		fprintf(stderr, "output: %s\n", ret);
		exit(EXIT_FAILURE);
	}

	if (pclose(pipe) != 0)
		fprintf(stderr, " Error: Failed to close command stream \n");

	free(bash_maxima_eval_cmd);

	buf_len = strlen(buffer) + 1;
	char *val_list = malloc(buf_len * sizeof(char));
	strncpy(val_list, buffer, buf_len);
	val_list[strlen(val_list) - 1] = '\0'; // remove the \n
	// printf("=val_list=> %s\n", val_list);

	// get the lenght of the list to iterate through it
	int nb_root = count_chars(val_list, ',') + 1;

	// check wich root gave the correct result
	// TODO: be careful with fixed size string allocation
	char *bash_maxima_is_equal_cmd =
		malloc(512 * sizeof(char)); // var name shouldnt be 64+ char long
	// // get the main var back has a isl_dim_set to get its min value
	isl_set *main_var_min =
		isl_set_move_dims(isl_set_copy(set), isl_dim_set, 0, isl_dim_param,
						  rank_main_var_has_param, 1);
	main_var_min = isl_set_lexmin(main_var_min);

	p = isl_printer_print_pw_aff(p, isl_set_dim_min(main_var_min, 0));
	char *var_min = isl_printer_get_str(p);
	p = isl_printer_flush(p);

	int correct_root_rank = 0; // meh if none is true

	// maxima list start at rank 1
	for (int i = 1; i < nb_root + 1; i++) {
		sprintf(bash_maxima_is_equal_cmd,
				"echo \"linel:4096\\$ display2d:false\\$ is (equal(%s[%d], "
				"%s=%s));\" | maxima --very-quiet",
				val_list, i, data->main_var, var_min);

		// printf("=cmd=> %s\n", bash_maxima_is_equal_cmd);
		pipe = popen(bash_maxima_is_equal_cmd, "r");

		if (!pipe) {
			perror("pipe");
			exit(EXIT_FAILURE);
		}
		// TODO: better error handling
		ret = fgets(buffer, sizeof(buffer), pipe); // get the first \n
		if (ret == nullptr) {
			fprintf(stderr, "failed to read command output \n");
			fprintf(stderr, "command: %s\n", bash_maxima_is_equal_cmd);
			fprintf(stderr, "output: %s\n", ret);
			exit(EXIT_FAILURE);
		}

		if (pclose(pipe) != 0)
			fprintf(stderr, " Error: Failed to close command stream \n");

		if (strstr(buffer, "true") != nullptr) {
			correct_root_rank = i;
			break;
		}
	}

	root_list[strlen(root_list) - 1] = '\0'; // remove the ]
	char *trahrhe_expression = strtok_r(root_list, ",", &context);

	// free(root_list);

	for (int i = 1; i < correct_root_rank; i++) {
		trahrhe_expression = strtok_r(context, ",", &context);
	}
	strtok_r(trahrhe_expression, "=", &trahrhe_expression);

	if (data->trahrhe_expressions == nullptr) {
		data->trahrhe_expressions =
			malloc((strlen(local_pcmin_str) + strlen(local_pcmax_str) +
					strlen(trahrhe_expression) + 32) *
				   sizeof(char));
		sprintf(data->trahrhe_expressions, "(%s <= pc) && (pc <= %s) ? %s;",
				local_pcmin_str, local_pcmax_str, trahrhe_expression);
	} else {
		char *trahrhe_piece =
			malloc((strlen(local_pcmin_str) + strlen(local_pcmax_str) +
					strlen(trahrhe_expression) + 32) *
				   sizeof(char));
		sprintf(trahrhe_piece, "(%s <= pc) && (pc <= %s) ? %s;",
				local_pcmin_str, local_pcmax_str, trahrhe_expression);

		int current_size = strlen(data->trahrhe_expressions);
		data->trahrhe_expressions = (char *)realloc(
			data->trahrhe_expressions,
			(strlen(trahrhe_piece) + current_size + 1) * sizeof(char));
		strcat(data->trahrhe_expressions, trahrhe_piece);

		free(trahrhe_piece);
	}

	isl_printer_free(p);

	// printf("=oui=> %s\n", data->trahrhe_expressions);

	return isl_stat_ok;
}

// Get the Trahrhe expressions by using Maxima solver on ranking polynomials
char *transform_ranking_polynomials_into_trahrhe_expressions(
	__isl_take isl_set *input_set, isl_pw_qpolynomial *ranking_pw_qpolynomial,
	isl_pw_qpolynomial *pcmin_pw_qpolynomial,
	isl_pw_qpolynomial *pcmax_pw_qpolynomial, int tiling_level) {
	isl_set *coalesced_set = isl_set_coalesce(input_set);

	isl_size nb_dim_set = isl_set_dim(coalesced_set, isl_dim_set);
	isl_size nb_dim_param = isl_set_dim(coalesced_set, isl_dim_param);

	char *dim_declare_list =
		calloc(32, (nb_dim_set + nb_dim_param) * sizeof(char));
	char *dim_set_list = calloc(16, nb_dim_set * sizeof(char));
	char *main_vars = calloc(16, nb_dim_set * sizeof(char));
	char *main_var = calloc(16, sizeof(char));

	char *dim_declare = calloc(32, sizeof(char));
	char *dim_set = calloc(16, sizeof(char));

	// list of variables to declare
	sprintf(dim_declare_list, "%s, integer",
			isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	for (isl_size i = 1; i < nb_dim_set; i++) {
		sprintf(dim_declare, ", %s, integer",
				isl_set_get_dim_name(coalesced_set, isl_dim_set, i));
		strcat(dim_declare_list, dim_declare);
	}
	for (isl_size i = 0; i < nb_dim_param; i++) {
		sprintf(dim_declare, ", %s, integer",
				isl_set_get_dim_name(coalesced_set, isl_dim_param, i));
		strcat(dim_declare_list, dim_declare);
	}

	// list of variables for the function
	sprintf(dim_set_list, "%s",
			isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	for (isl_size i = 1; i < nb_dim_set; i++) {
		sprintf(dim_set, ", %s",
				isl_set_get_dim_name(coalesced_set, isl_dim_set, i));
		strcat(dim_set_list, dim_set);
	}

	// main vars
	if (tiling_level > 0) {
		sprintf(
			main_var, "%s",
			isl_set_get_dim_name(coalesced_set, isl_dim_set, tiling_level - 1));
	} else {
		sprintf(main_var, "%s",
				isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	}
	sprintf(main_vars, "%s",
			isl_set_get_dim_name(coalesced_set, isl_dim_set, 0));
	for (isl_size i = 1; i < tiling_level; i++) {
		sprintf(dim_set, ", %s",
				isl_set_get_dim_name(coalesced_set, isl_dim_set, i));
		strcat(main_vars, dim_set);
	}

	char *trahrhe_expressions = nullptr;

	trahrhe_solve_data data = {dim_declare_list,
							   dim_set_list,
							   main_var,
							   main_vars,
							   nb_dim_param,
							   tiling_level,
							   pcmin_pw_qpolynomial,
							   pcmax_pw_qpolynomial,
							   trahrhe_expressions};

	isl_pw_qpolynomial_foreach_piece(ranking_pw_qpolynomial, solve_qpolynomial,
									 &data);

	free(dim_declare_list);
	free(dim_set_list);
	free(main_var);
	free(main_vars);

	char *return_trahrhe_expressions = malloc(
		(strlen(data.trahrhe_expressions) + 128) *
		sizeof(char)); //<== data.trahrhe_expressions ou trahrhe_expressions
	strcpy(return_trahrhe_expressions, data.trahrhe_expressions);

	// printf("====> %s\n", return_trahrhe_expressions);

	isl_set_free(coalesced_set);

	return return_trahrhe_expressions;
}

char *trahrhe_legacy_strcat(char *str1, char *str2) {
	char *result = calloc(strlen(str1) + strlen(str2) + 1,
						  sizeof(char)); // +1 for the null-terminator
	if (result != nullptr) {
		strcpy(result, str1);
		strcat(result, str2);
	}
	return result;
}

// for the min =>
// // isl_union_set_coalesce or isl_union_pw_qpolynomial_coalesce
// // and isl_union_set_lexmin

// display2d:false\$ solveradcan:true
// declare(t1, integer, t2, integer, t3, integer,NMAX, integer)$
// r(t1, t2, t3):=(2*t3+(2*NMAX-2*t1)*t2-NMAX*t1^2+(2*NMAX^2+NMAX-2)*t1+2)/2
// sols:solve(r(t1,0,t1)-pc,t1)$ length(sols);
// // peut avoir plusieurs solutions

// int main(int argc, char **argv) // int argc, char **argv
// {
//     const char *input_str = argv[1];

//     isl_ctx *test_ctx = isl_ctx_alloc();
//     isl_set *my_set = isl_set_read_from_str(test_ctx, input_str);

//     isl_set *transformed_set =
//     transform_domain_for_ranking_polynomials(my_set);

//     struct isl_pw_qpolynomial *my_pw_qp = card(transformed_set);

//     printf("aloooooooooors peut etre %s\n",
//     isl_pw_qpolynomial_to_str(my_pw_qp));

//     return 0;
// }
