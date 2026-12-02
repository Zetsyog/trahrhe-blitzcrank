/* Temporary: the domain API on top of the legacy code, to check that
 * test/domain pins its behaviour before the rewrite. */
#include <trahrhe/domain/domain.h>
#include <trahrhe/legacy/math.h>

__isl_give isl_set *trahrhe_ranking_domain(__isl_take isl_set *domain) {
	return transform_domain_for_ranking_polynomials(domain);
}

__isl_give isl_set *trahrhe_tiling_domain(__isl_take isl_set *domain,
										  int level) {
	return transform_domain_for_tiling_level(domain, level);
}
