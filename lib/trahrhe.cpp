#include <memory>

#include <trahrhe/legacy/math.h>

#include <trahrhe/trahrhe.hpp>

#include <barvinok/isl.h>
#include <isl/map.h>

trahrhe::TrahrheSolver::TrahrheSolver()
	: isl_context(nullptr), domain(nullptr), ehrhart_polynomials(nullptr),
	  verbosity(TRAHRHE_VERBOSITY_DEFAULT), tile_level(0), no_dichotomy(false) {
	isl_context = isl_ctx_alloc();
	if (!isl_context) {
		fprintf(stderr, "Failed to allocate ISL context\n");
		exit(EXIT_FAILURE);
	}
}
trahrhe::TrahrheSolver::~TrahrheSolver() {
	if (domain) {
		isl_set_free(domain);
	}
	if (ehrhart_polynomials) {
		isl_pw_qpolynomial_free(ehrhart_polynomials);
	}
	if (isl_context) {
		isl_ctx_free(isl_context);
	}
}

void trahrhe::TrahrheSolver::setVerbosity(int verbosity) {
	this->verbosity = verbosity;
}
void trahrhe::TrahrheSolver::setTileLevel(int tile_level) {
	this->tile_level = tile_level;
}
void trahrhe::TrahrheSolver::setDomain(__isl_take isl_set *domain) {
	if (!domain) {
		log(TRAHRHE_VERBOSITY_ERROR, "Domain is NULL");
		exit(EXIT_FAILURE);
	}
	if (this->domain) {
		isl_set_free(this->domain);
	}
	this->domain = isl_set_copy(domain);
	isl_set_free(domain);
	if (!this->domain) {
		log(TRAHRHE_VERBOSITY_ERROR, "Failed to copy domain");
		exit(EXIT_FAILURE);
	}
}
int trahrhe::TrahrheSolver::getVerbosity() const { return verbosity; }
int trahrhe::TrahrheSolver::getTileLevel() const { return tile_level; }
isl_ctx *trahrhe::TrahrheSolver::getIslContext() const { return isl_context; }
void trahrhe::TrahrheSolver::log(int level, const std::string message) {
	if (level <= verbosity) {
		fprintf(stderr, "[trahrhe] %s\n", message.c_str());
	}
}
void trahrhe::TrahrheSolver::compute() {
	// Placeholder for the actual computation logic
	// This is where the Ehrhart polynomial computation would be implemented
	// For now, we just print the domain
	if (domain) {
		log(TRAHRHE_VERBOSITY_DEBUG, "Domain:");
		// Print the domain using ISL
		isl_set_dump(domain);
	}
	if (this->ehrhart_polynomials) {
		isl_pw_qpolynomial_free(this->ehrhart_polynomials);
	}

	// Compute ehrhart polynomials
	this->ehrhart_polynomials = isl_set_card(isl_set_copy(domain));

	log(TRAHRHE_VERBOSITY_DEBUG, "Legacy domain");
	isl_set *legacy_set =
		transform_domain_for_ranking_polynomials(this->domain);

	isl_pw_qpolynomial *ranking_polynomial =
		isl_set_card(isl_set_copy(legacy_set));

	isl_pw_qpolynomial_dump(ranking_polynomial);

	isl_pw_qpolynomial_free(ranking_polynomial);
}
