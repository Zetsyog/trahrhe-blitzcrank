#ifndef TRAHRHE_H
#define TRAHRHE_H

#include <isl/ctx.h>
#include <isl/polynomial.h>
#include <isl/set.h>

#include <string>

#define TRAHRHE_VERSION "6.0"

#define TRAHRHE_VERBOSITY_NONE 0
#define TRAHRHE_VERBOSITY_ERROR 1
#define TRAHRHE_VERBOSITY_WARNING 2
#define TRAHRHE_VERBOSITY_INFO 3
#define TRAHRHE_VERBOSITY_DEBUG 4
#define TRAHRHE_VERBOSITY_ALL 1000

#define TRAHRHE_VERBOSITY_DEFAULT TRAHRHE_VERBOSITY_ALL

#define TRAHRHE_LOG_ERROR(context, ...)                                        \
	if (context->verbosity >= TRAHRHE_VERBOSITY_ERROR) {                       \
		fprintf(stderr, "[trahrhe] Error: " __VA_ARGS__);                      \
		fprintf(stderr, "\n");                                                 \
	}
#define TRAHRHE_LOG_WARN(context, ...)                                         \
	if (context->verbosity >= TRAHRHE_VERBOSITY_WARNING) {                     \
		fprintf(stderr, "[trahrhe] Warning: " __VA_ARGS__);                    \
		fprintf(stderr, "\n");                                                 \
	}
#define TRAHRHE_LOG_INFO(context, ...)                                         \
	if (context->verbosity >= TRAHRHE_VERBOSITY_ALL) {                         \
		fprintf(stderr, "[trahrhe] Info: " __VA_ARGS__);                       \
		fprintf(stderr, "\n");                                                 \
	}
#define TRAHRHE_LOG_DEBUG(context, ...)                                        \
	if (context->verbosity >= TRAHRHE_VERBOSITY_DEBUG) {                       \
		fprintf(stderr, "[trahrhe] Debug: " __VA_ARGS__);                      \
		fprintf(stderr, "\n");                                                 \
	}

namespace trahrhe {
class TrahrheSolver {
  public:
	TrahrheSolver();
	~TrahrheSolver();

	void compute();

	// Setters
	void setVerbosity(int verbosity);
	void setTileLevel(int tile_level);
	void setDomain(isl_set *domain);

	// Getters
	int getVerbosity() const;
	int getTileLevel() const;
	isl_ctx *getIslContext() const;

	// logging
	void log(int level, const std::string message);

  private:
	isl_ctx *isl_context;
	isl_set *domain;
	isl_pw_qpolynomial *ehrhart_polynomials;
	int verbosity;
	int tile_level;
	int no_dichotomy;
};
} // namespace trahrhe

#endif // TRAHRHE_H
