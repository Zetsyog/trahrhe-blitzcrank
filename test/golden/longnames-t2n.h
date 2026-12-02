#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#ifndef ceild
#define ceild(n,d)  (((n)<0) ? -((-(n))/(d)) : ((n)+(d)-1)/(d))
#endif
#ifndef floord
#define floord(n,d) (((n)<0) ? -((-(n)+(d)-1)/(d)) : (n)/(d))
#endif
#ifndef max
#define max(x,y)    ((x) > (y)? (x) : (y))
#endif
#ifndef min
#define min(x,y)    ((x) < (y)? (x) : (y))
#endif

#ifndef TRAHRHE_REAL_ROOTS_H
#define TRAHRHE_REAL_ROOTS_H
/*
 * Real roots of c[0] + c[1] x + ... + c[deg] x^deg = 0, deg <= 4, in closed
 * form (quadratic formula, Cardano / trigonometric cubic, Ferrari quartic),
 * each polished by Newton steps. Used by the trahrhe_<x>_closed_form
 * functions: the caller tries every root and keeps the one that lies in the
 * domain, so the order of the roots does not matter.
 */
#include <math.h>

#define TRAHRHE_MAX_DEGREE 4

static inline long double trahrhe_poly_eval(int deg, const long double *c,
											long double x) {
	long double v = c[deg];
	for (int k = deg - 1; k >= 0; k--)
		v = v * x + c[k];
	return v;
}

static inline long double trahrhe_poly_polish(int deg, const long double *c,
											  long double x) {
	for (int it = 0; it < 2; it++) {
		long double f = c[deg], df = 0.0L;
		for (int k = deg - 1; k >= 0; k--) {
			df = df * x + f;
			f = f * x + c[k];
		}
		if (df == 0.0L || !isfinite(f / df))
			break;
		/* keep a step only if it improves (a double root makes df ~ 0) */
		long double y = x - f / df;
		if (fabsl(trahrhe_poly_eval(deg, c, y)) >= fabsl(f))
			break;
		x = y;
	}
	return x;
}

/* x^2 + b x + c = 0 */
static inline int trahrhe_monic_quadratic(long double b, long double c,
										  long double *r) {
	long double d = b * b - 4.0L * c;
	if (d < 0.0L) {
		/* a double root pushed below 0 by rounding */
		if (d < -1e-12L * (b * b + fabsl(4.0L * c)))
			return 0;
		d = 0.0L;
	}
	/* no cancellation: q has the sign of -b */
	long double q = -0.5L * (b + copysignl(sqrtl(d), b));
	if (q == 0.0L) { /* b == 0 and c == 0 */
		r[0] = 0.0L;
		return 1;
	}
	r[0] = q;
	r[1] = c / q;
	return 2;
}

/* x^3 + a x^2 + b x + c = 0 */
static inline int trahrhe_monic_cubic(long double a, long double b,
									  long double c, long double *r) {
	long double q = (a * a - 3.0L * b) / 9.0L;
	long double s = (2.0L * a * a * a - 9.0L * a * b + 27.0L * c) / 54.0L;
	long double q3 = q * q * q;
	if (s * s < q3) { /* three real roots */
		long double t = s / sqrtl(q3);
		t = t < -1.0L ? -1.0L : (t > 1.0L ? 1.0L : t);
		long double theta = acosl(t);
		long double m = -2.0L * sqrtl(q);
		const long double two_pi = 6.283185307179586476925286766559L;
		r[0] = m * cosl(theta / 3.0L) - a / 3.0L;
		r[1] = m * cosl((theta + two_pi) / 3.0L) - a / 3.0L;
		r[2] = m * cosl((theta - two_pi) / 3.0L) - a / 3.0L;
		return 3;
	}
	long double u = -copysignl(cbrtl(fabsl(s) + sqrtl(s * s - q3)), s);
	long double v = u == 0.0L ? 0.0L : q / u;
	r[0] = u + v - a / 3.0L;
	/* the other roots are -(u + v)/2 - a/3 +- i sqrt(3)/2 (u - v): a double
	 * root when u == v up to rounding */
	if (fabsl(u - v) <= 1e-9L * (fabsl(u) + fabsl(v) + 1.0L)) {
		r[1] = -(u + v) / 2.0L - a / 3.0L;
		return 2;
	}
	return 1;
}

/* x^4 + a x^3 + b x^2 + c x + d = 0 */
static inline int trahrhe_monic_quartic(long double a, long double b,
										long double c, long double d,
										long double *r) {
	/* x = y - a/4: y^4 + p y^2 + q y + s = 0 */
	long double a2 = a * a;
	long double p = b - 3.0L * a2 / 8.0L;
	long double q = c - a * b / 2.0L + a2 * a / 8.0L;
	long double s = d - a * c / 4.0L + a2 * b / 16.0L - 3.0L * a2 * a2 / 256.0L;
	long double y[4];
	int n = 0;
	if (fabsl(q) <= 1e-15L * (fabsl(p) * fabsl(p) + fabsl(s) + 1.0L)) {
		/* biquadratic: z = y^2, z^2 + p z + s = 0 */
		long double z[2];
		int nz = trahrhe_monic_quadratic(p, s, z);
		for (int k = 0; k < nz; k++) {
			if (z[k] < 0.0L)
				continue;
			y[n++] = sqrtl(z[k]);
			if (z[k] > 0.0L)
				y[n++] = -sqrtl(z[k]);
		}
	} else {
		/* resolvent: 8m^3 + 8p m^2 + (2p^2 - 8s) m - q^2 = 0, m > 0 */
		long double m[3];
		int nm = trahrhe_monic_cubic(p, p * p / 4.0L - s, -q * q / 8.0L, m);
		long double mm = m[0];
		for (int k = 1; k < nm; k++)
			mm = m[k] > mm ? m[k] : mm;
		if (mm <= 0.0L)
			return 0;
		long double w = sqrtl(2.0L * mm);
		long double e = p / 2.0L + mm, f = q / (2.0L * w);
		n = trahrhe_monic_quadratic(-w, e + f, y);
		n += trahrhe_monic_quadratic(w, e - f, y + n);
	}
	for (int k = 0; k < n; k++)
		r[k] = y[k] - a / 4.0L;
	return n;
}

/*
 * Real roots of the polynomial of degree <= deg (leading coefficients equal
 * to 0 lower the degree). Returns their number, stored in r[0..3].
 */
static inline int trahrhe_real_roots(int deg, const long double *c,
									 long double *r) {
	while (deg > 0 && c[deg] == 0.0L)
		deg--;
	int n = 0;
	switch (deg) {
	case 1:
		r[0] = -c[0] / c[1];
		n = 1;
		break;
	case 2:
		n = trahrhe_monic_quadratic(c[1] / c[2], c[0] / c[2], r);
		break;
	case 3:
		n = trahrhe_monic_cubic(c[2] / c[3], c[1] / c[3], c[0] / c[3], r);
		break;
	case 4:
		n = trahrhe_monic_quartic(c[3] / c[4], c[2] / c[4], c[1] / c[4],
								  c[0] / c[4], r);
		break;
	default: /* constant: no root (or every x when c[0] == 0) */
		return 0;
	}
	for (int k = 0; k < n; k++)
		r[k] = trahrhe_poly_polish(deg, c, r[k]);
	return n;
}

/*
 * Integer value of the dimension for the root x of c (= ranking polynomial
 * minus pc): floor(x), corrected by one step if needed. The ranking
 * polynomial is increasing and integer-valued at integers, so the result k
 * is the one with c(k) <= 0 < c(k + 1). A plain floor is not enough: near
 * the last rank of k, x is within 1 / ranking'(x) of k + 1, which is below
 * the rounding error for large ranks.
 */
static inline long double trahrhe_root_floor(int deg, const long double *c,
											 long double x) {
	long double k = floorl(x + 0.5e-6L);
	if (trahrhe_poly_eval(deg, c, k) > 0.5L)
		k -= 1.0L;
	else if (trahrhe_poly_eval(deg, c, k + 1.0L) < 0.5L)
		k += 1.0L;
	return k;
}

#endif /* TRAHRHE_REAL_ROOTS_H */

/******************************** very_long_iterator_a_Ehrhart Polynomials ********************************/
static inline long int very_long_iterator_a_Ehrhart(long int LONG_PARAMETER_NAME)
{
    if((-1 + LONG_PARAMETER_NAME >= 0) )
    {
        return (((LONG_PARAMETER_NAME + LONG_PARAMETER_NAME*LONG_PARAMETER_NAME))/2) ;
    }
    fprintf(stderr,"Error very_long_iterator_a_Ehrhart: no corresponding domain: (,LONG_PARAMETER_NAME) = (,%ld)\n",LONG_PARAMETER_NAME);
    exit(1);
}  /* end very_long_iterator_a_Ehrhart */

/******************************** very_long_iterator_a_Ranking Polynomials ********************************/
static inline long int very_long_iterator_a_Ranking(long int very_long_iterator_a,long int very_long_iterator_b,long int LONG_PARAMETER_NAME)
{
    if((-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0 && very_long_iterator_b >= 0 && very_long_iterator_a - very_long_iterator_b >= 0) )
    {
        return ((((2 + very_long_iterator_a + very_long_iterator_a*very_long_iterator_a) + 2 * very_long_iterator_b))/2) ;
    }
    if((very_long_iterator_b == 0 && very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0) )
    {
        return ((1 + very_long_iterator_b)) ;
    }
    fprintf(stderr,"Error very_long_iterator_a_Ranking: no corresponding domain: (very_long_iterator_a,very_long_iterator_b,LONG_PARAMETER_NAME) = (%ld,%ld,%ld)\n",very_long_iterator_a,very_long_iterator_b,LONG_PARAMETER_NAME);
    exit(1);
}  /* end very_long_iterator_a_Ranking */

#ifndef TRAHRHE_NO_SOLUTION
#include <limits.h>
/* returned by the closed forms when no case applies */
#define TRAHRHE_NO_SOLUTION LONG_MIN
#endif
#ifndef TRAHRHE_FALLBACK
/* called when a closed form is wrong or missing and the dichotomic search
 * is used instead; define it before including this header to trace it */
#define TRAHRHE_FALLBACK(function_name) ((void)0)
#endif

/************************************** very_long_iterator_a_trahrhe_very_long_iterator_a_closed_form **************************************/
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a_closed_form(long int pc,long int LONG_PARAMETER_NAME)
{
    long int very_long_iterator_a;

    if(( (2)  <= pc) && (pc <=  (((LONG_PARAMETER_NAME + LONG_PARAMETER_NAME*LONG_PARAMETER_NAME))/2) ) && ((-2 + LONG_PARAMETER_NAME >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L),
            (1.0L/2.0L),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            very_long_iterator_a = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0) 
              return very_long_iterator_a;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-1 + LONG_PARAMETER_NAME >= 0) ) )
    {
        very_long_iterator_a = 0;
        if (very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0) 
          return very_long_iterator_a;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** very_long_iterator_a_trahrhe_very_long_iterator_a_dichotomy **************************************/
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a_dichotomy(long int pc,long int LONG_PARAMETER_NAME)
{
	long int very_long_iterator_a, very_long_iterator_b;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    very_long_iterator_a = 0;

    upper_bound = LONG_PARAMETER_NAME - 1;
    fixed_upper_bound = LONG_PARAMETER_NAME - 1;

	while (very_long_iterator_a+1 < upper_bound)
	{
		m = (very_long_iterator_a + upper_bound)/2;

    very_long_iterator_b = 0;

		rank = very_long_iterator_a_Ranking(m, very_long_iterator_b, LONG_PARAMETER_NAME);

		if (rank <= pc) {
			very_long_iterator_a = m;
		} else {
			upper_bound = m;
		}
	}
	if (very_long_iterator_a+1==fixed_upper_bound) {
		m=very_long_iterator_a+1;

    very_long_iterator_b = 0;
		rank = very_long_iterator_a_Ranking(m, very_long_iterator_b, LONG_PARAMETER_NAME);
		if (rank<=pc) very_long_iterator_a++;
	}
	return very_long_iterator_a;
}
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a_first_rank(long int m,long int LONG_PARAMETER_NAME)
{
	long int very_long_iterator_b;
    very_long_iterator_b = 0;
	return very_long_iterator_a_Ranking(m, very_long_iterator_b, LONG_PARAMETER_NAME);
}
/************************************** very_long_iterator_a_trahrhe_very_long_iterator_a **************************************/
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a(long int pc,long int LONG_PARAMETER_NAME)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = LONG_PARAMETER_NAME - 1;
	long int trahrhe_c = very_long_iterator_a_trahrhe_very_long_iterator_a_closed_form(pc, LONG_PARAMETER_NAME);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && very_long_iterator_a_trahrhe_very_long_iterator_a_first_rank(trahrhe_c, LONG_PARAMETER_NAME) <= pc
	    && (trahrhe_c == trahrhe_ub || very_long_iterator_a_trahrhe_very_long_iterator_a_first_rank(trahrhe_c + 1, LONG_PARAMETER_NAME) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("very_long_iterator_a_trahrhe_very_long_iterator_a");
	return very_long_iterator_a_trahrhe_very_long_iterator_a_dichotomy(pc, LONG_PARAMETER_NAME);
}
/******************************** very_long_iterator_b_Ehrhart Polynomials ********************************/
static inline long int very_long_iterator_b_Ehrhart(long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
    if((-1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && lbvery_long_iterator_a >= 0) )
    {
        return ((((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + 3 * ubvery_long_iterator_a + ubvery_long_iterator_a*ubvery_long_iterator_a))/2) ;
    }
    fprintf(stderr,"Error very_long_iterator_b_Ehrhart: no corresponding domain: (,LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a) = (,%ld,%ld,%ld)\n",LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a);
    exit(1);
}  /* end very_long_iterator_b_Ehrhart */

/**************** very_long_iterator_b_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int very_long_iterator_b_Ehrhart_max(long int LONG_PARAMETER_NAME)
{
    if((-1 + LONG_PARAMETER_NAME >= 0) )
    {
        return (LONG_PARAMETER_NAME) ;
    }
    fprintf(stderr,"Error very_long_iterator_b_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end very_long_iterator_b_Ehrhart_max */

/******************************** very_long_iterator_b_Ranking Polynomials ********************************/
static inline long int very_long_iterator_b_Ranking(long int very_long_iterator_b,long int very_long_iterator_a,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
    if((lbvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + very_long_iterator_b >= 0 && -very_long_iterator_b + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + (1 + 2 * ubvery_long_iterator_a) * very_long_iterator_b - very_long_iterator_b*very_long_iterator_b) + 2 * very_long_iterator_a))/2) ;
    }
    if((-1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -1 + very_long_iterator_b >= 0 && -1 + lbvery_long_iterator_a - very_long_iterator_b >= 0 && -lbvery_long_iterator_a + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return ((((1 - lbvery_long_iterator_a) + ((1 - lbvery_long_iterator_a) + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && 1 + lbvery_long_iterator_a - very_long_iterator_b >= 0 && -very_long_iterator_b + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && -2 + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -1 + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + lbvery_long_iterator_a >= 0 && 1 + lbvery_long_iterator_a - ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && -very_long_iterator_b + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + very_long_iterator_a == 0 && -1 + very_long_iterator_b == 0 && -1 + ubvery_long_iterator_a == 0 && lbvery_long_iterator_a == 0 && -2 + LONG_PARAMETER_NAME >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((very_long_iterator_b == 0 && -1 + lbvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 - lbvery_long_iterator_a) + very_long_iterator_a)) ;
    }
    if((very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 - very_long_iterator_b) + very_long_iterator_a)) ;
    }
    fprintf(stderr,"Error very_long_iterator_b_Ranking: no corresponding domain: (very_long_iterator_b,very_long_iterator_a,LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a) = (%ld,%ld,%ld,%ld,%ld)\n",very_long_iterator_b,very_long_iterator_a,LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a);
    exit(1);
}  /* end very_long_iterator_b_Ranking */

#ifndef TRAHRHE_NO_SOLUTION
#include <limits.h>
/* returned by the closed forms when no case applies */
#define TRAHRHE_NO_SOLUTION LONG_MIN
#endif
#ifndef TRAHRHE_FALLBACK
/* called when a closed form is wrong or missing and the dichotomic search
 * is used instead; define it before including this header to trace it */
#define TRAHRHE_FALLBACK(function_name) ((void)0)
#endif

/************************************** very_long_iterator_b_trahrhe_very_long_iterator_b_closed_form **************************************/
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b_closed_form(long int pc,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
    long int very_long_iterator_b;

    if(( (((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + (2 + lbvery_long_iterator_a) * ubvery_long_iterator_a))  <= pc) && (pc <=  ((((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + 3 * ubvery_long_iterator_a + ubvery_long_iterator_a*ubvery_long_iterator_a))/2) ) && ((lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbvery_long_iterator_a - 1.0L/2.0L*(long double)lbvery_long_iterator_a*(long double)lbvery_long_iterator_a),
            (3.0L/2.0L + (long double)ubvery_long_iterator_a),
            (-1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            very_long_iterator_b = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + very_long_iterator_b >= 0 && ubvery_long_iterator_a - very_long_iterator_b >= 0) 
              return very_long_iterator_b;
        }
    }
    if(( (((2 - lbvery_long_iterator_a) + ubvery_long_iterator_a))  <= pc) && (pc <=  (((lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + lbvery_long_iterator_a * ubvery_long_iterator_a)) ) && ((-2 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - (long double)lbvery_long_iterator_a + (long double)ubvery_long_iterator_a)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            very_long_iterator_b = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -1 + very_long_iterator_b >= 0 && -1 + lbvery_long_iterator_a - very_long_iterator_b >= 0) 
              return very_long_iterator_b;
        }
    }
    if(( (((1 + lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + lbvery_long_iterator_a * ubvery_long_iterator_a))  <= pc) && (pc <=  (((1 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + (2 + lbvery_long_iterator_a) * ubvery_long_iterator_a)) ) && ((-1 + lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - (long double)lbvery_long_iterator_a + (long double)ubvery_long_iterator_a)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            very_long_iterator_b = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && 1 + lbvery_long_iterator_a - very_long_iterator_b >= 0) 
              return very_long_iterator_b;
        }
    }
    if(( ((2 + ubvery_long_iterator_a))  <= pc) && (pc <=  ((1 + 2 * ubvery_long_iterator_a)) ) && ((lbvery_long_iterator_a == 0 && -2 + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = 1;
        if (-1 + very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && -2 + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) 
          return very_long_iterator_b;
    }
    if(( (((1 + lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + lbvery_long_iterator_a * ubvery_long_iterator_a))  <= pc) && (pc <=  ((1 + (1 - lbvery_long_iterator_a) * ubvery_long_iterator_a + ubvery_long_iterator_a*ubvery_long_iterator_a)) ) && ((-1 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && 1 + lbvery_long_iterator_a - ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - (long double)lbvery_long_iterator_a + (long double)ubvery_long_iterator_a)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            very_long_iterator_b = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + lbvery_long_iterator_a >= 0 && 1 + lbvery_long_iterator_a - ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && ubvery_long_iterator_a - very_long_iterator_b >= 0) 
              return very_long_iterator_b;
        }
    }
    if(( (3)  <= pc) && (pc <=  (3) ) && ((-1 + ubvery_long_iterator_a == 0 && lbvery_long_iterator_a == 0 && -2 + LONG_PARAMETER_NAME >= 0) ) )
    {
        very_long_iterator_b = 1;
        if (-1 + very_long_iterator_b == 0 && -1 + ubvery_long_iterator_a == 0 && lbvery_long_iterator_a == 0 && -2 + LONG_PARAMETER_NAME >= 0) 
          return very_long_iterator_b;
    }
    if(( (1)  <= pc) && (pc <=  (((1 - lbvery_long_iterator_a) + ubvery_long_iterator_a)) ) && ((-1 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = 0;
        if (very_long_iterator_b == 0 && -1 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) 
          return very_long_iterator_b;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + ubvery_long_iterator_a)) ) && ((lbvery_long_iterator_a == 0 && ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = 0;
        if (very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) 
          return very_long_iterator_b;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** very_long_iterator_b_trahrhe_very_long_iterator_b_dichotomy **************************************/
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b_dichotomy(long int pc,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
	long int very_long_iterator_b, very_long_iterator_a;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    very_long_iterator_b = 0;

    upper_bound = ubvery_long_iterator_a;
    fixed_upper_bound = ubvery_long_iterator_a;

	while (very_long_iterator_b+1 < upper_bound)
	{
		m = (very_long_iterator_b + upper_bound)/2;

    if(lbvery_long_iterator_a >= m ){
        very_long_iterator_a =  lbvery_long_iterator_a ;
    }else{
        very_long_iterator_a =  m;
}

		rank = very_long_iterator_b_Ranking(m, very_long_iterator_a, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);

		if (rank <= pc) {
			very_long_iterator_b = m;
		} else {
			upper_bound = m;
		}
	}
	if (very_long_iterator_b+1==fixed_upper_bound) {
		m=very_long_iterator_b+1;

    if(lbvery_long_iterator_a >= m ){
        very_long_iterator_a =  lbvery_long_iterator_a ;
    }else{
        very_long_iterator_a =  m;
}
		rank = very_long_iterator_b_Ranking(m, very_long_iterator_a, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
		if (rank<=pc) very_long_iterator_b++;
	}
	return very_long_iterator_b;
}
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b_first_rank(long int m,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
	long int very_long_iterator_a;
    if(lbvery_long_iterator_a >= m ){
        very_long_iterator_a =  lbvery_long_iterator_a ;
    }else{
        very_long_iterator_a =  m;
}
	return very_long_iterator_b_Ranking(m, very_long_iterator_a, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
}
/************************************** very_long_iterator_b_trahrhe_very_long_iterator_b **************************************/
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b(long int pc,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = ubvery_long_iterator_a;
	long int trahrhe_c = very_long_iterator_b_trahrhe_very_long_iterator_b_closed_form(pc, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && very_long_iterator_b_trahrhe_very_long_iterator_b_first_rank(trahrhe_c, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a) <= pc
	    && (trahrhe_c == trahrhe_ub || very_long_iterator_b_trahrhe_very_long_iterator_b_first_rank(trahrhe_c + 1, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("very_long_iterator_b_trahrhe_very_long_iterator_b");
	return very_long_iterator_b_trahrhe_very_long_iterator_b_dichotomy(pc, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
}
