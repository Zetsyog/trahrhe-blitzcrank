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

/******************************** i_Ehrhart Polynomials ********************************/
static inline long int i_Ehrhart(long int N)
{
    if((-1 + N >= 0) )
    {
        return (((2 * N + 3 * N*N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N) = (,%ld)\n",N);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int k,long int N)
{
    if((-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return (((((6 + 2 * i + 3 * i*i + i*i*i) + 3 * j + 3 * j*j) + 6 * k))/6) ;
    }
    if((k == 0 && j == 0 && -1 + i >= 0 && -1 + N - i >= 0) )
    {
        return (((6 + 2 * i + 3 * i*i + i*i*i))/6) ;
    }
    if((k == 0 && j == 0 && i == 0 && -1 + N >= 0) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,k,N) = (%ld,%ld,%ld,%ld)\n",i,j,k,N);
    exit(1);
}  /* end i_Ranking */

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

/************************************** i_trahrhe_i_closed_form **************************************/
static inline long int i_trahrhe_i_closed_form(long int pc,long int N)
{
    long int i;

    if(( (3)  <= pc) && (pc <=  (((2 * N + 3 * N*N + N*N*N))/6) ) && ((-2 + N >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L),
            (1.0L/3.0L),
            (1.0L/2.0L),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            i = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + i >= 0 && -1 + N - i >= 0) 
              return i;
        }
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) ) && ((-2 + N >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L),
            (1.0L/3.0L),
            (1.0L/2.0L),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            i = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + i >= 0 && -1 + N - i >= 0) 
              return i;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-1 + N >= 0) ) )
    {
        i = 0;
        if (i == 0 && -1 + N >= 0) 
          return i;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** i_trahrhe_i_dichotomy **************************************/
static inline long int i_trahrhe_i_dichotomy(long int pc,long int N)
{
	long int i, j, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    i = 0;

    upper_bound = N - 1;
    fixed_upper_bound = N - 1;

	while (i+1 < upper_bound)
	{
		m = (i + upper_bound)/2;

    j = 0;
    k = 0;

		rank = i_Ranking(m, j, k, N);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = 0;
    k = 0;
		rank = i_Ranking(m, j, k, N);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int i_trahrhe_i_first_rank(long int m,long int N)
{
	long int j, k;
    j = 0;
    k = 0;
	return i_Ranking(m, j, k, N);
}
/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = N - 1;
	long int trahrhe_c = i_trahrhe_i_closed_form(pc, N);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && i_trahrhe_i_first_rank(trahrhe_c, N) <= pc
	    && (trahrhe_c == trahrhe_ub || i_trahrhe_i_first_rank(trahrhe_c + 1, N) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("i_trahrhe_i");
	return i_trahrhe_i_dichotomy(pc, N);
}
/******************************** j_Ehrhart Polynomials ********************************/
static inline long int j_Ehrhart(long int N,long int lbi,long int ubi)
{
    if((-1 + N - ubi >= 0 && -lbi + ubi >= 0 && lbi >= 0) )
    {
        return ((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi))/6) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,lbi,ubi) = (,%ld,%ld,%ld)\n",N,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N)
{
    if((-1 + N >= 0) )
    {
        return (((N + N*N))/2) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int k,long int N,long int lbi,long int ubi)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0) )
    {
        return ((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + (-1 + 3 * ubi) * j + (-3 + 3 * ubi) * j*j - 2 * j*j*j) + (6 + 6 * j) * i) + 6 * k))/6) ;
    }
    if((-j + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + (5 + 3 * ubi) * j + (3 + 3 * ubi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0) )
    {
        return ((((((2 - 2 * lbi) + ((1 - 3 * lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if((-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * j + ((-1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if((-1 + j == 0 && lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0 && -2 + i >= 0 && ubi - i >= 0 && k >= 0 && 1 - k >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * j + ((-1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if((-1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * j + ((-1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if((-2 + i == 0 && -1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && k >= 0 && 1 - k >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * j + ((-1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return ((((2 + ((1 - lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + 2 * k))/2) ;
    }
    if((-j + i == 0 && -1 + lbi >= 0 && 1 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && ubi - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return ((((2 + ((1 - lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + 2 * k))/2) ;
    }
    if((-1 + i == 0 && -1 + j == 0 && -1 + ubi == 0 && lbi == 0 && -2 + N >= 0 && k >= 0 && 1 - k >= 0) )
    {
        return ((((2 + ((1 - lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + 2 * k))/2) ;
    }
    if((-j + i == 0 && -1 + lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return ((((2 + ((1 - lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + 2 * k))/2) ;
    }
    if((-1 + i == 0 && -1 + j == 0 && lbi == 0 && -2 + ubi >= 0 && -1 + N - ubi >= 0 && k >= 0 && 1 - k >= 0) )
    {
        return ((((2 + ((1 - lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + 2 * k))/2) ;
    }
    if((k == 0 && j == 0 && -1 + lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((k == 0 && j == 0 && lbi == 0 && -1 + N - ubi >= 0 && -1 + i >= 0 && ubi - i >= 0) )
    {
        return ((1 + i)) ;
    }
    if((k == 0 && -lbi + i == 0 && j == 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) )
    {
        return ((1 + k)) ;
    }
    if((k == 0 && i == 0 && j == 0 && lbi == 0 && ubi >= 0 && -1 + N - ubi >= 0) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error j_Ranking: no corresponding domain: (j,i,k,N,lbi,ubi) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",j,i,k,N,lbi,ubi);
    exit(1);
}  /* end j_Ranking */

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

/************************************** j_trahrhe_j_closed_form **************************************/
static inline long int j_trahrhe_j_closed_form(long int pc,long int N,long int lbi,long int ubi)
{
    long int j;

    if(( ((((10 - lbi - 4 * lbi*lbi - lbi*lbi*lbi) + (6 + 5 * lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((-2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi + 6 * ubi*ubi + ubi*ubi*ubi))/6) ) && ((lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (11.0L/6.0L + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L + 1.0L/2.0L*(long double)ubi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 + ubi - j >= 0) 
              return j;
        }
    }
    if(( ((((4 - 3 * lbi - 4 * lbi*lbi - lbi*lbi*lbi) + (6 + 5 * lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi))/6) ) && ((lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (5.0L/6.0L + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L + 1.0L/2.0L*(long double)ubi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0) 
              return j;
        }
    }
    if(( (((4 - lbi) + ubi))  <= pc) && (pc <=  ((((lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2) ) && ((-2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L),
            (3.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0) 
              return j;
        }
    }
    if(( ((((4 + 3 * lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((2 - 3 * lbi - 4 * lbi*lbi - lbi*lbi*lbi) + (6 + 5 * lbi + lbi*lbi) * ubi))/2) ) && ((-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L),
            (3.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0) 
              return j;
        }
    }
    if(( ((4 + ubi))  <= pc) && (pc <=  ((1 + 3 * ubi)) ) && ((lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) 
          return j;
    }
    if(( ((((4 + 3 * lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((3 + lbi) * ubi + -lbi * ubi*ubi + ubi*ubi*ubi))/2) ) && ((-1 + lbi >= 0 && -1 - lbi + ubi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L),
            (3.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + ubi - j >= 0) 
              return j;
        }
    }
    if(( (6)  <= pc) && (pc <=  (7) ) && ((-2 + ubi == 0 && lbi == 0 && -3 + N >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0) 
          return j;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  ((((lbi + 2 * lbi*lbi - lbi*lbi*lbi) + (-lbi + lbi*lbi) * ubi))/2) ) && ((-2 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0) 
              return j;
        }
    }
    if(( ((((2 + lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  (((2 + (3 - lbi) * ubi + (2 - lbi) * ubi*ubi + ubi*ubi*ubi))/2) ) && ((-1 + lbi >= 0 && -lbi + ubi >= 0 && 1 + lbi - ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + lbi >= 0 && 1 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && ubi - j >= 0) 
              return j;
        }
    }
    if(( (3)  <= pc) && (pc <=  (4) ) && ((-1 + ubi == 0 && lbi == 0 && -2 + N >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -1 + ubi == 0 && lbi == 0 && -2 + N >= 0) 
          return j;
    }
    if(( ((((2 + lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((6 + 3 * lbi - 2 * lbi*lbi - lbi*lbi*lbi) + (2 + 3 * lbi + lbi*lbi) * ubi))/2) ) && ((-1 + lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0) 
              return j;
        }
    }
    if(( ((2 + ubi))  <= pc) && (pc <=  ((3 + ubi)) ) && ((lbi == 0 && -2 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && lbi == 0 && -2 + ubi >= 0 && -1 + N - ubi >= 0) 
          return j;
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-1 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return j;
    }
    if(( (2)  <= pc) && (pc <=  ((1 + ubi)) ) && ((lbi == 0 && -1 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && lbi == 0 && -1 + ubi >= 0 && -1 + N - ubi >= 0) 
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((lbi == 0 && ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && lbi == 0 && ubi >= 0 && -1 + N - ubi >= 0) 
          return j;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** j_trahrhe_j_dichotomy **************************************/
static inline long int j_trahrhe_j_dichotomy(long int pc,long int N,long int lbi,long int ubi)
{
	long int j, i, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = 0;

    upper_bound = ubi;
    fixed_upper_bound = ubi;

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;

    if(lbi >= m ){
        i =  lbi ;
    }else{
        i =  m;
}
    k = 0;

		rank = j_Ranking(m, i, k, N, lbi, ubi);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    if(lbi >= m ){
        i =  lbi ;
    }else{
        i =  m;
}
    k = 0;
		rank = j_Ranking(m, i, k, N, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int j_trahrhe_j_first_rank(long int m,long int N,long int lbi,long int ubi)
{
	long int i, k;
    if(lbi >= m ){
        i =  lbi ;
    }else{
        i =  m;
}
    k = 0;
	return j_Ranking(m, i, k, N, lbi, ubi);
}
/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int lbi,long int ubi)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = ubi;
	long int trahrhe_c = j_trahrhe_j_closed_form(pc, N, lbi, ubi);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && j_trahrhe_j_first_rank(trahrhe_c, N, lbi, ubi) <= pc
	    && (trahrhe_c == trahrhe_ub || j_trahrhe_j_first_rank(trahrhe_c + 1, N, lbi, ubi) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("j_trahrhe_j");
	return j_trahrhe_j_dichotomy(pc, N, lbi, ubi);
}
/******************************** k_Ehrhart Polynomials ********************************/
static inline long int k_Ehrhart(long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((-1 + N - ubi >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -lbj + ubj >= 0) )
    {
        return (((((6 + 6 * ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((ubi - ubj >= 0 && -lbi + ubj >= 0 && lbi - lbj >= 0 && lbj >= 0 && -1 + N - ubi >= 0) )
    {
        return ((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 6 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-1 + N - ubj >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0) )
    {
        return ((((6 + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ;
    }
    if((-1 + N - ubj >= 0 && lbi - lbj >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && lbj >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) ;
    }
    if((-1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0) )
    {
        return ((((((2 - 2 * lbi) + 2 * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - 3 * lbi) + 3 * ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ;
    }
    fprintf(stderr,"Error k_Ehrhart: no corresponding domain: (,N,lbi,ubi,lbj,ubj) = (,%ld,%ld,%ld,%ld,%ld)\n",N,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ehrhart */

/**************** k_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int k_Ehrhart_max(long int N)
{
    if((-2 + N >= 0) )
    {
        return (N) ;
    }
    if((-1 + N == 0) )
    {
        return (N) ;
    }
    fprintf(stderr,"Error k_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end k_Ehrhart_max */

/******************************** k_Ranking Polynomials ********************************/
static inline long int k_Ranking(long int k,long int i,long int j,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) - 3 * ubj - 3 * ubj*ubj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + ((6 + 6 * ubj) - 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && 1 - ubi + k == 0 && -ubi + ubj == 0 && 3 - ubi + lbj == 0 && lbi >= 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && -1 - k + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && -1 - k + i >= 0 && 1 + ubj - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 3 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && -1 - k + i >= 0 && 1 + ubj - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) )
    {
        return ((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) - 3 * ubj - 3 * ubj*ubj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + ((6 + 6 * ubj) - 6 * k) * i) + 6 * j))/6) ;
    }
    if((-3 - lbi + i == 0 && -2 - lbi + k == 0 && -3 - lbi + ubj == 0 && -3 - lbi + ubi == 0 && -4 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + j >= 0 && 3 + lbi - j >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-ubi + ubj == 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + k >= 0 && -1 - k + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -4 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbi + k >= 0 && -1 - k + i >= 0 && 1 + ubj - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 3 + lbi - ubj >= 0 && -2 - lbi + k >= 0 && -1 - k + i >= 0 && 1 + ubj - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((11 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (lbi + (2 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj) + (-2 * lbi + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) - ubj - ubj*ubj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + ((2 + 2 * ubj) - 2 * k) * i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbi + i >= 0 && 1 + ubj - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0 && -2 - lbi + i >= 0 && 1 + ubj - i >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -ubi + ubj == 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-2 - lbi + i == 0 && -1 - lbi + k == 0 && -2 - lbi + ubj == 0 && -2 - lbi + ubi == 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + j >= 0 && 2 + lbi - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -k + j >= 0 && 1 + lbi - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && -k + j >= 0 && lbi - j >= 0) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 2 * lbi - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 2 * lbi - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + -2 * lbi * ubj) + (((1 - lbi) + 3 * ubi) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k + ((-1 + lbi) - ubi) * k*k) + ((2 + 2 * ubj) - 2 * k) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && -k + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 3 * lbi) + 3 * ubi) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (-1 + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (2 * ubi + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj) + (-2 * lbj + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + i >= 0 && 1 + ubj - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 2 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + i >= 0 && 1 + ubj - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + i == 0 && 1 - ubi + k == 0 && -ubi + ubj == 0 && 2 - ubi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + i == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + k >= 0 && -2 + ubi - k >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + i == 0 && 1 - ubi + k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if((-1 - lbj + j == 0 && -1 - lbj + i == 0 && -1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (-1 + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + (lbi + (2 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj) + (-2 * lbi + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (2 * ubi + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj) + (-2 * lbj + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbi + i >= 0 && 1 + ubj - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0 && -2 - lbi + i >= 0 && 1 + ubj - i >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-2 - lbi + i == 0 && -1 - lbi + k == 0 && -2 - lbi + ubj == 0 && -lbi + lbj == 0 && -2 - lbi + ubi == 0 && lbi >= 0 && -3 + N - lbi >= 0 && -1 - lbi + j >= 0 && 2 + lbi - j >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && -1 - lbj + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbj + j >= 0 && 1 + lbi - j >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && 1 + lbi - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && -lbj + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbj + j >= 0 && 1 + lbi - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((((2 - 2 * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return ((((2 + ((((-lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 - lbj + j >= 0 && lbi - j >= 0) )
    {
        return ((((2 + ((((-lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) )
    {
        return ((((2 + ((((-lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 + 3 * ubi + ubi*ubi) + (-2 + ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((2 + (-1 + 3 * ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if((-1 - lbj + j == 0 && -1 - lbj + i == 0 && -1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - 2 * lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((((2 - 2 * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbj + k == 0 && -lbi + ubi >= 0 && -1 + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return ((((2 + (((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 - lbj + k == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + j >= 0 && lbi - j >= 0) )
    {
        return ((((2 + (((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((2 + (((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((1 - lbi) + ubi * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (-lbi + ((1 - lbi) + ubi) * lbj) * ubj) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((1 - lbi) + ubi) + (-1 + lbi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 2 * lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj) + (-lbj + ubj) * i) + j)) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((1 - lbj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if((-lbi + i == 0 && -lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -1 + lbi - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((1 + (((-lbi + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if((-lbi + i == 0 && -1 - lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((1 + (((-lbi + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && -1 - k + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (2 + 12 * ubi + 3 * ubi*ubi) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && ubi - k >= 0) )
    {
        return ((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 12 * ubi + 3 * ubi*ubi) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && -1 - k + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (2 + 12 * ubi + 3 * ubi*ubi) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && ubi - k >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 12 * ubi + 3 * ubi*ubi) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((-1 - lbi + k == 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - lbi*lbi) + 4 * ubi + ubi*ubi) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && -k + j >= 0 && lbi - j >= 0) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - 2 * lbi - lbi*lbi) + 4 * ubi + ubi*ubi) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - 2 * lbi - lbi*lbi) + 4 * ubi + ubi*ubi) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) - ubj - ubj*ubj) + (2 + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((k == 0 && lbj == 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && j >= 0 && ubj - j >= 0) )
    {
        return (((((1 - lbi) + -lbi * ubj) + (1 + ubj) * i) + j)) ;
    }
    if((k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + i == 0 && k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbj + j >= 0 && 1 + lbi - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && lbj == 0 && lbi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && j >= 0 && i - j >= 0) )
    {
        return (((((2 - lbi - lbi*lbi) + i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((2 - lbi - lbi*lbi) + i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && j >= 0 && ubj - j >= 0) )
    {
        return (((((2 - lbi - lbi*lbi) + i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -ubi + ubj == 0 && lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && j >= 0 && i - j >= 0) )
    {
        return (((((2 - lbi - lbi*lbi) + i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && k == 0 && -1 - lbi + ubj == 0 && lbj == 0 && -1 - lbi + ubi == 0 && lbi >= 0 && -2 + N - lbi >= 0 && j >= 0 && 1 + lbi - j >= 0) )
    {
        return (((((2 - lbi - lbi*lbi) + i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && -lbi + ubi >= 0 && -1 + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -1 + lbi - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && lbj == 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && j >= 0 && lbi - j >= 0) )
    {
        return (((1 - k) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && lbj == 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && j >= 0 && lbi - j >= 0) )
    {
        return (((1 - k) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && lbj == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && j >= 0 && ubj - j >= 0) )
    {
        return (((1 - k) + j)) ;
    }
    fprintf(stderr,"Error k_Ranking: no corresponding domain: (k,i,j,N,lbi,ubi,lbj,ubj) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",k,i,j,N,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ranking */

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

/************************************** k_trahrhe_k_closed_form **************************************/
static inline long int k_trahrhe_k_closed_form(long int pc,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
    long int k;

    if(( (((((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + -2 * ubi * lbj*lbj + lbj*lbj*lbj) + ((3 + 4 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((6 + 6 * ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (3.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 5.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-2.0L/3.0L + 3.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((-12 + 10 * ubi))  <= pc) && (pc <=  ((-11 + 10 * ubi)) ) && ((-ubi + ubj == 0 && 3 - ubi + lbj == 0 && lbi >= 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (9.0L + 11.0L/3.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-8.0L/3.0L + 3.0L/2.0L*(long double)ubi - (long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - ubi + k == 0 && -ubi + ubj == 0 && 3 - ubi + lbj == 0 && lbi >= 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
              return k;
        }
    }
    if(( ((((6 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && -1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((12 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((12 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 3 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 3 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((4 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((2 - 2 * lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - lbi) + (4 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 6 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (3.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 5.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-2.0L/3.0L + 3.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 + ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((18 + 12 * lbi + 2 * lbi*lbi) - 2 * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((19 + 12 * lbi + 2 * lbi*lbi) - 2 * lbj - 2 * lbj*lbj)) ) && ((-3 - lbi + ubj == 0 && -3 - lbi + ubi == 0 && -4 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/3.0L + 1.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbi + k == 0 && -3 - lbi + ubj == 0 && -3 - lbi + ubi == 0 && -4 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0) 
              return k;
        }
    }
    if(( (((((6 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((-2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) ) && ((-ubi + ubj == 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + ubj == 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + k >= 0 && -1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((12 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -4 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -4 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((12 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 3 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 3 + lbi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((4 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((4 - 3 * lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 5.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi + 1.0L/2.0L*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj + (long double)lbi*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((((3 * lbi - 3 * lbi*lbi) + 2 * ubi) + ((-6 + 5 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((3 + 4 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (3.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 5.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 3 * lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 3.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi + 1.0L/2.0L*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj + (long double)lbi*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - (long double)lbi),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 3 * lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 3.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi + 1.0L/2.0L*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj + (long double)lbi*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - (long double)lbi),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((6 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 3.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi + 1.0L/2.0L*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj + (long double)lbi*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - (long double)lbi),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -ubi + ubj == 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((16 + 15 * lbi + 3 * lbi*lbi) - 3 * lbj - 3 * lbj*lbj))/2)  <= pc) && (pc <=  ((((18 + 15 * lbi + 3 * lbi*lbi) - 3 * lbj - 3 * lbj*lbj))/2) ) && ((-2 - lbi + ubj == 0 && -2 - lbi + ubi == 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -2 - lbi + ubj == 0 && -2 - lbi + ubi == 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
          return k;
    }
    if(( ((((((2 + 2 * lbi - 2 * lbi*lbi) + 2 * ubi) + ((-4 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi - 2 * lbi*lbi) + (3 * lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((5 - lbi) + 2 * lbi * ubi) * ubj + (1 - lbi) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + (long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( ((((((2 + 2 * lbi - 2 * lbi*lbi) + 2 * ubi) + ((-4 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi - 2 * lbi*lbi) + (3 * lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((5 - lbi) + 2 * lbi * ubi) * ubj + (1 - lbi) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + (long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( (((((2 + 2 * lbi - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-4 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + (long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( (((4 + 5 * lbi) + (-2 + 2 * lbi) * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((3 + 4 * lbi + lbi*lbi) - lbj - lbj*lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( ((((((4 - 2 * lbi*lbi) + 2 * ubi) + ((-2 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 + 3 * lbi - 3 * lbi*lbi) + (3 * lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (lbi + 2 * lbi * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( ((((((4 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((1 - lbi) + ubi) + ((-2 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((3 - 2 * lbi) + 2 * ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  ((((((2 - 2 * lbi) + 2 * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - 3 * lbi) + 3 * ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + (long double)ubj),
            (1.0L/2.0L - 3.0L/2.0L*(long double)lbi + 3.0L/2.0L*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - 2 * lbi) + 2 * ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  ((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - 3 * lbi) + 3 * ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - 3.0L/2.0L*(long double)lbi + 3.0L/2.0L*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((4 + ubi) + (-4 - ubi) * lbj + lbj*lbj) + ((3 + ubi) - lbj) * ubj))  <= pc) && (pc <=  (((((2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (3.0L - 5.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 5.0L/2.0L*(long double)ubj - (long double)lbj*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((6 + (-3 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (3.0L - 5.0L/2.0L*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 5.0L/2.0L*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 + 2 * ubi) - 4 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)ubi - 3.0L*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) - 4 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + (long double)ubi - 2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) - 4 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 2 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + (long double)ubi - 2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 2 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + (long double)ubi - 2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (3.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( ((-4 + 6 * ubi))  <= pc) && (pc <=  ((-3 + 6 * ubi)) ) && ((-ubi + ubj == 0 && 2 - ubi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = ubi - 1;
        if (1 - ubi + k == 0 && -ubi + ubj == 0 && 2 - ubi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + 4 * ubi * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + 4 * ubi * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (5)  <= pc) && (pc <=  ((-3 + 3 * ubi)) ) && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-3.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbj*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + k >= 0 && -2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((4 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((4 + (-3 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 3.0L/2.0L*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (5.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((4 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((4 + (-3 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 3.0L/2.0L*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (5.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((4 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 3.0L/2.0L*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (5.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( ((-1 + 3 * ubi))  <= pc) && (pc <=  (3 * ubi) ) && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = ubi - 1;
        if (1 - ubi + k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return k;
    }
    if(( (((((4 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((-2 * ubi + (5 + 4 * ubi) * lbj + (-4 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((-1 - 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((2 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((2 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L + (long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 - lbi - lbi*lbi) + ubi) + ((-3 + 2 * lbi) - ubi) * lbj) + ((3 + ubi) - lbj) * ubj))  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (3.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 2.0L*(long double)lbj + (long double)lbi*(long double)lbj + 5.0L/2.0L*(long double)ubj - (long double)lbj*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - lbi - lbi*lbi) + ((-2 + lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + 2 * ubi) + (lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (3.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 5.0L/2.0L*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 - 4 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi - 2 * lbi*lbi) * ubi) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) 
          return k;
    }
    if(( ((((((4 - 2 * lbi*lbi) + 2 * ubi) + (-4 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + 2 * ubi) + ((-2 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - (long double)lbi*(long double)lbi + (long double)ubi - 3.0L*(long double)lbj + 3.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 4 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 4 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0) 
          return k;
    }
    if(( ((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2)  <= pc) && (pc <=  ((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (4 - lbi - 2 * lbi*lbi) * ubi + (2 + lbi) * ubi*ubi))/2) ) && ((-ubi + ubj == 0 && -lbi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return k;
    }
    if(( ((8 + 6 * lbi))  <= pc) && (pc <=  ((9 + 6 * lbi)) ) && ((-2 - lbi + ubj == 0 && -lbi + lbj == 0 && -2 - lbi + ubi == 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -2 - lbi + ubj == 0 && -lbi + lbj == 0 && -2 - lbi + ubi == 0 && lbi >= 0 && -3 + N - lbi >= 0) 
          return k;
    }
    if(( ((((((4 + lbi - lbi*lbi) + 2 * ubi) + (-2 + lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-4 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - 2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((((4 + lbi - lbi*lbi) + 2 * ubi) + (-2 + lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-4 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - 2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - 2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( (((4 + 3 * lbi) + 2 * lbi * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((4 + 4 * lbi) + (-1 + 2 * lbi) * lbj - 2 * lbj*lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - (long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - (long double)lbj + 3.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((((6 + lbi - lbi*lbi) + 2 * ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + ((-lbi - lbi*lbi) + 4 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 + lbi - lbi*lbi) + 2 * ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + ((-lbi - lbi*lbi) + 4 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((((6 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((5 + 3 * lbi) - 3 * lbj))  <= pc) && (pc <=  (((3 + 2 * lbi) * lbj - 2 * lbj*lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubj - (long double)lbj*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + ((-2 + lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + ((-2 + lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) 
              return k;
        }
    }
    if(( (((2 + lbi) + (2 + 2 * lbi) * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((3 + 2 * lbi) + (1 + 2 * lbi) * lbj - 2 * lbj*lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)lbj*(long double)ubj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((((4 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((((3 * lbi + lbi*lbi) - 2 * ubi) + ((2 - 3 * lbi - lbi*lbi) + 4 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((-1 - 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((2 + ((2 - lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * lbi) + ((-lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((((4 - lbi - lbi*lbi) + 2 * ubi) + (lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 + lbi - lbi*lbi) + 2 * ubi) + (-2 + lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbj),
            (-1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubj + (long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 2.0L*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L),
            (1.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((4 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 3.0L/2.0L*(long double)lbj + 3.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/2.0L - (long double)lbj),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((4 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  ((((-3 * ubi - ubi*ubi) + (5 + 5 * ubi + ubi*ubi) * lbj + (-4 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((2 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  (((2 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((4 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((4 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 3.0L/2.0L*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2)  <= pc) && (pc <=  ((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (4 - lbi - 2 * lbi*lbi) * ubi + (2 + lbi) * ubi*ubi))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( (((((4 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((6 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubi >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbi - (long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)lbj + 3.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 - lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  (((((3 * lbi + lbi*lbi) - 3 * ubi - ubi*ubi) + ((2 - 3 * lbi - lbi*lbi) + 5 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-lbi + ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + ubi >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((2 + ((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 2 * lbi) + ((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((4 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2)  <= pc) && (pc <=  ((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L + (long double)lbj),
            (-1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((3 - lbi) + ubi) + ((-2 + lbi) - ubi) * lbj) + ((2 - lbi) + ubi) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - lbi) + ubi) * lbj * ubj)) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L - (long double)lbj + (long double)ubj),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((2 + (-lbi + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (1 + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (2.0L - (long double)lbj - (long double)lbi*(long double)lbj + (long double)ubi*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + (long double)ubj + (long double)lbj*(long double)ubj - (long double)lbi*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((2 - lbi) + ubi) - lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - 2 * lbi) + 2 * ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - (long double)lbi + (long double)ubi - 2.0L*(long double)lbj - (long double)lbj*(long double)lbj + (long double)lbi*(long double)lbj*(long double)lbj - (long double)ubi*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - (long double)lbi*(long double)lbj*(long double)ubj + (long double)ubi*(long double)lbj*(long double)ubj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj))  <= pc) && (pc <=  ((((lbi - ubi) + ((1 - 2 * lbi) + 2 * ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((lbi - ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((1 + ((1 - lbi) + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - lbi) + ubi) * lbj * ubj))  <= pc) && (pc <=  (((1 + (-lbi + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (1 + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) - lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) 
              return k;
        }
    }
    if(( ((((6 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && -1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((4 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((6 + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((-2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) ) && ((-3 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && -1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((4 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) ) && ((-2 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 1.0L/3.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (11.0L/6.0L + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L - 1.0L/2.0L*(long double)ubi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-2 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 3.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubi + (long double)lbi*(long double)ubi - 1.0L/2.0L*(long double)lbi*(long double)lbi*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbi*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - (long double)lbi),
            (1.0L/2.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -2 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((2 + 2 * lbi - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-4 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + (long double)lbi - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( (((((4 - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + 3 * lbi - 3 * lbi*lbi) + (4 * lbi - lbi*lbi) * ubi + lbi * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-lbi + ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0) 
              return k;
        }
    }
    if(( (((((4 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((4 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - (long double)lbi - 1.0L/2.0L*(long double)lbi*(long double)lbi + 2.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + k == 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((6 - 5 * lbj + lbj*lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) 
          return k;
    }
    if(( (((((6 - lbi - lbi*lbi) + (-4 + 2 * lbi) * lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) 
          return k;
    }
    if(( ((((6 - lbi - lbi*lbi) + 5 * ubj + ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 2 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj))/2) ) && ((lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) 
          return k;
    }
    if(( (((2 - lbj) + ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj)) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) 
          return k;
    }
    if(( ((2 + ubj))  <= pc) && (pc <=  ((((1 - lbi) + ubi) + ((1 - lbi) + ubi) * ubj)) ) && ((lbj == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && ubj >= 0 && -1 + lbi - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((4 - 5 * lbj + lbj*lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((4 - 5 * lbj + lbj*lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (3) ) && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2) ) && ((-1 - lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 - lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + (-4 + 2 * lbi) * lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + (-4 + 2 * lbi) * lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) 
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) 
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((3 + 2 * lbi) - 2 * lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) 
          return k;
    }
    if(( ((2 + lbi))  <= pc) && (pc <=  ((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi))/2) ) && ((lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( ((2 + lbi))  <= pc) && (pc <=  ((((4 - lbi - lbi*lbi) + 5 * ubj + ubj*ubj))/2) ) && ((lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( ((2 + lbi))  <= pc) && (pc <=  ((((4 - lbi - lbi*lbi) + 5 * ubj + ubj*ubj))/2) ) && ((lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) 
          return k;
    }
    if(( ((2 + lbi))  <= pc) && (pc <=  ((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi))/2) ) && ((-ubi + ubj == 0 && lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) 
          return k;
    }
    if(( ((2 + lbi))  <= pc) && (pc <=  ((3 + 2 * lbi)) ) && ((-1 - lbi + ubj == 0 && lbj == 0 && -1 - lbi + ubi == 0 && lbi >= 0 && -2 + N - lbi >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 - lbi + ubj == 0 && lbj == 0 && -1 - lbi + ubi == 0 && lbi >= 0 && -2 + N - lbi >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (((1 + lbi) - lbj)) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (((1 + lbi) - lbj)) ) && ((-lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (((1 - lbj) + ubj)) ) && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + lbi)) ) && ((lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + lbi)) ) && ((lbj == 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + ubj)) ) && ((lbj == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && lbj == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && ubj >= 0 && -1 + lbi - ubj >= 0) 
          return k;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** k_trahrhe_k_dichotomy **************************************/
static inline long int k_trahrhe_k_dichotomy(long int pc,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int k, i, j;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    k = 0;

    if(ubj >= ubi + 1 ){
        upper_bound =  ubi ;
    }else{
        upper_bound =  ubj;
}
    if(ubj >= ubi + 1 ){
        fixed_upper_bound =  ubi ;
    }else{
        fixed_upper_bound =  ubj;
}

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;

    if(lbi >= lbj && lbi >= m ){
        i =  lbi ;
    }else{
    if( lbj >= lbi + 1 && lbj >= m ){
        i =  lbj ;
    }else{
        i =  m;
}}
    if(lbj >= m ){
        j =  lbj ;
    }else{
        j =  m;
}

		rank = k_Ranking(m, i, j, N, lbi, ubi, lbj, ubj);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

    if(lbi >= lbj && lbi >= m ){
        i =  lbi ;
    }else{
    if( lbj >= lbi + 1 && lbj >= m ){
        i =  lbj ;
    }else{
        i =  m;
}}
    if(lbj >= m ){
        j =  lbj ;
    }else{
        j =  m;
}
		rank = k_Ranking(m, i, j, N, lbi, ubi, lbj, ubj);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int k_trahrhe_k_first_rank(long int m,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int i, j;
    if(lbi >= lbj && lbi >= m ){
        i =  lbi ;
    }else{
    if( lbj >= lbi + 1 && lbj >= m ){
        i =  lbj ;
    }else{
        i =  m;
}}
    if(lbj >= m ){
        j =  lbj ;
    }else{
        j =  m;
}
	return k_Ranking(m, i, j, N, lbi, ubi, lbj, ubj);
}
/************************************** k_trahrhe_k **************************************/
static inline long int k_trahrhe_k(long int pc,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    if(ubj >= ubi + 1 ){
        trahrhe_ub =  ubi ;
    }else{
        trahrhe_ub =  ubj;
}
	long int trahrhe_c = k_trahrhe_k_closed_form(pc, N, lbi, ubi, lbj, ubj);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && k_trahrhe_k_first_rank(trahrhe_c, N, lbi, ubi, lbj, ubj) <= pc
	    && (trahrhe_c == trahrhe_ub || k_trahrhe_k_first_rank(trahrhe_c + 1, N, lbi, ubi, lbj, ubj) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("k_trahrhe_k");
	return k_trahrhe_k_dichotomy(pc, N, lbi, ubi, lbj, ubj);
}
