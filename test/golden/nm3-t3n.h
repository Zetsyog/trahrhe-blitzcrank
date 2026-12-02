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
static inline long int i_Ehrhart(long int N,long int M)
{
    if((-2 + N - M >= 0 && -101 + M >= 0) )
    {
        return ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ;
    }
    if((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) )
    {
        return (((-N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int k,long int N,long int M)
{
    if((-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * i + (3 - 3 * N) * i*i + i*i*i) + (-9 + 6 * N) * j - 3 * j*j) + 6 * k))/6) ;
    }
    if((-i + j == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((-7 + 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * i + -3 * N * i*i + i*i*i) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((2 - 6 * N + 3 * N*N) * i + (3 - 3 * N) * i*i + i*i*i) + (-9 + 6 * N) * j - 3 * j*j) + 6 * k))/6) ;
    }
    if((-i + j == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((-7 + 3 * N*N) * i + -3 * N * i*i + i*i*i) + 6 * k))/6) ;
    }
    if((i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((-3 + 2 * N) * j - j*j) + 2 * k))/2) ;
    }
    if((i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((-3 + 2 * N) * j - j*j) + 2 * k))/2) ;
    }
    if((j == 0 && i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    if((j == 0 && i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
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
static inline long int i_trahrhe_i_closed_form(long int pc,long int N,long int M)
{
    long int i;

    if(( ((((-2 + 2 * N) + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  (((-6 * N + (5 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ) && ((-101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + ((long double)N),
            (-7.0L/6.0L + 1.0L/2.0L*(long double)N - 1.0L/2.0L*(long double)M + (long double)N*(long double)M - 1.0L/2.0L*(long double)M*(long double)M),
            (-1.0L/2.0L*(long double)N),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            i = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -2 + M - i >= 0) 
              return i;
        }
    }
    if(( (((2 + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ) && ((-101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)N - 1.0L/2.0L*(long double)M + (long double)N*(long double)M - 1.0L/2.0L*(long double)M*(long double)M),
            (-1.0L/2.0L*(long double)N),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            i = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0) 
              return i;
        }
    }
    if(( (((-2 + N + N*N))/2)  <= pc) && (pc <=  (((-6 - N + N*N*N))/6) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + ((long double)N),
            (-7.0L/6.0L + 1.0L/2.0L*(long double)N*(long double)N),
            (-1.0L/2.0L*(long double)N),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            i = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -3 + N - i >= 0) 
              return i;
        }
    }
    if(( (((2 - N + N*N))/2)  <= pc) && (pc <=  (((-N + N*N*N))/6) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)N*(long double)N),
            (-1.0L/2.0L*(long double)N),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            i = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -2 + N - i >= 0) 
              return i;
        }
    }
    if(( (N)  <= pc) && (pc <=  ((((-1 + 2 * N) * M - M*M))/2) ) && ((-101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -101 + M >= 0 && -2 + N - M >= 0) 
          return i;
    }
    if(( (N)  <= pc) && (pc <=  (((-N + N*N))/2) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) 
          return i;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) ) && ((-2 + N - M >= 0 && -101 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -2 + N - M >= 0 && -101 + M >= 0) 
          return i;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) 
          return i;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** i_trahrhe_i_dichotomy **************************************/
static inline long int i_trahrhe_i_dichotomy(long int pc,long int N,long int M)
{
	long int i, j, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    i = 0;

    if(M >= N ){
        upper_bound =  N - 2 ;
    }else{
        upper_bound =  M - 1;
}
    if(M >= N ){
        fixed_upper_bound =  N - 2 ;
    }else{
        fixed_upper_bound =  M - 1;
}

	while (i+1 < upper_bound)
	{
		m = (i + upper_bound)/2;

    j = m;
    k = m + 1;

		rank = i_Ranking(m, j, k, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = m;
    k = m + 1;
		rank = i_Ranking(m, j, k, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int i_trahrhe_i_first_rank(long int m,long int N,long int M)
{
	long int j, k;
    j = m;
    k = m + 1;
	return i_Ranking(m, j, k, N, M);
}
/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    if(M >= N ){
        trahrhe_ub =  N - 2 ;
    }else{
        trahrhe_ub =  M - 1;
}
	long int trahrhe_c = i_trahrhe_i_closed_form(pc, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && i_trahrhe_i_first_rank(trahrhe_c, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || i_trahrhe_i_first_rank(trahrhe_c + 1, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("i_trahrhe_i");
	return i_trahrhe_i_dichotomy(pc, N, M);
}
/******************************** j_Ehrhart Polynomials ********************************/
static inline long int j_Ehrhart(long int N,long int M,long int lbi,long int ubi)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((-3 * N + 3 * N*N) + (1 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return ((((((-3 + 6 * N) * M - 3 * M*M) + ((1 - 3 * N) + (3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,M,lbi,ubi) = (,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N,long int M)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0) )
    {
        return (((-N + N*N))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0) )
    {
        return ((((-1 + 2 * N) * M - M*M))/2) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int k,long int N,long int M,long int lbi,long int ubi)
{
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (3 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + 6 * k))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - ubi >= 0 && 1 + ubi - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && 1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (3 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && 1 + ubi - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && 2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -lbi + j == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    if((-lbi + i == 0 && -lbi + j == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    fprintf(stderr,"Error j_Ranking: no corresponding domain: (j,i,k,N,M,lbi,ubi) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",j,i,k,N,M,lbi,ubi);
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
static inline long int j_trahrhe_j_closed_form(long int pc,long int N,long int M,long int lbi,long int ubi)
{
    long int j;

    if(( (((((-30 + 18 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-37 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((((-3 + 6 * N) * M - 3 * M*M) + ((1 - 3 * N) + (3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + ((long double)N + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-3.0L/2.0L + (long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi - 1.0L/2.0L*(long double)ubi + (long double)N*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0) 
              return j;
        }
    }
    if(( (((((-12 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((((-3 + 6 * N) * M - 3 * M*M) + ((1 + 3 * N) + (-3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((2 - 9 * N) + (3 + 6 * N) * M - 3 * M*M) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + (long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi - 1.0L/2.0L*(long double)ubi + (long double)N*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0) 
              return j;
        }
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + ((long double)N + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-7.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0) 
              return j;
        }
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  (((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M) + ((1 - 3 * N) + (3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) ) && ((1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + ((long double)N + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-7.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 + M - j >= 0) 
              return j;
        }
    }
    if(( ((N - lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-19 + 9 * N) + (9 - 6 * N) * lbi) * ubi + ((-9 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0) 
              return j;
        }
    }
    if(( ((N - lbi))  <= pc) && (pc <=  ((((6 * N + (-7 - 3 * N) * M + (3 + 3 * N) * M*M - 2 * M*M*M) + ((1 + 3 * N) + (-3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) ) && ((1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 + M - j >= 0) 
              return j;
        }
    }
    if(( (((((-30 + 18 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-37 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-3 * N + 3 * N*N) + (1 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + ((long double)N + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-3.0L/2.0L + (long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi - 1.0L/2.0L*(long double)ubi + (long double)N*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + j >= 0 && -2 + N - j >= 0) 
              return j;
        }
    }
    if(( (((((-12 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-3 * N + 3 * N*N) + (7 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 - 6 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)N*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + (long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi - 1.0L/2.0L*(long double)ubi + (long double)N*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -2 + N - j >= 0) 
              return j;
        }
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + ((long double)N + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-7.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0) 
              return j;
        }
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  ((((-N + N*N*N) + (1 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) ) && ((2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + ((long double)N + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-7.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -2 + N - j >= 0) 
              return j;
        }
    }
    if(( ((N - lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-19 + 9 * N) + (9 - 6 * N) * lbi) * ubi + ((-9 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0) 
              return j;
        }
    }
    if(( ((N - lbi))  <= pc) && (pc <=  ((((12 - 7 * N + N*N*N) + (7 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) ) && ((2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/2.0L*(long double)N*(long double)lbi + 1.0L/2.0L*(long double)N*(long double)lbi*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi - (long double)N*(long double)lbi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)N + 1.0L/2.0L*(long double)lbi),
            (-1.0L/3.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            j = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -2 + N - j >= 0) 
              return j;
        }
    }
    if(( (1)  <= pc) && (pc <=  (((-1 + N) - lbi)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubi >= 0) ) )
    {
        j = lbi;
        if (-lbi + j == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubi >= 0) 
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (((-1 + N) - lbi)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0) ) )
    {
        j = lbi;
        if (-lbi + j == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0) 
          return j;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** j_trahrhe_j_dichotomy **************************************/
static inline long int j_trahrhe_j_dichotomy(long int pc,long int N,long int M,long int lbi,long int ubi)
{
	long int j, i, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = lbi;

    if(M >= N ){
        upper_bound =  N - 2 ;
    }else{
        upper_bound =  M - 1;
}
    if(M >= N ){
        fixed_upper_bound =  N - 2 ;
    }else{
        fixed_upper_bound =  M - 1;
}

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;

    i = lbi;
    k = m + 1;

		rank = j_Ranking(m, i, k, N, M, lbi, ubi);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    i = lbi;
    k = m + 1;
		rank = j_Ranking(m, i, k, N, M, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int j_trahrhe_j_first_rank(long int m,long int N,long int M,long int lbi,long int ubi)
{
	long int i, k;
    i = lbi;
    k = m + 1;
	return j_Ranking(m, i, k, N, M, lbi, ubi);
}
/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int M,long int lbi,long int ubi)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = lbi;
    if(M >= N ){
        trahrhe_ub =  N - 2 ;
    }else{
        trahrhe_ub =  M - 1;
}
	long int trahrhe_c = j_trahrhe_j_closed_form(pc, N, M, lbi, ubi);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && j_trahrhe_j_first_rank(trahrhe_c, N, M, lbi, ubi) <= pc
	    && (trahrhe_c == trahrhe_ub || j_trahrhe_j_first_rank(trahrhe_c + 1, N, M, lbi, ubi) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("j_trahrhe_j");
	return j_trahrhe_j_dichotomy(pc, N, M, lbi, ubi);
}
/******************************** k_Ehrhart Polynomials ********************************/
static inline long int k_Ehrhart(long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    fprintf(stderr,"Error k_Ehrhart: no corresponding domain: (,N,M,lbi,ubi,lbj,ubj) = (,%ld,%ld,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ehrhart */

/**************** k_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int k_Ehrhart_max(long int N,long int M)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0) )
    {
        return ((-1 + N)) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0) )
    {
        return ((-1 + N)) ;
    }
    fprintf(stderr,"Error k_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end k_Ehrhart_max */

/******************************** k_Ranking Polynomials ********************************/
static inline long int k_Ranking(long int k,long int i,long int j,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -ubi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 * lbi - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * ubi + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 * lbi - 2 * ubi) + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + 3 * lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((2 + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 - lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + (-2 * lbj + 2 * k) * i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((3 - N + j == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((3 - N + j == 0 && -lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 * lbi + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && 1 + ubi - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && 1 + ubi - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 + ubi - lbj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - ubi + j == 0 && -1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + i >= 0 && -2 + ubi - i >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -2 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + M - lbi >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - ubi + j == 0 && 1 - ubi + i == 0 && -1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -3 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0 && -lbj + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 2 - ubi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -lbj + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((1 - ubi + j == 0 && -lbi + i == 0 && -1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -ubi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0 && -5 + N - lbi >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && -lbj + i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -5 + N - lbi >= 0 && -1 - lbi + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -5 + N - lbj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((3 - N + j == 0 && 3 - N + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 4 - N + lbj == 0 && 3 - N + ubi == 0 && 4 - N + lbi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 4 - N + lbj >= 0 && -1 - lbi + lbj >= 0 && -lbj + i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 3 - N + ubj >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -lbj + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 - 6 * lbi + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + -6 * lbi * ubj) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + -6 * lbi * ubj) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -ubi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -1 - lbi + lbj == 0 && -1 - lbi + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 * lbi - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * ubi + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 * lbi - 2 * ubi) + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + 3 * lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + 2 * j))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((2 + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 - lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + (-2 * lbj + 2 * k) * i) + 2 * j))/2) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((4 - 4 * lbi) + 2 * ubi) + ((-5 + 5 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 5 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 * lbi + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -lbi + lbj >= 0 && 2 + ubi - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && 1 + ubj - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && 2 + ubi - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && 1 + ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && 2 + ubi - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -2 - ubi + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -ubi + j >= 0 && 1 + ubi - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -3 + N - lbj >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -ubi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -2 - ubj + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -ubi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 - 6 * lbi + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 18 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -3 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (11 - 18 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - lbj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-ubi + j == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + i >= 0 && -1 + ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-ubi + j == 0 && -ubi + i == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-ubi + j == 0 && -lbi + i == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    fprintf(stderr,"Error k_Ranking: no corresponding domain: (k,i,j,N,M,lbi,ubi,lbj,ubj) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",k,i,j,N,M,lbi,ubi,lbj,ubj);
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
static inline long int k_trahrhe_k_closed_form(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    long int k;

    if(( (((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((21 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (7.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((24 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-15 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((21 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (4 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-3 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((18 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-3 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 6 * lbi) + (1 + 7 * lbi) * ubi + (-6 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((5 - 7 * lbi) + (5 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-1 + (-1 + 2 * N) * lbi) * ubi + ((2 - 2 * N) - lbi) * ubi*ubi + ubi*ubi*ubi) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ) && ((-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((24 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((27 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((18 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + ((long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + N - k >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((8 - 4 * lbi) + 4 * ubi) + ((-7 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((7 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (4 - 2 * N) * lbi) + (-4 + 2 * N) * ubi) + (((1 - 2 * N) + (-3 + 2 * N) * lbi) + (3 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (5 - 2 * N) * lbi) + (-5 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + ((long double)lbi - (long double)ubi + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + ubi))  <= pc) && (pc <=  ((((((-1 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((3 - lbi) + ubi))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * ubi)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 3.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) 
              return k;
        }
    }
    if(( (((3 - lbi) + ubi))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * ubi)) ) && ((3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -4 + N - ubi >= 0) 
              return k;
        }
    }
    if(( ((((4 + ((-3 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((4 + ((-3 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((4 - 3 * N + N*N) + (-4 + 3 * N - N*N) * lbi) + (4 - 3 * N + N*N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  ((((((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  (((2 - lbi) + ubi)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  (((2 - lbi) + ubi)) ) && ((3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) 
              return k;
        }
    }
    if(( ((((2 + ((-1 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi) + 2 * ubi) + ((-5 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((2 + ((-1 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((4 - 3 * N + N*N) + (-2 + 3 * N - N*N) * lbi) + (2 - 3 * N + N*N) * ubi) + (((1 - 2 * N) + (-3 + 2 * N) * lbi) + (3 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + 2 * ubj))/2) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 7.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (7.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 13.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 12 * lbi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((26 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-22 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 7.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (4 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-10 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 7.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 18 * lbi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-10 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 13.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((3 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  ((((-1 + N) + (1 - N) * lbi) + ((-2 + N) + lbi) * lbj - lbj*lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 7.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 18 * lbi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((32 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 1.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + ((long double)lbi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 13.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj - 13.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -3 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (11 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - lbj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((((1 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  ((((-6 * lbi + (2 - 9 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((4 + 9 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((-6 - 11 * lbi - lbi*lbi*lbi) + (11 + 3 * lbi*lbi) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  ((((-6 + (-11 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 3 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 14 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (14 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (14 - 9 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 9 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((3 - lbi) + lbj))  <= pc) && (pc <=  (((1 - 2 * lbi) + 2 * lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 11.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  (((-1 - 2 * lbi) + 2 * ubi)) ) && ((1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
              return k;
        }
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 12 * lbi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 * lbi + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((4 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-6 * lbi + 6 * lbj) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  (4) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - (long double)lbi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
              return k;
        }
    }
    if(( (((2 - 2 * lbi) + 2 * lbj))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj - (long double)lbj*(long double)ubj + (long double)ubj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  (4) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -2 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + M - lbi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-(long double)lbi + (long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -2 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + M - lbi >= 0) 
              return k;
        }
    }
    if(( ((-2 * lbi + 2 * ubi))  <= pc) && (pc <=  ((-2 * lbi + 2 * ubi)) ) && ((1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - (long double)lbi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
              return k;
        }
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 6 * lbi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - (long double)lbi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((7 - 5 * lbi) + 5 * lbj)) ) && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((7 - 5 * lbi) + 5 * lbj)) ) && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-(long double)lbi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj - (long double)lbj*(long double)ubj + (long double)ubj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0) 
              return k;
        }
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((12 - 6 * lbi) + 6 * lbj) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 6 * lbi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((12 - 6 * lbi) + 6 * lbj) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - (long double)lbi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((((18 - 12 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((10 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((18 - 12 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((10 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-(long double)lbi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj - (long double)lbj*(long double)ubj + (long double)ubj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 6 * lbi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((14 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - (long double)lbi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 6 * lbi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((14 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - (long double)lbi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  (((2 - lbi) + lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (((1 - lbi) + ubi))  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
              return k;
        }
    }
    if(( ((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 6 * lbi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((17 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + 6 * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  (((((-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((5 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  ((((6 + (8 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  (2) ) && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  (2) ) && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)ubi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) 
              return k;
        }
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((-5 * lbi - lbi*lbi*lbi) + (5 + 3 * lbi*lbi) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((30 - 18 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((24 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-6 - 11 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((9 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - ubi + k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 18 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((7 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * ubi))  <= pc) && (pc <=  (((((-1 + lbi) * ubi + -lbi * ubi*ubi + ubi*ubi*ubi) + ((1 - lbi) + (-1 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((6 - 12 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((1 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (((((-6 + 8 * N - 3 * N*N + N*N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((2 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-8 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -3 + N - lbj >= 0) 
              return k;
        }
    }
    if(( (((((12 - ubi + ubi*ubi*ubi) + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - ubi + ubi*ubi*ubi) + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((6 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-6 * lbi + 6 * lbj) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (23 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0) 
              return k;
        }
    }
    if(( (((((12 - 12 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((1 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (7)  <= pc) && (pc <=  (7) ) && ((-1 - lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0 && -5 + N - lbi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 4.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0 && -5 + N - lbi >= 0) 
              return k;
        }
    }
    if(( (((((12 - 12 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((1 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (17 - 15 * lbi) * ubi + (12 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) + (-9 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((-6 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((-30 + 14 * N - 3 * N*N + N*N*N) + (-14 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6) ) && ((3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -5 + N - lbi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -5 + N - lbi >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-8 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-30 + 14 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-20 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -5 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -5 + N - lbj >= 0) 
              return k;
        }
    }
    if(( (7)  <= pc) && (pc <=  (7) ) && ((3 - N + ubj == 0 && 4 - N + lbj == 0 && 3 - N + ubi == 0 && 4 - N + lbi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 4 - N + lbj == 0 && 3 - N + ubi == 0 && 4 - N + lbi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-8 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((42 - 28 * N + 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((22 - 9 * N) + (-3 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 4 - N + lbj >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 4 - N + lbj >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0) 
              return k;
        }
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((21 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 2 + ubj - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi + lbi*lbi) + (1 - 2 * lbi) * ubj + ubj*ubj))  <= pc) && (pc <=  (((2 - 4 * lbi + lbi*lbi) + (4 - 2 * lbi) * ubj + ubj*ubj)) ) && ((-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) - 6 * ubi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-14 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + 12 * ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 + N - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((12 - 6 * lbi) + 6 * lbj) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi + lbi*lbi) + (1 - 2 * lbi) * ubj + ubj*ubj))  <= pc) && (pc <=  ((((5 - 4 * N + N*N) + (2 - 2 * N) * lbi + lbi*lbi) + 2 * ubj)) ) && ((-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 3 - N + ubj >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 3 - N + ubj >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((4 - 3 * N) + (-3 + 6 * N) * lbi) - 6 * ubi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 12 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (20 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (((((-24 + 14 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-20 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((6 - 7 * N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -5 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -5 + N - lbj >= 0) 
              return k;
        }
    }
    if(( ((((((12 - 6 * lbi) - ubi + ubi*ubi*ubi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((12 - 6 * lbi) - ubi + ubi*ubi*ubi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (14 - 12 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - (long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 2.0L*(long double)ubj - (long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 6 * lbi) + (11 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 6 * lbi) + (11 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0) 
              return k;
        }
    }
    if(( (((((6 + 2 * N - 3 * N*N + N*N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + ((4 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-12 + 8 * N - 3 * N*N + N*N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0) 
              return k;
        }
    }
    if(( (((((6 - ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && 2 + ubj - k >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( (((((6 - ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + 6 * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - k >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - ubi + k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0) 
              return k;
        }
    }
    if(( ((((6 + 2 * N - 3 * N*N + N*N*N) + (-2 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((-12 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6) ) && ((3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) 
              return k;
        }
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 2 + ubj - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 + N - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((24 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((-6 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((6 - 7 * N + N*N*N) + (7 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -4 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -4 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-11 + 6 * N - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (14 - 12 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)ubj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - ubi + k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((6 + 2 * N - 3 * N*N + N*N*N) + (-2 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((-12 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6) ) && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 2 + ubj - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 + N - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (2.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  (2) ) && ((-lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)ubj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  (2) ) && ((-lbi + ubj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)ubi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
              return k;
        }
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((-5 * lbi - lbi*lbi*lbi) + (5 + 3 * lbi*lbi) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((21 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (7.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((24 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-15 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((6 - 6 * lbi) + (1 + 7 * lbi) * ubi + (-6 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((5 - 7 * lbi) + (5 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-1 + (-1 + 2 * N) * lbi) * ubi + ((2 - 2 * N) - lbi) * ubi*ubi + ubi*ubi*ubi) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ) && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((18 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-3 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((1 - 4 * lbi + lbi*lbi) + (4 - 2 * lbi) * ubj + ubj*ubj))  <= pc) && (pc <=  ((((3 - 2 * N) * lbi + lbi*lbi) + (-3 + 2 * N) * ubj - ubj*ubj)) ) && ((-1 - lbi + lbj == 0 && -1 - lbi + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbi + lbj == 0 && -1 - lbi + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((24 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-3 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((24 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((27 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj + (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((18 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + ((long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + N - k >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 2.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 1.0L/2.0L*(long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0) 
              return k;
        }
    }
    if(( ((((((8 - 4 * lbi) + 4 * ubi) + ((-7 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((7 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (4 - 2 * N) * lbi) + (-4 + 2 * N) * ubi) + (((1 - 2 * N) + (-3 + 2 * N) * lbi) + (3 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (5 - 2 * N) * lbi) + (-5 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + ((long double)lbi - (long double)ubi + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj - 3.0L/2.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubi*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/2.0L*(long double)ubi*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi + (long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj + (long double)ubj - (long double)lbi*(long double)ubj + (long double)ubi*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + ubi))  <= pc) && (pc <=  ((((((2 - 2 * lbi) + 2 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((6 - 2 * lbi) + 2 * ubi) + ((-5 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  ((((2 + ((-3 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((4 - 2 * lbi) + 2 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi) + 2 * ubi) + ((-5 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/2.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/2.0L*(long double)ubi*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)ubi - (long double)lbj + (long double)lbi*(long double)lbj - (long double)ubi*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 7.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (7.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi - 13.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 12 * lbi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((26 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-22 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + (long double)lbi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 7.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 18 * lbi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-10 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (7.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 13.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((3 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  ((((-1 + N) + (1 - N) * lbi) + ((-2 + N) + lbi) * lbj - lbj*lbj)) ) && ((-lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 7.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj - (long double)lbj*(long double)ubj - 1.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (4 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-10 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 7.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 18 * lbi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((32 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 1.0L/6.0L*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj + (long double)lbj*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + ((long double)lbi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj - 13.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - (long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj - 13.0L/6.0L*(long double)ubj + 3.0L/2.0L*(long double)lbi*(long double)ubj - 3.0L/2.0L*(long double)ubj*(long double)ubj + 1.0L/2.0L*(long double)lbi*(long double)ubj*(long double)ubj - 1.0L/3.0L*(long double)ubj*(long double)ubj*(long double)ubj),
            (1.0L - 3.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbi*(long double)lbi + 3.0L/2.0L*(long double)ubj - (long double)lbi*(long double)ubj + 1.0L/2.0L*(long double)ubj*(long double)ubj)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0) 
              return k;
        }
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((18 - 18 * lbi) + (26 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && -3 - lbj + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((18 - 18 * lbi) + (26 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (-11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (11.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -3 - lbj + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  ((((-6 * lbi + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((((6 - 18 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((7 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 14 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (14 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((14 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((24 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (23 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (5.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((24 - 18 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((2 - 3 * lbi) + 3 * ubi))  <= pc) && (pc <=  (((3 - 3 * lbi) + 3 * ubi)) ) && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubi + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((18 - 6 * lbi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((17 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 12 * lbi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (23 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((((12 - 12 * lbi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((2 - 2 * lbi) + 2 * lbj))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * lbj)) ) && ((-lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        k = lbj + 2;
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -3 + N - lbj >= 0) 
          return k;
    }
    if(( (((((18 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  ((((6 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  (((((18 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 6 * lbi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 6 * lbi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((17 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + (long double)lbj),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (((((54 - 36 * lbi) + (38 - 21 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-2 + 21 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-12 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 11.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (3.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((42 - 18 * lbi) + (32 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-14 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-6 * lbi - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((42 - 32 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (32 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 14 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((15 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi - 5.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && -3 - ubi + k >= 0) 
              return k;
        }
    }
    if(( (((((24 - 36 * lbi) + (26 - 21 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((10 + 21 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-12 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((4 - 6 * lbi) + 6 * ubi))  <= pc) && (pc <=  (((((2 - 2 * lbi) + (-1 + 3 * lbi) * ubi + (-2 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((3 - 3 * lbi) + (1 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj + 1.0L/2.0L*(long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L - 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((18 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((21 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) 
          return k;
    }
    if(( ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((((4 - 4 * lbi) + (1 + 5 * lbi) * ubi + (-4 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((3 - 5 * lbi) + (3 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - 4 * lbi) + (-1 + 5 * lbi) * ubi + (-4 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((5 - 5 * lbi) + (3 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( ((((((18 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (((((24 - 18 * lbi) + (26 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((6 - ubi + ubi*ubi*ubi) + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( ((((((12 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj + 1.0L/2.0L*(long double)lbj*(long double)lbj - 1.0L/2.0L*(long double)lbi*(long double)lbj*(long double)lbj + 1.0L/3.0L*(long double)lbj*(long double)lbj*(long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi - 1.0L/2.0L*(long double)lbj + (long double)lbi*(long double)lbj - 1.0L/2.0L*(long double)lbj*(long double)lbj),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) 
              return k;
        }
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && -3 - ubi + k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi + (long double)lbj),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) 
              return k;
        }
    }
    if(( ((((42 - 32 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (32 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && -3 - ubi + k >= 0) 
              return k;
        }
    }
    if(( (((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) ) )
    {
        const long double trahrhe_p[3] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi + 1.0L/3.0L*(long double)ubi + 1.0L/2.0L*(long double)ubi*(long double)ubi + 1.0L/6.0L*(long double)ubi*(long double)ubi*(long double)ubi),
            (-1.0L/2.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi - (long double)ubi - 1.0L/2.0L*(long double)ubi*(long double)ubi),
            (1.0L/2.0L - 1.0L/2.0L*(long double)lbi + 1.0L/2.0L*(long double)ubi)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(2, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(2, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((18 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (4)  <= pc) && (pc <=  ((((18 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L - 5.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (5.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = ubj + 2;
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0) 
              return k;
        }
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[4] = {
            -(long double)pc + (1.0L + 1.0L/6.0L*(long double)lbi - 1.0L/6.0L*(long double)lbi*(long double)lbi*(long double)lbi),
            (-1.0L/6.0L + 1.0L/2.0L*(long double)lbi*(long double)lbi),
            (-1.0L/2.0L*(long double)lbi),
            (1.0L/6.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(3, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(3, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + lbj)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) 
          return k;
    }
    if(( (((1 - lbi) + lbj))  <= pc) && (pc <=  (((1 - lbi) + lbj)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + ubi)) ) && ((-ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = ubi + 1;
        if (-1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
          return k;
    }
    if(( (((1 - lbi) + lbj))  <= pc) && (pc <=  (((1 - lbi) + lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) 
          return k;
    }
    if(( (((1 - lbi) + ubi))  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = ubi + 1;
        if (-1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) 
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + lbj)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) 
          return k;
    }
    if(( (((1 - lbi) + lbj))  <= pc) && (pc <=  (((1 - lbi) + lbj)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) 
              return k;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) 
              return k;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) ) )
    {
        k = lbj + 1;
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = ubi + 1;
        if (-1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) 
              return k;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        const long double trahrhe_p[2] = {
            -(long double)pc + (-(long double)lbj),
            (1.0L)};
        long double trahrhe_x[TRAHRHE_MAX_DEGREE];
        int trahrhe_n = trahrhe_real_roots(1, trahrhe_p, trahrhe_x);
        for (int trahrhe_k = 0; trahrhe_k < trahrhe_n; trahrhe_k++) {
            if (!(fabsl(trahrhe_x[trahrhe_k]) < 1e18L))
                continue;
            k = (long int)trahrhe_root_floor(1, trahrhe_p, trahrhe_x[trahrhe_k]);
            if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) 
              return k;
        }
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) 
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = lbi + 1;
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) 
          return k;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** k_trahrhe_k_dichotomy **************************************/
static inline long int k_trahrhe_k_dichotomy(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int k, i, j;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    if(lbi >= lbj ){
        k =  lbi + 1 ;
    }else{
        k =  lbj + 1;
}

    upper_bound = N - 1;
    fixed_upper_bound = N - 1;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;

    i = lbi;
    if(lbi >= lbj + 1 ){
        j =  lbi ;
    }else{
        j =  lbj;
}

		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

    i = lbi;
    if(lbi >= lbj + 1 ){
        j =  lbi ;
    }else{
        j =  lbj;
}
		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int k_trahrhe_k_first_rank(long int m,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int i, j;
    i = lbi;
    if(lbi >= lbj + 1 ){
        j =  lbi ;
    }else{
        j =  lbj;
}
	return k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
}
/************************************** k_trahrhe_k **************************************/
static inline long int k_trahrhe_k(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    if(lbi >= lbj ){
        trahrhe_lb =  lbi + 1 ;
    }else{
        trahrhe_lb =  lbj + 1;
}
    trahrhe_ub = N - 1;
	long int trahrhe_c = k_trahrhe_k_closed_form(pc, N, M, lbi, ubi, lbj, ubj);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && k_trahrhe_k_first_rank(trahrhe_c, N, M, lbi, ubi, lbj, ubj) <= pc
	    && (trahrhe_c == trahrhe_ub || k_trahrhe_k_first_rank(trahrhe_c + 1, N, M, lbi, ubi, lbj, ubj) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("k_trahrhe_k");
	return k_trahrhe_k_dichotomy(pc, N, M, lbi, ubi, lbj, ubj);
}
