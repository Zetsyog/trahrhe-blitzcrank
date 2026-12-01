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

/******************************** Ehrhart Polynomials ********************************/
static inline long int Ehrhart(long int N,long int M)
{
    if((-1 + N >= 0 && M >= 0) )
    {
        return ((((N + N*N) + (N + N*N) * M))/2) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int k,long int N,long int M)
{
    if((-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((((2 + (1 + M) * i + (1 + M) * i*i) + (2 + 2 * M) * j) + 2 * k))/2) ;
    }
    if((j == 0 && -1 + i >= 0 && -1 + N - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((2 + (1 + M) * i + (1 + M) * i*i) + 2 * k))/2) ;
    }
    if((j == 0 && i == 0 && -1 + N >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
    exit(1);
}  /* end Ranking */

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

/************************************** trahrhe_i_closed_form **************************************/
static inline long int trahrhe_i_closed_form(long int pc,long int N,long int M)
{
    long int i;

    if(( ((3 + 2 * M))  <= pc) && (pc <=  ((((N + N*N) + (N + N*N) * M))/2) ) && ((-2 + N >= 0 && M >= 0) ) )
    {
        i = floorl(creall((csqrtl((8.L*(long double)M+8.L)*(long double)pc-7.L*cpowl((long double)M,2.L)-22.L*(long double)M-15.L)-(long double)M-1.L)/(2.L*(long double)M+2.L))+0.00000001);
        if (M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((2 - N + N*N) + (2 - N + N*N) * M))/2) )  && ((-2 + N >= 0 && M >= 0) ) )
    {
        i = floorl(creall((csqrtl((8.L*(long double)M+8.L)*(long double)pc+cpowl((long double)M,2.L)-6.L*(long double)M-7.L)-(long double)M-1.L)/(2.L*(long double)M+2.L))+0.00000001);
        if (M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((-1 + N >= 0 && M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -1 + N >= 0 && M >= 0)  
          return i;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_i_dichotomy **************************************/
static inline long int trahrhe_i_dichotomy(long int pc,long int N,long int M)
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

		rank = Ranking(m, j, k, N, M);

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
		rank = Ranking(m, j, k, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int trahrhe_i_first_rank(long int m,long int N,long int M)
{
	long int j, k;
    j = 0;
    k = 0;
	return Ranking(m, j, k, N, M);
}
/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = N - 1;
	long int trahrhe_c = trahrhe_i_closed_form(pc, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_i_first_rank(trahrhe_c, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_i_first_rank(trahrhe_c + 1, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_i");
	return trahrhe_i_dichotomy(pc, N, M);
}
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

/************************************** trahrhe_j_closed_form **************************************/
static inline long int trahrhe_j_closed_form(long int pc,long int i,long int N,long int M)
{
    long int j;

    if(( ((3 + 2 * M))  <= pc) && (pc <=  ((((N + N*N) + (N + N*N) * M))/2) ) && ((M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = floorl(creall((2.L*(long double)pc+(-(long double)M-1.L)*cpowl((long double)i,2.L)+(-(long double)M-1.L)*(long double)i-2.L)/(2.L*(long double)M+2.L))+0.00000001);
        if (M >= 0 && -1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((2 - N + N*N) + (2 - N + N*N) * M))/2) ) && ((M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = 0;
        if (j == 0 && M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((i == 0 && -1 + N >= 0 && M >= 0) ) )
    {
        j = 0;
        if (j == 0 && i == 0 && -1 + N >= 0 && M >= 0)  
          return j;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_j_dichotomy **************************************/
static inline long int trahrhe_j_dichotomy(long int pc,long int i,long int N,long int M)
{
	long int j, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = 0;

    upper_bound = i;
    fixed_upper_bound = i;

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;

    k = 0;

		rank = Ranking(i, m, k, N, M);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    k = 0;
		rank = Ranking(i, j+1, k, N, M);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int trahrhe_j_first_rank(long int m,long int i,long int N,long int M)
{
	long int k;
    k = 0;
	return Ranking(i, m, k, N, M);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = i;
	long int trahrhe_c = trahrhe_j_closed_form(pc, i, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_j_first_rank(trahrhe_c, i, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_j_first_rank(trahrhe_c + 1, i, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_j");
	return trahrhe_j_dichotomy(pc, i, N, M);
}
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

/************************************** trahrhe_k_closed_form **************************************/
static inline long int trahrhe_k_closed_form(long int pc,long int i,long int j,long int N,long int M)
{
    long int k;

    if(( ((3 + 2 * M))  <= pc) && (pc <=  ((((N + N*N) + (N + N*N) * M))/2) ) && ((M >= 0 && -1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+(-(2.L*(long double)M)-2.L)*(long double)j+(-(long double)M-1.L)*cpowl((long double)i,2.L)+(-(long double)M-1.L)*(long double)i-2.L)/2.L)+0.00000001);
        if (-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((2 - N + N*N) + (2 - N + N*N) * M))/2) )  && ((j == 0 && M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+(-(long double)M-1.L)*cpowl((long double)i,2.L)+(-(long double)M-1.L)*(long double)i-2.L)/2.L)+0.00000001);
        if (j == 0 && -1 + i >= 0 && -1 + N - i >= 0 && k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) )  && ((j == 0 && i == 0 && -1 + N >= 0 && M >= 0) ) )
    {
        k = floorl(creall((long double)pc-1.L)+0.00000001);
        if (j == 0 && i == 0 && -1 + N >= 0 && k >= 0 && M - k >= 0)  
          return k;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_k_dichotomy **************************************/
static inline long int trahrhe_k_dichotomy(long int pc,long int i,long int j,long int N,long int M)
{
	long int k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    k = 0;

    upper_bound = M;
    fixed_upper_bound = M;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;


		rank = Ranking(i, j, m, N, M);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

		rank = Ranking(i, j, k+1, N, M);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int trahrhe_k_first_rank(long int m,long int i,long int j,long int N,long int M)
{
	return Ranking(i, j, m, N, M);
}
/************************************** trahrhe_k **************************************/
static inline long int trahrhe_k(long int pc,long int i,long int j,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = M;
	long int trahrhe_c = trahrhe_k_closed_form(pc, i, j, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_k_first_rank(trahrhe_c, i, j, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_k_first_rank(trahrhe_c + 1, i, j, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_k");
	return trahrhe_k_dichotomy(pc, i, j, N, M);
}
