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
    if((-1 + N >= 0 && -1 + M >= 0) )
    {
        return (N * M) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int N,long int M)
{
    if((-1 + i >= 0 && -1 + N - i >= 0 && j >= 0 && -1 + M - j >= 0) )
    {
        return (((1 + M * i) + j)) ;
    }
    if((i == 0 && -1 + N >= 0 && j >= 0 && -1 + M - j >= 0) )
    {
        return ((1 + j)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,N,M) = (%ld,%ld,%ld,%ld)\n",i,j,N,M);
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

    if(( ((1 + M))  <= pc) && (pc <=  (N * M) ) && ((-2 + N >= 0 && -1 + M >= 0) ) )
    {
        i = floorl(creall(((long double)pc-1.L)/(long double)M)+0.00000001);
        if (-1 + M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  (M) ) && ((-1 + N >= 0 && -1 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -1 + N >= 0 && -1 + M >= 0)  
          return i;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_i_dichotomy **************************************/
static inline long int trahrhe_i_dichotomy(long int pc,long int N,long int M)
{
	long int i, j;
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

		rank = Ranking(m, j, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = 0;
		rank = Ranking(m, j, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int trahrhe_i_first_rank(long int m,long int N,long int M)
{
	long int j;
    j = 0;
	return Ranking(m, j, N, M);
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

    if(( ((1 + M))  <= pc) && (pc <=  (N * M) ) && ((-1 + M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = floorl(creall((long double)pc-(long double)M*(long double)i-1.L)+0.00000001);
        if (-1 + i >= 0 && -1 + N - i >= 0 && j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (M) )  && ((i == 0 && -1 + N >= 0 && -1 + M >= 0) ) )
    {
        j = floorl(creall((long double)pc-1.L)+0.00000001);
        if (i == 0 && -1 + N >= 0 && j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_j_dichotomy **************************************/
static inline long int trahrhe_j_dichotomy(long int pc,long int i,long int N,long int M)
{
	long int j;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = 0;

    upper_bound = M - 1;
    fixed_upper_bound = M - 1;

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;


		rank = Ranking(i, m, N, M);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

		rank = Ranking(i, j+1, N, M);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int trahrhe_j_first_rank(long int m,long int i,long int N,long int M)
{
	return Ranking(i, m, N, M);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = M - 1;
	long int trahrhe_c = trahrhe_j_closed_form(pc, i, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_j_first_rank(trahrhe_c, i, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_j_first_rank(trahrhe_c + 1, i, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_j");
	return trahrhe_j_dichotomy(pc, i, N, M);
}
