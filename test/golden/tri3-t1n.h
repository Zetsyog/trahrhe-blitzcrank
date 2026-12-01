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
        i = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-972.L*(long double)pc+971.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+12.L))/6.L-1.L),(1.L/3.L))+1.L/(3.L*cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-972.L*(long double)pc+971.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+12.L))/6.L-1.L),(1.L/3.L)))-1.L)+0.00000001);
        if (-1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) )  && ((-2 + N >= 0) ) )
    {
        i = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+6.L))/6.L-1.L),(1.L/3.L))+1.L/(3.L*cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+6.L))/6.L-1.L),(1.L/3.L)))-1.L)+0.00000001);
        if (-1 + i >= 0 && -1 + N - i >= 0)  
          return i;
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
