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
static inline long int Ehrhart(long int N)
{
    if((-1 + N >= 0) )
    {
        return (((2 * N + 3 * N*N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N) = (,%ld)\n",N);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int k,long int N)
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
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,k,N) = (%ld,%ld,%ld,%ld)\n",i,j,k,N);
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
static inline long int trahrhe_i_closed_form(long int pc,long int N)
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
/************************************** trahrhe_i_dichotomy **************************************/
static inline long int trahrhe_i_dichotomy(long int pc,long int N)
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

		rank = Ranking(m, j, k, N);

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
		rank = Ranking(m, j, k, N);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int trahrhe_i_first_rank(long int m,long int N)
{
	long int j, k;
    j = 0;
    k = 0;
	return Ranking(m, j, k, N);
}
/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = N - 1;
	long int trahrhe_c = trahrhe_i_closed_form(pc, N);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_i_first_rank(trahrhe_c, N) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_i_first_rank(trahrhe_c + 1, N) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_i");
	return trahrhe_i_dichotomy(pc, N);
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
static inline long int trahrhe_j_closed_form(long int pc,long int i,long int N)
{
    long int j;

    if(( (3)  <= pc) && (pc <=  (((2 * N + 3 * N*N + N*N*N))/6) ) && ((-1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = floorl(creall((csqrtl(3.L)*csqrtl(24.L*(long double)pc-4.L*cpowl((long double)i,3.L)-12.L*cpowl((long double)i,2.L)-8.L*(long double)i-21.L)-3.L)/6.L)+0.00000001);
        if (-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0)  
          return j;
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) ) && ((-1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = 0;
        if (j == 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((i == 0 && -1 + N >= 0) ) )
    {
        j = 0;
        if (j == 0 && i == 0 && -1 + N >= 0)  
          return j;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_j_dichotomy **************************************/
static inline long int trahrhe_j_dichotomy(long int pc,long int i,long int N)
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

		rank = Ranking(i, m, k, N);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    k = 0;
		rank = Ranking(i, j+1, k, N);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int trahrhe_j_first_rank(long int m,long int i,long int N)
{
	long int k;
    k = 0;
	return Ranking(i, m, k, N);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = i;
	long int trahrhe_c = trahrhe_j_closed_form(pc, i, N);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_j_first_rank(trahrhe_c, i, N) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_j_first_rank(trahrhe_c + 1, i, N) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_j");
	return trahrhe_j_dichotomy(pc, i, N);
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
static inline long int trahrhe_k_closed_form(long int pc,long int i,long int j,long int N)
{
    long int k;

    if(( (3)  <= pc) && (pc <=  (((2 * N + 3 * N*N + N*N*N))/6) ) && ((-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0) ) )
    {
        k = floorl(creall((6.L*(long double)pc-3.L*cpowl((long double)j,2.L)-3.L*(long double)j-cpowl((long double)i,3.L)-3.L*cpowl((long double)i,2.L)-2.L*(long double)i-6.L)/6.L)+0.00000001);
        if (-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && j - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) ) && ((j == 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        k = 0;
        if (k == 0 && j == 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((j == 0 && i == 0 && -1 + N >= 0) ) )
    {
        k = 0;
        if (k == 0 && j == 0 && i == 0 && -1 + N >= 0)  
          return k;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_k_dichotomy **************************************/
static inline long int trahrhe_k_dichotomy(long int pc,long int i,long int j,long int N)
{
	long int k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    k = 0;

    upper_bound = j;
    fixed_upper_bound = j;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;


		rank = Ranking(i, j, m, N);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

		rank = Ranking(i, j, k+1, N);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int trahrhe_k_first_rank(long int m,long int i,long int j,long int N)
{
	return Ranking(i, j, m, N);
}
/************************************** trahrhe_k **************************************/
static inline long int trahrhe_k(long int pc,long int i,long int j,long int N)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = j;
	long int trahrhe_c = trahrhe_k_closed_form(pc, i, j, N);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_k_first_rank(trahrhe_c, i, j, N) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_k_first_rank(trahrhe_c + 1, i, j, N) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_k");
	return trahrhe_k_dichotomy(pc, i, j, N);
}
