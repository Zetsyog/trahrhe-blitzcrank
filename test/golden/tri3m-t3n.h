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
static inline long int i_Ehrhart(long int N,long int M)
{
    if((-1 + N >= 0 && M >= 0) )
    {
        return ((((N + N*N) + (N + N*N) * M))/2) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int k,long int N,long int M)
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
/************************************** i_trahrhe_i_dichotomy **************************************/
static inline long int i_trahrhe_i_dichotomy(long int pc,long int N,long int M)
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

		rank = i_Ranking(m, j, k, N, M);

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
		rank = i_Ranking(m, j, k, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int i_trahrhe_i_first_rank(long int m,long int N,long int M)
{
	long int j, k;
    j = 0;
    k = 0;
	return i_Ranking(m, j, k, N, M);
}
/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = N - 1;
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
    if((lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && M >= 0) )
    {
        return (((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi))/2) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,M,lbi,ubi) = (,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N,long int M)
{
    if((-1 + N >= 0 && M >= 0) )
    {
        return ((N + N * M)) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int k,long int N,long int M,long int lbi,long int ubi)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((((2 + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((1 + M) + (2 + 2 * M) * ubi) * j + (-1 - M) * j*j) + (2 + 2 * M) * i) + 2 * k))/2) ;
    }
    if((-j + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((((2 + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((3 + 3 * M) + (2 + 2 * M) * ubi) * j + (-1 - M) * j*j) + 2 * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((((1 + (-1 - M) * lbi) + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + j == 0 && lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0 && -2 + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-2 + i == 0 && -1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-lbi + i == 0 && -lbi + j == 0 && -lbi + ubi == 0 && -2 + lbi >= 0 && -1 + N - lbi >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-j + i == 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-1 + i == 0 && -1 + j == 0 && -1 + ubi == 0 && -1 + lbi == 0 && -2 + N >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-j + i == 0 && 1 - lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && 1 + lbi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((j == 0 && -1 + lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + (-1 - M) * lbi) + (1 + M) * i) + k)) ;
    }
    if((j == 0 && lbi == 0 && -1 + N - ubi >= 0 && -1 + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (1 + M) * i) + k)) ;
    }
    if((-lbi + i == 0 && j == 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((1 + k)) ;
    }
    if((i == 0 && j == 0 && lbi == 0 && ubi >= 0 && -1 + N - ubi >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((1 + k)) ;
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

    if(( ((((3 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((2 + 2 * M) + (1 + M) * lbi) * ubi))  <= pc) && (pc <=  (((((-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi))/2) ) && ((M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl((4.L*cpowl((long double)M,2.L)+8.L*(long double)M+4.L)*cpowl((long double)ubi,2.L)+(12.L*cpowl((long double)M,2.L)+24.L*(long double)M+12.L)*(long double)ubi+(-(8.L*(long double)M)-8.L)*(long double)pc+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*cpowl((long double)lbi,2.L)+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*(long double)lbi+17.L*cpowl((long double)M,2.L)+42.L*(long double)M+25.L)+(-(2.L*(long double)M)-2.L)*(long double)ubi-3.L*(long double)M-3.L)/(2.L*(long double)M+2.L)))+0.00000001);
        if (M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 + ubi - j >= 0)  
          return j;
    }
    if(( ((((2 + M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((2 + 2 * M) + (1 + M) * lbi) * ubi))  <= pc) && (pc <=  (((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi))/2) )  && ((M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl((4.L*cpowl((long double)M,2.L)+8.L*(long double)M+4.L)*cpowl((long double)ubi,2.L)+(12.L*cpowl((long double)M,2.L)+24.L*(long double)M+12.L)*(long double)ubi+(-(8.L*(long double)M)-8.L)*(long double)pc+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*cpowl((long double)lbi,2.L)+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*(long double)lbi+9.L*cpowl((long double)M,2.L)+26.L*(long double)M+17.L)+(-(2.L*(long double)M)-2.L)*(long double)ubi-3.L*(long double)M-3.L)/(2.L*(long double)M+2.L)))+0.00000001);
        if (M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0)  
          return j;
    }
    if(( ((((3 + 2 * M) + (-1 - M) * lbi) + (1 + M) * ubi))  <= pc) && (pc <=  ((((1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi)) )  && ((M >= 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-(long double)M-2.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0)  
          return j;
    }
    if(( ((((2 + M) + (1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi))  <= pc) && (pc <=  ((((1 + M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((2 + 2 * M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && -1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-(long double)M-2.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( (((3 + 2 * M) + (1 + M) * ubi))  <= pc) && (pc <=  (((1 + M) + (2 + 2 * M) * ubi)) ) && ((lbi == 0 && M >= 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && lbi == 0 && M >= 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( ((((2 + M) + (1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi))  <= pc) && (pc <=  ((((1 + M) + (1 + M) * lbi) + (-1 - M) * lbi * ubi + (1 + M) * ubi*ubi)) )  && ((M >= 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-(long double)M-2.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + ubi - j >= 0)  
          return j;
    }
    if(( ((5 + 4 * M))  <= pc) && (pc <=  ((5 + 5 * M)) ) && ((-2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && M >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && M >= 0)  
          return j;
    }
    if(( ((((2 + M) + (-1 - M) * lbi) + (1 + M) * ubi))  <= pc) && (pc <=  ((((2 + 2 * M) * lbi + (-1 - M) * lbi*lbi) + ((-1 - M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && -2 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0)  
          return j;
    }
    if(( ((1 + (1 + M) * lbi))  <= pc) && (pc <=  (((1 + M) + (1 + M) * lbi)) )  && ((-lbi + ubi == 0 && M >= 0 && -2 + lbi >= 0 && -1 + N - lbi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (-lbi + j == 0 && -lbi + ubi == 0 && M >= 0 && -2 + lbi >= 0 && -1 + N - lbi >= 0)  
          return j;
    }
    if(( (((1 + (1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi))  <= pc) && (pc <=  ((((2 + 2 * M) + (-1 - M) * lbi*lbi) + ((1 + M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((2 + 2 * M)) ) && ((-1 + ubi == 0 && -1 + lbi == 0 && -2 + N >= 0 && M >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -1 + ubi == 0 && -1 + lbi == 0 && -2 + N >= 0 && M >= 0)  
          return j;
    }
    if(( ((((2 + M) + (-1 - M) * lbi) + (1 + M) * ubi))  <= pc) && (pc <=  ((((2 + 2 * M) + (-1 - M) * lbi*lbi) + ((1 + M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && lbi >= 0 && 1 - lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && 1 - lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi)) ) && ((M >= 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && M >= 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  (((1 + M) + (1 + M) * ubi)) ) && ((lbi == 0 && M >= 0 && -1 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && lbi == 0 && M >= 0 && -1 + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((M >= 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && M >= 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((lbi == 0 && M >= 0 && ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && lbi == 0 && M >= 0 && ubi >= 0 && -1 + N - ubi >= 0)  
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

		rank = j_Ranking(m, i, k, N, M, lbi, ubi);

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
		rank = j_Ranking(m, i, k, N, M, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int j_trahrhe_j_first_rank(long int m,long int N,long int M,long int lbi,long int ubi)
{
	long int i, k;
    if(lbi >= m ){
        i =  lbi ;
    }else{
        i =  m;
}
    k = 0;
	return j_Ranking(m, i, k, N, M, lbi, ubi);
}
/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int M,long int lbi,long int ubi)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = ubi;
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
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && M >= 0 && lbj >= 0 && -1 + N - ubi >= 0) )
    {
        return (((((2 + 2 * M) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && M >= 0 && -1 + N - ubj >= 0 && lbj >= 0) )
    {
        return ((((((2 + 2 * M) + (2 + 2 * M) * ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj) + ((1 + M) + (2 + 2 * M) * ubi) * ubj + (-1 - M) * ubj*ubj))/2) ;
    }
    if((-lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0) )
    {
        return ((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && M >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (2 + 2 * M) * ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj) + ((1 + M) + (2 + 2 * M) * ubi) * ubj + (-1 - M) * ubj*ubj))/2) ;
    }
    if((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && M >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) + (((-1 - M) + (1 + M) * lbi) + (-1 - M) * ubi) * lbj) + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * ubj)) ;
    }
    fprintf(stderr,"Error k_Ehrhart: no corresponding domain: (,N,M,lbi,ubi,lbj,ubj) = (,%ld,%ld,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ehrhart */

/**************** k_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int k_Ehrhart_max(long int N,long int M)
{
    if((-2 + N >= 0 && M >= 0) )
    {
        return ((1 + M)) ;
    }
    if((-1 + N == 0 && M >= 0) )
    {
        return ((1 + M)) ;
    }
    fprintf(stderr,"Error k_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end k_Ehrhart_max */

/******************************** k_Ranking Polynomials ********************************/
static inline long int k_Ranking(long int k,long int i,long int j,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + k >= 0 && M - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + i == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + k >= 0 && M - k >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && 1 + lbi - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((((2 - 2 * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if((lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((((2 - 2 * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((1 - lbj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if((k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -ubi + ubj == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-ubi + i == 0 && k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && 1 - ubi + j >= 0 && ubi - j >= 0) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && -ubi + ubj == 0 && M >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbi + i == 0 && k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && M >= 0 && -2 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbj + j >= 0 && 1 + lbi - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && M >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + i == 0 && k == 0 && M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && k == 0 && M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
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

    if(( ((((4 + ubi) + (-4 - ubi) * lbj + lbj*lbj) + ((3 + ubi) - lbj) * ubj))  <= pc) && (pc <=  ((((((2 + 2 * M) + (2 + 2 * M) * ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj) + ((1 + M) + (2 + 2 * M) * ubi) * ubj + (-1 - M) * ubj*ubj))/2) ) && ((-1 + M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((cpowl((long double)ubj,2.L)+(5*-2.L*(long double)lbj)*(long double)ubj-2.L*(long double)pc+cpowl((long double)lbj,2.L)-5.L*(long double)lbj+6.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 + 2 * M) + 2 * M * ubi) + ((-5 - 3 * M) + -2 * M * ubi) * lbj + (1 + M) * lbj*lbj) + (((5 + M) + 2 * M * ubi) - 2 * lbj) * ubj + (1 - M) * ubj*ubj))/2) )  && ((-1 + M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 + 2 * M) + 2 * M * ubi) + ((-5 - 3 * M) + -2 * M * ubi) * lbj + (1 + M) * lbj*lbj) + (((5 + M) + 2 * M * ubi) - 2 * lbj) * ubj + (1 - M) * ubj*ubj))/2) )  && ((-1 + M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + 2 * M) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj))/2) )  && ((-ubi + ubj == 0 && -1 + M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (5)  <= pc) && (pc <=  ((3 + 3 * M)) )  && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && -1 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = floorl(creall((cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi-2.L*(long double)pc+cpowl((long double)lbj,2.L)-3.L*(long double)lbj)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L))+0.00000001);
        if (-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((4 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 + 2 * M) + 2 * M * ubi) + (-3 * M + -2 * M * ubi) * lbj + M * lbj*lbj) + (M + 2 * M * ubi) * ubj + -M * ubj*ubj))/2) )  && ((-1 + M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((4 - lbi - lbi*lbi) + ubi) + ((-3 + 2 * lbi) - ubi) * lbj) + ((3 + ubi) - lbj) * ubj))  <= pc) && (pc <=  (((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (2 + 2 * M) * ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj) + ((1 + M) + (2 + 2 * M) * ubi) * ubj + (-1 - M) * ubj*ubj))/2) )  && ((-1 + M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((cpowl((long double)ubj,2.L)+(5*-2.L*(long double)lbj)*(long double)ubj-2.L*(long double)pc+(2.L*(long double)lbi-4.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi+6.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((((6 + lbi - lbi*lbi) + 2 * ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((((4 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + 2 * M * ubi) + (((-4 - 2 * M) + (2 + 2 * M) * lbi) + -2 * M * ubi) * lbj) + (((5 + M) + 2 * M * ubi) - 2 * lbj) * ubj + (1 - M) * ubj*ubj))/2) )  && ((-1 + M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((((6 + lbi - lbi*lbi) + 2 * ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((((4 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + 2 * M * ubi) + (((-4 - 2 * M) + (2 + 2 * M) * lbi) + -2 * M * ubi) * lbj) + (((5 + M) + 2 * M * ubi) - 2 * lbj) * ubj + (1 - M) * ubj*ubj))/2) )  && ((-1 + M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((6 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  ((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj))/2) )  && ((-ubi + ubj == 0 && -1 + M >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((5 + 3 * lbi) - 3 * lbj))  <= pc) && (pc <=  ((((3 + 3 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * lbj)) )  && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -1 + M >= 0 && -2 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((((4 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((((2 + 2 * M) + (2 - M) * lbi + -M * lbi*lbi) + 2 * M * ubi) + (((-2 - 2 * M) + 2 * M * lbi) + -2 * M * ubi) * lbj) + (M + 2 * M * ubi) * ubj + -M * ubj*ubj))/2) )  && ((-1 + M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + 2 * M) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj))/2) )  && ((-1 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-4.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+cpowl((long double)lbj,2.L)-3.L*(long double)lbj+2.L))+0.00000001);
        if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((4 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + 2 * M) + 3 * M * ubi + M * ubi*ubi) + (-3 * M + -2 * M * ubi) * lbj + M * lbj*lbj))/2) )  && ((-1 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+cpowl((long double)lbj,2.L)-3.L*(long double)lbj+2.L))+0.00000001);
        if (lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((6 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  ((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj))/2) )  && ((-1 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi+2.L))+0.00000001);
        if (-1 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((4 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  ((((((2 + 2 * M) + (2 - M) * lbi + -M * lbi*lbi) + 3 * M * ubi + M * ubi*ubi) + (((-2 - 2 * M) + 2 * M * lbi) + -2 * M * ubi) * lbj))/2) )  && ((-1 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi+2.L))+0.00000001);
        if (-lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((3 - lbi) + ubi) + ((-2 + lbi) - ubi) * lbj) + ((2 - lbi) + ubi) * ubj))  <= pc) && (pc <=  ((((((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) + (((-1 - M) + (1 + M) * lbi) + (-1 - M) * ubi) * lbj) + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * ubj)) )  && ((-1 + M >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-(((long double)ubj-(long double)pc-(long double)lbj+2.L)/(((long double)ubi-(long double)lbi+1.L)*(long double)ubj+(1*-(long double)lbj)*(long double)ubi+((long double)lbi-1.L)*(long double)lbj-(long double)lbi+1.L)))+0.00000001);
        if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj))  <= pc) && (pc <=  ((((((1 + M) + -M * lbi) + M * ubi) + (((-1 - M) + M * lbi) + -M * ubi) * lbj) + (((1 + M) + -M * lbi) + M * ubi) * ubj)) )  && ((-1 + M >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)pc-1.L)/(((long double)ubi-(long double)lbi+1.L)*(long double)ubj+(1*-(long double)lbj)*(long double)ubi+((long double)lbi-1.L)*(long double)lbj-(long double)lbi+1.L))+0.00000001);
        if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((((6 - 5 * lbj + lbj*lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2) ) && ((M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((6 - lbi - lbi*lbi) + (-4 + 2 * lbi) * lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2) ) && ((M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2) ) && ((M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((4 - 5 * lbj + lbj*lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((4 - 5 * lbj + lbj*lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2) ) && ((-ubi + ubj == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (3) ) && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2) ) && ((M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + (-4 + 2 * lbi) * lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + (-4 + 2 * lbi) * lbj) + (5 - 2 * lbj) * ubj + ubj*ubj))/2) ) && ((M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2) ) && ((-ubi + ubj == 0 && M >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -ubi + ubj == 0 && M >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0)  
          return k;
    }
    if(( (((2 + lbi) - lbj))  <= pc) && (pc <=  (((3 + 2 * lbi) - 2 * lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && M >= 0 && -2 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = 0;
        if (k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && M >= 0 && -2 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0)  
          return k;
    }
    if(( (((2 - lbj) + ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj)) ) && ((M >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (((1 - lbj) + ubj)) ) && ((M >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (((1 + lbi) - lbj)) ) && ((M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (((1 + lbi) - lbj)) ) && ((M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = 0;
        if (k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0)  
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

    k = 0;

    upper_bound = M;
    fixed_upper_bound = M;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;

    if(lbi >= lbj ){
        i =  lbi ;
    }else{
        i =  lbj;
}
    j = lbj;

		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

    if(lbi >= lbj ){
        i =  lbi ;
    }else{
        i =  lbj;
}
    j = lbj;
		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int k_trahrhe_k_first_rank(long int m,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int i, j;
    if(lbi >= lbj ){
        i =  lbi ;
    }else{
        i =  lbj;
}
    j = lbj;
	return k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
}
/************************************** k_trahrhe_k **************************************/
static inline long int k_trahrhe_k(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = M;
	long int trahrhe_c = k_trahrhe_k_closed_form(pc, N, M, lbi, ubi, lbj, ubj);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && k_trahrhe_k_first_rank(trahrhe_c, N, M, lbi, ubi, lbj, ubj) <= pc
	    && (trahrhe_c == trahrhe_ub || k_trahrhe_k_first_rank(trahrhe_c + 1, N, M, lbi, ubi, lbj, ubj) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("k_trahrhe_k");
	return k_trahrhe_k_dichotomy(pc, N, M, lbi, ubi, lbj, ubj);
}
