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
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(-(81.L*cpowl((long double)ubi,4.L))-(648.L*(long double)pc+108.L*cpowl((long double)lbi,3.L)+324.L*cpowl((long double)lbi,2.L)+216.L*(long double)lbi-324.L)*cpowl((long double)ubi,3.L)-(3888.L*(long double)pc+648.L*cpowl((long double)lbi,3.L)+1944.L*cpowl((long double)lbi,2.L)+1296.L*(long double)lbi-3042.L)*cpowl((long double)ubi,2.L)-(11016.L*(long double)pc+1836.L*cpowl((long double)lbi,3.L)+5508.L*cpowl((long double)lbi,2.L)+3672.L*(long double)lbi-10548.L)*(long double)ubi+3888.L*cpowl((long double)pc,2.L)-(-(1296.L*cpowl((long double)lbi,3.L))-3888.L*cpowl((long double)lbi,2.L)-2592.L*(long double)lbi+23328.L)*(long double)pc+108.L*cpowl((long double)lbi,6.L)+648.L*cpowl((long double)lbi,5.L)+1404.L*cpowl((long double)lbi,4.L)-2592.L*cpowl((long double)lbi,3.L)-11232.L*cpowl((long double)lbi,2.L)-7776.L*(long double)lbi+19367.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)ubi+3.L),3.L)/216.L+(((3.L*(long double)ubi+3.L)*(3.L*(long double)ubi+11.L))/4.L-(3.L*(cpowl((long double)lbi,3.L)+3.L*cpowl((long double)lbi,2.L)+2.L*(long double)lbi+6.L*(long double)pc-12.L))/2.L)/6.L),(1.L/3.L))-((-(cpowl((3.L*(long double)ubi+3.L),2.L)/36.L)-(3.L*(long double)ubi+11.L)/6.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(-(81.L*cpowl((long double)ubi,4.L))-(648.L*(long double)pc+108.L*cpowl((long double)lbi,3.L)+324.L*cpowl((long double)lbi,2.L)+216.L*(long double)lbi-324.L)*cpowl((long double)ubi,3.L)-(3888.L*(long double)pc+648.L*cpowl((long double)lbi,3.L)+1944.L*cpowl((long double)lbi,2.L)+1296.L*(long double)lbi-3042.L)*cpowl((long double)ubi,2.L)-(11016.L*(long double)pc+1836.L*cpowl((long double)lbi,3.L)+5508.L*cpowl((long double)lbi,2.L)+3672.L*(long double)lbi-10548.L)*(long double)ubi+3888.L*cpowl((long double)pc,2.L)-(-(1296.L*cpowl((long double)lbi,3.L))-3888.L*cpowl((long double)lbi,2.L)-2592.L*(long double)lbi+23328.L)*(long double)pc+108.L*cpowl((long double)lbi,6.L)+648.L*cpowl((long double)lbi,5.L)+1404.L*cpowl((long double)lbi,4.L)-2592.L*cpowl((long double)lbi,3.L)-11232.L*cpowl((long double)lbi,2.L)-7776.L*(long double)lbi+19367.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)ubi+3.L),3.L)/216.L+(((3.L*(long double)ubi+3.L)*(3.L*(long double)ubi+11.L))/4.L-(3.L*(cpowl((long double)lbi,3.L)+3.L*cpowl((long double)lbi,2.L)+2.L*(long double)lbi+6.L*(long double)pc-12.L))/2.L)/6.L),(1.L/3.L))+(3.L*(long double)ubi+3.L)/6.L)+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 + ubi - j >= 0)  
          return j;
    }
    if(( ((((4 - 3 * lbi - 4 * lbi*lbi - lbi*lbi*lbi) + (6 + 5 * lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi))/6) )  && ((lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(-(81.L*cpowl((long double)ubi,4.L))-(648.L*(long double)pc+108.L*cpowl((long double)lbi,3.L)+324.L*cpowl((long double)lbi,2.L)+216.L*(long double)lbi)*cpowl((long double)ubi,3.L)-(3888.L*(long double)pc+648.L*cpowl((long double)lbi,3.L)+1944.L*cpowl((long double)lbi,2.L)+1296.L*(long double)lbi-1962.L)*cpowl((long double)ubi,2.L)-(7128.L*(long double)pc+1188.L*cpowl((long double)lbi,3.L)+3564.L*cpowl((long double)lbi,2.L)+2376.L*(long double)lbi-4608.L)*(long double)ubi+3888.L*cpowl((long double)pc,2.L)-(-(1296.L*cpowl((long double)lbi,3.L))-3888.L*cpowl((long double)lbi,2.L)-2592.L*(long double)lbi+11664.L)*(long double)pc+108.L*cpowl((long double)lbi,6.L)+648.L*cpowl((long double)lbi,5.L)+1404.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-5400.L*cpowl((long double)lbi,2.L)-3888.L*(long double)lbi+6551.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)ubi+3.L),3.L)/216.L+(((3.L*(long double)ubi+3.L)*(3.L*(long double)ubi+5.L))/4.L-(3.L*(cpowl((long double)lbi,3.L)+3.L*cpowl((long double)lbi,2.L)+2.L*(long double)lbi+6.L*(long double)pc-6.L))/2.L)/6.L),(1.L/3.L))-((-(cpowl((3.L*(long double)ubi+3.L),2.L)/36.L)-(3.L*(long double)ubi+5.L)/6.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(-(81.L*cpowl((long double)ubi,4.L))-(648.L*(long double)pc+108.L*cpowl((long double)lbi,3.L)+324.L*cpowl((long double)lbi,2.L)+216.L*(long double)lbi)*cpowl((long double)ubi,3.L)-(3888.L*(long double)pc+648.L*cpowl((long double)lbi,3.L)+1944.L*cpowl((long double)lbi,2.L)+1296.L*(long double)lbi-1962.L)*cpowl((long double)ubi,2.L)-(7128.L*(long double)pc+1188.L*cpowl((long double)lbi,3.L)+3564.L*cpowl((long double)lbi,2.L)+2376.L*(long double)lbi-4608.L)*(long double)ubi+3888.L*cpowl((long double)pc,2.L)-(-(1296.L*cpowl((long double)lbi,3.L))-3888.L*cpowl((long double)lbi,2.L)-2592.L*(long double)lbi+11664.L)*(long double)pc+108.L*cpowl((long double)lbi,6.L)+648.L*cpowl((long double)lbi,5.L)+1404.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-5400.L*cpowl((long double)lbi,2.L)-3888.L*(long double)lbi+6551.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)ubi+3.L),3.L)/216.L+(((3.L*(long double)ubi+3.L)*(3.L*(long double)ubi+5.L))/4.L-(3.L*(cpowl((long double)lbi,3.L)+3.L*cpowl((long double)lbi,2.L)+2.L*(long double)lbi+6.L*(long double)pc-6.L))/2.L)/6.L),(1.L/3.L))+(3.L*(long double)ubi+3.L)/6.L)+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0)  
          return j;
    }
    if(( (((4 - lbi) + ubi))  <= pc) && (pc <=  ((((lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2) )  && ((-2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-10.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+10.L*(long double)lbi-7.L)-(long double)ubi+(long double)lbi-3.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0)  
          return j;
    }
    if(( ((((4 + 3 * lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((2 - 3 * lbi - 4 * lbi*lbi - lbi*lbi*lbi) + (6 + 5 * lbi + lbi*lbi) * ubi))/2) )  && ((-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-10.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+10.L*(long double)lbi-7.L)-(long double)ubi+(long double)lbi-3.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( ((4 + ubi))  <= pc) && (pc <=  ((1 + 3 * ubi)) ) && ((lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( ((((4 + 3 * lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((3 + lbi) * ubi + -lbi * ubi*ubi + ubi*ubi*ubi))/2) )  && ((-1 + lbi >= 0 && -1 - lbi + ubi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-10.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+10.L*(long double)lbi-7.L)-(long double)ubi+(long double)lbi-3.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + ubi - j >= 0)  
          return j;
    }
    if(( (6)  <= pc) && (pc <=  (7) ) && ((-2 + ubi == 0 && lbi == 0 && -3 + N >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0)  
          return j;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  ((((lbi + 2 * lbi*lbi - lbi*lbi*lbi) + (-lbi + lbi*lbi) * ubi))/2) )  && ((-2 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)-(long double)ubi+(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0)  
          return j;
    }
    if(( ((((2 + lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  (((2 + (3 - lbi) * ubi + (2 - lbi) * ubi*ubi + ubi*ubi*ubi))/2) )  && ((-1 + lbi >= 0 && -lbi + ubi >= 0 && 1 + lbi - ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)-(long double)ubi+(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-1 + lbi >= 0 && 1 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && ubi - j >= 0)  
          return j;
    }
    if(( (3)  <= pc) && (pc <=  (4) ) && ((-1 + ubi == 0 && lbi == 0 && -2 + N >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -1 + ubi == 0 && lbi == 0 && -2 + N >= 0)  
          return j;
    }
    if(( ((((2 + lbi - lbi*lbi*lbi) + (lbi + lbi*lbi) * ubi))/2)  <= pc) && (pc <=  ((((6 + 3 * lbi - 2 * lbi*lbi - lbi*lbi*lbi) + (2 + 3 * lbi + lbi*lbi) * ubi))/2) )  && ((-1 + lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)-(long double)ubi+(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-1 + lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0)  
          return j;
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
