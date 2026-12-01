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
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(324*-648.L*(long double)ubi)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)-1620.L*(long double)ubi+1080.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+3726.L*cpowl((long double)ubi,2.L)-2376.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-3726.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+2187.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-486.L*cpowl((long double)lbj,2.L)-810.L*(long double)lbj-4860.L)*(long double)ubi-1368.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3186.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+1458.L*cpowl((long double)lbj,2.L)+2106.L*(long double)lbj-810.L)*cpowl((long double)ubi,2.L)+(972.L*(long double)pc-324.L*cpowl((long double)lbj,3.L)+2430.L*cpowl((long double)lbj,2.L)+2754.L*(long double)lbj-6336.L)*(long double)ubi+3888.L*(long double)pc-1296.L*cpowl((long double)lbj,3.L)+1944.L*cpowl((long double)lbj,2.L)+3240.L*(long double)lbj-6012.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)+162.L*cpowl((long double)lbj,2.L)-54.L*(long double)lbj-162.L)*cpowl((long double)ubi,3.L)-(972.L*(long double)pc-243.L*cpowl((long double)lbj,4.L)-810.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+648.L*(long double)lbj+549.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj-324.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1188.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1674.L*(long double)lbj-1116.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+3888.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2106.L*cpowl((long double)lbj,3.L)-1269.L*cpowl((long double)lbj,2.L)-3240.L*(long double)lbj+2516.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L+(((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)-3.L*(long double)ubj-4.L)*(-(3.L*(long double)ubi)-3.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+3.L*cpowl((long double)ubj,2.L)+15.L*(long double)ubj+18.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-3.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)-3.L*(long double)ubj-4.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(324*-648.L*(long double)ubi)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)-1620.L*(long double)ubi+1080.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+3726.L*cpowl((long double)ubi,2.L)-2376.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-3726.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+2187.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-486.L*cpowl((long double)lbj,2.L)-810.L*(long double)lbj-4860.L)*(long double)ubi-1368.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3186.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+1458.L*cpowl((long double)lbj,2.L)+2106.L*(long double)lbj-810.L)*cpowl((long double)ubi,2.L)+(972.L*(long double)pc-324.L*cpowl((long double)lbj,3.L)+2430.L*cpowl((long double)lbj,2.L)+2754.L*(long double)lbj-6336.L)*(long double)ubi+3888.L*(long double)pc-1296.L*cpowl((long double)lbj,3.L)+1944.L*cpowl((long double)lbj,2.L)+3240.L*(long double)lbj-6012.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)+162.L*cpowl((long double)lbj,2.L)-54.L*(long double)lbj-162.L)*cpowl((long double)ubi,3.L)-(972.L*(long double)pc-243.L*cpowl((long double)lbj,4.L)-810.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+648.L*(long double)lbj+549.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj-324.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1188.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1674.L*(long double)lbj-1116.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+3888.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2106.L*cpowl((long double)lbj,3.L)-1269.L*cpowl((long double)lbj,2.L)-3240.L*(long double)lbj+2516.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L+(((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)-3.L*(long double)ubj-4.L)*(-(3.L*(long double)ubi)-3.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+3.L*cpowl((long double)ubj,2.L)+15.L*(long double)ubj+18.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-3.L))/3.L)+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((-12 + 10 * ubi))  <= pc) && (pc <=  ((-11 + 10 * ubi)) )  && ((-ubi + ubj == 0 && 3 - ubi + lbj == 0 && lbi >= 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+1134.L*(long double)ubi+189.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))-810.L*cpowl((long double)ubi,2.L)+216.L*(long double)ubi+162.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+729.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1296.L*(long double)lbj+810.L)*(long double)ubi-972.L*(long double)pc+324.L*cpowl((long double)lbj,3.L)-486.L*cpowl((long double)lbj,2.L)-810.L*(long double)lbj-99.L)*cpowl((long double)ubj,2.L)-(-(648.L*cpowl((long double)ubi,4.L))+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3996.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+2430.L*cpowl((long double)lbj,2.L)+3078.L*(long double)lbj-4860.L)*cpowl((long double)ubi,2.L)+(2916.L*(long double)pc-972.L*cpowl((long double)lbj,3.L)+1944.L*cpowl((long double)lbj,2.L)+2916.L*(long double)lbj-1584.L)*(long double)ubi+972.L*(long double)pc-324.L*cpowl((long double)lbj,3.L)+486.L*cpowl((long double)lbj,2.L)+810.L*(long double)lbj-36.L)*(long double)ubj-324.L*cpowl((long double)ubi,5.L)-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+1296.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-324.L*cpowl((long double)lbj,2.L)-540.L*(long double)lbj+324.L)*cpowl((long double)ubi,3.L)-(-(243.L*cpowl((long double)lbj,4.L))-486.L*cpowl((long double)lbj,3.L)+1053.L*cpowl((long double)lbj,2.L)+1296.L*(long double)lbj-1584.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+2592.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-2160.L*cpowl((long double)lbj,3.L)+486.L*cpowl((long double)lbj,2.L)+2160.L*(long double)lbj+36.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+810.L*cpowl((long double)lbj,3.L)+675.L*cpowl((long double)lbj,2.L)-4.L)/(2.L*cpowl(3.L,(3.L/2.L)))+((-(3.L*(long double)ubi)-3.L)*((6.L*(long double)ubj+3.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+2.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+3.L*cpowl((long double)ubi,2.L)+9.L*(long double)ubi))/6.L+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-3.L),2.L))/9.L+((6.L*(long double)ubj+3.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+2.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+1134.L*(long double)ubi+189.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))-810.L*cpowl((long double)ubi,2.L)+216.L*(long double)ubi+162.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+729.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1296.L*(long double)lbj+810.L)*(long double)ubi-972.L*(long double)pc+324.L*cpowl((long double)lbj,3.L)-486.L*cpowl((long double)lbj,2.L)-810.L*(long double)lbj-99.L)*cpowl((long double)ubj,2.L)-(-(648.L*cpowl((long double)ubi,4.L))+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3996.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+2430.L*cpowl((long double)lbj,2.L)+3078.L*(long double)lbj-4860.L)*cpowl((long double)ubi,2.L)+(2916.L*(long double)pc-972.L*cpowl((long double)lbj,3.L)+1944.L*cpowl((long double)lbj,2.L)+2916.L*(long double)lbj-1584.L)*(long double)ubi+972.L*(long double)pc-324.L*cpowl((long double)lbj,3.L)+486.L*cpowl((long double)lbj,2.L)+810.L*(long double)lbj-36.L)*(long double)ubj-324.L*cpowl((long double)ubi,5.L)-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+1296.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-324.L*cpowl((long double)lbj,2.L)-540.L*(long double)lbj+324.L)*cpowl((long double)ubi,3.L)-(-(243.L*cpowl((long double)lbj,4.L))-486.L*cpowl((long double)lbj,3.L)+1053.L*cpowl((long double)lbj,2.L)+1296.L*(long double)lbj-1584.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+2592.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-2160.L*cpowl((long double)lbj,3.L)+486.L*cpowl((long double)lbj,2.L)+2160.L*(long double)lbj+36.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+810.L*cpowl((long double)lbj,3.L)+675.L*cpowl((long double)lbj,2.L)-4.L)/(2.L*cpowl(3.L,(3.L/2.L)))+((-(3.L*(long double)ubi)-3.L)*((6.L*(long double)ubj+3.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+2.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+3.L*cpowl((long double)ubi,2.L)+9.L*(long double)ubi))/6.L+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-3.L))/3.L)+0.00000001);
        if (1 - ubi + k == 0 && -ubi + ubj == 0 && 3 - ubi + lbj == 0 && lbi >= 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return k;
    }
    if(( ((((6 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj+648.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-16488.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+2916.L*cpowl((long double)lbj,2.L)+4266.L*(long double)lbj-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj+648.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-16488.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+2916.L*cpowl((long double)lbj,2.L)+4266.L*(long double)lbj-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && -1 + ubi - k >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((12 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj+648.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-16488.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+2916.L*cpowl((long double)lbj,2.L)+4266.L*(long double)lbj-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj+648.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-16488.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+2916.L*cpowl((long double)lbj,2.L)+4266.L*(long double)lbj-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -4 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((12 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 3 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj+648.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-16488.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+2916.L*cpowl((long double)lbj,2.L)+4266.L*(long double)lbj-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj+648.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-16488.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+2916.L*cpowl((long double)lbj,2.L)+4266.L*(long double)lbj-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 3 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((((4 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj-324.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+3060.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-7938.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-11628.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-3924.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+2430.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+1413.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+1944.L*cpowl((long double)lbj,2.L)+3294.L*(long double)lbj-3204.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+3888.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2106.L*cpowl((long double)lbj,3.L)-1269.L*cpowl((long double)lbj,2.L)-3240.L*(long double)lbj+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+324.L*cpowl((long double)lbj,3.L)-1458.L*cpowl((long double)lbj,2.L)-1782.L*(long double)lbj-324.L)*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+3060.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+4050.L*(long double)lbj-7938.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc-1620.L*cpowl((long double)lbj,3.L)+3402.L*cpowl((long double)lbj,2.L)+5022.L*(long double)lbj-11628.L)*(long double)ubi+1944.L*(long double)pc-648.L*cpowl((long double)lbj,3.L)+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-3924.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+216.L*cpowl((long double)lbj,3.L)-810.L*cpowl((long double)lbj,2.L)-1026.L*(long double)lbj+2430.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-162.L*cpowl((long double)lbj,3.L)+81.L*cpowl((long double)lbj,2.L)+1413.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+324.L*cpowl((long double)lbj,5.L)-162.L*cpowl((long double)lbj,4.L)-1836.L*cpowl((long double)lbj,3.L)+1944.L*cpowl((long double)lbj,2.L)+3294.L*(long double)lbj-3204.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-(648.L*cpowl((long double)lbj,3.L)-972.L*cpowl((long double)lbj,2.L)-1620.L*(long double)lbj+3888.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2106.L*cpowl((long double)lbj,3.L)-1269.L*cpowl((long double)lbj,2.L)-3240.L*(long double)lbj+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((((2 - 2 * lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - lbi) + (4 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 6 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(324*-648.L*(long double)ubi)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)-1620.L*(long double)ubi+1080.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+3726.L*cpowl((long double)ubi,2.L)-2376.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-3726.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+2187.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-486.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi-4860.L)*(long double)ubi-1368.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3186.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(1458*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1458*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-810.L)*cpowl((long double)ubi,2.L)+(972.L*(long double)pc+(2430*-486.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(2430*-486.L*(long double)lbi)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-6336.L)*(long double)ubi+3888.L*(long double)pc+(1944*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944*-1944.L*(long double)lbi)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+1944.L*cpowl((long double)lbi,2.L)+1296.L*(long double)lbi-6012.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi+162.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi+162.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi-162.L)*cpowl((long double)ubi,3.L)-(972.L*(long double)pc-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(81*-486.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(324*-486.L*(long double)lbi)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi+549.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj-324.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi+1296.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-162.L*(long double)lbi+1782.L)*(long double)lbj-54.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-108.L*(long double)lbi-1116.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3888.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi+1701.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi+1944.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)-1836.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi+2516.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L+(((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)-3.L*(long double)ubj-4.L)*(-(3.L*(long double)ubi)-3.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+3.L*cpowl((long double)ubj,2.L)+15.L*(long double)ubj+18.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-3.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)-3.L*(long double)ubj-4.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(324*-648.L*(long double)ubi)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)-1620.L*(long double)ubi+1080.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+3726.L*cpowl((long double)ubi,2.L)-2376.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-3726.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+2187.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-486.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi-4860.L)*(long double)ubi-1368.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3186.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(1458*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1458*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-810.L)*cpowl((long double)ubi,2.L)+(972.L*(long double)pc+(2430*-486.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(2430*-486.L*(long double)lbi)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-6336.L)*(long double)ubi+3888.L*(long double)pc+(1944*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944*-1944.L*(long double)lbi)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+1944.L*cpowl((long double)lbi,2.L)+1296.L*(long double)lbi-6012.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi+162.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi+162.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi-162.L)*cpowl((long double)ubi,3.L)-(972.L*(long double)pc-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(81*-486.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(324*-486.L*(long double)lbi)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi+549.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj-324.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi+1296.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-162.L*(long double)lbi+1782.L)*(long double)lbj-54.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-108.L*(long double)lbi-1116.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3888.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi+1701.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi+1944.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)-1836.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi+2516.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L+(((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)-3.L*(long double)ubj-4.L)*(-(3.L*(long double)ubi)-3.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+3.L*cpowl((long double)ubj,2.L)+15.L*(long double)ubj+18.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-3.L))/3.L)+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 + ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((18 + 12 * lbi + 2 * lbi*lbi) - 2 * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((19 + 12 * lbi + 2 * lbi*lbi) - 2 * lbj - 2 * lbj*lbj)) )  && ((-3 - lbi + ubj == 0 && -3 - lbi + ubi == 0 && -4 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+486.L*(long double)ubi+648.L*(long double)lbi+2133.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1782.L*cpowl((long double)ubi,2.L)+(-(2592.L*(long double)lbi)-6264.L)*(long double)ubi-1296.L*(long double)lbi-3726.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-3402.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+2916.L*(long double)lbi+6885.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-972.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)+3402.L*(long double)lbi+6048.L)*(long double)ubi-972.L*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-486.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)+1296.L*cpowl((long double)lbi,2.L)+11934.L*(long double)lbi+20637.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-648.L*(long double)lbi-5130.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(2430*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(2430*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)-1944.L*(long double)lbi-2052.L)*cpowl((long double)ubi,2.L)+(2916.L*(long double)pc+(1944*-1458.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944*-1458.L*(long double)lbi)*(long double)lbj+486.L*cpowl((long double)lbi,3.L)-2592.L*cpowl((long double)lbi,2.L)-23382.L*(long double)lbi-37278.L)*(long double)ubi+972.L*(long double)pc+(486*-486.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(486*-486.L*(long double)lbi)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)-1296.L*cpowl((long double)lbi,2.L)-11286.L*(long double)lbi-18828.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi+162.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi+162.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)+1728.L*(long double)lbi+1782.L)*cpowl((long double)ubi,3.L)-(972.L*(long double)pc-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(-(1458.L*(long double)lbi)-1863.L)*cpowl((long double)lbj,2.L)+(-(1458.L*(long double)lbi)-1620.L)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)+324.L*cpowl((long double)lbi,2.L)+1566.L*(long double)lbi+4653.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj-1944.L*(long double)lbi-4212.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)+4698.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)+4212.L*(long double)lbi+3726.L)*(long double)lbj-324.L*cpowl((long double)lbi,4.L)-702.L*cpowl((long double)lbi,3.L)+4860.L*cpowl((long double)lbi,2.L)+16794.L*(long double)lbi+12276.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)+6156.L*(long double)lbi+11664.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)-162.L*cpowl((long double)lbi,3.L)-3321.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi+5589.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)-162.L*cpowl((long double)lbi,3.L)-3078.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+5832.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)-1026.L*cpowl((long double)lbi,4.L)-2808.L*cpowl((long double)lbi,3.L)+1539.L*cpowl((long double)lbi,2.L)+10944.L*(long double)lbi+7556.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L+((-(6.L*(long double)lbi)+(6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj-16.L)*(-(3.L*(long double)ubi)-3.L)-3.L*(-cpowl((long double)lbi,3.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+25.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+54.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-3.L),2.L))/9.L+(-(6.L*(long double)lbi)+(6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj-16.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+486.L*(long double)ubi+648.L*(long double)lbi+2133.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1782.L*cpowl((long double)ubi,2.L)+(-(2592.L*(long double)lbi)-6264.L)*(long double)ubi-1296.L*(long double)lbi-3726.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-3402.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj+2916.L*(long double)lbi+6885.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-972.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)+3402.L*(long double)lbi+6048.L)*(long double)ubi-972.L*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-486.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)+1296.L*cpowl((long double)lbi,2.L)+11934.L*(long double)lbi+20637.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-648.L*(long double)lbi-5130.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(2430*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(2430*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)-1944.L*(long double)lbi-2052.L)*cpowl((long double)ubi,2.L)+(2916.L*(long double)pc+(1944*-1458.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944*-1458.L*(long double)lbi)*(long double)lbj+486.L*cpowl((long double)lbi,3.L)-2592.L*cpowl((long double)lbi,2.L)-23382.L*(long double)lbi-37278.L)*(long double)ubi+972.L*(long double)pc+(486*-486.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(486*-486.L*(long double)lbi)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)-1296.L*cpowl((long double)lbi,2.L)-11286.L*(long double)lbi-18828.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi+162.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi+162.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)+1728.L*(long double)lbi+1782.L)*cpowl((long double)ubi,3.L)-(972.L*(long double)pc-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(-(1458.L*(long double)lbi)-1863.L)*cpowl((long double)lbj,2.L)+(-(1458.L*(long double)lbi)-1620.L)*(long double)lbj+162.L*cpowl((long double)lbi,3.L)+324.L*cpowl((long double)lbi,2.L)+1566.L*(long double)lbi+4653.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj-1944.L*(long double)lbi-4212.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)+4698.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)+4212.L*(long double)lbi+3726.L)*(long double)lbj-324.L*cpowl((long double)lbi,4.L)-702.L*cpowl((long double)lbi,3.L)+4860.L*cpowl((long double)lbi,2.L)+16794.L*(long double)lbi+12276.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)+6156.L*(long double)lbi+11664.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)-162.L*cpowl((long double)lbi,3.L)-3321.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi+5589.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)-162.L*cpowl((long double)lbi,3.L)-3078.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+5832.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)-1026.L*cpowl((long double)lbi,4.L)-2808.L*cpowl((long double)lbi,3.L)+1539.L*cpowl((long double)lbi,2.L)+10944.L*(long double)lbi+7556.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-3.L),3.L))/27.L+((-(6.L*(long double)lbi)+(6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj-16.L)*(-(3.L*(long double)ubi)-3.L)-3.L*(-cpowl((long double)lbi,3.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+25.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+54.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-3.L))/3.L)+0.00000001);
        if (-2 - lbi + k == 0 && -3 - lbi + ubj == 0 && -3 - lbi + ubi == 0 && -4 + N - lbi >= 0 && lbj >= 0 && lbi - lbj >= 0)  
          return k;
    }
    if(( (((((6 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((-2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) )  && ((-ubi + ubj == 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+648.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-16488.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+3726.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5832.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+2673.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-3240.L*(long double)lbi+2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+648.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-16488.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+3726.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5832.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+2673.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-3240.L*(long double)lbi+2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (-ubi + ubj == 0 && -4 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + k >= 0 && -1 + ubi - k >= 0)  
          return k;
    }
    if(( ((((((6 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((12 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -4 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+648.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-16488.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+3726.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5832.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+2673.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-3240.L*(long double)lbi+2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+648.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-16488.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+3726.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5832.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+2673.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-3240.L*(long double)lbi+2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -4 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((((6 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((12 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 3 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+648.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-16488.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+3726.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5832.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+2673.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-3240.L*(long double)lbi+2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+648.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5004.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-9882.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-16488.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5868.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+3078.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+2385.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3240.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+3726.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-4824.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+5832.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-2754.L*(long double)lbi+2673.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-3240.L*(long double)lbi+2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && 3 + lbi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((((4 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi-324.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3060.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-7938.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-11628.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-3924.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+2430.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+1413.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+2754.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-3204.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3888.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi+1701.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi+1944.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)-1836.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(-(108.L*cpowl((long double)ubj,6.L))-(-(648.L*(long double)ubi)-324.L)*cpowl((long double)ubj,5.L)-(1377.L*cpowl((long double)ubi,2.L)+648.L*(long double)ubi-540.L)*cpowl((long double)ubj,4.L)-(-(1188.L*cpowl((long double)ubi,3.L))+1134.L*cpowl((long double)ubi,2.L)+4104.L*(long double)ubi+1620.L)*cpowl((long double)ubj,3.L)-(324.L*cpowl((long double)ubi,4.L)-2754.L*cpowl((long double)ubi,3.L)+(-(486.L*cpowl((long double)lbj,2.L))-486.L*(long double)lbj-5589.L)*cpowl((long double)ubi,2.L)+(-(972.L*(long double)pc)+(486.L*(long double)lbi-1458.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi-1458.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi-324.L)*(long double)ubi-1944.L*(long double)pc+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3060.L)*cpowl((long double)ubj,2.L)-(972.L*cpowl((long double)ubi,4.L)+(972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-270.L)*cpowl((long double)ubi,3.L)+(1944.L*(long double)pc+(3402*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-7938.L)*cpowl((long double)ubi,2.L)+(4860.L*(long double)pc+(3402*-2430.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(3402*-2430.L*(long double)lbi)*(long double)lbj+810.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-11628.L)*(long double)ubi+1944.L*(long double)pc+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-3924.L)*(long double)ubj-(-(324.L*cpowl((long double)lbj,2.L))-324.L*(long double)lbj+729.L)*cpowl((long double)ubi,4.L)-(-(648.L*(long double)pc)+(324.L*(long double)lbi-810.L)*cpowl((long double)lbj,2.L)+(324.L*(long double)lbi-810.L)*(long double)lbj-108.L*cpowl((long double)lbi,3.L)-324.L*cpowl((long double)lbi,2.L)-216.L*(long double)lbi+2430.L)*cpowl((long double)ubi,3.L)-(-(972.L*(long double)pc)-243.L*cpowl((long double)lbj,4.L)-486.L*cpowl((long double)lbj,3.L)+(486.L*(long double)lbi+81.L)*cpowl((long double)lbj,2.L)+(486.L*(long double)lbi+324.L)*(long double)lbj-162.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+1413.L)*cpowl((long double)ubi,2.L)-((-(972.L*cpowl((long double)lbj,2.L))-972.L*(long double)lbj+1620.L)*(long double)pc+(486.L*(long double)lbi-486.L)*cpowl((long double)lbj,4.L)+(972.L*(long double)lbi-972.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,3.L))-486.L*cpowl((long double)lbi,2.L)-1134.L*(long double)lbi+2754.L)*(long double)lbj+270.L*cpowl((long double)lbi,3.L)+810.L*cpowl((long double)lbi,2.L)+540.L*(long double)lbi-3204.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)-((972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-972.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+3888.L)*(long double)pc-(-(243.L*cpowl((long double)lbi,2.L))+486.L*(long double)lbi-243.L)*cpowl((long double)lbj,4.L)-(-(486.L*cpowl((long double)lbi,2.L))+972.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-405.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi+1701.L)*cpowl((long double)lbj,2.L)-(162.L*cpowl((long double)lbi,4.L)+324.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi+1944.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)-1836.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*((6.L*(long double)ubj+9.L)*(long double)ubi-3.L*cpowl((long double)ubj,2.L)+3.L*(long double)ubj+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((((4 - 3 * lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + (2 - lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( ((((((3 * lbi - 3 * lbi*lbi) + 2 * ubi) + ((-6 + 5 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((3 + 4 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(2*-4.L*(long double)ubi)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-6.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+7.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(10*-4.L*cpowl((long double)lbi,2.L))*(long double)ubi+2.L*cpowl((long double)lbi,2.L)-20.L*(long double)lbi+22.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-10.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+18.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)+2.L*cpowl((long double)lbi,2.L)-28.L*(long double)lbi+25.L)+cpowl((long double)ubj,2.L)+(1*-2.L*(long double)ubi)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( ((((((6 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 3 * lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( ((((((6 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 3 * lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0)  
          return k;
    }
    if(( (((((6 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -ubi + ubj == 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( ((((16 + 15 * lbi + 3 * lbi*lbi) - 3 * lbj - 3 * lbj*lbj))/2)  <= pc) && (pc <=  ((((18 + 15 * lbi + 3 * lbi*lbi) - 3 * lbj - 3 * lbj*lbj))/2) ) && ((-2 - lbi + ubj == 0 && -2 - lbi + ubi == 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((-1.L+(long double)ubi))+0.00000001);
        if (-1 - lbi + k == 0 && -2 - lbi + ubj == 0 && -2 - lbi + ubi == 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( ((((((2 + 2 * lbi - 2 * lbi*lbi) + 2 * ubi) + ((-4 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi - 2 * lbi*lbi) + (3 * lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((5 - lbi) + 2 * lbi * ubi) * ubj + (1 - lbi) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(-(4.L*(long double)ubi)-2.L)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-2.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-1.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(-(4.L*cpowl((long double)lbi,2.L))-8.L*(long double)lbi+10.L)*(long double)ubi-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+2.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-6.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+22.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)+cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( ((((((2 + 2 * lbi - 2 * lbi*lbi) + 2 * ubi) + ((-4 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi - 2 * lbi*lbi) + (3 * lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((5 - lbi) + 2 * lbi * ubi) * ubj + (1 - lbi) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(-(4.L*(long double)ubi)-2.L)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-2.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-1.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(-(4.L*cpowl((long double)lbi,2.L))-8.L*(long double)lbi+10.L)*(long double)ubi-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+2.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-6.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+22.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)+cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( (((((2 + 2 * lbi - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-4 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) )  && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(-(4.L*(long double)ubi)-2.L)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-2.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-1.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(-(4.L*cpowl((long double)lbi,2.L))-8.L*(long double)lbi+10.L)*(long double)ubi-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+2.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-6.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+22.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)+cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( (((4 + 5 * lbi) + (-2 + 2 * lbi) * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((3 + 4 * lbi + lbi*lbi) - lbj - lbj*lbj)) )  && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(-(4.L*(long double)ubi)-2.L)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-2.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-1.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(-(4.L*cpowl((long double)lbi,2.L))-8.L*(long double)lbi+10.L)*(long double)ubi-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+2.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-6.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+22.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)+cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( ((((((4 - 2 * lbi*lbi) + 2 * ubi) + ((-2 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 + 3 * lbi - 3 * lbi*lbi) + (3 * lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (lbi + 2 * lbi * ubi) * ubj + -lbi * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(-(4.L*(long double)ubi)-2.L)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-2.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-5.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(-(4.L*cpowl((long double)lbi,2.L))-8.L*(long double)lbi+18.L)*(long double)ubi-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+6.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+26.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)-20.L*(long double)lbi+17.L)+cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-3.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( ((((((4 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubj,4.L)+(-(4.L*(long double)ubi)-2.L)*cpowl((long double)ubj,3.L)+(4.L*cpowl((long double)ubi,2.L)-2.L*(long double)ubi+2.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-1.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(-(4.L*cpowl((long double)lbi,2.L))-8.L*(long double)lbi+10.L)*(long double)ubi-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+2.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-6.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+22.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)+cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj-3.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( (((((1 - lbi) + ubi) + ((-2 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((3 - 2 * lbi) + 2 * ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  ((((((2 - 2 * lbi) + 2 * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - 3 * lbi) + 3 * ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl((4.L*cpowl((long double)ubi,2.L)+(8*-8.L*(long double)lbi)*(long double)ubi+4.L*cpowl((long double)lbi,2.L)-8.L*(long double)lbi+4.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(24*-24.L*(long double)lbi)*(long double)ubi+12.L*cpowl((long double)lbi,2.L)-24.L*(long double)lbi+12.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-18.L*(long double)lbi+22.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+9.L*cpowl((long double)lbi,2.L)-22.L*(long double)lbi+17.L)+(-(2.L*(long double)ubi)+2.L*(long double)lbi-2.L)*(long double)ubj-3.L*(long double)ubi+3.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - 2 * lbi) + 2 * ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  ((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - 3 * lbi) + 3 * ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl((4.L*cpowl((long double)ubi,2.L)+(8*-8.L*(long double)lbi)*(long double)ubi+4.L*cpowl((long double)lbi,2.L)-8.L*(long double)lbi+4.L)*cpowl((long double)ubj,2.L)+(12.L*cpowl((long double)ubi,2.L)+(24*-24.L*(long double)lbi)*(long double)ubi+12.L*cpowl((long double)lbi,2.L)-24.L*(long double)lbi+12.L)*(long double)ubj+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj+9.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-18.L*(long double)lbi+26.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+9.L*cpowl((long double)lbi,2.L)-26.L*(long double)lbi+17.L)+(-(2.L*(long double)ubi)+2.L*(long double)lbi-2.L)*(long double)ubj-3.L*(long double)ubi+3.L*(long double)lbi-3.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((4 + ubi) + (-4 - ubi) * lbj + lbj*lbj) + ((3 + ubi) - lbj) * ubj))  <= pc) && (pc <=  (((((2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((cpowl((long double)ubj,2.L)+(5*-2.L*(long double)lbj)*(long double)ubj-2.L*(long double)pc+cpowl((long double)lbj,2.L)-5.L*(long double)lbj+6.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( ((((6 + (-3 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((4 + 2 * ubi) - 4 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) + (-2 - 2 * ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) - 4 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * ubi) - 4 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 2 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 2 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0)  
          return k;
    }
    if(( ((-4 + 6 * ubi))  <= pc) && (pc <=  ((-3 + 6 * ubi)) ) && ((-ubi + ubj == 0 && 2 - ubi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (1 - ubi + k == 0 && -ubi + ubj == 0 && 2 - ubi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + 4 * ubi * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((((6 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + 4 * ubi * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) )  && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (5)  <= pc) && (pc <=  ((-3 + 3 * ubi)) )  && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = floorl(creall((cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi-2.L*(long double)pc+cpowl((long double)lbj,2.L)-3.L*(long double)lbj)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L))+0.00000001);
        if (-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + k >= 0 && -2 + ubi - k >= 0)  
          return k;
    }
    if(( ((((4 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((4 + (-3 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( ((((4 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((4 + (-3 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && 1 + lbj - ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((4 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((-ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -ubi + ubj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( ((-1 + 3 * ubi))  <= pc) && (pc <=  (3 * ubi) ) && ((-ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (1 - ubi + k == 0 && -ubi + ubj == 0 && 1 - ubi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return k;
    }
    if(( (((((4 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((-2 * ubi + (5 + 4 * ubi) * lbj + (-4 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((-1 - 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( ((((2 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((2 + (2 + 2 * ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( (((((4 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 + 2 * ubi) - lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) )  && ((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi-cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)))+0.00000001);
        if (-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( (((((4 - lbi - lbi*lbi) + ubi) + ((-3 + 2 * lbi) - ubi) * lbj) + ((3 + ubi) - lbj) * ubj))  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((cpowl((long double)ubj,2.L)+(5*-2.L*(long double)lbj)*(long double)ubj-2.L*(long double)pc+(2.L*(long double)lbi-4.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi+6.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L))+0.00000001);
        if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((((6 - lbi - lbi*lbi) + ((-2 + lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - lbi - lbi*lbi) + 2 * ubi) + (lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((4 - 4 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi - 2 * lbi*lbi) * ubi) + ((2 + lbi) + (4 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( ((((((4 - 2 * lbi*lbi) + 2 * ubi) + (-4 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + 2 * ubi) + ((-2 + 3 * lbi - lbi*lbi) - 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((2 + 4 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 4 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -3 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 4 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((4 - lbi) + (2 + 2 * lbi) * ubi) * ubj + -lbi * ubj*ubj))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 2 + lbi - ubj >= 0)  
          return k;
    }
    if(( ((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2)  <= pc) && (pc <=  ((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (4 - lbi - 2 * lbi*lbi) * ubi + (2 + lbi) * ubi*ubi))/2) ) && ((-ubi + ubj == 0 && -lbi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return k;
    }
    if(( ((8 + 6 * lbi))  <= pc) && (pc <=  ((9 + 6 * lbi)) ) && ((-2 - lbi + ubj == 0 && -lbi + lbj == 0 && -2 - lbi + ubi == 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        k = floorl(creall((-1.L+(long double)ubi))+0.00000001);
        if (-1 - lbi + k == 0 && -2 - lbi + ubj == 0 && -lbi + lbj == 0 && -2 - lbi + ubi == 0 && lbi >= 0 && -3 + N - lbi >= 0)  
          return k;
    }
    if(( ((((((4 + lbi - lbi*lbi) + 2 * ubi) + (-2 + lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-4 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( ((((((4 + lbi - lbi*lbi) + 2 * ubi) + (-2 + lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-4 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 + 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + -lbj * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (((((4 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( (((4 + 3 * lbi) + 2 * lbi * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((4 + 4 * lbi) + (-1 + 2 * lbi) * lbj - 2 * lbj*lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( ((((((6 + lbi - lbi*lbi) + 2 * ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + ((-lbi - lbi*lbi) + 4 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( ((((((6 + lbi - lbi*lbi) + 2 * ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  (((((2 - 2 * ubi) + ((-lbi - lbi*lbi) + 4 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((4 - 2 * ubi) + (-1 + 2 * ubi) * lbj) * ubj + (2 - lbj) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((((6 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) )  && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((5 + 3 * lbi) - 3 * lbj))  <= pc) && (pc <=  (((3 + 2 * lbi) * lbj - 2 * lbj*lbj)) )  && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && lbi - lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + ((-2 + lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - lbi - lbi*lbi) + ((-2 + lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (5 + (-1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) ) && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && 1 + lbi - ubj >= 0)  
          return k;
    }
    if(( ((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -ubi + ubj == 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0)  
          return k;
    }
    if(( (((2 + lbi) + (2 + 2 * lbi) * lbj - 2 * lbj*lbj))  <= pc) && (pc <=  (((3 + 2 * lbi) + (1 + 2 * lbi) * lbj - 2 * lbj*lbj)) ) && ((-1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + ubi == 0 && -2 + N - lbi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0)  
          return k;
    }
    if(( ((((((4 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj))/2)  <= pc) && (pc <=  ((((((3 * lbi + lbi*lbi) - 2 * ubi) + ((2 - 3 * lbi - lbi*lbi) + 4 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((-1 - 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (1 - lbj) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi-2.L)))+0.00000001);
        if (-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( ((((2 + ((2 - lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2)  <= pc) && (pc <=  (((((2 + 2 * lbi) + ((-lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L*(long double)lbj-2.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi)))+0.00000001);
        if (-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( ((((((4 - lbi - lbi*lbi) + 2 * ubi) + (lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((2 + lbi - lbi*lbi) + 2 * ubi) + (-2 + lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj))/2) )  && ((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L*(long double)lbj-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi)))+0.00000001);
        if (-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( (((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj))/2) )  && ((-lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(-((2.L*(long double)pc-2.L*(long double)lbi-4.L)/(cpowl((long double)ubj,2.L)+(-(2.L*(long double)ubi)-1.L)*(long double)ubj+(2.L*(long double)lbj-2.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(long double)lbi)))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0)  
          return k;
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( ((((6 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) )  && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-4.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+cpowl((long double)lbj,2.L)-3.L*(long double)lbj+2.L))+0.00000001);
        if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((4 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) ) && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( ((((4 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj))/2)  <= pc) && (pc <=  ((((-3 * ubi - ubi*ubi) + (5 + 5 * ubi + ubi*ubi) * lbj + (-4 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) )  && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+cpowl((long double)lbj,2.L)-3.L*(long double)lbj+2.L))+0.00000001);
        if (lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((2 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  (((2 + (2 + 3 * ubi + ubi*ubi) * lbj + (-3 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) )  && ((lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+cpowl((long double)lbj,2.L)-3.L*(long double)lbj+2.L))+0.00000001);
        if (-lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( ((((4 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((4 + 3 * ubi + ubi*ubi) + (-1 + ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2) )  && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+cpowl((long double)lbj,2.L)-3.L*(long double)lbj+2.L))+0.00000001);
        if (-1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( ((((6 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2)  <= pc) && (pc <=  ((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (4 - lbi - 2 * lbi*lbi) * ubi + (2 + lbi) * ubi*ubi))/2) ) && ((-lbi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((((4 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((((6 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-4 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) )  && ((-1 - lbi + ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+2.L*(long double)lbj-2.L*(long double)lbi-4.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi+2.L))+0.00000001);
        if (-1 - lbi + ubi >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( ((((4 + 2 * lbi) + ((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) ) && ((-1 - lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -1 - lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((((4 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj))/2)  <= pc) && (pc <=  (((((3 * lbi + lbi*lbi) - 3 * ubi - ubi*ubi) + ((2 - 3 * lbi - lbi*lbi) + 5 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) )  && ((-lbi + ubi >= 0 && -2 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi+2.L))+0.00000001);
        if (-lbi + ubi >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((2 + ((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  ((((2 + 2 * lbi) + ((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) )  && ((-lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L*(long double)lbj-2.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi))+0.00000001);
        if (-lbj + k == 0 && -lbi + ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((((4 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2) )  && ((-lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L*(long double)lbj-4.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi))+0.00000001);
        if (-1 - lbj + k == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( ((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2)  <= pc) && (pc <=  ((((4 - lbi - 2 * lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi))/2) )  && ((-lbi + lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc-2.L*(long double)lbi-4.L)/(cpowl((long double)ubi,2.L)+(3*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-cpowl((long double)lbi,2.L)-(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((((3 - lbi) + ubi) + ((-2 + lbi) - ubi) * lbj) + ((2 - lbi) + ubi) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - lbi) + ubi) * lbj * ubj)) )  && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(-(((long double)ubj-(long double)pc-(long double)lbj+2.L)/(((long double)ubi-(long double)lbi+1.L)*(long double)ubj+(1*-(long double)lbj)*(long double)ubi+((long double)lbi-1.L)*(long double)lbj-(long double)lbi+1.L)))+0.00000001);
        if (-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((2 + (-lbi + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (1 + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)lbj))+0.00000001);
        if (-lbj + k == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (((((2 - lbi) + ubi) - lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - 2 * lbi) + 2 * ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) ) && ((-1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj))  <= pc) && (pc <=  ((((lbi - ubi) + ((1 - 2 * lbi) + 2 * ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((lbi - ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) )  && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -2 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)pc-1.L)/(((long double)ubi-(long double)lbi+1.L)*(long double)ubj+(1*-(long double)lbj)*(long double)ubi+((long double)lbi-1.L)*(long double)lbj-(long double)lbi+1.L))+0.00000001);
        if (-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0)  
          return k;
    }
    if(( (((1 + ((1 - lbi) + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - lbi) + ubi) * lbj * ubj))  <= pc) && (pc <=  (((1 + (-lbi + ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (1 + ((1 - lbi) + ubi) * lbj) * ubj)) )  && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)pc-(long double)lbj-1.L)/(((long double)ubi-(long double)lbi+1.L)*(long double)ubj+(1*-(long double)lbj)*(long double)ubi+((long double)lbi-1.L)*(long double)lbj-(long double)lbi))+0.00000001);
        if (-lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0)  
          return k;
    }
    if(( (((((2 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj))  <= pc) && (pc <=  (((((1 - lbi) + ubi) - lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((2 - lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj)) )  && ((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0) ) )
    {
        k = floorl(creall(((long double)pc-(long double)lbj-2.L)/(((long double)ubi-(long double)lbi+1.L)*(long double)ubj+(1*-(long double)lbj)*(long double)ubi+((long double)lbi-1.L)*(long double)lbj-(long double)lbi))+0.00000001);
        if (-1 - lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + lbi - ubj >= 0)  
          return k;
    }
    if(( ((((6 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+108.L*cpowl((long double)lbj,3.L)-1134.L*cpowl((long double)lbj,2.L)-1242.L*(long double)lbj+4536.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+1134.L*cpowl((long double)lbj,3.L)-2511.L*cpowl((long double)lbj,2.L)-3402.L*(long double)lbj+9099.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc-324.L*cpowl((long double)lbj,5.L)+162.L*cpowl((long double)lbj,4.L)+2484.L*cpowl((long double)lbj,3.L)-3888.L*cpowl((long double)lbj,2.L)-5886.L*(long double)lbj+10692.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+108.L*cpowl((long double)lbj,3.L)-1134.L*cpowl((long double)lbj,2.L)-1242.L*(long double)lbj+4536.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+1134.L*cpowl((long double)lbj,3.L)-2511.L*cpowl((long double)lbj,2.L)-3402.L*(long double)lbj+9099.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc-324.L*cpowl((long double)lbj,5.L)+162.L*cpowl((long double)lbj,4.L)+2484.L*cpowl((long double)lbj,3.L)-3888.L*cpowl((long double)lbj,2.L)-5886.L*(long double)lbj+10692.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-5832.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2754.L*cpowl((long double)lbj,3.L)-2241.L*cpowl((long double)lbj,2.L)-4860.L*(long double)lbj+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && -1 + ubi - k >= 0)  
          return k;
    }
    if(( ((((4 + 4 * ubi + 2 * ubi*ubi) + (-2 - ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj))/2)  <= pc) && (pc <=  ((((6 + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+108.L*cpowl((long double)lbj,3.L)-1134.L*cpowl((long double)lbj,2.L)-1242.L*(long double)lbj+4212.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+1134.L*cpowl((long double)lbj,3.L)-2511.L*cpowl((long double)lbj,2.L)-3402.L*(long double)lbj+7155.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc-324.L*cpowl((long double)lbj,5.L)+162.L*cpowl((long double)lbj,4.L)+2484.L*cpowl((long double)lbj,3.L)-2916.L*cpowl((long double)lbj,2.L)-4914.L*(long double)lbj+7128.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-3888.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2106.L*cpowl((long double)lbj,3.L)-1269.L*cpowl((long double)lbj,2.L)-3240.L*(long double)lbj+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+108.L*cpowl((long double)lbj,3.L)-1134.L*cpowl((long double)lbj,2.L)-1242.L*(long double)lbj+4212.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+1134.L*cpowl((long double)lbj,3.L)-2511.L*cpowl((long double)lbj,2.L)-3402.L*(long double)lbj+7155.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc-324.L*cpowl((long double)lbj,5.L)+162.L*cpowl((long double)lbj,4.L)+2484.L*cpowl((long double)lbj,3.L)-2916.L*cpowl((long double)lbj,2.L)-4914.L*(long double)lbj+7128.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+972.L*cpowl((long double)lbj,2.L)+1620.L*(long double)lbj-3888.L)*(long double)pc+108.L*cpowl((long double)lbj,6.L)-324.L*cpowl((long double)lbj,5.L)-297.L*cpowl((long double)lbj,4.L)+2106.L*cpowl((long double)lbj,3.L)-1269.L*cpowl((long double)lbj,2.L)-3240.L*(long double)lbj+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(2.L*cpowl((long double)lbj,3.L)+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-5.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && ubi - k >= 0)  
          return k;
    }
    if(( (((((6 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((-2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) )  && ((-3 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+(162.L*(long double)lbi-1134.L)*cpowl((long double)lbj,2.L)+(162.L*(long double)lbi-1134.L)*(long double)lbj-54.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-108.L*(long double)lbi+4536.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+486.L*cpowl((long double)lbj,3.L)+(972.L*(long double)lbi-2511.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-2754.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+9099.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc+(486*-486.L*(long double)lbi)*cpowl((long double)lbj,4.L)+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-4212.L)*cpowl((long double)lbj,2.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+2106.L*(long double)lbi-4698.L)*(long double)lbj-594.L*cpowl((long double)lbi,3.L)-1782.L*cpowl((long double)lbi,2.L)-1188.L*(long double)lbi+10692.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+((972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5832.L)*(long double)pc+(243.L*cpowl((long double)lbi,2.L)-486.L*(long double)lbi+243.L)*cpowl((long double)lbj,4.L)+(486.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+405.L*cpowl((long double)lbi,2.L)+2754.L*(long double)lbi-2673.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+162.L*cpowl((long double)lbi,2.L)+3240.L*(long double)lbi-2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+(162.L*(long double)lbi-1134.L)*cpowl((long double)lbj,2.L)+(162.L*(long double)lbi-1134.L)*(long double)lbj-54.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-108.L*(long double)lbi+4536.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+486.L*cpowl((long double)lbj,3.L)+(972.L*(long double)lbi-2511.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-2754.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+9099.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc+(486*-486.L*(long double)lbi)*cpowl((long double)lbj,4.L)+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-4212.L)*cpowl((long double)lbj,2.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+2106.L*(long double)lbi-4698.L)*(long double)lbj-594.L*cpowl((long double)lbi,3.L)-1782.L*cpowl((long double)lbi,2.L)-1188.L*(long double)lbi+10692.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+((972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-5832.L)*(long double)pc+(243.L*cpowl((long double)lbi,2.L)-486.L*(long double)lbi+243.L)*cpowl((long double)lbj,4.L)+(486.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+405.L*cpowl((long double)lbi,2.L)+2754.L*(long double)lbi-2673.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+162.L*cpowl((long double)lbi,2.L)+3240.L*(long double)lbi-2916.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-648.L*cpowl((long double)lbi,3.L)-2808.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi+8744.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+12.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && -1 + ubi - k >= 0)  
          return k;
    }
    if(( (((((4 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) )  && ((-2 - lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+(162.L*(long double)lbi-1134.L)*cpowl((long double)lbj,2.L)+(162.L*(long double)lbi-1134.L)*(long double)lbj-54.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-108.L*(long double)lbi+4212.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+486.L*cpowl((long double)lbj,3.L)+(972.L*(long double)lbi-2511.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-2754.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+7155.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc+(486*-486.L*(long double)lbi)*cpowl((long double)lbj,4.L)+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-3240.L)*cpowl((long double)lbj,2.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+2106.L*(long double)lbi-3726.L)*(long double)lbj-594.L*cpowl((long double)lbi,3.L)-1782.L*cpowl((long double)lbi,2.L)-1188.L*(long double)lbi+7128.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+((972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-3888.L)*(long double)pc+(243.L*cpowl((long double)lbi,2.L)-486.L*(long double)lbi+243.L)*cpowl((long double)lbj,4.L)+(486.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+405.L*cpowl((long double)lbi,2.L)+1782.L*(long double)lbi-1701.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+162.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)-1836.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((-1.L*cpowl((-(3.L*(long double)ubi)-6.L),2.L))/9.L+(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)/3.L)*(-1.L/2.L-(csqrtl(3.L)*I)/2.L))/cpowl((csqrtl(27.L*cpowl((long double)ubi,6.L)+324.L*cpowl((long double)ubi,5.L)+(-(162.L*cpowl((long double)lbj,2.L))-162.L*(long double)lbj+1566.L)*cpowl((long double)ubi,4.L)+(-(324.L*(long double)pc)+(162.L*(long double)lbi-1134.L)*cpowl((long double)lbj,2.L)+(162.L*(long double)lbi-1134.L)*(long double)lbj-54.L*cpowl((long double)lbi,3.L)-162.L*cpowl((long double)lbi,2.L)-108.L*(long double)lbi+4212.L)*cpowl((long double)ubi,3.L)+(-(1944.L*(long double)pc)+243.L*cpowl((long double)lbj,4.L)+486.L*cpowl((long double)lbj,3.L)+(972.L*(long double)lbi-2511.L)*cpowl((long double)lbj,2.L)+(972.L*(long double)lbi-2754.L)*(long double)lbj-324.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+7155.L)*cpowl((long double)ubi,2.L)+((972.L*cpowl((long double)lbj,2.L)+972.L*(long double)lbj-3564.L)*(long double)pc+(486*-486.L*(long double)lbi)*cpowl((long double)lbj,4.L)+(972*-972.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+1620.L*(long double)lbi-3240.L)*cpowl((long double)lbj,2.L)+(162.L*cpowl((long double)lbi,3.L)+486.L*cpowl((long double)lbi,2.L)+2106.L*(long double)lbi-3726.L)*(long double)lbj-594.L*cpowl((long double)lbi,3.L)-1782.L*cpowl((long double)lbi,2.L)-1188.L*(long double)lbi+7128.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+((972*-972.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(972*-972.L*(long double)lbi)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+648.L*(long double)lbi-3888.L)*(long double)pc+(243.L*cpowl((long double)lbi,2.L)-486.L*(long double)lbi+243.L)*cpowl((long double)lbj,4.L)+(486.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+405.L*cpowl((long double)lbi,2.L)+1782.L*(long double)lbi-1701.L)*cpowl((long double)lbj,2.L)+(-(162.L*cpowl((long double)lbi,4.L))-324.L*cpowl((long double)lbi,3.L)+162.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)lbj+27.L*cpowl((long double)lbi,6.L)+162.L*cpowl((long double)lbi,5.L)+351.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)-1836.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-1.L*cpowl((-(3.L*(long double)ubi)-6.L),3.L))/27.L+((-(3.L*(long double)ubi)-6.L)*(3.L*cpowl((long double)ubi,2.L)+12.L*(long double)ubi+11.L)-3.L*(-cpowl((long double)lbi,3.L)-3.L*cpowl((long double)lbi,2.L)+(3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-2.L)*(long double)lbi+(-(3.L*(long double)ubi)-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)ubi)-3.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(-1.L*(-(3.L*(long double)ubi)-6.L))/3.L)+0.00000001);
        if (lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && ubi - k >= 0)  
          return k;
    }
    if(( (((((6 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - lbi - lbi*lbi) + (4 - lbi*lbi) * ubi + (2 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) ) && ((-2 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -2 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
    }
    if(( (((((2 + 2 * lbi - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-4 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) )  && ((-1 - lbi + ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubi,4.L)+8.L*cpowl((long double)ubi,3.L)+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+18.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-8.L*cpowl((long double)lbi,2.L)-8.L*(long double)lbi+24.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)-cpowl((long double)ubi,2.L)-4.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 - lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( (((((4 - 2 * lbi*lbi) + 4 * ubi + 2 * ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) - ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((2 + 3 * lbi - 3 * lbi*lbi) + (4 * lbi - lbi*lbi) * ubi + lbi * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) )  && ((-lbi + ubi >= 0 && lbj >= 0 && -2 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubi,4.L)+8.L*cpowl((long double)ubi,3.L)+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+22.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-8.L*cpowl((long double)lbi,2.L)-16.L*(long double)lbi+32.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)-20.L*(long double)lbi+17.L)-cpowl((long double)ubi,2.L)-4.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-3.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0)  
          return k;
    }
    if(( (((((4 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2)  <= pc) && (pc <=  (((((4 - 2 * lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj))/2) )  && ((-1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) ) )
    {
        k = floorl(creall(-((csqrtl(cpowl((long double)ubi,4.L)+8.L*cpowl((long double)ubi,3.L)+(-(4.L*cpowl((long double)lbj,2.L))-4.L*(long double)lbj-2.L*cpowl((long double)lbi,2.L)-4.L*(long double)lbi+18.L)*cpowl((long double)ubi,2.L)+(-(8.L*(long double)pc)+(8.L*(long double)lbi-8.L)*cpowl((long double)lbj,2.L)+(8.L*(long double)lbi-8.L)*(long double)lbj-8.L*cpowl((long double)lbi,2.L)-8.L*(long double)lbi+24.L)*(long double)ubi+(8.L*(long double)lbi-8.L)*(long double)pc+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*cpowl((long double)lbj,2.L)+(-(4.L*cpowl((long double)lbi,2.L))+8.L*(long double)lbi-4.L)*(long double)lbj+cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-6.L*cpowl((long double)lbi,2.L)-12.L*(long double)lbi+17.L)-cpowl((long double)ubi,2.L)-4.L*(long double)ubi+cpowl((long double)lbi,2.L)+2.L*(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L)))+0.00000001);
        if (-1 - lbi + k == 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0)  
          return k;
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
