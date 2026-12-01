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

/******************************** t1_Ehrhart Polynomials ********************************/
static inline long int t1_Ehrhart(long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_M >= 0 && -1 + _PB_N >= 0) )
    {
        return (((_PB_N + _PB_N*_PB_N))/2) ;
    }
    fprintf(stderr,"Error t1_Ehrhart: no corresponding domain: (,_PB_N,_PB_M) = (,%ld,%ld)\n",_PB_N,_PB_M);
    exit(1);
}  /* end t1_Ehrhart */

/******************************** t1_Ranking Polynomials ********************************/
static inline long int t1_Ranking(long int t1,long int t2,long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_M >= 0 && -1 + t1 >= 0 && -1 + _PB_N - t1 >= 0 && t2 >= 0 && t1 - t2 >= 0) )
    {
        return ((((2 + t1 + t1*t1) + 2 * t2))/2) ;
    }
    if((t2 == 0 && t1 == 0 && -1 + _PB_N >= 0 && -1 + _PB_M >= 0) )
    {
        return ((1 + t2)) ;
    }
    fprintf(stderr,"Error t1_Ranking: no corresponding domain: (t1,t2,_PB_N,_PB_M) = (%ld,%ld,%ld,%ld)\n",t1,t2,_PB_N,_PB_M);
    exit(1);
}  /* end t1_Ranking */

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

/************************************** t1_trahrhe_t1_closed_form **************************************/
static inline long int t1_trahrhe_t1_closed_form(long int pc,long int _PB_N,long int _PB_M)
{
    long int t1;

    if(( (2)  <= pc) && (pc <=  (((_PB_N + _PB_N*_PB_N))/2) ) && ((-2 + _PB_N >= 0 && -1 + _PB_M >= 0) ) )
    {
        t1 = floorl(creall((csqrtl(8.L*(long double)pc-7.L)-1.L)/2.L)+0.00000001);
        if (-1 + _PB_M >= 0 && -1 + t1 >= 0 && -1 + _PB_N - t1 >= 0)  
          return t1;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-1 + _PB_N >= 0 && -1 + _PB_M >= 0) ) )
    {
        t1 = 0;
        if (t1 == 0 && -1 + _PB_N >= 0 && -1 + _PB_M >= 0)  
          return t1;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** t1_trahrhe_t1_dichotomy **************************************/
static inline long int t1_trahrhe_t1_dichotomy(long int pc,long int _PB_N,long int _PB_M)
{
	long int t1, t2;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t1 = 0;

    upper_bound = _PB_N - 1;
    fixed_upper_bound = _PB_N - 1;

	while (t1+1 < upper_bound)
	{
		m = (t1 + upper_bound)/2;

    t2 = 0;

		rank = t1_Ranking(m, t2, _PB_N, _PB_M);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    t2 = 0;
		rank = t1_Ranking(m, t2, _PB_N, _PB_M);
		if (rank<=pc) t1++;
	}
	return t1;
}
static inline long int t1_trahrhe_t1_first_rank(long int m,long int _PB_N,long int _PB_M)
{
	long int t2;
    t2 = 0;
	return t1_Ranking(m, t2, _PB_N, _PB_M);
}
/************************************** t1_trahrhe_t1 **************************************/
static inline long int t1_trahrhe_t1(long int pc,long int _PB_N,long int _PB_M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = _PB_N - 1;
	long int trahrhe_c = t1_trahrhe_t1_closed_form(pc, _PB_N, _PB_M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && t1_trahrhe_t1_first_rank(trahrhe_c, _PB_N, _PB_M) <= pc
	    && (trahrhe_c == trahrhe_ub || t1_trahrhe_t1_first_rank(trahrhe_c + 1, _PB_N, _PB_M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("t1_trahrhe_t1");
	return t1_trahrhe_t1_dichotomy(pc, _PB_N, _PB_M);
}
/******************************** t2_Ehrhart Polynomials ********************************/
static inline long int t2_Ehrhart(long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
    if((-1 + _PB_M >= 0 && -lbt1 + ubt1 >= 0 && lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0) )
    {
        return ((((2 - lbt1 - lbt1*lbt1) + 3 * ubt1 + ubt1*ubt1))/2) ;
    }
    fprintf(stderr,"Error t2_Ehrhart: no corresponding domain: (,_PB_N,_PB_M,lbt1,ubt1) = (,%ld,%ld,%ld,%ld)\n",_PB_N,_PB_M,lbt1,ubt1);
    exit(1);
}  /* end t2_Ehrhart */

/**************** t2_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t2_Ehrhart_max(long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_N >= 0 && -1 + _PB_M >= 0) )
    {
        return (_PB_N) ;
    }
    fprintf(stderr,"Error t2_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t2_Ehrhart_max */

/******************************** t2_Ranking Polynomials ********************************/
static inline long int t2_Ranking(long int t2,long int t1,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
    if((-1 + _PB_M >= 0 && lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -2 - lbt1 + t2 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((((2 - lbt1 - lbt1*lbt1) + (1 + 2 * ubt1) * t2 - t2*t2) + 2 * t1))/2) ;
    }
    if((-1 + _PB_M >= 0 && -1 + _PB_N - ubt1 >= 0 && -1 + t2 >= 0 && -1 + lbt1 - t2 >= 0 && -lbt1 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return ((((1 - lbt1) + ((1 - lbt1) + ubt1) * t2) + t1)) ;
    }
    if((-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -2 - lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -lbt1 + t2 >= 0 && 1 + lbt1 - t2 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((1 + (-lbt1 + ubt1) * t2) + t1)) ;
    }
    if((-1 + t2 == 0 && lbt1 == 0 && -1 + _PB_M >= 0 && -2 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -1 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((1 + (-lbt1 + ubt1) * t2) + t1)) ;
    }
    if((-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && 1 + lbt1 - ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -lbt1 + t2 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((1 + (-lbt1 + ubt1) * t2) + t1)) ;
    }
    if((-1 + t1 == 0 && -1 + t2 == 0 && -1 + ubt1 == 0 && lbt1 == 0 && -2 + _PB_N >= 0 && -1 + _PB_M >= 0) )
    {
        return (((1 + (-lbt1 + ubt1) * t2) + t1)) ;
    }
    if((t2 == 0 && -1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -lbt1 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((1 - lbt1) + t1)) ;
    }
    if((t2 == 0 && lbt1 == 0 && -1 + _PB_M >= 0 && -1 + _PB_N - ubt1 >= 0 && t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((1 - t2) + t1)) ;
    }
    fprintf(stderr,"Error t2_Ranking: no corresponding domain: (t2,t1,_PB_N,_PB_M,lbt1,ubt1) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",t2,t1,_PB_N,_PB_M,lbt1,ubt1);
    exit(1);
}  /* end t2_Ranking */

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

/************************************** t2_trahrhe_t2_closed_form **************************************/
static inline long int t2_trahrhe_t2_closed_form(long int pc,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
    long int t2;

    if(( (((2 - lbt1 - lbt1*lbt1) + (2 + lbt1) * ubt1))  <= pc) && (pc <=  ((((2 - lbt1 - lbt1*lbt1) + 3 * ubt1 + ubt1*ubt1))/2) ) && ((-1 + _PB_M >= 0 && lbt1 >= 0 && -2 - lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = floorl(creall(-((csqrtl(4.L*cpowl((long double)ubt1,2.L)+12.L*(long double)ubt1-8.L*(long double)pc-4.L*cpowl((long double)lbt1,2.L)-4.L*(long double)lbt1+17.L)-2.L*(long double)ubt1-3.L)/2.L))+0.00000001);
        if (-1 + _PB_M >= 0 && lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -2 - lbt1 + t2 >= 0 && ubt1 - t2 >= 0)  
          return t2;
    }
    if(( (((2 - lbt1) + ubt1))  <= pc) && (pc <=  (((lbt1 - lbt1*lbt1) + lbt1 * ubt1)) )  && ((-1 + _PB_M >= 0 && -2 + lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = floorl(creall(((long double)pc-1.L)/((long double)ubt1-(long double)lbt1+1.L))+0.00000001);
        if (-1 + _PB_M >= 0 && -lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -1 + t2 >= 0 && -1 + lbt1 - t2 >= 0)  
          return t2;
    }
    if(( (((1 + lbt1 - lbt1*lbt1) + lbt1 * ubt1))  <= pc) && (pc <=  (((1 - lbt1 - lbt1*lbt1) + (2 + lbt1) * ubt1)) )  && ((-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -2 - lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = floorl(creall(((long double)pc-1.L)/((long double)ubt1-(long double)lbt1+1.L))+0.00000001);
        if (-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -2 - lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -lbt1 + t2 >= 0 && 1 + lbt1 - t2 >= 0)  
          return t2;
    }
    if(( ((2 + ubt1))  <= pc) && (pc <=  ((1 + 2 * ubt1)) ) && ((lbt1 == 0 && -1 + _PB_M >= 0 && -2 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = 1;
        if (-1 + t2 == 0 && lbt1 == 0 && -1 + _PB_M >= 0 && -2 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0)  
          return t2;
    }
    if(( (((1 + lbt1 - lbt1*lbt1) + lbt1 * ubt1))  <= pc) && (pc <=  ((1 + (1 - lbt1) * ubt1 + ubt1*ubt1)) )  && ((-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -lbt1 + ubt1 >= 0 && 1 + lbt1 - ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = floorl(creall(((long double)pc-1.L)/((long double)ubt1-(long double)lbt1+1.L))+0.00000001);
        if (-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && 1 + lbt1 - ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -lbt1 + t2 >= 0 && ubt1 - t2 >= 0)  
          return t2;
    }
    if(( (3)  <= pc) && (pc <=  (3) ) && ((-1 + ubt1 == 0 && lbt1 == 0 && -2 + _PB_N >= 0 && -1 + _PB_M >= 0) ) )
    {
        t2 = 1;
        if (-1 + t2 == 0 && -1 + ubt1 == 0 && lbt1 == 0 && -2 + _PB_N >= 0 && -1 + _PB_M >= 0)  
          return t2;
    }
    if(( (1)  <= pc) && (pc <=  (((1 - lbt1) + ubt1)) ) && ((-1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && -1 + _PB_M >= 0 && -1 + lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0)  
          return t2;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + ubt1)) ) && ((lbt1 == 0 && -1 + _PB_M >= 0 && ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && lbt1 == 0 && -1 + _PB_M >= 0 && ubt1 >= 0 && -1 + _PB_N - ubt1 >= 0)  
          return t2;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** t2_trahrhe_t2_dichotomy **************************************/
static inline long int t2_trahrhe_t2_dichotomy(long int pc,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
	long int t2, t1;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = ubt1;
    fixed_upper_bound = ubt1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    if(lbt1 >= m ){
        t1 =  lbt1 ;
    }else{
        t1 =  m;
}

		rank = t2_Ranking(m, t1, _PB_N, _PB_M, lbt1, ubt1);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    if(lbt1 >= m ){
        t1 =  lbt1 ;
    }else{
        t1 =  m;
}
		rank = t2_Ranking(m, t1, _PB_N, _PB_M, lbt1, ubt1);
		if (rank<=pc) t2++;
	}
	return t2;
}
static inline long int t2_trahrhe_t2_first_rank(long int m,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
	long int t1;
    if(lbt1 >= m ){
        t1 =  lbt1 ;
    }else{
        t1 =  m;
}
	return t2_Ranking(m, t1, _PB_N, _PB_M, lbt1, ubt1);
}
/************************************** t2_trahrhe_t2 **************************************/
static inline long int t2_trahrhe_t2(long int pc,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = ubt1;
	long int trahrhe_c = t2_trahrhe_t2_closed_form(pc, _PB_N, _PB_M, lbt1, ubt1);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && t2_trahrhe_t2_first_rank(trahrhe_c, _PB_N, _PB_M, lbt1, ubt1) <= pc
	    && (trahrhe_c == trahrhe_ub || t2_trahrhe_t2_first_rank(trahrhe_c + 1, _PB_N, _PB_M, lbt1, ubt1) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("t2_trahrhe_t2");
	return t2_trahrhe_t2_dichotomy(pc, _PB_N, _PB_M, lbt1, ubt1);
}
