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
static inline long int t1_Ehrhart(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ;
    }
    fprintf(stderr,"Error t1_Ehrhart: no corresponding domain: (,NMAX) = (,%ld)\n",NMAX);
    exit(1);
}  /* end t1_Ehrhart */

/******************************** t1_Ranking Polynomials ********************************/
static inline long int t1_Ranking(long int t1,long int t2,long int t3,long int NMAX)
{
    if((-1 + t1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((((2 + (-2 + NMAX + 2 * NMAX*NMAX) * t1 + -NMAX * t1*t1) + (2 * NMAX - 2 * t1) * t2) + 2 * t3))/2) ;
    }
    if((t2 == 0 && -1 + t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return ((((2 + (-2 + NMAX + 2 * NMAX*NMAX) * t1 + -NMAX * t1*t1) + 2 * t3))/2) ;
    }
    if((t1 == 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((1 + NMAX * t2) + t3)) ;
    }
    if((t2 == 0 && t1 == 0 && t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((1 - t1) + t3)) ;
    }
    fprintf(stderr,"Error t1_Ranking: no corresponding domain: (t1,t2,t3,NMAX) = (%ld,%ld,%ld,%ld)\n",t1,t2,t3,NMAX);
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
static inline long int t1_trahrhe_t1_closed_form(long int pc,long int NMAX)
{
    long int t1;

    if(( ((NMAX + NMAX*NMAX))  <= pc) && (pc <=  (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ) && ((-2 + NMAX >= 0) ) )
    {
        t1 = floorl(creall(-((csqrtl(-(8.L*(long double)NMAX*(long double)pc)+4.L*cpowl((long double)NMAX,4.L)+4.L*cpowl((long double)NMAX,3.L)+cpowl((long double)NMAX,2.L)+4.L*(long double)NMAX+4.L)-2.L*cpowl((long double)NMAX,2.L)-(long double)NMAX+2.L)/(2.L*(long double)NMAX)))+0.00000001);
        if (-1 + NMAX - t1 >= 0 && -1 + t1 >= 0)  
          return t1;
    }
    if(( ((1 + NMAX*NMAX))  <= pc) && (pc <=  (((2 - 2 * NMAX + NMAX*NMAX + NMAX*NMAX*NMAX))/2) )  && ((-2 + NMAX >= 0) ) )
    {
        t1 = floorl(creall(-((csqrtl(-(8.L*(long double)NMAX*(long double)pc)+4.L*cpowl((long double)NMAX,4.L)+4.L*cpowl((long double)NMAX,3.L)+cpowl((long double)NMAX,2.L)+8.L*(long double)NMAX)-2.L*cpowl((long double)NMAX,2.L)-(long double)NMAX)/(2.L*(long double)NMAX)))+0.00000001);
        if (-1 + t1 >= 0 && -1 + NMAX - t1 >= 0)  
          return t1;
    }
    if(( ((1 + NMAX))  <= pc) && (pc <=  (NMAX*NMAX) ) && ((-2 + NMAX >= 0) ) )
    {
        t1 = 0;
        if (t1 == 0 && -2 + NMAX >= 0)  
          return t1;
    }
    if(( (1)  <= pc) && (pc <=  (NMAX) ) && ((-1 + NMAX >= 0) ) )
    {
        t1 = 0;
        if (t1 == 0 && -1 + NMAX >= 0)  
          return t1;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** t1_trahrhe_t1_dichotomy **************************************/
static inline long int t1_trahrhe_t1_dichotomy(long int pc,long int NMAX)
{
	long int t1, t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t1 = 0;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t1+1 < upper_bound)
	{
		m = (t1 + upper_bound)/2;

    t2 = 0;
    t3 = m;

		rank = t1_Ranking(m, t2, t3, NMAX);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    t2 = 0;
    t3 = m;
		rank = t1_Ranking(m, t2, t3, NMAX);
		if (rank<=pc) t1++;
	}
	return t1;
}
static inline long int t1_trahrhe_t1_first_rank(long int m,long int NMAX)
{
	long int t2, t3;
    t2 = 0;
    t3 = m;
	return t1_Ranking(m, t2, t3, NMAX);
}
/************************************** t1_trahrhe_t1 **************************************/
static inline long int t1_trahrhe_t1(long int pc,long int NMAX)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = NMAX - 1;
	long int trahrhe_c = t1_trahrhe_t1_closed_form(pc, NMAX);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && t1_trahrhe_t1_first_rank(trahrhe_c, NMAX) <= pc
	    && (trahrhe_c == trahrhe_ub || t1_trahrhe_t1_first_rank(trahrhe_c + 1, NMAX) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("t1_trahrhe_t1");
	return t1_trahrhe_t1_dichotomy(pc, NMAX);
}
/******************************** t2_Ehrhart Polynomials ********************************/
static inline long int t2_Ehrhart(long int NMAX,long int lbt1,long int ubt1)
{
    if((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + NMAX >= 0) )
    {
        return ((((2 * NMAX*NMAX + (-NMAX - 2 * NMAX*NMAX) * lbt1 + NMAX * lbt1*lbt1) + (-NMAX + 2 * NMAX*NMAX) * ubt1 + -NMAX * ubt1*ubt1))/2) ;
    }
    fprintf(stderr,"Error t2_Ehrhart: no corresponding domain: (,NMAX,lbt1,ubt1) = (,%ld,%ld,%ld)\n",NMAX,lbt1,ubt1);
    exit(1);
}  /* end t2_Ehrhart */

/**************** t2_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t2_Ehrhart_max(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (NMAX*NMAX) ;
    }
    fprintf(stderr,"Error t2_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t2_Ehrhart_max */

/******************************** t2_Ranking Polynomials ********************************/
static inline long int t2_Ranking(long int t2,long int t1,long int t3,long int NMAX,long int lbt1,long int ubt1)
{
    if((lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -1 - lbt1 + t1 >= 0 && ubt1 - t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return ((((((2 + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * t2) + (-1 + 2 * NMAX) * t1 - t1*t1) + 2 * t3))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -lbt1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((((2 - 2 * lbt1) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * t2) + 2 * t3))/2) ;
    }
    if((t2 == 0 && lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 - lbt1 + t1 >= 0 && ubt1 - t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((((2 + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * t1 - t1*t1) + 2 * t3))/2) ;
    }
    if((-lbt1 + t1 == 0 && t2 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -lbt1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((1 - t1) + t3)) ;
    }
    fprintf(stderr,"Error t2_Ranking: no corresponding domain: (t2,t1,t3,NMAX,lbt1,ubt1) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",t2,t1,t3,NMAX,lbt1,ubt1);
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
static inline long int t2_trahrhe_t2_closed_form(long int pc,long int NMAX,long int lbt1,long int ubt1)
{
    long int t2;

    if(( (((((2 + 4 * NMAX) + (-3 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1))/2)  <= pc) && (pc <=  ((((2 * NMAX*NMAX + (-NMAX - 2 * NMAX*NMAX) * lbt1 + NMAX * lbt1*lbt1) + (-NMAX + 2 * NMAX*NMAX) * ubt1 + -NMAX * ubt1*ubt1))/2) ) && ((-1 + NMAX - ubt1 >= 0 && lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0) ) )
    {
        t2 = floorl(creall(-((2.L*(long double)pc+2.L*(long double)lbt1-2.L*(long double)NMAX-2.L)/(cpowl((long double)ubt1,2.L)+(1*-2.L*(long double)NMAX)*(long double)ubt1-cpowl((long double)lbt1,2.L)+(2.L*(long double)NMAX+1.L)*(long double)lbt1-2.L*(long double)NMAX)))+0.00000001);
        if (lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0)  
          return t2;
    }
    if(( (((((2 + 2 * NMAX) + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1))/2)  <= pc) && (pc <=  ((((2 * NMAX*NMAX + (-1 + NMAX - 2 * NMAX*NMAX) * lbt1 + (-1 + NMAX) * lbt1*lbt1) + (1 - 3 * NMAX + 2 * NMAX*NMAX) * ubt1 + (1 - NMAX) * ubt1*ubt1))/2) )  && ((-2 + NMAX >= 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0) ) )
    {
        t2 = floorl(creall(-((2.L*(long double)pc-2.L)/(cpowl((long double)ubt1,2.L)+(1*-2.L*(long double)NMAX)*(long double)ubt1-cpowl((long double)lbt1,2.L)+(2.L*(long double)NMAX+1.L)*(long double)lbt1-2.L*(long double)NMAX)))+0.00000001);
        if (lbt1 >= 0 && -1 + NMAX - t2 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + t2 >= 0)  
          return t2;
    }
    if(( (((1 + NMAX) - lbt1))  <= pc) && (pc <=  ((((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1))/2) ) && ((lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0)  
          return t2;
    }
    if(( (1)  <= pc) && (pc <=  ((NMAX - lbt1)) ) && ((lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -lbt1 + ubt1 >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -lbt1 + ubt1 >= 0)  
          return t2;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** t2_trahrhe_t2_dichotomy **************************************/
static inline long int t2_trahrhe_t2_dichotomy(long int pc,long int NMAX,long int lbt1,long int ubt1)
{
	long int t2, t1, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    t1 = lbt1;
    t3 = lbt1;

		rank = t2_Ranking(m, t1, t3, NMAX, lbt1, ubt1);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    t1 = lbt1;
    t3 = lbt1;
		rank = t2_Ranking(m, t1, t3, NMAX, lbt1, ubt1);
		if (rank<=pc) t2++;
	}
	return t2;
}
static inline long int t2_trahrhe_t2_first_rank(long int m,long int NMAX,long int lbt1,long int ubt1)
{
	long int t1, t3;
    t1 = lbt1;
    t3 = lbt1;
	return t2_Ranking(m, t1, t3, NMAX, lbt1, ubt1);
}
/************************************** t2_trahrhe_t2 **************************************/
static inline long int t2_trahrhe_t2(long int pc,long int NMAX,long int lbt1,long int ubt1)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = NMAX - 1;
	long int trahrhe_c = t2_trahrhe_t2_closed_form(pc, NMAX, lbt1, ubt1);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && t2_trahrhe_t2_first_rank(trahrhe_c, NMAX, lbt1, ubt1) <= pc
	    && (trahrhe_c == trahrhe_ub || t2_trahrhe_t2_first_rank(trahrhe_c + 1, NMAX, lbt1, ubt1) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("t2_trahrhe_t2");
	return t2_trahrhe_t2_dichotomy(pc, NMAX, lbt1, ubt1);
}
/******************************** t3_Ehrhart Polynomials ********************************/
static inline long int t3_Ehrhart(long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
    if((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -lbt2 + ubt2 >= 0) )
    {
        return ((((((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) + ((-2 * NMAX + (1 + 2 * NMAX) * lbt1 - lbt1*lbt1) + (1 - 2 * NMAX) * ubt1 + ubt1*ubt1) * lbt2) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * ubt2))/2) ;
    }
    fprintf(stderr,"Error t3_Ehrhart: no corresponding domain: (,NMAX,lbt1,ubt1,lbt2,ubt2) = (,%ld,%ld,%ld,%ld,%ld)\n",NMAX,lbt1,ubt1,lbt2,ubt2);
    exit(1);
}  /* end t3_Ehrhart */

/**************** t3_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t3_Ehrhart_max(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (NMAX) ;
    }
    fprintf(stderr,"Error t3_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t3_Ehrhart_max */

/******************************** t3_Ranking Polynomials ********************************/
static inline long int t3_Ranking(long int t3,long int t1,long int t2,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
    if((lbt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -2 - ubt1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -1 - lbt1 + t1 >= 0 && ubt1 - t1 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return (((((((((2 - 3 * lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) + ((-2 + 3 * lbt1 - lbt1*lbt1) + ubt1 + ubt1*ubt1) * lbt2) + ((-3 * lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) * ubt2) + ((((2 - 2 * lbt1) + 2 * ubt1) + ((-2 + 2 * lbt1) - 2 * ubt1) * lbt2) + ((2 - 2 * lbt1) + 2 * ubt1) * ubt2) * t3) + ((2 - 2 * lbt2) + 2 * ubt2) * t1) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -2 - ubt1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return ((((((((2 - lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) + ((-2 + lbt1 - lbt1*lbt1) + ubt1 + ubt1*ubt1) * lbt2) + ((-lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) * ubt2) + ((((2 - 2 * lbt1) + 2 * ubt1) + ((-2 + 2 * lbt1) - 2 * ubt1) * lbt2) + ((2 - 2 * lbt1) + 2 * ubt1) * ubt2) * t3) + 2 * t2))/2) ;
    }
    if((1 - NMAX + ubt1 == 0 && lbt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 + NMAX - t3 >= 0 && -1 - lbt1 + t1 >= 0 && t3 - t1 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return ((((((((2 - 3 * lbt1 + lbt1*lbt1) + (-2 + 3 * lbt1 - lbt1*lbt1) * lbt2) + (-3 * lbt1 + lbt1*lbt1) * ubt2) + (((1 - 2 * lbt1) + (-1 + 2 * lbt1) * lbt2) + (1 - 2 * lbt1) * ubt2) * t3 + ((1 - lbt2) + ubt2) * t3*t3) + ((2 - 2 * lbt2) + 2 * ubt2) * t1) + 2 * t2))/2) ;
    }
    if((lbt1 >= 0 && -2 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && 1 + ubt1 - t3 >= 0 && -1 - lbt1 + t1 >= 0 && t3 - t1 >= 0 && ubt1 - t1 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return ((((((((2 - 3 * lbt1 + lbt1*lbt1) + (-2 + 3 * lbt1 - lbt1*lbt1) * lbt2) + (-3 * lbt1 + lbt1*lbt1) * ubt2) + (((1 - 2 * lbt1) + (-1 + 2 * lbt1) * lbt2) + (1 - 2 * lbt1) * ubt2) * t3 + ((1 - lbt2) + ubt2) * t3*t3) + ((2 - 2 * lbt2) + 2 * ubt2) * t1) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && -3 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && 1 + ubt1 - t3 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return (((((((2 - lbt1 + lbt1*lbt1) + (-2 + lbt1 - lbt1*lbt1) * lbt2) + (-lbt1 + lbt1*lbt1) * ubt2) + (((1 - 2 * lbt1) + (-1 + 2 * lbt1) * lbt2) + (1 - 2 * lbt1) * ubt2) * t3 + ((1 - lbt2) + ubt2) * t3*t3) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && 2 - NMAX + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return (((((((2 - lbt1 + lbt1*lbt1) + (-2 + lbt1 - lbt1*lbt1) * lbt2) + (-lbt1 + lbt1*lbt1) * ubt2) + (((1 - 2 * lbt1) + (-1 + 2 * lbt1) * lbt2) + (1 - 2 * lbt1) * ubt2) * t3 + ((1 - lbt2) + ubt2) * t3*t3) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && -lbt1 + t3 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return (((1 - lbt2) + t2)) ;
    }
    fprintf(stderr,"Error t3_Ranking: no corresponding domain: (t3,t1,t2,NMAX,lbt1,ubt1,lbt2,ubt2) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",t3,t1,t2,NMAX,lbt1,ubt1,lbt2,ubt2);
    exit(1);
}  /* end t3_Ranking */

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

/************************************** t3_trahrhe_t3_closed_form **************************************/
static inline long int t3_trahrhe_t3_closed_form(long int pc,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
    long int t3;

    if(( ((((((8 - 5 * lbt1 + lbt1*lbt1) + (5 - 2 * lbt1) * ubt1 + ubt1*ubt1) + ((-6 + 5 * lbt1 - lbt1*lbt1) + (-5 + 2 * lbt1) * ubt1 - ubt1*ubt1) * lbt2) + ((6 - 5 * lbt1 + lbt1*lbt1) + (5 - 2 * lbt1) * ubt1 + ubt1*ubt1) * ubt2))/2)  <= pc) && (pc <=  ((((((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) + ((-2 * NMAX + (1 + 2 * NMAX) * lbt1 - lbt1*lbt1) + (1 - 2 * NMAX) * ubt1 + ubt1*ubt1) * lbt2) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * ubt2))/2) ) && ((lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && -3 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall(((cpowl((long double)ubt1,2.L)+(long double)ubt1-cpowl((long double)lbt1,2.L)+(long double)lbt1-2.L)*(long double)ubt2+(1*-(long double)lbt2)*cpowl((long double)ubt1,2.L)+(1*-(long double)lbt2)*(long double)ubt1+2.L*(long double)pc+(cpowl((long double)lbt1,2.L)-(long double)lbt1+2.L)*(long double)lbt2-cpowl((long double)lbt1,2.L)+(long double)lbt1-4.L)/((2.L*(long double)ubt1-2.L*(long double)lbt1+2.L)*(long double)ubt2+(2*-2.L*(long double)lbt2)*(long double)ubt1+(2.L*(long double)lbt1-2.L)*(long double)lbt2-2.L*(long double)lbt1+2.L))+0.00000001);
        if (lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -2 - ubt1 + t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( ((((((6 - 5 * lbt1 + lbt1*lbt1) + (5 - 2 * lbt1) * ubt1 + ubt1*ubt1) + ((-4 + 5 * lbt1 - lbt1*lbt1) + (-5 + 2 * lbt1) * ubt1 - ubt1*ubt1) * lbt2) + ((4 - 5 * lbt1 + lbt1*lbt1) + (5 - 2 * lbt1) * ubt1 + ubt1*ubt1) * ubt2))/2)  <= pc) && (pc <=  ((((((2 * NMAX + (1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-3 + 2 * NMAX) * ubt1 - ubt1*ubt1) + ((-2 * NMAX + (-1 + 2 * NMAX) * lbt1 - lbt1*lbt1) + (3 - 2 * NMAX) * ubt1 + ubt1*ubt1) * lbt2) + ((2 * NMAX + (1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-3 + 2 * NMAX) * ubt1 - ubt1*ubt1) * ubt2))/2) )  && ((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -3 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall(((cpowl((long double)ubt1,2.L)+(long double)ubt1-cpowl((long double)lbt1,2.L)+(long double)lbt1)*(long double)ubt2+(1*-(long double)lbt2)*cpowl((long double)ubt1,2.L)+(1*-(long double)lbt2)*(long double)ubt1+2.L*(long double)pc+(cpowl((long double)lbt1,2.L)-(long double)lbt1)*(long double)lbt2-cpowl((long double)lbt1,2.L)+(long double)lbt1-2.L)/((2.L*(long double)ubt1-2.L*(long double)lbt1+2.L)*(long double)ubt2+(2*-2.L*(long double)lbt2)*(long double)ubt1+(2.L*(long double)lbt1-2.L)*(long double)lbt2-2.L*(long double)lbt1+2.L))+0.00000001);
        if (lbt1 >= 0 && -lbt1 + ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -2 - ubt1 + t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( (((3 - 2 * lbt2) + 2 * ubt2))  <= pc) && (pc <=  ((((((NMAX + NMAX*NMAX) + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + ((-NMAX - NMAX*NMAX) + (1 + 2 * NMAX) * lbt1 - lbt1*lbt1) * lbt2) + ((NMAX + NMAX*NMAX) + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) * ubt2))/2) )  && ((1 - NMAX + ubt1 == 0 && lbt1 >= 0 && -2 + NMAX - lbt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall((csqrtl(-(7.L*cpowl((long double)ubt2,2.L))+(8.L*(long double)pc+14.L*(long double)lbt2-22.L)*(long double)ubt2+(8*-8.L*(long double)lbt2)*(long double)pc-7.L*cpowl((long double)lbt2,2.L)+22.L*(long double)lbt2-15.L)+(2.L*(long double)lbt1-1.L)*(long double)ubt2+(1*-2.L*(long double)lbt1)*(long double)lbt2+2.L*(long double)lbt1-1.L)/(2.L*(long double)ubt2-2.L*(long double)lbt2+2.L))+0.00000001);
        if (1 - NMAX + ubt1 == 0 && lbt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( (((3 - 2 * lbt2) + 2 * ubt2))  <= pc) && (pc <=  ((((((4 - 5 * lbt1 + lbt1*lbt1) + (5 - 2 * lbt1) * ubt1 + ubt1*ubt1) + ((-4 + 5 * lbt1 - lbt1*lbt1) + (-5 + 2 * lbt1) * ubt1 - ubt1*ubt1) * lbt2) + ((4 - 5 * lbt1 + lbt1*lbt1) + (5 - 2 * lbt1) * ubt1 + ubt1*ubt1) * ubt2))/2) )  && ((lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && -2 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall((csqrtl(-(7.L*cpowl((long double)ubt2,2.L))+(8.L*(long double)pc+14.L*(long double)lbt2-22.L)*(long double)ubt2+(8*-8.L*(long double)lbt2)*(long double)pc-7.L*cpowl((long double)lbt2,2.L)+22.L*(long double)lbt2-15.L)+(2.L*(long double)lbt1-1.L)*(long double)ubt2+(1*-2.L*(long double)lbt1)*(long double)lbt2+2.L*(long double)lbt1-1.L)/(2.L*(long double)ubt2-2.L*(long double)lbt2+2.L))+0.00000001);
        if (lbt1 >= 0 && -1 - lbt1 + ubt1 >= 0 && -2 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && 1 + ubt1 - t3 >= 0)  
          return t3;
    }
    if(( (((2 - lbt2) + ubt2))  <= pc) && (pc <=  ((((((4 - 3 * lbt1 + lbt1*lbt1) + (3 - 2 * lbt1) * ubt1 + ubt1*ubt1) + ((-4 + 3 * lbt1 - lbt1*lbt1) + (-3 + 2 * lbt1) * ubt1 - ubt1*ubt1) * lbt2) + ((4 - 3 * lbt1 + lbt1*lbt1) + (3 - 2 * lbt1) * ubt1 + ubt1*ubt1) * ubt2))/2) )  && ((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -3 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall((csqrtl(cpowl((long double)ubt2,2.L)+(8.L*(long double)pc-2.L*(long double)lbt2-6.L)*(long double)ubt2+(8*-8.L*(long double)lbt2)*(long double)pc+cpowl((long double)lbt2,2.L)+6.L*(long double)lbt2-7.L)+(2.L*(long double)lbt1-1.L)*(long double)ubt2+(1*-2.L*(long double)lbt1)*(long double)lbt2+2.L*(long double)lbt1-1.L)/(2.L*(long double)ubt2-2.L*(long double)lbt2+2.L))+0.00000001);
        if (lbt1 >= 0 && -3 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && 1 + ubt1 - t3 >= 0)  
          return t3;
    }
    if(( (((2 - lbt2) + ubt2))  <= pc) && (pc <=  ((((((2 - NMAX + NMAX*NMAX) + (1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + ((-2 + NMAX - NMAX*NMAX) + (-1 + 2 * NMAX) * lbt1 - lbt1*lbt1) * lbt2) + ((2 - NMAX + NMAX*NMAX) + (1 - 2 * NMAX) * lbt1 + lbt1*lbt1) * ubt2))/2) )  && ((lbt1 >= 0 && -2 + NMAX - lbt1 >= 0 && 2 - NMAX + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall((csqrtl(cpowl((long double)ubt2,2.L)+(8.L*(long double)pc-2.L*(long double)lbt2-6.L)*(long double)ubt2+(8*-8.L*(long double)lbt2)*(long double)pc+cpowl((long double)lbt2,2.L)+6.L*(long double)lbt2-7.L)+(2.L*(long double)lbt1-1.L)*(long double)ubt2+(1*-2.L*(long double)lbt1)*(long double)lbt2+2.L*(long double)lbt1-1.L)/(2.L*(long double)ubt2-2.L*(long double)lbt2+2.L))+0.00000001);
        if (lbt1 >= 0 && 2 - NMAX + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( (1)  <= pc) && (pc <=  (((1 - lbt2) + ubt2)) ) && ((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0) ) )
    {
        t3 = floorl(creall(((long double)lbt1))+0.00000001);
        if (-lbt1 + t3 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -lbt2 + ubt2 >= 0 && -1 + NMAX - ubt2 >= 0)  
          return t3;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** t3_trahrhe_t3_dichotomy **************************************/
static inline long int t3_trahrhe_t3_dichotomy(long int pc,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
	long int t3, t1, t2;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t3 = lbt1;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t3+1 < upper_bound)
	{
		m = (t3 + upper_bound)/2;

    t1 = lbt1;
    t2 = lbt2;

		rank = t3_Ranking(m, t1, t2, NMAX, lbt1, ubt1, lbt2, ubt2);

		if (rank <= pc) {
			t3 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t3+1==fixed_upper_bound) {
		m=t3+1;

    t1 = lbt1;
    t2 = lbt2;
		rank = t3_Ranking(m, t1, t2, NMAX, lbt1, ubt1, lbt2, ubt2);
		if (rank<=pc) t3++;
	}
	return t3;
}
static inline long int t3_trahrhe_t3_first_rank(long int m,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
	long int t1, t2;
    t1 = lbt1;
    t2 = lbt2;
	return t3_Ranking(m, t1, t2, NMAX, lbt1, ubt1, lbt2, ubt2);
}
/************************************** t3_trahrhe_t3 **************************************/
static inline long int t3_trahrhe_t3(long int pc,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = lbt1;
    trahrhe_ub = NMAX - 1;
	long int trahrhe_c = t3_trahrhe_t3_closed_form(pc, NMAX, lbt1, ubt1, lbt2, ubt2);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && t3_trahrhe_t3_first_rank(trahrhe_c, NMAX, lbt1, ubt1, lbt2, ubt2) <= pc
	    && (trahrhe_c == trahrhe_ub || t3_trahrhe_t3_first_rank(trahrhe_c + 1, NMAX, lbt1, ubt1, lbt2, ubt2) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("t3_trahrhe_t3");
	return t3_trahrhe_t3_dichotomy(pc, NMAX, lbt1, ubt1, lbt2, ubt2);
}
