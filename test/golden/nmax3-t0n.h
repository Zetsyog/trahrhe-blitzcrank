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
static inline long int Ehrhart(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,NMAX) = (,%ld)\n",NMAX);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int t1,long int t2,long int t3,long int NMAX)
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
    fprintf(stderr,"Error Ranking: no corresponding domain: (t1,t2,t3,NMAX) = (%ld,%ld,%ld,%ld)\n",t1,t2,t3,NMAX);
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

/************************************** trahrhe_t1_closed_form **************************************/
static inline long int trahrhe_t1_closed_form(long int pc,long int NMAX)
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
/************************************** trahrhe_t1_dichotomy **************************************/
static inline long int trahrhe_t1_dichotomy(long int pc,long int NMAX)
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

		rank = Ranking(m, t2, t3, NMAX);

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
		rank = Ranking(m, t2, t3, NMAX);
		if (rank<=pc) t1++;
	}
	return t1;
}
static inline long int trahrhe_t1_first_rank(long int m,long int NMAX)
{
	long int t2, t3;
    t2 = 0;
    t3 = m;
	return Ranking(m, t2, t3, NMAX);
}
/************************************** trahrhe_t1 **************************************/
static inline long int trahrhe_t1(long int pc,long int NMAX)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = NMAX - 1;
	long int trahrhe_c = trahrhe_t1_closed_form(pc, NMAX);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_t1_first_rank(trahrhe_c, NMAX) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_t1_first_rank(trahrhe_c + 1, NMAX) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_t1");
	return trahrhe_t1_dichotomy(pc, NMAX);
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

/************************************** trahrhe_t2_closed_form **************************************/
static inline long int trahrhe_t2_closed_form(long int pc,long int t1,long int NMAX)
{
    long int t2;

    if(( ((NMAX + NMAX*NMAX))  <= pc) && (pc <=  (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ) && ((-1 + NMAX - t1 >= 0 && -1 + t1 >= 0) ) )
    {
        t2 = floorl(creall(-(((long double)NMAX*cpowl((long double)t1,2.L)+(-(2.L*cpowl((long double)NMAX,2.L))-(long double)NMAX)*(long double)t1+2.L*(long double)pc-2.L)/(2.L*(long double)t1-2.L*(long double)NMAX)))+0.00000001);
        if (-1 + t1 >= 0 && -1 + NMAX - t1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0)  
          return t2;
    }
    if(( ((1 + NMAX*NMAX))  <= pc) && (pc <=  (((2 - 2 * NMAX + NMAX*NMAX + NMAX*NMAX*NMAX))/2) ) && ((-1 + t1 >= 0 && -1 + NMAX - t1 >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && -1 + t1 >= 0 && -1 + NMAX - t1 >= 0)  
          return t2;
    }
    if(( ((1 + NMAX))  <= pc) && (pc <=  (NMAX*NMAX) )  && ((t1 == 0 && -2 + NMAX >= 0) ) )
    {
        t2 = floorl(creall(((long double)pc-1.L)/(long double)NMAX)+0.00000001);
        if (t1 == 0 && -1 + NMAX - t2 >= 0 && -1 + t2 >= 0)  
          return t2;
    }
    if(( (1)  <= pc) && (pc <=  (NMAX) ) && ((t1 == 0 && -1 + NMAX >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && t1 == 0 && -1 + NMAX >= 0)  
          return t2;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_t2_dichotomy **************************************/
static inline long int trahrhe_t2_dichotomy(long int pc,long int t1,long int NMAX)
{
	long int t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    t3 = t1;

		rank = Ranking(t1, m, t3, NMAX);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    t3 = t1;
		rank = Ranking(t1, t2+1, t3, NMAX);
		if (rank<=pc) t2++;
	}
	return t2;
}
static inline long int trahrhe_t2_first_rank(long int m,long int t1,long int NMAX)
{
	long int t3;
    t3 = t1;
	return Ranking(t1, m, t3, NMAX);
}
/************************************** trahrhe_t2 **************************************/
static inline long int trahrhe_t2(long int pc,long int t1,long int NMAX)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = NMAX - 1;
	long int trahrhe_c = trahrhe_t2_closed_form(pc, t1, NMAX);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_t2_first_rank(trahrhe_c, t1, NMAX) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_t2_first_rank(trahrhe_c + 1, t1, NMAX) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_t2");
	return trahrhe_t2_dichotomy(pc, t1, NMAX);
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

/************************************** trahrhe_t3_closed_form **************************************/
static inline long int trahrhe_t3_closed_form(long int pc,long int t1,long int t2,long int NMAX)
{
    long int t3;

    if(( ((NMAX + NMAX*NMAX))  <= pc) && (pc <=  (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ) && ((-1 + t1 >= 0 && -1 + NMAX - t1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0) ) )
    {
        t3 = floorl(creall(((2.L*(long double)t1-2.L*(long double)NMAX)*(long double)t2+(long double)NMAX*cpowl((long double)t1,2.L)+(-(2.L*cpowl((long double)NMAX,2.L))-(long double)NMAX+2.L)*(long double)t1+2.L*(long double)pc-2.L)/2.L)+0.00000001);
        if (-1 + t1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( ((1 + NMAX*NMAX))  <= pc) && (pc <=  (((2 - 2 * NMAX + NMAX*NMAX + NMAX*NMAX*NMAX))/2) )  && ((t2 == 0 && -1 + t1 >= 0 && -1 + NMAX - t1 >= 0) ) )
    {
        t3 = floorl(creall(((long double)NMAX*cpowl((long double)t1,2.L)+(-(2.L*cpowl((long double)NMAX,2.L))-(long double)NMAX+2.L)*(long double)t1+2.L*(long double)pc-2.L)/2.L)+0.00000001);
        if (t2 == 0 && -1 + t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( ((1 + NMAX))  <= pc) && (pc <=  (NMAX*NMAX) )  && ((t1 == 0 && -1 + NMAX - t2 >= 0 && -1 + t2 >= 0) ) )
    {
        t3 = floorl(creall(-((long double)NMAX*(long double)t2)+(long double)pc-1.L)+0.00000001);
        if (t1 == 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    if(( (1)  <= pc) && (pc <=  (NMAX) )  && ((t2 == 0 && t1 == 0 && -1 + NMAX >= 0) ) )
    {
        t3 = floorl(creall((long double)t1+(long double)pc-1.L)+0.00000001);
        if (t2 == 0 && t1 == 0 && t3 >= 0 && -1 + NMAX - t3 >= 0)  
          return t3;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_t3_dichotomy **************************************/
static inline long int trahrhe_t3_dichotomy(long int pc,long int t1,long int t2,long int NMAX)
{
	long int t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t3 = t1;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t3+1 < upper_bound)
	{
		m = (t3 + upper_bound)/2;


		rank = Ranking(t1, t2, m, NMAX);

		if (rank <= pc) {
			t3 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t3+1==fixed_upper_bound) {
		m=t3+1;

		rank = Ranking(t1, t2, t3+1, NMAX);
		if (rank<=pc) t3++;
	}
	return t3;
}
static inline long int trahrhe_t3_first_rank(long int m,long int t1,long int t2,long int NMAX)
{
	return Ranking(t1, t2, m, NMAX);
}
/************************************** trahrhe_t3 **************************************/
static inline long int trahrhe_t3(long int pc,long int t1,long int t2,long int NMAX)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = t1;
    trahrhe_ub = NMAX - 1;
	long int trahrhe_c = trahrhe_t3_closed_form(pc, t1, t2, NMAX);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_t3_first_rank(trahrhe_c, t1, t2, NMAX) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_t3_first_rank(trahrhe_c + 1, t1, t2, NMAX) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_t3");
	return trahrhe_t3_dichotomy(pc, t1, t2, NMAX);
}
