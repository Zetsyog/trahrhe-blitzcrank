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
static inline long int Ehrhart(long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_M >= 0 && -1 + _PB_N >= 0) )
    {
        return (((_PB_N + _PB_N*_PB_N))/2) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,_PB_N,_PB_M) = (,%ld,%ld)\n",_PB_N,_PB_M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int t1,long int t2,long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_M >= 0 && -1 + t1 >= 0 && -1 + _PB_N - t1 >= 0 && t2 >= 0 && t1 - t2 >= 0) )
    {
        return ((((2 + t1 + t1*t1) + 2 * t2))/2) ;
    }
    if((t2 == 0 && t1 == 0 && -1 + _PB_N >= 0 && -1 + _PB_M >= 0) )
    {
        return ((1 + t2)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (t1,t2,_PB_N,_PB_M) = (%ld,%ld,%ld,%ld)\n",t1,t2,_PB_N,_PB_M);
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
static inline long int trahrhe_t1_closed_form(long int pc,long int _PB_N,long int _PB_M)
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
/************************************** trahrhe_t1_dichotomy **************************************/
static inline long int trahrhe_t1_dichotomy(long int pc,long int _PB_N,long int _PB_M)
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

		rank = Ranking(m, t2, _PB_N, _PB_M);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    t2 = 0;
		rank = Ranking(m, t2, _PB_N, _PB_M);
		if (rank<=pc) t1++;
	}
	return t1;
}
static inline long int trahrhe_t1_first_rank(long int m,long int _PB_N,long int _PB_M)
{
	long int t2;
    t2 = 0;
	return Ranking(m, t2, _PB_N, _PB_M);
}
/************************************** trahrhe_t1 **************************************/
static inline long int trahrhe_t1(long int pc,long int _PB_N,long int _PB_M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = _PB_N - 1;
	long int trahrhe_c = trahrhe_t1_closed_form(pc, _PB_N, _PB_M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_t1_first_rank(trahrhe_c, _PB_N, _PB_M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_t1_first_rank(trahrhe_c + 1, _PB_N, _PB_M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_t1");
	return trahrhe_t1_dichotomy(pc, _PB_N, _PB_M);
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
static inline long int trahrhe_t2_closed_form(long int pc,long int t1,long int _PB_N,long int _PB_M)
{
    long int t2;

    if(( (2)  <= pc) && (pc <=  (((_PB_N + _PB_N*_PB_N))/2) ) && ((-1 + _PB_M >= 0 && -1 + t1 >= 0 && -1 + _PB_N - t1 >= 0) ) )
    {
        t2 = floorl(creall(-((cpowl((long double)t1,2.L)+(long double)t1-2.L*(long double)pc+2.L)/2.L))+0.00000001);
        if (-1 + _PB_M >= 0 && -1 + t1 >= 0 && -1 + _PB_N - t1 >= 0 && t2 >= 0 && t1 - t2 >= 0)  
          return t2;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((t1 == 0 && -1 + _PB_N >= 0 && -1 + _PB_M >= 0) ) )
    {
        t2 = 0;
        if (t2 == 0 && t1 == 0 && -1 + _PB_N >= 0 && -1 + _PB_M >= 0)  
          return t2;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_t2_dichotomy **************************************/
static inline long int trahrhe_t2_dichotomy(long int pc,long int t1,long int _PB_N,long int _PB_M)
{
	long int t2;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = t1;
    fixed_upper_bound = t1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;


		rank = Ranking(t1, m, _PB_N, _PB_M);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

		rank = Ranking(t1, t2+1, _PB_N, _PB_M);
		if (rank<=pc) t2++;
	}
	return t2;
}
static inline long int trahrhe_t2_first_rank(long int m,long int t1,long int _PB_N,long int _PB_M)
{
	return Ranking(t1, m, _PB_N, _PB_M);
}
/************************************** trahrhe_t2 **************************************/
static inline long int trahrhe_t2(long int pc,long int t1,long int _PB_N,long int _PB_M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = t1;
	long int trahrhe_c = trahrhe_t2_closed_form(pc, t1, _PB_N, _PB_M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_t2_first_rank(trahrhe_c, t1, _PB_N, _PB_M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_t2_first_rank(trahrhe_c + 1, t1, _PB_N, _PB_M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_t2");
	return trahrhe_t2_dichotomy(pc, t1, _PB_N, _PB_M);
}
