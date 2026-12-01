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

/******************************** very_long_iterator_a_Ehrhart Polynomials ********************************/
static inline long int very_long_iterator_a_Ehrhart(long int LONG_PARAMETER_NAME)
{
    if((-1 + LONG_PARAMETER_NAME >= 0) )
    {
        return (((LONG_PARAMETER_NAME + LONG_PARAMETER_NAME*LONG_PARAMETER_NAME))/2) ;
    }
    fprintf(stderr,"Error very_long_iterator_a_Ehrhart: no corresponding domain: (,LONG_PARAMETER_NAME) = (,%ld)\n",LONG_PARAMETER_NAME);
    exit(1);
}  /* end very_long_iterator_a_Ehrhart */

/******************************** very_long_iterator_a_Ranking Polynomials ********************************/
static inline long int very_long_iterator_a_Ranking(long int very_long_iterator_a,long int very_long_iterator_b,long int LONG_PARAMETER_NAME)
{
    if((-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0 && very_long_iterator_b >= 0 && very_long_iterator_a - very_long_iterator_b >= 0) )
    {
        return ((((2 + very_long_iterator_a + very_long_iterator_a*very_long_iterator_a) + 2 * very_long_iterator_b))/2) ;
    }
    if((very_long_iterator_b == 0 && very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0) )
    {
        return ((1 + very_long_iterator_b)) ;
    }
    fprintf(stderr,"Error very_long_iterator_a_Ranking: no corresponding domain: (very_long_iterator_a,very_long_iterator_b,LONG_PARAMETER_NAME) = (%ld,%ld,%ld)\n",very_long_iterator_a,very_long_iterator_b,LONG_PARAMETER_NAME);
    exit(1);
}  /* end very_long_iterator_a_Ranking */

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

/************************************** very_long_iterator_a_trahrhe_very_long_iterator_a_closed_form **************************************/
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a_closed_form(long int pc,long int LONG_PARAMETER_NAME)
{
    long int very_long_iterator_a;

    if(( (2)  <= pc) && (pc <=  (((LONG_PARAMETER_NAME + LONG_PARAMETER_NAME*LONG_PARAMETER_NAME))/2) ) && ((-2 + LONG_PARAMETER_NAME >= 0) ) )
    {
        very_long_iterator_a = floorl(creall((csqrtl(8.L*(long double)pc-7.L)-1.L)/2.L)+0.00000001);
        if (-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0)  
          return very_long_iterator_a;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-1 + LONG_PARAMETER_NAME >= 0) ) )
    {
        very_long_iterator_a = 0;
        if (very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0)  
          return very_long_iterator_a;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** very_long_iterator_a_trahrhe_very_long_iterator_a_dichotomy **************************************/
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a_dichotomy(long int pc,long int LONG_PARAMETER_NAME)
{
	long int very_long_iterator_a, very_long_iterator_b;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    very_long_iterator_a = 0;

    upper_bound = LONG_PARAMETER_NAME - 1;
    fixed_upper_bound = LONG_PARAMETER_NAME - 1;

	while (very_long_iterator_a+1 < upper_bound)
	{
		m = (very_long_iterator_a + upper_bound)/2;

    very_long_iterator_b = 0;

		rank = very_long_iterator_a_Ranking(m, very_long_iterator_b, LONG_PARAMETER_NAME);

		if (rank <= pc) {
			very_long_iterator_a = m;
		} else {
			upper_bound = m;
		}
	}
	if (very_long_iterator_a+1==fixed_upper_bound) {
		m=very_long_iterator_a+1;

    very_long_iterator_b = 0;
		rank = very_long_iterator_a_Ranking(m, very_long_iterator_b, LONG_PARAMETER_NAME);
		if (rank<=pc) very_long_iterator_a++;
	}
	return very_long_iterator_a;
}
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a_first_rank(long int m,long int LONG_PARAMETER_NAME)
{
	long int very_long_iterator_b;
    very_long_iterator_b = 0;
	return very_long_iterator_a_Ranking(m, very_long_iterator_b, LONG_PARAMETER_NAME);
}
/************************************** very_long_iterator_a_trahrhe_very_long_iterator_a **************************************/
static inline long int very_long_iterator_a_trahrhe_very_long_iterator_a(long int pc,long int LONG_PARAMETER_NAME)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = LONG_PARAMETER_NAME - 1;
	long int trahrhe_c = very_long_iterator_a_trahrhe_very_long_iterator_a_closed_form(pc, LONG_PARAMETER_NAME);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && very_long_iterator_a_trahrhe_very_long_iterator_a_first_rank(trahrhe_c, LONG_PARAMETER_NAME) <= pc
	    && (trahrhe_c == trahrhe_ub || very_long_iterator_a_trahrhe_very_long_iterator_a_first_rank(trahrhe_c + 1, LONG_PARAMETER_NAME) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("very_long_iterator_a_trahrhe_very_long_iterator_a");
	return very_long_iterator_a_trahrhe_very_long_iterator_a_dichotomy(pc, LONG_PARAMETER_NAME);
}
/******************************** very_long_iterator_b_Ehrhart Polynomials ********************************/
static inline long int very_long_iterator_b_Ehrhart(long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
    if((-1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && lbvery_long_iterator_a >= 0) )
    {
        return ((((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + 3 * ubvery_long_iterator_a + ubvery_long_iterator_a*ubvery_long_iterator_a))/2) ;
    }
    fprintf(stderr,"Error very_long_iterator_b_Ehrhart: no corresponding domain: (,LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a) = (,%ld,%ld,%ld)\n",LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a);
    exit(1);
}  /* end very_long_iterator_b_Ehrhart */

/**************** very_long_iterator_b_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int very_long_iterator_b_Ehrhart_max(long int LONG_PARAMETER_NAME)
{
    if((-1 + LONG_PARAMETER_NAME >= 0) )
    {
        return (LONG_PARAMETER_NAME) ;
    }
    fprintf(stderr,"Error very_long_iterator_b_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end very_long_iterator_b_Ehrhart_max */

/******************************** very_long_iterator_b_Ranking Polynomials ********************************/
static inline long int very_long_iterator_b_Ranking(long int very_long_iterator_b,long int very_long_iterator_a,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
    if((lbvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + very_long_iterator_b >= 0 && -very_long_iterator_b + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + (1 + 2 * ubvery_long_iterator_a) * very_long_iterator_b - very_long_iterator_b*very_long_iterator_b) + 2 * very_long_iterator_a))/2) ;
    }
    if((-1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -1 + very_long_iterator_b >= 0 && -1 + lbvery_long_iterator_a - very_long_iterator_b >= 0 && -lbvery_long_iterator_a + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return ((((1 - lbvery_long_iterator_a) + ((1 - lbvery_long_iterator_a) + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && 1 + lbvery_long_iterator_a - very_long_iterator_b >= 0 && -very_long_iterator_b + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && -2 + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -1 + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + lbvery_long_iterator_a >= 0 && 1 + lbvery_long_iterator_a - ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && -very_long_iterator_b + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((-1 + very_long_iterator_a == 0 && -1 + very_long_iterator_b == 0 && -1 + ubvery_long_iterator_a == 0 && lbvery_long_iterator_a == 0 && -2 + LONG_PARAMETER_NAME >= 0) )
    {
        return (((1 + (-lbvery_long_iterator_a + ubvery_long_iterator_a) * very_long_iterator_b) + very_long_iterator_a)) ;
    }
    if((very_long_iterator_b == 0 && -1 + lbvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 - lbvery_long_iterator_a) + very_long_iterator_a)) ;
    }
    if((very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && very_long_iterator_a >= 0 && ubvery_long_iterator_a - very_long_iterator_a >= 0) )
    {
        return (((1 - very_long_iterator_b) + very_long_iterator_a)) ;
    }
    fprintf(stderr,"Error very_long_iterator_b_Ranking: no corresponding domain: (very_long_iterator_b,very_long_iterator_a,LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a) = (%ld,%ld,%ld,%ld,%ld)\n",very_long_iterator_b,very_long_iterator_a,LONG_PARAMETER_NAME,lbvery_long_iterator_a,ubvery_long_iterator_a);
    exit(1);
}  /* end very_long_iterator_b_Ranking */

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

/************************************** very_long_iterator_b_trahrhe_very_long_iterator_b_closed_form **************************************/
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b_closed_form(long int pc,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
    long int very_long_iterator_b;

    if(( (((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + (2 + lbvery_long_iterator_a) * ubvery_long_iterator_a))  <= pc) && (pc <=  ((((2 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + 3 * ubvery_long_iterator_a + ubvery_long_iterator_a*ubvery_long_iterator_a))/2) ) && ((lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = floorl(creall(-((csqrtl(4.L*cpowl((long double)ubvery_long_iterator_a,2.L)+12.L*(long double)ubvery_long_iterator_a-8.L*(long double)pc-4.L*cpowl((long double)lbvery_long_iterator_a,2.L)-4.L*(long double)lbvery_long_iterator_a+17.L)-2.L*(long double)ubvery_long_iterator_a-3.L)/2.L))+0.00000001);
        if (lbvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + very_long_iterator_b >= 0 && ubvery_long_iterator_a - very_long_iterator_b >= 0)  
          return very_long_iterator_b;
    }
    if(( (((2 - lbvery_long_iterator_a) + ubvery_long_iterator_a))  <= pc) && (pc <=  (((lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + lbvery_long_iterator_a * ubvery_long_iterator_a)) )  && ((-2 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = floorl(creall(((long double)pc-1.L)/((long double)ubvery_long_iterator_a-(long double)lbvery_long_iterator_a+1.L))+0.00000001);
        if (-lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -1 + very_long_iterator_b >= 0 && -1 + lbvery_long_iterator_a - very_long_iterator_b >= 0)  
          return very_long_iterator_b;
    }
    if(( (((1 + lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + lbvery_long_iterator_a * ubvery_long_iterator_a))  <= pc) && (pc <=  (((1 - lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + (2 + lbvery_long_iterator_a) * ubvery_long_iterator_a)) )  && ((-1 + lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = floorl(creall(((long double)pc-1.L)/((long double)ubvery_long_iterator_a-(long double)lbvery_long_iterator_a+1.L))+0.00000001);
        if (-1 + lbvery_long_iterator_a >= 0 && -2 - lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && 1 + lbvery_long_iterator_a - very_long_iterator_b >= 0)  
          return very_long_iterator_b;
    }
    if(( ((2 + ubvery_long_iterator_a))  <= pc) && (pc <=  ((1 + 2 * ubvery_long_iterator_a)) ) && ((lbvery_long_iterator_a == 0 && -2 + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = 1;
        if (-1 + very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && -2 + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0)  
          return very_long_iterator_b;
    }
    if(( (((1 + lbvery_long_iterator_a - lbvery_long_iterator_a*lbvery_long_iterator_a) + lbvery_long_iterator_a * ubvery_long_iterator_a))  <= pc) && (pc <=  ((1 + (1 - lbvery_long_iterator_a) * ubvery_long_iterator_a + ubvery_long_iterator_a*ubvery_long_iterator_a)) )  && ((-1 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && 1 + lbvery_long_iterator_a - ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = floorl(creall(((long double)pc-1.L)/((long double)ubvery_long_iterator_a-(long double)lbvery_long_iterator_a+1.L))+0.00000001);
        if (-1 + lbvery_long_iterator_a >= 0 && 1 + lbvery_long_iterator_a - ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + very_long_iterator_b >= 0 && ubvery_long_iterator_a - very_long_iterator_b >= 0)  
          return very_long_iterator_b;
    }
    if(( (3)  <= pc) && (pc <=  (3) ) && ((-1 + ubvery_long_iterator_a == 0 && lbvery_long_iterator_a == 0 && -2 + LONG_PARAMETER_NAME >= 0) ) )
    {
        very_long_iterator_b = 1;
        if (-1 + very_long_iterator_b == 0 && -1 + ubvery_long_iterator_a == 0 && lbvery_long_iterator_a == 0 && -2 + LONG_PARAMETER_NAME >= 0)  
          return very_long_iterator_b;
    }
    if(( (1)  <= pc) && (pc <=  (((1 - lbvery_long_iterator_a) + ubvery_long_iterator_a)) ) && ((-1 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = 0;
        if (very_long_iterator_b == 0 && -1 + lbvery_long_iterator_a >= 0 && -lbvery_long_iterator_a + ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0)  
          return very_long_iterator_b;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + ubvery_long_iterator_a)) ) && ((lbvery_long_iterator_a == 0 && ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = 0;
        if (very_long_iterator_b == 0 && lbvery_long_iterator_a == 0 && ubvery_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - ubvery_long_iterator_a >= 0)  
          return very_long_iterator_b;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** very_long_iterator_b_trahrhe_very_long_iterator_b_dichotomy **************************************/
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b_dichotomy(long int pc,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
	long int very_long_iterator_b, very_long_iterator_a;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    very_long_iterator_b = 0;

    upper_bound = ubvery_long_iterator_a;
    fixed_upper_bound = ubvery_long_iterator_a;

	while (very_long_iterator_b+1 < upper_bound)
	{
		m = (very_long_iterator_b + upper_bound)/2;

    if(lbvery_long_iterator_a >= m ){
        very_long_iterator_a =  lbvery_long_iterator_a ;
    }else{
        very_long_iterator_a =  m;
}

		rank = very_long_iterator_b_Ranking(m, very_long_iterator_a, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);

		if (rank <= pc) {
			very_long_iterator_b = m;
		} else {
			upper_bound = m;
		}
	}
	if (very_long_iterator_b+1==fixed_upper_bound) {
		m=very_long_iterator_b+1;

    if(lbvery_long_iterator_a >= m ){
        very_long_iterator_a =  lbvery_long_iterator_a ;
    }else{
        very_long_iterator_a =  m;
}
		rank = very_long_iterator_b_Ranking(m, very_long_iterator_a, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
		if (rank<=pc) very_long_iterator_b++;
	}
	return very_long_iterator_b;
}
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b_first_rank(long int m,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
	long int very_long_iterator_a;
    if(lbvery_long_iterator_a >= m ){
        very_long_iterator_a =  lbvery_long_iterator_a ;
    }else{
        very_long_iterator_a =  m;
}
	return very_long_iterator_b_Ranking(m, very_long_iterator_a, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
}
/************************************** very_long_iterator_b_trahrhe_very_long_iterator_b **************************************/
static inline long int very_long_iterator_b_trahrhe_very_long_iterator_b(long int pc,long int LONG_PARAMETER_NAME,long int lbvery_long_iterator_a,long int ubvery_long_iterator_a)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    trahrhe_ub = ubvery_long_iterator_a;
	long int trahrhe_c = very_long_iterator_b_trahrhe_very_long_iterator_b_closed_form(pc, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && very_long_iterator_b_trahrhe_very_long_iterator_b_first_rank(trahrhe_c, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a) <= pc
	    && (trahrhe_c == trahrhe_ub || very_long_iterator_b_trahrhe_very_long_iterator_b_first_rank(trahrhe_c + 1, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("very_long_iterator_b_trahrhe_very_long_iterator_b");
	return very_long_iterator_b_trahrhe_very_long_iterator_b_dichotomy(pc, LONG_PARAMETER_NAME, lbvery_long_iterator_a, ubvery_long_iterator_a);
}
