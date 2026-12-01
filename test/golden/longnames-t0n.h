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
static inline long int Ehrhart(long int LONG_PARAMETER_NAME)
{
    if((-1 + LONG_PARAMETER_NAME >= 0) )
    {
        return (((LONG_PARAMETER_NAME + LONG_PARAMETER_NAME*LONG_PARAMETER_NAME))/2) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,LONG_PARAMETER_NAME) = (,%ld)\n",LONG_PARAMETER_NAME);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int very_long_iterator_a,long int very_long_iterator_b,long int LONG_PARAMETER_NAME)
{
    if((-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0 && very_long_iterator_b >= 0 && very_long_iterator_a - very_long_iterator_b >= 0) )
    {
        return ((((2 + very_long_iterator_a + very_long_iterator_a*very_long_iterator_a) + 2 * very_long_iterator_b))/2) ;
    }
    if((very_long_iterator_b == 0 && very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0) )
    {
        return ((1 + very_long_iterator_b)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (very_long_iterator_a,very_long_iterator_b,LONG_PARAMETER_NAME) = (%ld,%ld,%ld)\n",very_long_iterator_a,very_long_iterator_b,LONG_PARAMETER_NAME);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_very_long_iterator_a **************************************/
static inline long int trahrhe_very_long_iterator_a(long int pc,long int LONG_PARAMETER_NAME)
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
    fprintf(stderr,"Error trahrhe_very_long_iterator_a: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_very_long_iterator_b **************************************/
static inline long int trahrhe_very_long_iterator_b(long int pc,long int very_long_iterator_a,long int LONG_PARAMETER_NAME)
{
    long int very_long_iterator_b;

    if(( (2)  <= pc) && (pc <=  (((LONG_PARAMETER_NAME + LONG_PARAMETER_NAME*LONG_PARAMETER_NAME))/2) ) && ((-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0) ) )
    {
        very_long_iterator_b = floorl(creall(-((cpowl((long double)very_long_iterator_a,2.L)+(long double)very_long_iterator_a-2.L*(long double)pc+2.L)/2.L))+0.00000001);
        if (-1 + very_long_iterator_a >= 0 && -1 + LONG_PARAMETER_NAME - very_long_iterator_a >= 0 && very_long_iterator_b >= 0 && very_long_iterator_a - very_long_iterator_b >= 0)  
          return very_long_iterator_b;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0) ) )
    {
        very_long_iterator_b = 0;
        if (very_long_iterator_b == 0 && very_long_iterator_a == 0 && -1 + LONG_PARAMETER_NAME >= 0)  
          return very_long_iterator_b;
    }
    fprintf(stderr,"Error trahrhe_very_long_iterator_b: no corresponding domain\n");
    exit(1);
}
