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

/************************************** t1_trahrhe_t1 **************************************/
static inline long int t1_trahrhe_t1(long int pc,long int NMAX)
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
    fprintf(stderr,"Error t1_trahrhe_t1: no corresponding domain\n");
    exit(1);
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

/************************************** t2_trahrhe_t2 **************************************/
static inline long int t2_trahrhe_t2(long int pc,long int NMAX,long int lbt1,long int ubt1)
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
    fprintf(stderr,"Error t2_trahrhe_t2: no corresponding domain\n");
    exit(1);
}
