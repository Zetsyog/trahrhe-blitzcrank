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

/************************************** t3_trahrhe_t3 **************************************/
static inline long int t3_trahrhe_t3(long int pc,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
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
    fprintf(stderr,"Error t3_trahrhe_t3: no corresponding domain\n");
    exit(1);
}
