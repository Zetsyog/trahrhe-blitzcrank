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

/************************************** trahrhe_t1 **************************************/
static inline long int trahrhe_t1(long int pc,long int NMAX)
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
    fprintf(stderr,"Error trahrhe_t1: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_t2 **************************************/
static inline long int trahrhe_t2(long int pc,long int t1,long int NMAX)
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
    fprintf(stderr,"Error trahrhe_t2: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_t3 **************************************/
static inline long int trahrhe_t3(long int pc,long int t1,long int t2,long int NMAX)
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
    fprintf(stderr,"Error trahrhe_t3: no corresponding domain\n");
    exit(1);
}
