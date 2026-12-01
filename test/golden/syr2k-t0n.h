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

/************************************** trahrhe_t1 **************************************/
static inline long int trahrhe_t1(long int pc,long int _PB_N,long int _PB_M)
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
    fprintf(stderr,"Error trahrhe_t1: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_t2 **************************************/
static inline long int trahrhe_t2(long int pc,long int t1,long int _PB_N,long int _PB_M)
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
    fprintf(stderr,"Error trahrhe_t2: no corresponding domain\n");
    exit(1);
}
