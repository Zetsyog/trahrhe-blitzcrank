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
static inline long int Ehrhart(long int N,long int M)
{
    if((-1 + N >= 0 && -1 + M >= 0) )
    {
        return (N * M) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int N,long int M)
{
    if((-1 + i >= 0 && -1 + N - i >= 0 && j >= 0 && -1 + M - j >= 0) )
    {
        return (((1 + M * i) + j)) ;
    }
    if((i == 0 && -1 + N >= 0 && j >= 0 && -1 + M - j >= 0) )
    {
        return ((1 + j)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,N,M) = (%ld,%ld,%ld,%ld)\n",i,j,N,M);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N,long int M)
{
    long int i;

    if(( ((1 + M))  <= pc) && (pc <=  (N * M) ) && ((-2 + N >= 0 && -1 + M >= 0) ) )
    {
        i = floorl(creall(((long double)pc-1.L)/(long double)M)+0.00000001);
        if (-1 + M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  (M) ) && ((-1 + N >= 0 && -1 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -1 + N >= 0 && -1 + M >= 0)  
          return i;
    }
    fprintf(stderr,"Error trahrhe_i: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
    long int j;

    if(( ((1 + M))  <= pc) && (pc <=  (N * M) ) && ((-1 + M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = floorl(creall((long double)pc-(long double)M*(long double)i-1.L)+0.00000001);
        if (-1 + i >= 0 && -1 + N - i >= 0 && j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (M) )  && ((i == 0 && -1 + N >= 0 && -1 + M >= 0) ) )
    {
        j = floorl(creall((long double)pc-1.L)+0.00000001);
        if (i == 0 && -1 + N >= 0 && j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    fprintf(stderr,"Error trahrhe_j: no corresponding domain\n");
    exit(1);
}
