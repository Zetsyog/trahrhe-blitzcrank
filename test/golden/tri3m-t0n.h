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
    if((-1 + N >= 0 && M >= 0) )
    {
        return ((((N + N*N) + (N + N*N) * M))/2) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int k,long int N,long int M)
{
    if((-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((((2 + (1 + M) * i + (1 + M) * i*i) + (2 + 2 * M) * j) + 2 * k))/2) ;
    }
    if((j == 0 && -1 + i >= 0 && -1 + N - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((2 + (1 + M) * i + (1 + M) * i*i) + 2 * k))/2) ;
    }
    if((j == 0 && i == 0 && -1 + N >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N,long int M)
{
    long int i;

    if(( ((3 + 2 * M))  <= pc) && (pc <=  ((((N + N*N) + (N + N*N) * M))/2) ) && ((-2 + N >= 0 && M >= 0) ) )
    {
        i = floorl(creall((csqrtl((8.L*(long double)M+8.L)*(long double)pc-7.L*cpowl((long double)M,2.L)-22.L*(long double)M-15.L)-(long double)M-1.L)/(2.L*(long double)M+2.L))+0.00000001);
        if (M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((2 - N + N*N) + (2 - N + N*N) * M))/2) )  && ((-2 + N >= 0 && M >= 0) ) )
    {
        i = floorl(creall((csqrtl((8.L*(long double)M+8.L)*(long double)pc+cpowl((long double)M,2.L)-6.L*(long double)M-7.L)-(long double)M-1.L)/(2.L*(long double)M+2.L))+0.00000001);
        if (M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((-1 + N >= 0 && M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -1 + N >= 0 && M >= 0)  
          return i;
    }
    fprintf(stderr,"Error trahrhe_i: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
    long int j;

    if(( ((3 + 2 * M))  <= pc) && (pc <=  ((((N + N*N) + (N + N*N) * M))/2) ) && ((M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = floorl(creall((2.L*(long double)pc+(-(long double)M-1.L)*cpowl((long double)i,2.L)+(-(long double)M-1.L)*(long double)i-2.L)/(2.L*(long double)M+2.L))+0.00000001);
        if (M >= 0 && -1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((2 - N + N*N) + (2 - N + N*N) * M))/2) ) && ((M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = 0;
        if (j == 0 && M >= 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((i == 0 && -1 + N >= 0 && M >= 0) ) )
    {
        j = 0;
        if (j == 0 && i == 0 && -1 + N >= 0 && M >= 0)  
          return j;
    }
    fprintf(stderr,"Error trahrhe_j: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_k **************************************/
static inline long int trahrhe_k(long int pc,long int i,long int j,long int N,long int M)
{
    long int k;

    if(( ((3 + 2 * M))  <= pc) && (pc <=  ((((N + N*N) + (N + N*N) * M))/2) ) && ((M >= 0 && -1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+(-(2.L*(long double)M)-2.L)*(long double)j+(-(long double)M-1.L)*cpowl((long double)i,2.L)+(-(long double)M-1.L)*(long double)i-2.L)/2.L)+0.00000001);
        if (-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && M - k >= 0)  
          return k;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((2 - N + N*N) + (2 - N + N*N) * M))/2) )  && ((j == 0 && M >= 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+(-(long double)M-1.L)*cpowl((long double)i,2.L)+(-(long double)M-1.L)*(long double)i-2.L)/2.L)+0.00000001);
        if (j == 0 && -1 + i >= 0 && -1 + N - i >= 0 && k >= 0 && M - k >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) )  && ((j == 0 && i == 0 && -1 + N >= 0 && M >= 0) ) )
    {
        k = floorl(creall((long double)pc-1.L)+0.00000001);
        if (j == 0 && i == 0 && -1 + N >= 0 && k >= 0 && M - k >= 0)  
          return k;
    }
    fprintf(stderr,"Error trahrhe_k: no corresponding domain\n");
    exit(1);
}
