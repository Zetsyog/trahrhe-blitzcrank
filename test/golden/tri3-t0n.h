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
static inline long int Ehrhart(long int N)
{
    if((-1 + N >= 0) )
    {
        return (((2 * N + 3 * N*N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N) = (,%ld)\n",N);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int k,long int N)
{
    if((-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return (((((6 + 2 * i + 3 * i*i + i*i*i) + 3 * j + 3 * j*j) + 6 * k))/6) ;
    }
    if((k == 0 && j == 0 && -1 + i >= 0 && -1 + N - i >= 0) )
    {
        return (((6 + 2 * i + 3 * i*i + i*i*i))/6) ;
    }
    if((k == 0 && j == 0 && i == 0 && -1 + N >= 0) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,k,N) = (%ld,%ld,%ld,%ld)\n",i,j,k,N);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N)
{
    long int i;

    if(( (3)  <= pc) && (pc <=  (((2 * N + 3 * N*N + N*N*N))/6) ) && ((-2 + N >= 0) ) )
    {
        i = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-972.L*(long double)pc+971.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+12.L))/6.L-1.L),(1.L/3.L))+1.L/(3.L*cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-972.L*(long double)pc+971.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+12.L))/6.L-1.L),(1.L/3.L)))-1.L)+0.00000001);
        if (-1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) )  && ((-2 + N >= 0) ) )
    {
        i = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+6.L))/6.L-1.L),(1.L/3.L))+1.L/(3.L*cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+(6*-3.L*(-(6.L*(long double)pc)+6.L))/6.L-1.L),(1.L/3.L)))-1.L)+0.00000001);
        if (-1 + i >= 0 && -1 + N - i >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-1 + N >= 0) ) )
    {
        i = 0;
        if (i == 0 && -1 + N >= 0)  
          return i;
    }
    fprintf(stderr,"Error trahrhe_i: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N)
{
    long int j;

    if(( (3)  <= pc) && (pc <=  (((2 * N + 3 * N*N + N*N*N))/6) ) && ((-1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = floorl(creall((csqrtl(3.L)*csqrtl(24.L*(long double)pc-4.L*cpowl((long double)i,3.L)-12.L*cpowl((long double)i,2.L)-8.L*(long double)i-21.L)-3.L)/6.L)+0.00000001);
        if (-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0)  
          return j;
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) ) && ((-1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        j = 0;
        if (j == 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((i == 0 && -1 + N >= 0) ) )
    {
        j = 0;
        if (j == 0 && i == 0 && -1 + N >= 0)  
          return j;
    }
    fprintf(stderr,"Error trahrhe_j: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_k **************************************/
static inline long int trahrhe_k(long int pc,long int i,long int j,long int N)
{
    long int k;

    if(( (3)  <= pc) && (pc <=  (((2 * N + 3 * N*N + N*N*N))/6) ) && ((-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0) ) )
    {
        k = floorl(creall((6.L*(long double)pc-3.L*cpowl((long double)j,2.L)-3.L*(long double)j-cpowl((long double)i,3.L)-3.L*cpowl((long double)i,2.L)-2.L*(long double)i-6.L)/6.L)+0.00000001);
        if (-1 + N - i >= 0 && -1 + j >= 0 && i - j >= 0 && k >= 0 && j - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((6 - N + N*N*N))/6) ) && ((j == 0 && -1 + i >= 0 && -1 + N - i >= 0) ) )
    {
        k = 0;
        if (k == 0 && j == 0 && -1 + i >= 0 && -1 + N - i >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((j == 0 && i == 0 && -1 + N >= 0) ) )
    {
        k = 0;
        if (k == 0 && j == 0 && i == 0 && -1 + N >= 0)  
          return k;
    }
    fprintf(stderr,"Error trahrhe_k: no corresponding domain\n");
    exit(1);
}
