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

/******************************** i_Ehrhart Polynomials ********************************/
static inline long int i_Ehrhart(long int N,long int M)
{
    if((-1 + N >= 0 && M >= 0) )
    {
        return ((((N + N*N) + (N + N*N) * M))/2) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int k,long int N,long int M)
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
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
    exit(1);
}  /* end i_Ranking */

/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N,long int M)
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
    fprintf(stderr,"Error i_trahrhe_i: no corresponding domain\n");
    exit(1);
}
/******************************** j_Ehrhart Polynomials ********************************/
static inline long int j_Ehrhart(long int N,long int M,long int lbi,long int ubi)
{
    if((lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && M >= 0) )
    {
        return (((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi))/2) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,M,lbi,ubi) = (,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N,long int M)
{
    if((-1 + N >= 0 && M >= 0) )
    {
        return ((N + N * M)) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int k,long int N,long int M,long int lbi,long int ubi)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((((2 + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((1 + M) + (2 + 2 * M) * ubi) * j + (-1 - M) * j*j) + (2 + 2 * M) * i) + 2 * k))/2) ;
    }
    if((-j + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((((2 + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((3 + 3 * M) + (2 + 2 * M) * ubi) * j + (-1 - M) * j*j) + 2 * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((((1 + (-1 - M) * lbi) + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + j == 0 && lbi == 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0 && -2 + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-2 + i == 0 && -1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-lbi + i == 0 && -lbi + j == 0 && -lbi + ubi == 0 && -2 + lbi >= 0 && -1 + N - lbi >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-j + i == 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-1 + i == 0 && -1 + j == 0 && -1 + ubi == 0 && -1 + lbi == 0 && -2 + N >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((-j + i == 0 && 1 - lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && 1 + lbi - j >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((j == 0 && -1 + lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((((1 + (-1 - M) * lbi) + (1 + M) * i) + k)) ;
    }
    if((j == 0 && lbi == 0 && -1 + N - ubi >= 0 && -1 + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (1 + M) * i) + k)) ;
    }
    if((-lbi + i == 0 && j == 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((1 + k)) ;
    }
    if((i == 0 && j == 0 && lbi == 0 && ubi >= 0 && -1 + N - ubi >= 0 && k >= 0 && M - k >= 0) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error j_Ranking: no corresponding domain: (j,i,k,N,M,lbi,ubi) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",j,i,k,N,M,lbi,ubi);
    exit(1);
}  /* end j_Ranking */

/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int M,long int lbi,long int ubi)
{
    long int j;

    if(( ((((3 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((2 + 2 * M) + (1 + M) * lbi) * ubi))  <= pc) && (pc <=  (((((-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi))/2) ) && ((M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl((4.L*cpowl((long double)M,2.L)+8.L*(long double)M+4.L)*cpowl((long double)ubi,2.L)+(12.L*cpowl((long double)M,2.L)+24.L*(long double)M+12.L)*(long double)ubi+(-(8.L*(long double)M)-8.L)*(long double)pc+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*cpowl((long double)lbi,2.L)+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*(long double)lbi+17.L*cpowl((long double)M,2.L)+42.L*(long double)M+25.L)+(-(2.L*(long double)M)-2.L)*(long double)ubi-3.L*(long double)M-3.L)/(2.L*(long double)M+2.L)))+0.00000001);
        if (M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 + ubi - j >= 0)  
          return j;
    }
    if(( ((((2 + M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((2 + 2 * M) + (1 + M) * lbi) * ubi))  <= pc) && (pc <=  (((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi))/2) )  && ((M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl((4.L*cpowl((long double)M,2.L)+8.L*(long double)M+4.L)*cpowl((long double)ubi,2.L)+(12.L*cpowl((long double)M,2.L)+24.L*(long double)M+12.L)*(long double)ubi+(-(8.L*(long double)M)-8.L)*(long double)pc+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*cpowl((long double)lbi,2.L)+(-(4.L*cpowl((long double)M,2.L))-8.L*(long double)M-4.L)*(long double)lbi+9.L*cpowl((long double)M,2.L)+26.L*(long double)M+17.L)+(-(2.L*(long double)M)-2.L)*(long double)ubi-3.L*(long double)M-3.L)/(2.L*(long double)M+2.L)))+0.00000001);
        if (M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0)  
          return j;
    }
    if(( ((((3 + 2 * M) + (-1 - M) * lbi) + (1 + M) * ubi))  <= pc) && (pc <=  ((((1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi)) )  && ((M >= 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-(long double)M-2.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0)  
          return j;
    }
    if(( ((((2 + M) + (1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi))  <= pc) && (pc <=  ((((1 + M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((2 + 2 * M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && -1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-(long double)M-2.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -1 + lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( (((3 + 2 * M) + (1 + M) * ubi))  <= pc) && (pc <=  (((1 + M) + (2 + 2 * M) * ubi)) ) && ((lbi == 0 && M >= 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && lbi == 0 && M >= 0 && -3 + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( ((((2 + M) + (1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi))  <= pc) && (pc <=  ((((1 + M) + (1 + M) * lbi) + (-1 - M) * lbi * ubi + (1 + M) * ubi*ubi)) )  && ((M >= 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-(long double)M-2.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -1 + lbi >= 0 && 2 + lbi - ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + ubi - j >= 0)  
          return j;
    }
    if(( ((5 + 4 * M))  <= pc) && (pc <=  ((5 + 5 * M)) ) && ((-2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && M >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -2 + ubi == 0 && lbi == 0 && -3 + N >= 0 && M >= 0)  
          return j;
    }
    if(( ((((2 + M) + (-1 - M) * lbi) + (1 + M) * ubi))  <= pc) && (pc <=  ((((2 + 2 * M) * lbi + (-1 - M) * lbi*lbi) + ((-1 - M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && -2 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0)  
          return j;
    }
    if(( ((1 + (1 + M) * lbi))  <= pc) && (pc <=  (((1 + M) + (1 + M) * lbi)) )  && ((-lbi + ubi == 0 && M >= 0 && -2 + lbi >= 0 && -1 + N - lbi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (-lbi + j == 0 && -lbi + ubi == 0 && M >= 0 && -2 + lbi >= 0 && -1 + N - lbi >= 0)  
          return j;
    }
    if(( (((1 + (1 + M) * lbi + (-1 - M) * lbi*lbi) + (1 + M) * lbi * ubi))  <= pc) && (pc <=  ((((2 + 2 * M) + (-1 - M) * lbi*lbi) + ((1 + M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && -2 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((2 + 2 * M)) ) && ((-1 + ubi == 0 && -1 + lbi == 0 && -2 + N >= 0 && M >= 0) ) )
    {
        j = 1;
        if (-1 + j == 0 && -1 + ubi == 0 && -1 + lbi == 0 && -2 + N >= 0 && M >= 0)  
          return j;
    }
    if(( ((((2 + M) + (-1 - M) * lbi) + (1 + M) * ubi))  <= pc) && (pc <=  ((((2 + 2 * M) + (-1 - M) * lbi*lbi) + ((1 + M) + (1 + M) * lbi) * ubi)) )  && ((M >= 0 && lbi >= 0 && 1 - lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = floorl(creall(((long double)pc-1.L)/(((long double)M+1.L)*(long double)ubi+(-(long double)M-1.L)*(long double)lbi+(long double)M+1.L))+0.00000001);
        if (M >= 0 && 1 - lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && 1 + lbi - j >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  ((((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi)) ) && ((M >= 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && M >= 0 && -1 + lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( ((2 + M))  <= pc) && (pc <=  (((1 + M) + (1 + M) * ubi)) ) && ((lbi == 0 && M >= 0 && -1 + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && lbi == 0 && M >= 0 && -1 + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((M >= 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && M >= 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((1 + M)) ) && ((lbi == 0 && M >= 0 && ubi >= 0 && -1 + N - ubi >= 0) ) )
    {
        j = 0;
        if (j == 0 && lbi == 0 && M >= 0 && ubi >= 0 && -1 + N - ubi >= 0)  
          return j;
    }
    fprintf(stderr,"Error j_trahrhe_j: no corresponding domain\n");
    exit(1);
}
