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
    if((-2 + N - M >= 0 && -101 + M >= 0) )
    {
        return ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ;
    }
    if((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) )
    {
        return (((-N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int k,long int N,long int M)
{
    if((-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * i + (3 - 3 * N) * i*i + i*i*i) + (-9 + 6 * N) * j - 3 * j*j) + 6 * k))/6) ;
    }
    if((-i + j == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((-7 + 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * i + -3 * N * i*i + i*i*i) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((2 - 6 * N + 3 * N*N) * i + (3 - 3 * N) * i*i + i*i*i) + (-9 + 6 * N) * j - 3 * j*j) + 6 * k))/6) ;
    }
    if((-i + j == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((-7 + 3 * N*N) * i + -3 * N * i*i + i*i*i) + 6 * k))/6) ;
    }
    if((i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((-3 + 2 * N) * j - j*j) + 2 * k))/2) ;
    }
    if((i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((-3 + 2 * N) * j - j*j) + 2 * k))/2) ;
    }
    if((j == 0 && i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    if((j == 0 && i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N,long int M)
{
    long int i;

    if(( ((((-2 + 2 * N) + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  (((-6 * N + (5 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ) && ((-101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        i = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)N,3.L)+(-(1944.L*(long double)M)-972.L)*cpowl((long double)N,2.L)+(972.L*cpowl((long double)M,2.L)+972.L*(long double)M+324.L)*(long double)N)*(long double)pc+(-(324.L*cpowl((long double)M,2.L))-324.L*(long double)M-729.L)*cpowl((long double)N,4.L)+(1188.L*cpowl((long double)M,3.L)+1782.L*cpowl((long double)M,2.L)+3510.L*(long double)M+1458.L)*cpowl((long double)N,3.L)+(-(1377.L*cpowl((long double)M,4.L))-2754.L*cpowl((long double)M,3.L)-6075.L*cpowl((long double)M,2.L)-4698.L*(long double)M-2493.L)*cpowl((long double)N,2.L)+(648.L*cpowl((long double)M,5.L)+1620.L*cpowl((long double)M,4.L)+4320.L*cpowl((long double)M,3.L)+4860.L*cpowl((long double)M,2.L)+5040.L*(long double)M+1764.L)*(long double)N-108.L*cpowl((long double)M,6.L)-324.L*cpowl((long double)M,5.L)-1080.L*cpowl((long double)M,4.L)-1620.L*cpowl((long double)M,3.L)-2520.L*cpowl((long double)M,2.L)-1764.L*(long double)M-1372.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*(6.L*(long double)N-6.L*(long double)pc))-3.L*(-(3.L*cpowl((long double)M,2.L))+(6.L*(long double)N-3.L)*(long double)M+3.L*(long double)N-7.L)*(long double)N)/6.L+cpowl((long double)N,3.L)),(1.L/3.L))-((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*((-(3.L*cpowl((long double)M,2.L))+(6.L*(long double)N-3.L)*(long double)M+3.L*(long double)N-7.L)/3.L-cpowl((long double)N,2.L)))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)N,3.L)+(-(1944.L*(long double)M)-972.L)*cpowl((long double)N,2.L)+(972.L*cpowl((long double)M,2.L)+972.L*(long double)M+324.L)*(long double)N)*(long double)pc+(-(324.L*cpowl((long double)M,2.L))-324.L*(long double)M-729.L)*cpowl((long double)N,4.L)+(1188.L*cpowl((long double)M,3.L)+1782.L*cpowl((long double)M,2.L)+3510.L*(long double)M+1458.L)*cpowl((long double)N,3.L)+(-(1377.L*cpowl((long double)M,4.L))-2754.L*cpowl((long double)M,3.L)-6075.L*cpowl((long double)M,2.L)-4698.L*(long double)M-2493.L)*cpowl((long double)N,2.L)+(648.L*cpowl((long double)M,5.L)+1620.L*cpowl((long double)M,4.L)+4320.L*cpowl((long double)M,3.L)+4860.L*cpowl((long double)M,2.L)+5040.L*(long double)M+1764.L)*(long double)N-108.L*cpowl((long double)M,6.L)-324.L*cpowl((long double)M,5.L)-1080.L*cpowl((long double)M,4.L)-1620.L*cpowl((long double)M,3.L)-2520.L*cpowl((long double)M,2.L)-1764.L*(long double)M-1372.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*(6.L*(long double)N-6.L*(long double)pc))-3.L*(-(3.L*cpowl((long double)M,2.L))+(6.L*(long double)N-3.L)*(long double)M+3.L*(long double)N-7.L)*(long double)N)/6.L+cpowl((long double)N,3.L)),(1.L/3.L))+(long double)N)+0.00000001);
        if (-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -2 + M - i >= 0)  
          return i;
    }
    if(( (((2 + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) )  && ((-101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        i = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)N,3.L)+(-(1944.L*(long double)M)-972.L)*cpowl((long double)N,2.L)+(972.L*cpowl((long double)M,2.L)+972.L*(long double)M+324.L)*(long double)N-1944.L)*(long double)pc+(-(324.L*cpowl((long double)M,2.L))-324.L*(long double)M-81.L)*cpowl((long double)N,4.L)+(1188.L*cpowl((long double)M,3.L)+1782.L*cpowl((long double)M,2.L)+918.L*(long double)M-486.L)*cpowl((long double)N,3.L)+(-(1377.L*cpowl((long double)M,4.L))-2754.L*cpowl((long double)M,3.L)-2187.L*cpowl((long double)M,2.L)+1134.L*(long double)M+855.L)*cpowl((long double)N,2.L)+(648.L*cpowl((long double)M,5.L)+1620.L*cpowl((long double)M,4.L)+1728.L*cpowl((long double)M,3.L)-684.L*(long double)M-288.L)*(long double)N-108.L*cpowl((long double)M,6.L)-324.L*cpowl((long double)M,5.L)-432.L*cpowl((long double)M,4.L)-324.L*cpowl((long double)M,3.L)-144.L*cpowl((long double)M,2.L)-36.L*(long double)M+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)N,3.L)+(-(3.L*(-(3.L*cpowl((long double)M,2.L))+(6.L*(long double)N-3.L)*(long double)M+3.L*(long double)N-1.L)*(long double)N)-3.L*(-(6.L*(long double)pc)+6.L))/6.L),(1.L/3.L))-((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*((-(3.L*cpowl((long double)M,2.L))+(6.L*(long double)N-3.L)*(long double)M+3.L*(long double)N-1.L)/3.L-cpowl((long double)N,2.L)))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)N,3.L)+(-(1944.L*(long double)M)-972.L)*cpowl((long double)N,2.L)+(972.L*cpowl((long double)M,2.L)+972.L*(long double)M+324.L)*(long double)N-1944.L)*(long double)pc+(-(324.L*cpowl((long double)M,2.L))-324.L*(long double)M-81.L)*cpowl((long double)N,4.L)+(1188.L*cpowl((long double)M,3.L)+1782.L*cpowl((long double)M,2.L)+918.L*(long double)M-486.L)*cpowl((long double)N,3.L)+(-(1377.L*cpowl((long double)M,4.L))-2754.L*cpowl((long double)M,3.L)-2187.L*cpowl((long double)M,2.L)+1134.L*(long double)M+855.L)*cpowl((long double)N,2.L)+(648.L*cpowl((long double)M,5.L)+1620.L*cpowl((long double)M,4.L)+1728.L*cpowl((long double)M,3.L)-684.L*(long double)M-288.L)*(long double)N-108.L*cpowl((long double)M,6.L)-324.L*cpowl((long double)M,5.L)-432.L*cpowl((long double)M,4.L)-324.L*cpowl((long double)M,3.L)-144.L*cpowl((long double)M,2.L)-36.L*(long double)M+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)N,3.L)+(-(3.L*(-(3.L*cpowl((long double)M,2.L))+(6.L*(long double)N-3.L)*(long double)M+3.L*(long double)N-1.L)*(long double)N)-3.L*(-(6.L*(long double)pc)+6.L))/6.L),(1.L/3.L))+(long double)N)+0.00000001);
        if (-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0)  
          return i;
    }
    if(( (((-2 + N + N*N))/2)  <= pc) && (pc <=  (((-6 - N + N*N*N))/6) )  && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        i = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(324.L*(long double)N-324.L*cpowl((long double)N,3.L))*(long double)pc+27.L*cpowl((long double)N,6.L)-54.L*cpowl((long double)N,4.L)+27.L*cpowl((long double)N,2.L)-1372.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*(6.L*(long double)N-6.L*(long double)pc))-3.L*(3.L*cpowl((long double)N,2.L)-7.L)*(long double)N)/6.L+cpowl((long double)N,3.L)),(1.L/3.L))-((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*((3.L*cpowl((long double)N,2.L)-7.L)/3.L-cpowl((long double)N,2.L)))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(324.L*(long double)N-324.L*cpowl((long double)N,3.L))*(long double)pc+27.L*cpowl((long double)N,6.L)-54.L*cpowl((long double)N,4.L)+27.L*cpowl((long double)N,2.L)-1372.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*(6.L*(long double)N-6.L*(long double)pc))-3.L*(3.L*cpowl((long double)N,2.L)-7.L)*(long double)N)/6.L+cpowl((long double)N,3.L)),(1.L/3.L))+(long double)N)+0.00000001);
        if (-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -3 + N - i >= 0)  
          return i;
    }
    if(( (((2 - N + N*N))/2)  <= pc) && (pc <=  (((-N + N*N*N))/6) )  && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        i = floorl(creall(((csqrtl(3.L)*I)/2.L+(-1.L)/2.L)*cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(324.L*cpowl((long double)N,3.L))+324.L*(long double)N-1944.L)*(long double)pc+27.L*cpowl((long double)N,6.L)-54.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)+27.L*cpowl((long double)N,2.L)-324.L*(long double)N+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)N,3.L)+(-(3.L*(3.L*cpowl((long double)N,2.L)-1.L)*(long double)N)-3.L*(-(6.L*(long double)pc)+6.L))/6.L),(1.L/3.L))-((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*((3.L*cpowl((long double)N,2.L)-1.L)/3.L-cpowl((long double)N,2.L)))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(324.L*cpowl((long double)N,3.L))+324.L*(long double)N-1944.L)*(long double)pc+27.L*cpowl((long double)N,6.L)-54.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)+27.L*cpowl((long double)N,2.L)-324.L*(long double)N+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)N,3.L)+(-(3.L*(3.L*cpowl((long double)N,2.L)-1.L)*(long double)N)-3.L*(-(6.L*(long double)pc)+6.L))/6.L),(1.L/3.L))+(long double)N)+0.00000001);
        if (-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -2 + N - i >= 0)  
          return i;
    }
    if(( (N)  <= pc) && (pc <=  ((((-1 + 2 * N) * M - M*M))/2) ) && ((-101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -101 + M >= 0 && -2 + N - M >= 0)  
          return i;
    }
    if(( (N)  <= pc) && (pc <=  (((-N + N*N))/2) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) ) && ((-2 + N - M >= 0 && -101 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -2 + N - M >= 0 && -101 + M >= 0)  
          return i;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        i = 0;
        if (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0)  
          return i;
    }
    fprintf(stderr,"Error trahrhe_i: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
    long int j;

    if(( ((((-2 + 2 * N) + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  (((-6 * N + (5 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ) && ((-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -2 + M - i >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(3.L)*csqrtl(-(24.L*(long double)pc)+4.L*cpowl((long double)i,3.L)+(12*-12.L*(long double)N)*cpowl((long double)i,2.L)+((24.L*(long double)M-12.L)*(long double)N-12.L*cpowl((long double)M,2.L)-12.L*(long double)M+8.L)*(long double)i+12.L*cpowl((long double)N,2.L)-12.L*(long double)N+27.L)-6.L*(long double)N+3.L)/6.L))+0.00000001);
        if (-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (((2 + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ) && ((-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0) ) )
    {
        j = floorl(creall(((long double)i))+0.00000001);
        if (-i + j == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0)  
          return j;
    }
    if(( (((-2 + N + N*N))/2)  <= pc) && (pc <=  (((-6 - N + N*N*N))/6) )  && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -3 + N - i >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(3.L)*csqrtl(-(24.L*(long double)pc)+4.L*cpowl((long double)i,3.L)+(12*-12.L*(long double)N)*cpowl((long double)i,2.L)+(12.L*cpowl((long double)N,2.L)-24.L*(long double)N+8.L)*(long double)i+12.L*cpowl((long double)N,2.L)-12.L*(long double)N+27.L)-6.L*(long double)N+3.L)/6.L))+0.00000001);
        if (-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -2 + N - j >= 0)  
          return j;
    }
    if(( (((2 - N + N*N))/2)  <= pc) && (pc <=  (((-N + N*N*N))/6) ) && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -2 + N - i >= 0) ) )
    {
        j = floorl(creall(((long double)i))+0.00000001);
        if (-i + j == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -2 + N - i >= 0)  
          return j;
    }
    if(( (N)  <= pc) && (pc <=  ((((-1 + 2 * N) * M - M*M))/2) )  && ((i == 0 && -101 + M >= 0 && -2 + N - M >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(-(8.L*(long double)pc)+4.L*cpowl((long double)N,2.L)-4.L*(long double)N+9.L)-2.L*(long double)N+1.L)/2.L))+0.00000001);
        if (i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (N)  <= pc) && (pc <=  (((-N + N*N))/2) )  && ((i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(-(8.L*(long double)pc)+4.L*cpowl((long double)N,2.L)-4.L*(long double)N+9.L)-2.L*(long double)N+1.L)/2.L))+0.00000001);
        if (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + j >= 0 && -2 + N - j >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) ) && ((i == 0 && -2 + N - M >= 0 && -101 + M >= 0) ) )
    {
        j = 0;
        if (j == 0 && i == 0 && -2 + N - M >= 0 && -101 + M >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) ) && ((i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        j = 0;
        if (j == 0 && i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0)  
          return j;
    }
    fprintf(stderr,"Error trahrhe_j: no corresponding domain\n");
    exit(1);
}
/************************************** trahrhe_k **************************************/
static inline long int trahrhe_k(long int pc,long int i,long int j,long int N,long int M)
{
    long int k;

    if(( ((((-2 + 2 * N) + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  (((-6 * N + (5 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ) && ((-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 + M - j >= 0) ) )
    {
        k = floorl(creall((6.L*(long double)pc+3.L*cpowl((long double)j,2.L)+(9*-6.L*(long double)N)*(long double)j-cpowl((long double)i,3.L)+(3.L*(long double)N-3.L)*cpowl((long double)i,2.L)+((3*-6.L*(long double)M)*(long double)N+3.L*cpowl((long double)M,2.L)+3.L*(long double)M-2.L)*(long double)i)/6.L)+0.00000001);
        if (-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((2 + (-1 + 2 * N) * M - M*M))/2)  <= pc) && (pc <=  ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) )  && ((-i + j == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0) ) )
    {
        k = floorl(creall((6.L*(long double)pc-cpowl((long double)i,3.L)+3.L*(long double)N*cpowl((long double)i,2.L)+((-(6.L*(long double)M)-3.L)*(long double)N+3.L*cpowl((long double)M,2.L)+3.L*(long double)M+7.L)*(long double)i)/6.L)+0.00000001);
        if (-i + j == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((-2 + N + N*N))/2)  <= pc) && (pc <=  (((-6 - N + N*N*N))/6) )  && ((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -2 + N - j >= 0) ) )
    {
        k = floorl(creall((6.L*(long double)pc+3.L*cpowl((long double)j,2.L)+(9*-6.L*(long double)N)*(long double)j-cpowl((long double)i,3.L)+(3.L*(long double)N-3.L)*cpowl((long double)i,2.L)+(-(3.L*cpowl((long double)N,2.L))+6.L*(long double)N-2.L)*(long double)i)/6.L)+0.00000001);
        if (-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((2 - N + N*N))/2)  <= pc) && (pc <=  (((-N + N*N*N))/6) )  && ((-i + j == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -2 + N - i >= 0) ) )
    {
        k = floorl(creall((6.L*(long double)pc-cpowl((long double)i,3.L)+3.L*(long double)N*cpowl((long double)i,2.L)+(7*-3.L*cpowl((long double)N,2.L))*(long double)i)/6.L)+0.00000001);
        if (-i + j == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (N)  <= pc) && (pc <=  ((((-1 + 2 * N) * M - M*M))/2) )  && ((i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + j >= 0 && -1 + M - j >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+cpowl((long double)j,2.L)+(3*-2.L*(long double)N)*(long double)j)/2.L)+0.00000001);
        if (i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (N)  <= pc) && (pc <=  (((-N + N*N))/2) )  && ((i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + j >= 0 && -2 + N - j >= 0) ) )
    {
        k = floorl(creall((2.L*(long double)pc+cpowl((long double)j,2.L)+(3*-2.L*(long double)N)*(long double)j)/2.L)+0.00000001);
        if (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) )  && ((j == 0 && i == 0 && -2 + N - M >= 0 && -101 + M >= 0) ) )
    {
        k = floorl(creall((long double)pc+(long double)j)+0.00000001);
        if (j == 0 && i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  ((-1 + N)) )  && ((j == 0 && i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) ) )
    {
        k = floorl(creall((long double)pc+(long double)j)+0.00000001);
        if (j == 0 && i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    fprintf(stderr,"Error trahrhe_k: no corresponding domain\n");
    exit(1);
}
