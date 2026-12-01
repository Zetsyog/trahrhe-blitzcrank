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
    if((-2 + N - M >= 0 && -101 + M >= 0) )
    {
        return ((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M))/6) ;
    }
    if((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0) )
    {
        return (((-N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int k,long int N,long int M)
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
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
    exit(1);
}  /* end i_Ranking */

#ifndef TRAHRHE_NO_SOLUTION
#include <limits.h>
/* returned by the closed forms when no case applies */
#define TRAHRHE_NO_SOLUTION LONG_MIN
#endif
#ifndef TRAHRHE_FALLBACK
/* called when a closed form is wrong or missing and the dichotomic search
 * is used instead; define it before including this header to trace it */
#define TRAHRHE_FALLBACK(function_name) ((void)0)
#endif

/************************************** i_trahrhe_i_closed_form **************************************/
static inline long int i_trahrhe_i_closed_form(long int pc,long int N,long int M)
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
    return TRAHRHE_NO_SOLUTION;
}
/************************************** i_trahrhe_i_dichotomy **************************************/
static inline long int i_trahrhe_i_dichotomy(long int pc,long int N,long int M)
{
	long int i, j, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    i = 0;

    if(M >= N ){
        upper_bound =  N - 2 ;
    }else{
        upper_bound =  M - 1;
}
    if(M >= N ){
        fixed_upper_bound =  N - 2 ;
    }else{
        fixed_upper_bound =  M - 1;
}

	while (i+1 < upper_bound)
	{
		m = (i + upper_bound)/2;

    j = m;
    k = m + 1;

		rank = i_Ranking(m, j, k, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = m;
    k = m + 1;
		rank = i_Ranking(m, j, k, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int i_trahrhe_i_first_rank(long int m,long int N,long int M)
{
	long int j, k;
    j = m;
    k = m + 1;
	return i_Ranking(m, j, k, N, M);
}
/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    if(M >= N ){
        trahrhe_ub =  N - 2 ;
    }else{
        trahrhe_ub =  M - 1;
}
	long int trahrhe_c = i_trahrhe_i_closed_form(pc, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && i_trahrhe_i_first_rank(trahrhe_c, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || i_trahrhe_i_first_rank(trahrhe_c + 1, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("i_trahrhe_i");
	return i_trahrhe_i_dichotomy(pc, N, M);
}
/******************************** j_Ehrhart Polynomials ********************************/
static inline long int j_Ehrhart(long int N,long int M,long int lbi,long int ubi)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((-3 * N + 3 * N*N) + (1 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return ((((((-3 + 6 * N) * M - 3 * M*M) + ((1 - 3 * N) + (3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,M,lbi,ubi) = (,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N,long int M)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0) )
    {
        return (((-N + N*N))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0) )
    {
        return ((((-1 + 2 * N) * M - M*M))/2) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int k,long int N,long int M,long int lbi,long int ubi)
{
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (3 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + 6 * k))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - ubi >= 0 && 1 + ubi - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && 1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (3 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && 1 + ubi - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && 2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -lbi + j == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    if((-lbi + i == 0 && -lbi + j == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + k >= 0 && -1 + N - k >= 0) )
    {
        return ((-j + k)) ;
    }
    fprintf(stderr,"Error j_Ranking: no corresponding domain: (j,i,k,N,M,lbi,ubi) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",j,i,k,N,M,lbi,ubi);
    exit(1);
}  /* end j_Ranking */

#ifndef TRAHRHE_NO_SOLUTION
#include <limits.h>
/* returned by the closed forms when no case applies */
#define TRAHRHE_NO_SOLUTION LONG_MIN
#endif
#ifndef TRAHRHE_FALLBACK
/* called when a closed form is wrong or missing and the dichotomic search
 * is used instead; define it before including this header to trace it */
#define TRAHRHE_FALLBACK(function_name) ((void)0)
#endif

/************************************** j_trahrhe_j_closed_form **************************************/
static inline long int j_trahrhe_j_closed_form(long int pc,long int N,long int M,long int lbi,long int ubi)
{
    long int j;

    if(( (((((-30 + 18 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-37 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((((-3 + 6 * N) * M - 3 * M*M) + ((1 - 3 * N) + (3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + M - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(3.L)*csqrtl(4.L*cpowl((long double)ubi,4.L)+(-(4.L*(long double)lbi)-12.L*(long double)N+16.L)*cpowl((long double)ubi,3.L)+((12.L*(long double)N-12.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-36.L*(long double)N+23.L)*cpowl((long double)ubi,2.L)+(-(24.L*(long double)pc)-4.L*cpowl((long double)lbi,3.L)+12.L*(long double)N*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+24.L*(long double)N-10.L)*(long double)lbi+24.L*cpowl((long double)N,2.L)-36.L*(long double)N+26.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)pc+4.L*cpowl((long double)lbi,4.L)+(-(12.L*(long double)N)-4.L)*cpowl((long double)lbi,3.L)+(12.L*cpowl((long double)N,2.L)+12.L*(long double)N-1.L)*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+12.L*(long double)N-14.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-12.L*(long double)N+27.L)+(3*-6.L*(long double)N)*(long double)ubi+(6.L*(long double)N-3.L)*(long double)lbi-6.L*(long double)N+9.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L)))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (((((-12 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((((-3 + 6 * N) * M - 3 * M*M) + ((1 + 3 * N) + (-3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((2 - 9 * N) + (3 + 6 * N) * M - 3 * M*M) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + M - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(3.L)*csqrtl(4.L*cpowl((long double)ubi,4.L)+(-(4.L*(long double)lbi)-12.L*(long double)N+16.L)*cpowl((long double)ubi,3.L)+((12.L*(long double)N-12.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-36.L*(long double)N+23.L)*cpowl((long double)ubi,2.L)+(-(24.L*(long double)pc)-4.L*cpowl((long double)lbi,3.L)+12.L*(long double)N*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+24.L*(long double)N-10.L)*(long double)lbi+24.L*cpowl((long double)N,2.L)-36.L*(long double)N+38.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)pc+4.L*cpowl((long double)lbi,4.L)+(-(12.L*(long double)N)-4.L)*cpowl((long double)lbi,3.L)+(12.L*cpowl((long double)N,2.L)+12.L*(long double)N-1.L)*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+12.L*(long double)N-26.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-12.L*(long double)N+27.L)+(3*-6.L*(long double)N)*(long double)ubi+(6.L*(long double)N-3.L)*(long double)lbi-6.L*(long double)N+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L)))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + M - ubi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0)  
          return j;
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  (((((-1 + 3 * N) * M + (-3 + 3 * N) * M*M - 2 * M*M*M) + ((1 - 3 * N) + (3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) )  && ((1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( ((N - lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-19 + 9 * N) + (9 - 6 * N) * lbi) * ubi + ((-9 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + M - ubi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0)  
          return j;
    }
    if(( ((N - lbi))  <= pc) && (pc <=  ((((6 * N + (-7 - 3 * N) * M + (3 + 3 * N) * M*M - 2 * M*M*M) + ((1 + 3 * N) + (-3 - 6 * N) * M + 3 * M*M) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) )  && ((1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (1 - M + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -1 + M - j >= 0)  
          return j;
    }
    if(( (((((-30 + 18 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-37 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-3 * N + 3 * N*N) + (1 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(3.L)*csqrtl(4.L*cpowl((long double)ubi,4.L)+(-(4.L*(long double)lbi)-12.L*(long double)N+16.L)*cpowl((long double)ubi,3.L)+((12.L*(long double)N-12.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-36.L*(long double)N+23.L)*cpowl((long double)ubi,2.L)+(-(24.L*(long double)pc)-4.L*cpowl((long double)lbi,3.L)+12.L*(long double)N*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+24.L*(long double)N-10.L)*(long double)lbi+24.L*cpowl((long double)N,2.L)-36.L*(long double)N+26.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)pc+4.L*cpowl((long double)lbi,4.L)+(-(12.L*(long double)N)-4.L)*cpowl((long double)lbi,3.L)+(12.L*cpowl((long double)N,2.L)+12.L*(long double)N-1.L)*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+12.L*(long double)N-14.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-12.L*(long double)N+27.L)+(3*-6.L*(long double)N)*(long double)ubi+(6.L*(long double)N-3.L)*(long double)lbi-6.L*(long double)N+9.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L)))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + j >= 0 && -2 + N - j >= 0)  
          return j;
    }
    if(( (((((-12 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-3 * N + 3 * N*N) + (7 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 - 6 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        j = floorl(creall(-((csqrtl(3.L)*csqrtl(4.L*cpowl((long double)ubi,4.L)+(-(4.L*(long double)lbi)-12.L*(long double)N+16.L)*cpowl((long double)ubi,3.L)+((12.L*(long double)N-12.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-36.L*(long double)N+23.L)*cpowl((long double)ubi,2.L)+(-(24.L*(long double)pc)-4.L*cpowl((long double)lbi,3.L)+12.L*(long double)N*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+24.L*(long double)N-10.L)*(long double)lbi+24.L*cpowl((long double)N,2.L)-36.L*(long double)N+38.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)pc+4.L*cpowl((long double)lbi,4.L)+(-(12.L*(long double)N)-4.L)*cpowl((long double)lbi,3.L)+(12.L*cpowl((long double)N,2.L)+12.L*(long double)N-1.L)*cpowl((long double)lbi,2.L)+(-(24.L*cpowl((long double)N,2.L))+12.L*(long double)N-26.L)*(long double)lbi+12.L*cpowl((long double)N,2.L)-12.L*(long double)N+27.L)+(3*-6.L*(long double)N)*(long double)ubi+(6.L*(long double)N-3.L)*(long double)lbi-6.L*(long double)N+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L)))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -2 + N - j >= 0)  
          return j;
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (19 - 15 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-31 + 15 * N) + (15 - 6 * N) * lbi) * ubi + ((-15 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0)  
          return j;
    }
    if(( (((-2 + 2 * N) - 2 * lbi))  <= pc) && (pc <=  ((((-N + N*N*N) + (1 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) )  && ((2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)+3240.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)-3240.L*(long double)N-3888.L)*(long double)pc+567.L*cpowl((long double)lbi,4.L)+(-(2268.L*(long double)N)-324.L)*cpowl((long double)lbi,3.L)+(3402.L*cpowl((long double)N,2.L)+972.L*(long double)N-414.L)*cpowl((long double)lbi,2.L)+(-(2268.L*cpowl((long double)N,3.L))-972.L*cpowl((long double)N,2.L)+828.L*(long double)N-1620.L)*(long double)lbi+567.L*cpowl((long double)N,4.L)+324.L*cpowl((long double)N,3.L)-414.L*cpowl((long double)N,2.L)+1620.L*(long double)N+2303.L)/(8.L*cpowl(3.L,(3.L/2.L)))+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi+6.L)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+7.L))/4.L)/6.L+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -2 + N - j >= 0)  
          return j;
    }
    if(( ((N - lbi))  <= pc) && (pc <=  (((((-18 + 12 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-19 + 9 * N) + (9 - 6 * N) * lbi) * ubi + ((-9 + 3 * N) + 3 * lbi) * ubi*ubi - 2 * ubi*ubi*ubi))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + N - ubi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0)  
          return j;
    }
    if(( ((N - lbi))  <= pc) && (pc <=  ((((12 - 7 * N + N*N*N) + (7 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) )  && ((2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        j = floorl(creall((-1.L/2.L-(csqrtl(3.L)*I)/2.L)*cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))-((((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L)/6.L-cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),2.L)/36.L)*((csqrtl(3.L)*I)/2.L+(-1.L)/2.L))/cpowl((csqrtl(3888.L*cpowl((long double)pc,2.L)+(648.L*cpowl((long double)lbi,3.L)-1944.L*(long double)N*cpowl((long double)lbi,2.L)+(1944.L*cpowl((long double)N,2.L)-648.L)*(long double)lbi-648.L*cpowl((long double)N,3.L)+648.L*(long double)N-7776.L)*(long double)pc-81.L*cpowl((long double)lbi,4.L)+(324.L*(long double)N-648.L)*cpowl((long double)lbi,3.L)+(-(486.L*cpowl((long double)N,2.L))+1944.L*(long double)N+18.L)*cpowl((long double)lbi,2.L)+(324.L*cpowl((long double)N,3.L)-1944.L*cpowl((long double)N,2.L)-36.L*(long double)N+648.L)*(long double)lbi-81.L*cpowl((long double)N,4.L)+648.L*cpowl((long double)N,3.L)+18.L*cpowl((long double)N,2.L)-648.L*(long double)N+3887.L)/(8.L*cpowl(3.L,(3.L/2.L)))+cpowl((3.L*(long double)N+3.L*(long double)lbi-3.L),3.L)/216.L+((3.L*((3.L*cpowl((long double)lbi,2.L)-3.L*(long double)lbi)*(long double)N-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/2.L-((3.L*(long double)N+3.L*(long double)lbi-3.L)*((6.L*(long double)lbi-3.L)*(long double)N-3.L*(long double)lbi+1.L))/4.L)/6.L),(1.L/3.L))+(3.L*(long double)N+3.L*(long double)lbi-3.L)/6.L)+0.00000001);
        if (2 - N + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + j >= 0 && -2 + N - j >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (((-1 + N) - lbi)) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubi >= 0) ) )
    {
        j = floorl(creall(-(long double)pc+(long double)lbi+1.L)+0.00000001);
        if (-lbi + j == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubi >= 0)  
          return j;
    }
    if(( (1)  <= pc) && (pc <=  (((-1 + N) - lbi)) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0) ) )
    {
        j = floorl(creall(-(long double)pc+(long double)lbi+1.L)+0.00000001);
        if (-lbi + j == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0)  
          return j;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** j_trahrhe_j_dichotomy **************************************/
static inline long int j_trahrhe_j_dichotomy(long int pc,long int N,long int M,long int lbi,long int ubi)
{
	long int j, i, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = lbi;

    if(M >= N ){
        upper_bound =  N - 2 ;
    }else{
        upper_bound =  M - 1;
}
    if(M >= N ){
        fixed_upper_bound =  N - 2 ;
    }else{
        fixed_upper_bound =  M - 1;
}

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;

    i = lbi;
    k = m + 1;

		rank = j_Ranking(m, i, k, N, M, lbi, ubi);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    i = lbi;
    k = m + 1;
		rank = j_Ranking(m, i, k, N, M, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int j_trahrhe_j_first_rank(long int m,long int N,long int M,long int lbi,long int ubi)
{
	long int i, k;
    i = lbi;
    k = m + 1;
	return j_Ranking(m, i, k, N, M, lbi, ubi);
}
/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int M,long int lbi,long int ubi)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = lbi;
    if(M >= N ){
        trahrhe_ub =  N - 2 ;
    }else{
        trahrhe_ub =  M - 1;
}
	long int trahrhe_c = j_trahrhe_j_closed_form(pc, N, M, lbi, ubi);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && j_trahrhe_j_first_rank(trahrhe_c, N, M, lbi, ubi) <= pc
	    && (trahrhe_c == trahrhe_ub || j_trahrhe_j_first_rank(trahrhe_c + 1, N, M, lbi, ubi) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("j_trahrhe_j");
	return j_trahrhe_j_dichotomy(pc, N, M, lbi, ubi);
}
