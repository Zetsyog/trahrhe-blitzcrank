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
/******************************** k_Ehrhart Polynomials ********************************/
static inline long int k_Ehrhart(long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    fprintf(stderr,"Error k_Ehrhart: no corresponding domain: (,N,M,lbi,ubi,lbj,ubj) = (,%ld,%ld,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ehrhart */

/**************** k_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int k_Ehrhart_max(long int N,long int M)
{
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0) )
    {
        return ((-1 + N)) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0) )
    {
        return ((-1 + N)) ;
    }
    fprintf(stderr,"Error k_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end k_Ehrhart_max */

/******************************** k_Ranking Polynomials ********************************/
static inline long int k_Ranking(long int k,long int i,long int j,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -ubi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 * lbi - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * ubi + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 * lbi - 2 * ubi) + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + 3 * lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((2 + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 - lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + (-2 * lbj + 2 * k) * i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((3 - N + j == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((3 - N + j == 0 && -lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 * lbi + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && 1 + ubi - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && 1 + ubi - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 + ubi - lbj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - ubi + j == 0 && -1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + i >= 0 && -2 + ubi - i >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -2 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + M - lbi >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - ubi + j == 0 && 1 - ubi + i == 0 && -1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -3 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0 && -lbj + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 2 - ubi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -lbj + i >= 0 && -i + j >= 0 && 1 + lbj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((1 - ubi + j == 0 && -lbi + i == 0 && -1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -ubi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + j == 0 && -1 - lbi + i == 0 && -3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0 && -5 + N - lbi >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && -lbj + i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -5 + N - lbi >= 0 && -1 - lbi + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -5 + N - lbj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((3 - N + j == 0 && 3 - N + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 4 - N + lbj == 0 && 3 - N + ubi == 0 && 4 - N + lbi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 4 - N + lbj >= 0 && -1 - lbi + lbj >= 0 && -lbj + i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 3 - N + ubj >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -lbj + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 - 6 * lbi + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubi - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + j >= 0 && ubi - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && 1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + j >= 0 && -3 + N - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + -6 * lbi * ubj) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + -6 * lbi * ubj) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -2 - lbi + k == 0 && -lbi + ubj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -ubi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -1 - lbi + lbj == 0 && -1 - lbi + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 * lbi - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * ubi + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((2 * lbi - 2 * ubi) + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + 3 * lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + 2 * j))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((2 + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 - lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + (-2 * lbj + 2 * k) * i) + 2 * j))/2) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((4 - 4 * lbi) + 2 * ubi) + ((-5 + 5 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 5 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 * lbi + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -lbi + lbj >= 0 && 2 + ubi - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && 1 + ubj - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && 2 + ubi - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && 1 + ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && 2 + ubi - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -2 - ubi + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -ubi + j >= 0 && 1 + ubi - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -2 - lbj + k == 0 && -lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -3 + N - lbj >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -ubi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-1 - lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-ubi + i == 0 && -2 - ubj + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -ubi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 - 6 * lbi + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 18 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -3 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (11 - 18 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - lbj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-ubi + j == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + i >= 0 && -1 + ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-ubi + j == 0 && -ubi + i == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-ubi + j == 0 && -lbi + i == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - lbj) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    if((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) )
    {
        return (((1 - i) + j)) ;
    }
    fprintf(stderr,"Error k_Ranking: no corresponding domain: (k,i,j,N,M,lbi,ubi,lbj,ubj) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",k,i,j,N,M,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ranking */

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

/************************************** k_trahrhe_k_closed_form **************************************/
static inline long int k_trahrhe_k_closed_form(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    long int k;

    if(( (((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((21 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc+cpowl((long double)lbi,3.L)-(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((24 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-15 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((21 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (4 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-3 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((18 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-3 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-6.L*(long double)lbj-3.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-7.L)*(long double)lbj)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((6 - 6 * lbi) + (1 + 7 * lbi) * ubi + (-6 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((5 - 7 * lbi) + (5 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-1 + (-1 + 2 * N) * lbi) * ubi + ((2 - 2 * N) - lbi) * ubi*ubi + ubi*ubi*ubi) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) )  && ((-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(3.L*(long double)ubi-3.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+(6.L*(long double)lbj-2.L)*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-1.L)*(long double)lbj)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((24 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((27 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-6.L*(long double)lbj-3.L*(long double)lbi-3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(5*-3.L*(long double)lbi)*(long double)lbj-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((18 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi-1.L)*(long double)lbj-6.L*(long double)lbi)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + N - k >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((8 - 4 * lbi) + 4 * ubi) + ((-7 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((7 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((((long double)ubi-(long double)lbi+1.L)*cpowl((long double)ubj,2.L)+(3.L*(long double)ubi-3.L*(long double)lbi+1.L)*(long double)ubj+(-cpowl((long double)lbj,2.L)-(long double)lbj+2.L)*(long double)ubi+2.L*(long double)pc+((long double)lbi-1.L)*cpowl((long double)lbj,2.L)+((long double)lbi+1.L)*(long double)lbj-2.L*(long double)lbi-2.L)/((2.L*(long double)ubi-2.L*(long double)lbi+2.L)*(long double)ubj+(2*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((6 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (4 - 2 * N) * lbi) + (-4 + 2 * N) * ubi) + (((1 - 2 * N) + (-3 + 2 * N) * lbi) + (3 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (5 - 2 * N) * lbi) + (-5 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((((long double)ubi-(long double)lbi+1.L)*cpowl((long double)ubj,2.L)+(3.L*(long double)ubi-3.L*(long double)lbi+3.L)*(long double)ubj+(-cpowl((long double)lbj,2.L)-(long double)lbj+2.L)*(long double)ubi+2.L*(long double)pc+((long double)lbi-1.L)*cpowl((long double)lbj,2.L)+((long double)lbi-1.L)*(long double)lbj-2.L*(long double)lbi)/((2.L*(long double)ubi-2.L*(long double)lbi+2.L)*(long double)ubj+(2*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + ubi))  <= pc) && (pc <=  ((((((-1 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-10.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+10.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((3 - lbi) + ubi))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * ubi)) )  && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl((-(8.L*(long double)ubi)+8.L*(long double)lbi-8.L)*(long double)ubj+cpowl((long double)ubi,2.L)+(8.L*(long double)pc+8.L*(long double)lbj-2.L*(long double)lbi-14.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+(8*-8.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+14.L*(long double)lbi-15.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0)  
          return k;
    }
    if(( (((3 - lbi) + ubi))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * ubi)) )  && ((3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        k = floorl(creall((csqrtl((-(8.L*(long double)ubi)+8.L*(long double)lbi-8.L)*(long double)ubj+cpowl((long double)ubi,2.L)+(8.L*(long double)pc+16.L*(long double)lbj-2.L*(long double)lbi-8.L*(long double)N+10.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+(16*-16.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(8.L*(long double)N-10.L)*(long double)lbi-8.L*(long double)N+9.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -4 + N - ubi >= 0)  
          return k;
    }
    if(( ((((4 + ((-3 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl((-(8.L*(long double)ubi)+8.L*(long double)lbi-8.L)*(long double)ubj+cpowl((long double)ubi,2.L)+(8.L*(long double)pc+8.L*(long double)lbj-2.L*(long double)lbi-14.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+(8*-8.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+14.L*(long double)lbi-15.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((4 + ((-3 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((4 - 3 * N + N*N) + (-4 + 3 * N - N*N) * lbi) + (4 - 3 * N + N*N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl((-(8.L*(long double)ubi)+8.L*(long double)lbi-8.L)*(long double)ubj+cpowl((long double)ubi,2.L)+(8.L*(long double)pc+8.L*(long double)lbj-2.L*(long double)lbi-14.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+(8*-8.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+14.L*(long double)lbi-15.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  ((((((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  (((2 - lbi) + ubi)) )  && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -4 + N - lbj >= 0)  
          return k;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  (((2 - lbi) + ubi)) )  && ((3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc+8.L*(long double)lbj-2.L*(long double)lbi-8.L*(long double)N+18.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+(8*-8.L*(long double)lbi)*(long double)lbj+cpowl((long double)lbi,2.L)+(8.L*(long double)N-18.L)*(long double)lbi-8.L*(long double)N+17.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + lbj == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -4 + N - ubi >= 0)  
          return k;
    }
    if(( ((((2 + ((-1 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi) + 2 * ubi) + ((-5 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((2 + ((-1 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((1 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((4 - 3 * N + N*N) + (-2 + 3 * N - N*N) * lbi) + (2 - 3 * N + N*N) * ubi) + (((1 - 2 * N) + (-3 + 2 * N) * lbi) + (3 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + 2 * ubj))/2) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && 3 - N + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(7*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc+cpowl((long double)lbi,3.L)-(long double)lbi-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(13*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((24 - 12 * lbi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((26 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-22 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(7*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (4 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-10 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(7*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 18 * lbi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-10 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(-(6.L*(long double)lbj)-3.L*(long double)lbi+13.L)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-7.L)*(long double)lbj)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((3 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  ((((-1 + N) + (1 - N) * lbi) + ((-2 + N) + lbi) * lbj - lbj*lbj)) )  && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(-(6.L*(long double)lbj)-3.L*(long double)lbi+13.L)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-7.L)*(long double)lbj)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((24 - 18 * lbi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((32 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(-(6.L*(long double)lbj)-3.L*(long double)lbi+1.L)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(5*-3.L*(long double)lbi)*(long double)lbj-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(13*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi-1.L)*(long double)lbj-6.L*(long double)lbi)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(13*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -3 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -3 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (11 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - lbj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((((1 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  ((((-6 * lbi + (2 - 9 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((4 + 9 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((-6 - 11 * lbi - lbi*lbi*lbi) + (11 + 3 * lbi*lbi) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  ((((-6 + (-11 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 3 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 14 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (14 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (14 - 9 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 9 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((3 - lbi) + lbj))  <= pc) && (pc <=  (((1 - 2 * lbi) + 2 * lbj)) )  && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  (((-1 - 2 * lbi) + 2 * ubi)) )  && ((1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(1944.L*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-3564.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+1944.L)*(long double)ubj+972.L*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-3564.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+1944.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-1377.L*cpowl((long double)lbj,4.L)+(4212.L*(long double)lbi-1458.L)*cpowl((long double)lbj,3.L)+(-(4374.L*cpowl((long double)lbi,2.L))+2430.L*(long double)lbi+4095.L)*cpowl((long double)lbj,2.L)+(1620.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-1062.L*(long double)lbi-3600.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubi+6.L*(long double)ubj+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(1944.L*(long double)ubi-1944.L*(long double)pc+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-3564.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+1944.L)*(long double)ubj+972.L*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-3564.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+1944.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-1377.L*cpowl((long double)lbj,4.L)+(4212.L*(long double)lbi-1458.L)*cpowl((long double)lbj,3.L)+(-(4374.L*cpowl((long double)lbi,2.L))+2430.L*(long double)lbi+4095.L)*cpowl((long double)lbj,2.L)+(1620.L*cpowl((long double)lbi,3.L)-486.L*cpowl((long double)lbi,2.L)-1062.L*(long double)lbi-3600.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubi+6.L*(long double)ubj+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 12 * lbi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 * lbi + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((4 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-6 * lbi + 6 * lbj) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  (4) )  && ((-1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( (((2 - 2 * lbi) + 2 * lbj))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * lbj)) )  && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  (4) )  && ((-1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -2 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + M - lbi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -1 - lbi + lbj == 0 && -2 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + M - lbi >= 0)  
          return k;
    }
    if(( ((-2 * lbi + 2 * ubi))  <= pc) && (pc <=  ((-2 * lbi + 2 * ubi)) )  && ((1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)lbi)-1944.L)*(long double)ubi+972.L*cpowl((long double)lbi,2.L)+1944.L*(long double)lbi+972.L)*cpowl((long double)ubj,2.L)+((1944*-1944.L*(long double)lbj)*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)+1944.L*(long double)lbi+4212.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-4212.L*(long double)lbi-1944.L)*(long double)ubi+(1944.L*(long double)lbi+1944.L)*(long double)pc+(-(648.L*(long double)lbi)-648.L)*cpowl((long double)lbj,3.L)+(1944.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,3.L))-1944.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)+1296.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi)*(long double)ubj+(972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbj+972.L)*cpowl((long double)ubi,2.L)+((1944.L*(long double)lbj-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,4.L)+(1944.L*(long double)lbi-324.L)*cpowl((long double)lbj,3.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-1296.L)*cpowl((long double)lbj,2.L)+(648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi+2268.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi)*(long double)pc+(648.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(1944.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-162.L*(long double)lbi+1179.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+162.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi-36.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1179.L*cpowl((long double)lbi,2.L)+36.L*(long double)lbi-4.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)ubi)+7.L)*(long double)lbj-6.L*(long double)pc+(6.L*(long double)ubj+6.L)*(long double)ubi-6.L*(long double)ubj))-3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)lbi)-1944.L)*(long double)ubi+972.L*cpowl((long double)lbi,2.L)+1944.L*(long double)lbi+972.L)*cpowl((long double)ubj,2.L)+((1944*-1944.L*(long double)lbj)*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)+1944.L*(long double)lbi+4212.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-4212.L*(long double)lbi-1944.L)*(long double)ubi+(1944.L*(long double)lbi+1944.L)*(long double)pc+(-(648.L*(long double)lbi)-648.L)*cpowl((long double)lbj,3.L)+(1944.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,3.L))-1944.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-324.L*cpowl((long double)lbi,3.L)+1296.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi)*(long double)ubj+(972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbj+972.L)*cpowl((long double)ubi,2.L)+((1944.L*(long double)lbj-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,4.L)+(1944.L*(long double)lbi-324.L)*cpowl((long double)lbj,3.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-1296.L)*cpowl((long double)lbj,2.L)+(648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi+2268.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-2268.L*(long double)lbi)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi)*(long double)pc+(648.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(1944.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-162.L*(long double)lbi+1179.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+162.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi-36.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1179.L*cpowl((long double)lbi,2.L)+36.L*(long double)lbi-4.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)ubi)+7.L)*(long double)lbj-6.L*(long double)pc+(6.L*(long double)ubj+6.L)*(long double)ubi-6.L*(long double)ubj))-3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((((6 - 6 * lbi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((7 - 5 * lbi) + 5 * lbj)) )  && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((7 - 5 * lbi) + 5 * lbj)) )  && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -3 + ubi - lbj >= 0 && -2 - lbj + k >= 0 && 3 + lbj - k >= 0)  
          return k;
    }
    if(( ((((12 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((12 - 6 * lbi) + 6 * lbj) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 + lbi - lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((((6 - 6 * lbi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((12 - 6 * lbi) + 6 * lbj) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((((18 - 12 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((10 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubj,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi+3888.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-3888.L)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi+162.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+2475.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-3330.L*(long double)lbi-3276.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-1134.L*cpowl((long double)lbi,3.L)+1827.L*cpowl((long double)lbi,2.L)-612.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && 1 + lbi - lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((18 - 12 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((10 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)-1944.L*(long double)lbi*(long double)lbj+972.L*cpowl((long double)lbi,2.L))*cpowl((long double)ubj,2.L)+((1944.L*(long double)lbi-1944.L*(long double)lbj)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(-(2592.L*(long double)lbi)-972.L)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)+972.L*(long double)lbi+2268.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+972.L*cpowl((long double)lbi,2.L)-4536.L*(long double)lbi+1944.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-972.L*cpowl((long double)lbi,3.L)+2268.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-2268.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-1944.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi+567.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))-1296.L*(long double)lbi-810.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)+162.L*(long double)lbi+207.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))-1296.L*cpowl((long double)lbi,3.L)+2106.L*cpowl((long double)lbi,2.L)-2358.L*(long double)lbi+2232.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-1458.L*cpowl((long double)lbi,3.L)+2151.L*cpowl((long double)lbi,2.L)-2232.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj+7.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && 2 - ubi + lbj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((((12 - 6 * lbi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((14 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)+(3888*-1944.L*(long double)lbi)*(long double)lbj+972.L*cpowl((long double)lbi,2.L)-3888.L*(long double)lbi+3888.L)*cpowl((long double)ubj,2.L)+((-(1944.L*(long double)lbj)+1944.L*(long double)lbi-3888.L)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(324*-2592.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)-2916.L*(long double)lbi-3564.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+4860.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+648.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-2268.L*cpowl((long double)lbi,3.L)+4212.L*cpowl((long double)lbi,2.L)-8424.L*(long double)lbi+7776.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(1620*-1944.L*cpowl((long double)lbi,2.L))*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-3888.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi-729.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))+2592.L*(long double)lbi+1782.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)-2430.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi-1413.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))+2106.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi-3276.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-2106.L*cpowl((long double)lbi,3.L)+3123.L*cpowl((long double)lbi,2.L)-4500.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj-5.L)*(long double)lbj-6.L*(long double)pc+12.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)+(3888*-1944.L*(long double)lbi)*(long double)lbj+972.L*cpowl((long double)lbi,2.L)-3888.L*(long double)lbi+3888.L)*cpowl((long double)ubj,2.L)+((-(1944.L*(long double)lbj)+1944.L*(long double)lbi-3888.L)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(324*-2592.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)-2916.L*(long double)lbi-3564.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+4860.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+648.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-2268.L*cpowl((long double)lbi,3.L)+4212.L*cpowl((long double)lbi,2.L)-8424.L*(long double)lbi+7776.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(1620*-1944.L*cpowl((long double)lbi,2.L))*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-3888.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi-729.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))+2592.L*(long double)lbi+1782.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)-2430.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi-1413.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))+2106.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi-3276.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-2106.L*cpowl((long double)lbi,3.L)+3123.L*cpowl((long double)lbi,2.L)-4500.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj-5.L)*(long double)lbj-6.L*(long double)pc+12.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((((12 - 6 * lbi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((14 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)+(3888*-1944.L*(long double)lbi)*(long double)lbj+972.L*cpowl((long double)lbi,2.L)-3888.L*(long double)lbi+3888.L)*cpowl((long double)ubj,2.L)+((-(1944.L*(long double)lbj)+1944.L*(long double)lbi-3888.L)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(324*-2592.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)-2916.L*(long double)lbi-3564.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+4860.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+648.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-2268.L*cpowl((long double)lbi,3.L)+4212.L*cpowl((long double)lbi,2.L)-8424.L*(long double)lbi+7776.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(1620*-1944.L*cpowl((long double)lbi,2.L))*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-3888.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi-729.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))+2592.L*(long double)lbi+1782.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)-2430.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi-1413.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))+2106.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi-3276.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-2106.L*cpowl((long double)lbi,3.L)+3123.L*cpowl((long double)lbi,2.L)-4500.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj-5.L)*(long double)lbj-6.L*(long double)pc+12.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl((972.L*cpowl((long double)lbj,2.L)+(3888*-1944.L*(long double)lbi)*(long double)lbj+972.L*cpowl((long double)lbi,2.L)-3888.L*(long double)lbi+3888.L)*cpowl((long double)ubj,2.L)+((-(1944.L*(long double)lbj)+1944.L*(long double)lbi-3888.L)*(long double)pc+648.L*cpowl((long double)lbj,4.L)+(324*-2592.L*(long double)lbi)*cpowl((long double)lbj,3.L)+(3888.L*cpowl((long double)lbi,2.L)-2916.L*(long double)lbi-3564.L)*cpowl((long double)lbj,2.L)+(-(2592.L*cpowl((long double)lbi,3.L))+4860.L*cpowl((long double)lbi,2.L)-648.L*(long double)lbi+648.L)*(long double)lbj+648.L*cpowl((long double)lbi,4.L)-2268.L*cpowl((long double)lbi,3.L)+4212.L*cpowl((long double)lbi,2.L)-8424.L*(long double)lbi+7776.L)*(long double)ubj+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(1620*-1944.L*cpowl((long double)lbi,2.L))*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+2268.L*(long double)lbi-3888.L)*(long double)pc-648.L*cpowl((long double)lbj,5.L)+(2592.L*(long double)lbi-729.L)*cpowl((long double)lbj,4.L)+(-(3888.L*cpowl((long double)lbi,2.L))+2592.L*(long double)lbi+1782.L)*cpowl((long double)lbj,3.L)+(2592.L*cpowl((long double)lbi,3.L)-2430.L*cpowl((long double)lbi,2.L)-1782.L*(long double)lbi-1413.L)*cpowl((long double)lbj,2.L)+(-(648.L*cpowl((long double)lbi,4.L))+2106.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi-3276.L)*(long double)lbj+567.L*cpowl((long double)lbi,4.L)-2106.L*cpowl((long double)lbi,3.L)+3123.L*cpowl((long double)lbi,2.L)-4500.L*(long double)lbi+3884.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj-6.L*(long double)ubj-6.L)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)ubj-5.L)*(long double)lbj-6.L*(long double)pc+12.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -2 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  (((2 - lbi) + lbj)) )  && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( (((1 - lbi) + ubi))  <= pc) && (pc <=  (((1 - lbi) + ubi)) )  && ((1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi-1134.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))+2430.L*(long double)lbi+531.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)+558.L*(long double)lbi-36.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+162.L*cpowl((long double)lbi,3.L)-117.L*cpowl((long double)lbi,2.L)+36.L*(long double)lbi-4.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubi))-3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)ubi,2.L)+(-(1944.L*(long double)pc)+648.L*cpowl((long double)lbj,3.L)+(972*-1944.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(1944.L*cpowl((long double)lbi,2.L)-1944.L*(long double)lbi-1620.L)*(long double)lbj-648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-324.L*(long double)lbi)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi)*(long double)pc-729.L*cpowl((long double)lbj,4.L)+(2268.L*(long double)lbi-1134.L)*cpowl((long double)lbj,3.L)+(-(2430.L*cpowl((long double)lbi,2.L))+2430.L*(long double)lbi+531.L)*cpowl((long double)lbj,2.L)+(972.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)+558.L*(long double)lbi-36.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+162.L*cpowl((long double)lbi,3.L)-117.L*cpowl((long double)lbi,2.L)+36.L*(long double)lbi-4.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L*(long double)ubi))-3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - ubi + k == 0 && 1 - ubi + ubj == 0 && 1 - ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( ((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 6 * lbi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((17 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 + (2 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + 6 * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  (((((-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((5 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  ((((6 + (8 - 3 * lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 3 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + (-3 * lbi - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (2) )  && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (2) )  && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0)  
          return k;
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((-5 * lbi - lbi*lbi*lbi) + (5 + 3 * lbi*lbi) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((((30 - 18 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(-(12.L*(long double)lbi)-6.L)*(long double)lbj+18.L*(long double)lbi-26.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(32*-36.L*(long double)lbi)*(long double)lbj+20.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-14.L)*cpowl((long double)lbj,3.L)+(18.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(62*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)-18.L*(long double)lbi+27.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)lbi)-3.L)*(long double)lbj+3.L*(long double)lbi-9.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((((24 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-15.L)*cpowl((long double)lbj,2.L)+(14*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi-3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((24 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-6 - 11 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((9 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-15.L)*cpowl((long double)lbj,2.L)+(14*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi-3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - ubi + k >= 0)  
          return k;
    }
    if(( (((((12 - 18 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((7 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 3 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(-(12.L*(long double)lbi)-6.L)*(long double)lbj+18.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-14.L)*cpowl((long double)lbj,3.L)+(18.L*(long double)lbi+21.L)*cpowl((long double)lbj,2.L)+(-(26.L*(long double)lbi)-10.L)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)lbi)-3.L)*(long double)lbj+3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * ubi))  <= pc) && (pc <=  (((((-1 + lbi) * ubi + -lbi * ubi*ubi + ubi*ubi*ubi) + ((1 - lbi) + (-1 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-16.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(30*-12.L*(long double)lbi)*(long double)lbj+18.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi-12.L)*cpowl((long double)lbj,2.L)+(20*-36.L*(long double)lbi)*(long double)lbj+8.L*(long double)lbi-32.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(18.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-14.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj+3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((((18 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((6 - 12 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((1 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0)  
          return k;
    }
    if(( (((((-6 + 8 * N - 3 * N*N + N*N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((2 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-8 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -3 + N - lbj >= 0)  
          return k;
    }
    if(( (((((12 - ubi + ubi*ubi*ubi) + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((((12 - ubi + ubi*ubi*ubi) + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((6 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-6 * lbi + 6 * lbj) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (23 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0)  
          return k;
    }
    if(( (((((12 - 12 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((1 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( (7)  <= pc) && (pc <=  (7) )  && ((-1 - lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0 && -5 + N - lbi >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-3 - lbi + k == 0 && -1 - lbi + ubj == 0 && -lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 + M - lbi >= 0 && -5 + N - lbi >= 0)  
          return k;
    }
    if(( (((((12 - 12 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((1 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (17 - 15 * lbi) * ubi + (12 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) + (-9 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0)  
          return k;
    }
    if(( ((((-6 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((-30 + 14 * N - 3 * N*N + N*N*N) + (-14 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6) )  && ((3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -5 + N - lbi >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -5 + N - lbi >= 0)  
          return k;
    }
    if(( (((((6 + 2 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-8 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-30 + 14 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-20 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -5 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -5 + N - lbj >= 0)  
          return k;
    }
    if(( (7)  <= pc) && (pc <=  (7) )  && ((3 - N + ubj == 0 && 4 - N + lbj == 0 && 3 - N + ubi == 0 && 4 - N + lbi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)N+72.L)*(long double)ubi-24.L*cpowl((long double)lbi,2.L)+(24.L*(long double)N-48.L)*(long double)lbi-24.L*(long double)N+72.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)+24.L*(long double)N-64.L)*(long double)lbj+20.L*(long double)lbi-24.L*(long double)N+52.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)+(46*-24.L*(long double)N)*(long double)lbi+24.L*(long double)N-70.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+(24.L*(long double)N-30.L)*(long double)lbi-24.L*(long double)N+51.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 4 - N + lbj == 0 && 3 - N + ubi == 0 && 4 - N + lbi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0)  
          return k;
    }
    if(( (((((6 + 2 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-8 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((42 - 28 * N + 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((22 - 9 * N) + (-3 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 4 - N + lbj >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 4 - N + lbj >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0)  
          return k;
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((21 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 2 + ubj - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((2 - lbi + lbi*lbi) + (1 - 2 * lbi) * ubj + ubj*ubj))  <= pc) && (pc <=  (((2 - 4 * lbi + lbi*lbi) + (4 - 2 * lbi) * ubj + ubj*ubj)) )  && ((-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) - 6 * ubi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-14 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + 12 * ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 + N - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((12 - 6 * lbi) + 6 * lbj) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((2 - lbi + lbi*lbi) + (1 - 2 * lbi) * ubj + ubj*ubj))  <= pc) && (pc <=  ((((5 - 4 * N + N*N) + (2 - 2 * N) * lbi + lbi*lbi) + 2 * ubj)) )  && ((-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 3 - N + ubj >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(26*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && 3 - N + ubj >= 0 && -2 - lbi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((4 - 3 * N) + (-3 + 6 * N) * lbi) - 6 * ubi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((24.L*(long double)lbi-24.L*(long double)lbj)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+24.L*(long double)lbi)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-2.L*(long double)lbi-22.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+42.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && 1 - ubi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 12 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (20 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((-(24.L*(long double)lbj)+24.L*(long double)lbi-48.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+72.L*(long double)lbi-48.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(32*-36.L*(long double)lbi)*(long double)lbj+20.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-50.L*(long double)lbi+26.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+66.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0)  
          return k;
    }
    if(( (((((-24 + 14 * N - 3 * N*N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((-20 + 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((6 - 7 * N + N*N*N) + (6 + 3 * N - 3 * N*N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -5 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((-(24.L*(long double)lbj)+24.L*(long double)lbi-48.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+72.L*(long double)lbi-48.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(32*-36.L*(long double)lbi)*(long double)lbj+20.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-50.L*(long double)lbi+26.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+66.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -5 + N - lbj >= 0)  
          return k;
    }
    if(( ((((((12 - 6 * lbi) - ubi + ubi*ubi*ubi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((-(24.L*(long double)lbj)+24.L*(long double)lbi-48.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+72.L*(long double)lbi-48.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(32*-36.L*(long double)lbi)*(long double)lbj+20.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-50.L*(long double)lbi+26.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+66.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((((12 - 6 * lbi) - ubi + ubi*ubi*ubi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-12 + 9 * N - 3 * N*N) * lbi) + (14 - 12 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(((-(24.L*(long double)lbj)+24.L*(long double)lbi-48.L)*(long double)ubi+(24.L*(long double)lbi-24.L)*(long double)lbj-24.L*cpowl((long double)lbi,2.L)+72.L*(long double)lbi-48.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(32*-36.L*(long double)lbi)*(long double)lbj+20.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(21*-18.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(24.L*cpowl((long double)lbi,2.L)-50.L*(long double)lbi+26.L)*(long double)lbj-21.L*cpowl((long double)lbi,2.L)+66.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((12 - 6 * lbi) + (11 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (((((12 - 6 * lbi) + (11 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((12 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0)  
          return k;
    }
    if(( (((((6 + 2 * N - 3 * N*N + N*N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + ((4 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-12 + 8 * N - 3 * N*N + N*N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -3 + N - lbj >= 0)  
          return k;
    }
    if(( (((((6 - ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && 2 + ubj - k >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( (((((6 - ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((12 - 9 * N + 3 * N*N) + (-6 + 9 * N - 3 * N*N) * lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + 6 * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - k >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - ubi + k >= 0)  
          return k;
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0)  
          return k;
    }
    if(( ((((6 + 2 * N - 3 * N*N + N*N*N) + (-2 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((-12 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6) )  && ((3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + N - lbi >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && -lbi + lbj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -3 + N - lbi >= 0)  
          return k;
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 2 + ubj - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) )  && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && 3 - N + ubj >= 0 && -1 + N - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( ((((24 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+28.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-14.L*cpowl((long double)lbi,2.L)+44.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)-3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+28.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-26.L*cpowl((long double)lbi,2.L)+68.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( ((((-6 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((6 - 7 * N + N*N*N) + (7 - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -4 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+28.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-26.L*cpowl((long double)lbi,2.L)+68.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -4 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+28.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-26.L*cpowl((long double)lbi,2.L)+68.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( (((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-11 + 6 * N - 3 * N*N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (14 - 12 * N + 3 * N*N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl((-(24.L*(long double)ubi)+24.L*(long double)lbi-24.L)*(long double)ubj-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+28.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-26.L*cpowl((long double)lbi,2.L)+68.L*(long double)lbi-45.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((-5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && -2 - ubi + k >= 0)  
          return k;
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && -1 + M - ubi >= 0 && -4 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( ((((6 + 2 * N - 3 * N*N + N*N*N) + (-2 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6)  <= pc) && (pc <=  ((((-12 + 8 * N - 3 * N*N + N*N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi))/6) )  && ((3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (1 - N + k == 0 && 3 - N + ubj == 0 && 3 - N + ubi == 0 && 2 - N + M >= 0 && -101 + M >= 0 && -1 + N - M >= 0 && -3 + N - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 2 + ubj - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -4 + N - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( (((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((3 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 9 * N + 3 * N*N) + (-8 + 6 * N - 3 * N*N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * N + 3 * N*N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 3 - N + ubj >= 0 && -1 + N - k >= 0 && -1 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -1 - ubj + k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( ((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)ubj,2.L)+(-(486.L*(long double)pc)-486.L*(long double)lbi+972.L)*(long double)ubj+243.L*cpowl((long double)pc,2.L)+(486.L*(long double)lbi-972.L)*(long double)pc+243.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+971.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)ubj,2.L)+(-(486.L*(long double)pc)-486.L*(long double)lbi+972.L)*(long double)ubj+243.L*cpowl((long double)pc,2.L)+(486.L*(long double)lbi-972.L)*(long double)pc+243.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+971.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((12 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)ubj,2.L)+(-(486.L*(long double)pc)-486.L*(long double)lbi+972.L)*(long double)ubj+243.L*cpowl((long double)pc,2.L)+(486.L*(long double)lbi-972.L)*(long double)pc+243.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+971.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)ubj,2.L)+(-(486.L*(long double)pc)-486.L*(long double)lbi+972.L)*(long double)ubj+243.L*cpowl((long double)pc,2.L)+(486.L*(long double)lbi-972.L)*(long double)pc+243.L*cpowl((long double)lbi,2.L)-972.L*(long double)lbi+971.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L*(long double)ubj+12.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (2) )  && ((-lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (2) )  && ((-lbi + ubj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - lbi + k == 0 && -lbi + ubj == 0 && -1 - lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -2 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -2 + ubi - ubj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0)  
          return k;
    }
    if(( ((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (2 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + 6 * ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 - ubi + ubj >= 0 && -1 - ubj + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((-5 * lbi - lbi*lbi*lbi) + (5 + 3 * lbi*lbi) * ubj + -3 * lbi * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubi + (3 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubi - k >= 0)  
          return k;
    }
    if(( (((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((21 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc+cpowl((long double)lbi,3.L)-(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((24 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-15 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((6 - 6 * lbi) + (1 + 7 * lbi) * ubi + (-6 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((5 - 7 * lbi) + (5 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-1 + (-1 + 2 * N) * lbi) * ubi + ((2 - 2 * N) - lbi) * ubi*ubi + ubi*ubi*ubi) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) )  && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(3.L*(long double)ubi-3.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+(6.L*(long double)lbj-2.L)*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-1.L)*(long double)lbj)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((18 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-3 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-6.L*(long double)lbj-3.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-7.L)*(long double)lbj)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((1 - 4 * lbi + lbi*lbi) + (4 - 2 * lbi) * ubj + ubj*ubj))  <= pc) && (pc <=  ((((3 - 2 * N) * lbi + lbi*lbi) + (-3 + 2 * N) * ubj - ubj*ubj)) )  && ((-1 - lbi + lbj == 0 && -1 - lbi + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-1 - lbi + lbj == 0 && -1 - lbi + ubi == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((24 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((((-3 + 6 * N) + (9 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) + 6 * lbj) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && 1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((24 - 18 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((27 - 21 * lbi) + 12 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + (-4 + 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-9 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-6.L*(long double)lbj-3.L*(long double)lbi-3.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(5*-3.L*(long double)lbi)*(long double)lbj-6.L)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((18 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi-1.L)*(long double)lbj-6.L*(long double)lbi)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 + N - k >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( (((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + (-7 + 3 * N) * ubi + (6 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (15 - 6 * N) * lbi) + (-15 + 6 * N) * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall(((3.L*(long double)ubi-3.L*(long double)lbi+3.L)*cpowl((long double)ubj,2.L)+(9.L*(long double)ubi-9.L*(long double)lbi+9.L)*(long double)ubj-cpowl((long double)ubi,3.L)-3.L*cpowl((long double)ubi,2.L)+4.L*(long double)ubi+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/((6.L*(long double)ubi-6.L*(long double)lbi+6.L)*(long double)ubj-3.L*cpowl((long double)ubi,2.L)+3.L*(long double)ubi+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + N - k >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0)  
          return k;
    }
    if(( ((((((8 - 4 * lbi) + 4 * ubi) + ((-7 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((7 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (2 - 2 * N) * lbi) + (-2 + 2 * N) * ubi) + (((1 - 2 * N) + (-1 + 2 * N) * lbi) + (1 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (3 - 2 * N) * lbi) + (-3 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((((long double)ubi-(long double)lbi+1.L)*cpowl((long double)ubj,2.L)+(3.L*(long double)ubi-3.L*(long double)lbi+1.L)*(long double)ubj+(-cpowl((long double)lbj,2.L)-(long double)lbj+2.L)*(long double)ubi+2.L*(long double)pc+((long double)lbi-1.L)*cpowl((long double)lbj,2.L)+((long double)lbi+1.L)*(long double)lbj-2.L*(long double)lbi-2.L)/((2.L*(long double)ubi-2.L*(long double)lbi+2.L)*(long double)ubj+(2*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-2.L*(long double)lbi+2.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((((6 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((((-2 + 2 * N) + (4 - 2 * N) * lbi) + (-4 + 2 * N) * ubi) + (((1 - 2 * N) + (-3 + 2 * N) * lbi) + (3 - 2 * N) * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-3 + 2 * N) + (5 - 2 * N) * lbi) + (-5 + 2 * N) * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj))/2) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((((long double)ubi-(long double)lbi+1.L)*cpowl((long double)ubj,2.L)+(3.L*(long double)ubi-3.L*(long double)lbi+3.L)*(long double)ubj+(-cpowl((long double)lbj,2.L)-(long double)lbj+2.L)*(long double)ubi+2.L*(long double)pc+((long double)lbi-1.L)*cpowl((long double)lbj,2.L)+((long double)lbi-1.L)*(long double)lbj-2.L*(long double)lbi)/((2.L*(long double)ubi-2.L*(long double)lbi+2.L)*(long double)ubj+(2*-2.L*(long double)lbj)*(long double)ubi+(2.L*(long double)lbi-2.L)*(long double)lbj-2.L*(long double)lbi+2.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + ubi))  <= pc) && (pc <=  ((((((2 - 2 * lbi) + 2 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-10.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+10.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi-1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( ((((((6 - 2 * lbi) + 2 * ubi) + ((-5 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 4 * lbi) + 4 * ubi) + ((-5 + 5 * lbi) - 5 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 5 * lbi) + 5 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((2 - lbi) + ubi))  <= pc) && (pc <=  ((((2 + ((-3 + lbi) - ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - lbi) + ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( ((((((4 - 2 * lbi) + 2 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  ((((((4 - 2 * lbi) + 2 * ubi) + ((-5 + 3 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((5 - 3 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(cpowl((long double)ubi,2.L)+(8.L*(long double)pc-2.L*(long double)lbi-6.L)*(long double)ubi+(8*-8.L*(long double)lbi)*(long double)pc+cpowl((long double)lbi,2.L)+6.L*(long double)lbi-7.L)+(2.L*(long double)lbj+1.L)*(long double)ubi+(2*-2.L*(long double)lbi)*(long double)lbj-(long double)lbi+1.L)/(2.L*(long double)ubi-2.L*(long double)lbi+2.L))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(7*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc+cpowl((long double)lbi,3.L)-(long double)lbi-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(13*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((24 - 12 * lbi) + (-14 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((26 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-12 + 6 * N) + (6 - 6 * N) * lbi) + ((10 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-22 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(7*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 18 * lbi) + (-2 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((-2 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + (-3 * N - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-10 + 9 * N) + (9 - 6 * N) * lbi) + 6 * lbj) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(-(6.L*(long double)lbj)-3.L*(long double)lbi+13.L)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-7.L)*(long double)lbj)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((3 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  ((((-1 + N) + (1 - N) * lbi) + ((-2 + N) + lbi) * lbj - lbj*lbj)) )  && ((-lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -4 + N - lbj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(-(6.L*(long double)lbj)-3.L*(long double)lbi+13.L)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(-(3.L*(long double)lbi)-7.L)*(long double)lbj)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (4 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-10 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(7*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi+5.L)*(long double)lbj-6.L*(long double)lbi-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((24 - 18 * lbi) + (-14 + 21 * lbi) * lbj + (-12 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((32 - 21 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (6 - 6 * N) * lbi) + ((1 - 3 * N) + (-3 + 6 * N) * lbi) * lbj + ((3 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-13 + 9 * N) + (9 - 6 * N) * lbi) * ubj + ((-9 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(-(6.L*(long double)lbj)-3.L*(long double)lbi+1.L)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi+3.L)*cpowl((long double)lbj,2.L)+(5*-3.L*(long double)lbi)*(long double)lbj-6.L)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((((18 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((((-6 + 6 * N) + (12 - 6 * N) * lbi) + ((-2 - 3 * N) + (-9 + 6 * N) * lbi) * lbj + ((6 - 3 * N) - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(13*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc-2.L*cpowl((long double)lbj,3.L)+(3.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(3.L*(long double)lbi-1.L)*(long double)lbj-6.L*(long double)lbi)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj-3.L*cpowl((long double)lbj,2.L)+(6.L*(long double)lbi-3.L)*(long double)lbj-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( ((((18 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((-6 + 6 * N) + (10 - 9 * N) * lbi + (-3 + 3 * N) * lbi*lbi - lbi*lbi*lbi) + ((-16 + 9 * N) + (15 - 6 * N) * lbi) * ubj + ((-12 + 3 * N) + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -4 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L*cpowl((long double)ubj,3.L)+(9*-3.L*(long double)lbi)*cpowl((long double)ubj,2.L)+(13*-9.L*(long double)lbi)*(long double)ubj+6.L*(long double)pc+cpowl((long double)lbi,3.L)-7.L*(long double)lbi)/(3.L*cpowl((long double)ubj,2.L)+(9*-6.L*(long double)lbi)*(long double)ubj+3.L*cpowl((long double)lbi,2.L)-9.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0)  
          return k;
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((18 - 18 * lbi) + (26 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -3 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -3 - lbj + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && -3 - lbj + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((10 - 6 * lbi) + 6 * lbj))  <= pc) && (pc <=  (((((18 - 18 * lbi) + (26 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi+3564.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)-3564.L*(long double)lbi)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi-486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))+1458.L*(long double)lbi+99.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)-1458.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+4356.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)+486.L*cpowl((long double)lbi,3.L)+99.L*cpowl((long double)lbi,2.L)-4356.L*(long double)lbi+5324.L)/(2.L*cpowl(3.L,(3.L/2.L)))+(-(3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)-11.L*(long double)lbj-6.L*(long double)pc))-3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj+11.L)*(long double)lbi)/6.L+cpowl((long double)lbi,3.L)),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -3 - lbj + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  ((((-6 * lbi + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((4 - lbi) + lbj))  <= pc) && (pc <=  (((((6 - 18 * lbi) + (11 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((7 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 14 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (14 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((6 - 6 * lbi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((14 - 9 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((24 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (23 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi+1620.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)-1620.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi+1287.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)-2574.L*(long double)lbi-2520.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)+1287.L*cpowl((long double)lbi,2.L)+2520.L*(long double)lbi+1472.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+5.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)-5.L*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * lbj))  <= pc) && (pc <=  (((((24 - 18 * lbi) + (23 - 15 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-5 + 15 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-9 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi+972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+810.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-2430.L*(long double)lbi-1089.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+2430.L*cpowl((long double)lbi,2.L)+2178.L*(long double)lbi+360.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)+3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)-3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (((2 - 3 * lbi) + 3 * ubi))  <= pc) && (pc <=  (((3 - 3 * lbi) + 3 * ubi)) )  && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(864.L*cpowl((long double)ubi,3.L)+(-(324.L*cpowl((long double)lbj,2.L))+(648.L*(long double)lbi-1296.L)*(long double)lbj-324.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi-432.L)*cpowl((long double)ubi,2.L)+((1944.L*(long double)lbj-1944.L*(long double)lbi)*(long double)pc+324.L*cpowl((long double)lbj,3.L)+(756*-324.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(-(324.L*cpowl((long double)lbi,2.L))+1080.L*(long double)lbi-1512.L)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+756.L*cpowl((long double)lbi,2.L)+2376.L*(long double)lbi+72.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+486.L*cpowl((long double)lbj,3.L)+(162.L*cpowl((long double)lbi,2.L)-2214.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(1674.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+6.L*(long double)ubi-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)ubi)+1.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+6.L*(long double)ubi-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(864.L*cpowl((long double)ubi,3.L)+(-(324.L*cpowl((long double)lbj,2.L))+(648.L*(long double)lbi-1296.L)*(long double)lbj-324.L*cpowl((long double)lbi,2.L)-1296.L*(long double)lbi-432.L)*cpowl((long double)ubi,2.L)+((1944.L*(long double)lbj-1944.L*(long double)lbi)*(long double)pc+324.L*cpowl((long double)lbj,3.L)+(756*-324.L*(long double)lbi)*cpowl((long double)lbj,2.L)+(-(324.L*cpowl((long double)lbi,2.L))+1080.L*(long double)lbi-1512.L)*(long double)lbj+324.L*cpowl((long double)lbi,3.L)+756.L*cpowl((long double)lbi,2.L)+2376.L*(long double)lbi+72.L)*(long double)ubi+972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)+972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+486.L*cpowl((long double)lbj,3.L)+(162.L*cpowl((long double)lbi,2.L)-2214.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(1674.L*cpowl((long double)lbi,2.L)-198.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-810.L*cpowl((long double)lbi,3.L)-1089.L*cpowl((long double)lbi,2.L)-360.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj-3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj+6.L*(long double)ubi-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))+3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)ubi)+1.L)*(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - ubi + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (((((18 - 6 * lbi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((17 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((6 - 12 * lbi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (23 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((((12 - 12 * lbi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((2 - 2 * lbi) + 2 * lbj))  <= pc) && (pc <=  (((2 - 2 * lbi) + 2 * lbj)) ) && ((-lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -3 + N - lbj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - lbj + k == 0 && -lbj + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -3 + N - lbj >= 0)  
          return k;
    }
    if(( (((((18 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((23 - 15 * lbi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((20 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 - lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  ((((6 + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((8 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((2 - lbi) + lbj))  <= pc) && (pc <=  (((((18 - 6 * lbi) + (17 - 9 * lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-11 + 9 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-3 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (((((12 - 6 * lbi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 6 * lbi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((17 - 9 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-(((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(972.L*cpowl((long double)pc,2.L)+(-(648.L*cpowl((long double)lbj,3.L))+(1944.L*(long double)lbi-972.L)*cpowl((long double)lbj,2.L)+(-(1944.L*cpowl((long double)lbi,2.L))+1944.L*(long double)lbi-324.L)*(long double)lbj+648.L*cpowl((long double)lbi,3.L)-972.L*cpowl((long double)lbi,2.L)+324.L*(long double)lbi-1944.L)*(long double)pc-81.L*cpowl((long double)lbj,4.L)+(324.L*(long double)lbi+486.L)*cpowl((long double)lbj,3.L)+(-(486.L*cpowl((long double)lbi,2.L))-1458.L*(long double)lbi+855.L)*cpowl((long double)lbj,2.L)+(324.L*cpowl((long double)lbi,3.L)+1458.L*cpowl((long double)lbi,2.L)-1710.L*(long double)lbi+288.L)*(long double)lbj-81.L*cpowl((long double)lbi,4.L)-486.L*cpowl((long double)lbi,3.L)+855.L*cpowl((long double)lbi,2.L)-288.L*(long double)lbi+968.L)/(2.L*cpowl(3.L,(3.L/2.L)))+cpowl((long double)lbi,3.L)+(-(3.L*((6.L*(long double)lbj+3.L)*(long double)lbi-3.L*cpowl((long double)lbj,2.L)-3.L*(long double)lbj-1.L)*(long double)lbi)-3.L*((-(3.L*cpowl((long double)lbj,2.L))-3.L*(long double)lbj)*(long double)lbi+2.L*cpowl((long double)lbj,3.L)+3.L*cpowl((long double)lbj,2.L)+(long double)lbj-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((((54 - 36 * lbi) + (38 - 21 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-2 + 21 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-12 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(-(12.L*(long double)lbi)-6.L)*(long double)lbj+18.L*(long double)lbi-26.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(32*-36.L*(long double)lbi)*(long double)lbj+20.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-14.L)*cpowl((long double)lbj,3.L)+(18.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(62*-26.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)-18.L*(long double)lbi+27.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)lbi)-3.L)*(long double)lbj+3.L*(long double)lbi-9.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((((42 - 18 * lbi) + (32 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-14 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((-6 * lbi - ubi + ubi*ubi*ubi) + (4 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((3 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-15.L)*cpowl((long double)lbj,2.L)+(14*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi-3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( ((((42 - 32 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (32 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 14 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((15 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(32*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-15.L)*cpowl((long double)lbj,2.L)+(14*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi-3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && -3 - ubi + k >= 0)  
          return k;
    }
    if(( (((((24 - 36 * lbi) + (26 - 21 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((10 + 21 * lbi) + (3 + 6 * lbi) * ubi) * lbj + ((-12 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  ((((((6 - 6 * lbi) - ubi + ubi*ubi*ubi) + (-8 + 9 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(-(12.L*(long double)lbi)-6.L)*(long double)lbj+18.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi+24.L)*cpowl((long double)lbj,2.L)+(-(36.L*(long double)lbi)-16.L)*(long double)lbj+20.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-14.L)*cpowl((long double)lbj,3.L)+(18.L*(long double)lbi+21.L)*cpowl((long double)lbj,2.L)+(-(26.L*(long double)lbi)-10.L)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(-(6.L*(long double)lbi)-3.L)*(long double)lbj+3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((4 - 6 * lbi) + 6 * ubi))  <= pc) && (pc <=  (((((2 - 2 * lbi) + (-1 + 3 * lbi) * ubi + (-2 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((3 - 3 * lbi) + (1 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) )  && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-16.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(30*-12.L*(long double)lbi)*(long double)lbj+18.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+(12.L*(long double)lbi-12.L)*cpowl((long double)lbj,2.L)+(20*-36.L*(long double)lbi)*(long double)lbj+8.L*(long double)lbi-32.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(18.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-14.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+30.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj+3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( ((((((18 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((6 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 23 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((21 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0)  
          return k;
    }
    if(( ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((((4 - 4 * lbi) + (1 + 5 * lbi) * ubi + (-4 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((3 - 5 * lbi) + (3 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2)  <= pc) && (pc <=  (((((4 - 4 * lbi) + (-1 + 5 * lbi) * ubi + (-4 - lbi) * ubi*ubi + ubi*ubi*ubi) + ((5 - 5 * lbi) + (3 + 2 * lbi) * ubi - 2 * ubi*ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ) && ((-ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -ubi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( ((((((18 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-9 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((21 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 12 * lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 15 * lbi) + 12 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (((((24 - 18 * lbi) + (26 - 15 * lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi) + ((-8 + 15 * lbi) + (-3 + 6 * lbi) * ubi) * lbj + ((-6 - 3 * lbi) - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6)  <= pc) && (pc <=  (((((6 - ubi + ubi*ubi*ubi) + (-8 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 3 * lbi) - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( ((((((12 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  ((((((12 - 6 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 9 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((15 - 9 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(6.L*cpowl((long double)lbj,2.L)+(6*-12.L*(long double)lbi)*(long double)lbj+6.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc-8.L*cpowl((long double)lbj,3.L)+12.L*(long double)lbi*cpowl((long double)lbj,2.L)+(8*-12.L*(long double)lbi)*(long double)lbj-4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc+3.L*cpowl((long double)lbj,4.L)+(-(4.L*(long double)lbi)-2.L)*cpowl((long double)lbj,3.L)+(6.L*(long double)lbi-3.L)*cpowl((long double)lbj,2.L)+(2*-2.L*(long double)lbi)*(long double)lbj+3.L*cpowl((long double)lbi,2.L)+18.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi+3.L*cpowl((long double)lbj,2.L)+(3*-6.L*(long double)lbi)*(long double)lbj-3.L*(long double)lbi+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && -3 - ubi + k >= 0)  
          return k;
    }
    if(( (((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0)  
          return k;
    }
    if(( ((((42 - 32 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (32 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-14.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+28.L*(long double)lbi-44.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-14.L*cpowl((long double)lbi,2.L)+44.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)-3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 5 * ubi - 6 * ubi*ubi + ubi*ubi*ubi) + ((15 - 18 * lbi + 3 * lbi*lbi) + 12 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( ((((24 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6)  <= pc) && (pc <=  (((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - ubi + ubi*ubi*ubi) + ((9 - 6 * lbi + 3 * lbi*lbi) - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && -3 - ubi + k >= 0)  
          return k;
    }
    if(( (((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6)  <= pc) && (pc <=  (((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((15 - 12 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0) ) )
    {
        k = floorl(creall((csqrtl(3.L)*csqrtl(-cpowl((long double)ubi,4.L)+(4.L*(long double)lbi-4.L)*cpowl((long double)ubi,3.L)+(-(6.L*cpowl((long double)lbi,2.L))+12.L*(long double)lbi-2.L)*cpowl((long double)ubi,2.L)+(24.L*(long double)pc+4.L*cpowl((long double)lbi,3.L)-12.L*cpowl((long double)lbi,2.L)+4.L*(long double)lbi-20.L)*(long double)ubi+(24*-24.L*(long double)lbi)*(long double)pc-cpowl((long double)lbi,4.L)+4.L*cpowl((long double)lbi,3.L)-2.L*cpowl((long double)lbi,2.L)+20.L*(long double)lbi-21.L)+3.L*cpowl((long double)ubi,2.L)+6.L*(long double)ubi-3.L*cpowl((long double)lbi,2.L)+3.L)/(6.L*(long double)ubi-6.L*(long double)lbi+6.L))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -3 + N - ubj >= 0 && -1 - ubi + ubj >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((18 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-1 - ubi + ubj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && -3 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((6 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (4)  <= pc) && (pc <=  ((((18 - 26 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (26 - 18 * lbi + 3 * lbi*lbi) * ubi + (9 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)+5.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+368.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)+5.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)-5.L*(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (20 - 18 * lbi + 3 * lbi*lbi) * ubj + (9 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall((2.L+(long double)ubj))+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (8 - 6 * lbi + 3 * lbi*lbi) * ubj + (3 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && 1 + ubi - ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((((18 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubi + (6 - 3 * lbi) * ubi*ubi + ubi*ubi*ubi))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubi + ubj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 2 + ubi - k >= 0)  
          return k;
    }
    if(( ((((12 - 11 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (11 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6)  <= pc) && (pc <=  ((((12 - 17 * lbi + 6 * lbi*lbi - lbi*lbi*lbi) + (17 - 12 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj))/6) )  && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0) ) )
    {
        k = floorl(creall(cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))-((3.L*cpowl((long double)lbi,2.L)-1.L)/3.L-cpowl((long double)lbi,2.L))/cpowl((csqrtl(243.L*cpowl((long double)pc,2.L)-486.L*(long double)pc+242.L)/cpowl(3.L,(3.L/2.L))+cpowl((long double)lbi,3.L)+(-(3.L*(3.L*cpowl((long double)lbi,2.L)-1.L)*(long double)lbi)-3.L*(-cpowl((long double)lbi,3.L)+(long double)lbi-6.L*(long double)pc+6.L))/6.L),(1.L/3.L))+(long double)lbi)+0.00000001);
        if (-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + lbj)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (((1 - lbi) + lbj))  <= pc) && (pc <=  (((1 - lbi) + lbj)) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubj))+0.00000001);
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubj))+0.00000001);
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + ubi)) ) && ((-ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -2 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( (((1 - lbi) + lbj))  <= pc) && (pc <=  (((1 - lbi) + lbj)) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubj))+0.00000001);
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0)  
          return k;
    }
    if(( (((1 - lbi) + ubi))  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  (((1 - lbi) + ubi)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (2)  <= pc) && (pc <=  ((-lbi + lbj)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (((1 - lbi) + lbj))  <= pc) && (pc <=  (((1 - lbi) + lbj)) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubj))+0.00000001);
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubj))+0.00000001);
        if (-1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubi))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)ubi))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbi))+0.00000001);
        if (-1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0)  
          return k;
    }
    if(( (1)  <= pc) && (pc <=  (1) ) && ((-lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) ) )
    {
        k = floorl(creall((1.L+(long double)lbj))+0.00000001);
        if (-1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0)  
          return k;
    }
    return TRAHRHE_NO_SOLUTION;
}
/************************************** k_trahrhe_k_dichotomy **************************************/
static inline long int k_trahrhe_k_dichotomy(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int k, i, j;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    if(lbi >= lbj ){
        k =  lbi + 1 ;
    }else{
        k =  lbj + 1;
}

    upper_bound = N - 1;
    fixed_upper_bound = N - 1;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;

    i = lbi;
    if(lbi >= lbj + 1 ){
        j =  lbi ;
    }else{
        j =  lbj;
}

		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

    i = lbi;
    if(lbi >= lbj + 1 ){
        j =  lbi ;
    }else{
        j =  lbj;
}
		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int k_trahrhe_k_first_rank(long int m,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int i, j;
    i = lbi;
    if(lbi >= lbj + 1 ){
        j =  lbi ;
    }else{
        j =  lbj;
}
	return k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
}
/************************************** k_trahrhe_k **************************************/
static inline long int k_trahrhe_k(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    if(lbi >= lbj ){
        trahrhe_lb =  lbi + 1 ;
    }else{
        trahrhe_lb =  lbj + 1;
}
    trahrhe_ub = N - 1;
	long int trahrhe_c = k_trahrhe_k_closed_form(pc, N, M, lbi, ubi, lbj, ubj);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && k_trahrhe_k_first_rank(trahrhe_c, N, M, lbi, ubi, lbj, ubj) <= pc
	    && (trahrhe_c == trahrhe_ub || k_trahrhe_k_first_rank(trahrhe_c + 1, N, M, lbi, ubi, lbj, ubj) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("k_trahrhe_k");
	return k_trahrhe_k_dichotomy(pc, N, M, lbi, ubi, lbj, ubj);
}
