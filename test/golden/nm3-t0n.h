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

/************************************** trahrhe_i_closed_form **************************************/
static inline long int trahrhe_i_closed_form(long int pc,long int N,long int M)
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
/************************************** trahrhe_i_dichotomy **************************************/
static inline long int trahrhe_i_dichotomy(long int pc,long int N,long int M)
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
    k = j + 1;

		rank = Ranking(m, j, k, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = m;
    k = j + 1;
		rank = Ranking(m, j, k, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
static inline long int trahrhe_i_first_rank(long int m,long int N,long int M)
{
	long int j, k;
    j = m;
    k = j + 1;
	return Ranking(m, j, k, N, M);
}
/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = 0;
    if(M >= N ){
        trahrhe_ub =  N - 2 ;
    }else{
        trahrhe_ub =  M - 1;
}
	long int trahrhe_c = trahrhe_i_closed_form(pc, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_i_first_rank(trahrhe_c, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_i_first_rank(trahrhe_c + 1, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_i");
	return trahrhe_i_dichotomy(pc, N, M);
}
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

/************************************** trahrhe_j_closed_form **************************************/
static inline long int trahrhe_j_closed_form(long int pc,long int i,long int N,long int M)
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
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_j_dichotomy **************************************/
static inline long int trahrhe_j_dichotomy(long int pc,long int i,long int N,long int M)
{
	long int j, k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = i;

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

    k = m + 1;

		rank = Ranking(i, m, k, N, M);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    k = m + 1;
		rank = Ranking(i, j+1, k, N, M);
		if (rank<=pc) j++;
	}
	return j;
}
static inline long int trahrhe_j_first_rank(long int m,long int i,long int N,long int M)
{
	long int k;
    k = m + 1;
	return Ranking(i, m, k, N, M);
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = i;
    if(M >= N ){
        trahrhe_ub =  N - 2 ;
    }else{
        trahrhe_ub =  M - 1;
}
	long int trahrhe_c = trahrhe_j_closed_form(pc, i, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_j_first_rank(trahrhe_c, i, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_j_first_rank(trahrhe_c + 1, i, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_j");
	return trahrhe_j_dichotomy(pc, i, N, M);
}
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

/************************************** trahrhe_k_closed_form **************************************/
static inline long int trahrhe_k_closed_form(long int pc,long int i,long int j,long int N,long int M)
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
    return TRAHRHE_NO_SOLUTION;
}
/************************************** trahrhe_k_dichotomy **************************************/
static inline long int trahrhe_k_dichotomy(long int pc,long int i,long int j,long int N,long int M)
{
	long int k;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    k = j + 1;

    upper_bound = N - 1;
    fixed_upper_bound = N - 1;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;


		rank = Ranking(i, j, m, N, M);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

		rank = Ranking(i, j, k+1, N, M);
		if (rank<=pc) k++;
	}
	return k;
}
static inline long int trahrhe_k_first_rank(long int m,long int i,long int j,long int N,long int M)
{
	return Ranking(i, j, m, N, M);
}
/************************************** trahrhe_k **************************************/
static inline long int trahrhe_k(long int pc,long int i,long int j,long int N,long int M)
{
	long int trahrhe_lb = 1, trahrhe_ub = 0;
    trahrhe_lb = j + 1;
    trahrhe_ub = N - 1;
	long int trahrhe_c = trahrhe_k_closed_form(pc, i, j, N, M);
	if (trahrhe_c != TRAHRHE_NO_SOLUTION && trahrhe_lb <= trahrhe_c && trahrhe_c <= trahrhe_ub
	    && trahrhe_k_first_rank(trahrhe_c, i, j, N, M) <= pc
	    && (trahrhe_c == trahrhe_ub || trahrhe_k_first_rank(trahrhe_c + 1, i, j, N, M) > pc))
		return trahrhe_c;
	TRAHRHE_FALLBACK("trahrhe_k");
	return trahrhe_k_dichotomy(pc, i, j, N, M);
}
