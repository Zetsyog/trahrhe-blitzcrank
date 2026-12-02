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
    if((-101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && -11 + N >= 0) )
    {
        return (((((((2 - 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * i + (3 - 3 * N) * i*i + i*i*i) + (-9 + 6 * N) * j - 3 * j*j) + 6 * k))/6) ;
    }
    if((-i + j == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + i >= 0 && -1 + M - i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0 && -11 + N >= 0) )
    {
        return ((((((-7 + 3 * N) + (-3 + 6 * N) * M - 3 * M*M) * i + -3 * N * i*i + i*i*i) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && -1 + M - j >= 0) )
    {
        return ((((((2 - 6 * N + 3 * N*N) * i + (3 - 3 * N) * i*i + i*i*i) + (-9 + 6 * N) * j - 3 * j*j) + 6 * k))/6) ;
    }
    if((-i + j == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + i >= 0 && -1 - i + k >= 0 && -1 + N - k >= 0 && -1 + M - i >= 0) )
    {
        return (((((-7 + 3 * N*N) * i + -3 * N * i*i + i*i*i) + 6 * k))/6) ;
    }
    if(((i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && -11 + N >= 0) || (i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && -1 + M - j >= 0)) )
    {
        return (((((-3 + 2 * N) * j - j*j) + 2 * k))/2) ;
    }
    if(((j == 0 && i == 0 && -101 + M >= 0 && -2 + N - M >= 0 && -1 + N - k >= 0 && -1 + k >= 0) || (j == 0 && i == 0 && -11 + N >= 0 && 1 - N + M >= 0 && -101 + M >= 0 && -1 + N - k >= 0 && -1 + k >= 0)) )
    {
        return ((-j + k)) ;
    }
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,k,N,M) = (%ld,%ld,%ld,%ld,%ld)\n",i,j,k,N,M);
    exit(1);
}  /* end i_Ranking */

/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N,long int M)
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
    if((-101 + M >= 0 && -1 + N - M >= 0) )
    {
        return ((((-1 + 2 * N) * M - M*M))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0) )
    {
        return (((-N + N*N))/2) ;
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
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && 1 + ubi - j >= 0 && -1 + M - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0 && -1 + M - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return ((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (3 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 - ubi + j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && j - i >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (9 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -2 - ubi + j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((1 - 3 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + (2 - 3 * N) * ubi + (3 - 3 * N) * ubi*ubi + ubi*ubi*ubi) + (((-9 + 6 * N) + (3 - 6 * N) * lbi) + (-3 + 6 * N) * ubi) * j + ((-3 + 3 * lbi) - 3 * ubi) * j*j) + 6 * k))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && 1 + ubi - j >= 0 && -1 - lbi + i >= 0 && j - i >= 0 && ubi - i >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0) )
    {
        return (((((((7 - 9 * N) * lbi + 3 * N * lbi*lbi - lbi*lbi*lbi) + ((-7 + 3 * N) + (9 - 6 * N) * lbi) * j + ((-3 + 3 * N) + 3 * lbi) * j*j - 2 * j*j*j) + ((-6 + 6 * N) - 6 * j) * i) + 6 * k))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + j >= 0 && 1 + ubi - j >= 0 && -1 - j + k >= 0 && -1 + N - k >= 0 && -lbi + ubi >= 0) )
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

/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int M,long int lbi,long int ubi)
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
