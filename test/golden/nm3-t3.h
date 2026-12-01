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
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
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
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + -2 * lbi * ubj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) || (-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0)) )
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
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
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
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbj + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbj + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -lbi + lbj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 6 * lbi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -lbj + j >= 0 && ubj - j >= 0) || (-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0)) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -2 - lbi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) || (-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0)) )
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
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -lbj + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((((6 - 6 * lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + -6 * lbi * ubj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0) || (-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0)) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) || (-lbi + i == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0)) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return (((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 - 6 * lbi + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return ((((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + -6 * lbi * ubj) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0) || (-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - ubi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0)) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && -1 + k - j >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0) )
    {
        return (((((((6 - 8 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + -6 * lbi * ubj) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - lbi + k >= 0 && -1 - ubj + k >= 0 && 2 + ubj - k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && ubj - j >= 0) || (-lbi + i == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + M - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && 1 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0)) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbj + i >= 0 && -2 + N - ubj >= 0 && lbi >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -2 + N - ubi >= 0 && -2 + N - ubj >= 0 && lbi >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -2 + N - ubj >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbj + i >= 0 && -2 + N - ubj >= 0 && lbj >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbi + i >= 0 && -2 + N - ubj >= 0 && lbj >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((-4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 3 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((6 * lbi - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + ((((6 - 6 * lbi) + 3 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubj >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((lbi - lbi*lbi*lbi) - 4 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-9 + 9 * lbi) - 9 * ubi) * ubj + ((-3 + 3 * lbi) - 3 * ubi) * ubj*ubj) + (((6 - 9 * lbi + 3 * lbi*lbi) + 3 * ubi - 3 * ubi*ubi) + ((6 - 6 * lbi) + 6 * ubi) * ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -1 + lbj - i >= 0 && -2 + N - ubj >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((-2 * ubi + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -1 - lbi + lbj >= 0 && -2 + N - ubi >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((2 * lbi - 2 * ubi) + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + ((-3 + 3 * lbi) - 3 * ubi) * ubj + ((-1 + lbi) - ubi) * ubj*ubj) + ((((2 - 2 * lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k) + 2 * j))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -1 + lbj - i >= 0 && -1 + N - k >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((2 + ((-1 + lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 - lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + (-2 * lbj + 2 * k) * i) + 2 * j))/2) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -1 + lbj - i >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((4 - 4 * lbi) + 2 * ubi) + ((-5 + 5 * lbi) - 3 * ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((3 - 5 * lbi) + 3 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * ubj + ((1 - lbi) + ubi) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -1 - lbi + lbj >= 0 && -2 + N - ubi >= 0 && -1 + N - k >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -1 - lbi + lbj >= 0 && -2 + N - ubi >= 0)) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * lbj + ((1 - lbi) + ubi) * lbj*lbj) + (((-1 + lbi) - ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k + ((1 - lbi) + ubi) * k*k) + 2 * j))/2) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && ubi - i >= 0 && -lbj + i >= 0 && lbi >= 0 && -2 + N - ubj >= 0) )
    {
        return (((((((-2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0 && lbi >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && ubi - i >= 0 && -2 + N - ubj >= 0) )
    {
        return ((((((((-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && ubi - i >= 0 && -lbj + i >= 0 && -2 + N - ubj >= 0 && lbj >= 0) )
    {
        return ((((((((1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && ubi - i >= 0 && -lbi + i >= 0 && -2 + N - ubj >= 0 && lbj >= 0) )
    {
        return ((((((((-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 3 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0) )
    {
        return ((((((6 * lbi + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + (((6 - 6 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 + N - ubj >= 0 && -1 + ubi - ubj >= 0 && -3 - ubj + k >= 0 && -1 + N - k >= 0 && -lbi + j >= 0 && ubj - j >= 0 && -1 + k - j >= 0 && -lbi + ubi >= 0) )
    {
        return ((((((lbi - lbi*lbi*lbi) + (-13 + 9 * lbi) * ubj + (-9 + 3 * lbi) * ubj*ubj - 2 * ubj*ubj*ubj) + ((6 - 9 * lbi + 3 * lbi*lbi) + (9 - 6 * lbi) * ubj + 3 * ubj*ubj) * k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - k >= 0 && lbj >= 0) )
    {
        return ((((((6 + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -1 + N - k >= 0) )
    {
        return ((((((6 + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbj + i >= 0 && -1 + N - k >= 0 && lbj >= 0) )
    {
        return ((((((6 + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 - 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && ubi - i >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-11 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && ubi - i >= 0 && -lbj + i >= 0 && lbj >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -2 - lbj + i >= 0 && -i + j >= 0 && ubj - j >= 0 && ubi - i >= 0 && -lbi + i >= 0 && lbj >= 0) )
    {
        return (((((((12 - 12 * lbi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 - 15 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbj + k >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -1 + N - k >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0)) )
    {
        return (((((6 + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((-1 + 3 * lbi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 + N - k >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0)) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - k >= 0 && lbj >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-2 + 3 * lbi) * lbj + -3 * lbi * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -1 + N - k >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-6 * lbj + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbj + i >= 0 && -1 + N - k >= 0 && lbj >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (1 + 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 - 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + ((-6 - 6 * lbj) + 6 * k) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-11 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + ((6 - 6 * lbj) + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && 1 + lbj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && -i + j >= 0 && ubj - j >= 0 && -lbj + i >= 0 && lbj >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-5 + 15 * lbi) * lbj + (-3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (-6 * lbj + 6 * ubj) * i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && lbj >= 0 && -2 + N - ubi >= 0) )
    {
        return ((((((((12 - 12 * lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + (-8 + 15 * lbi) * lbj + (-6 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((9 - 15 * lbi) + 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbj + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0 && -1 + N - k >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -2 + N - ubi >= 0)) )
    {
        return ((((((6 + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * lbi) * lbj + (3 - 3 * lbi) * lbj*lbj + 2 * lbj*lbj*lbj) + (((-3 + 3 * lbi) - 6 * ubi - 3 * ubi*ubi) + (-3 + 6 * lbi) * lbj - 3 * lbj*lbj) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -1 + N - k >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0)) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbj + i >= 0 && -1 + N - k >= 0 && lbi >= 0 && -2 + N - ubi >= 0) )
    {
        return (((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 - 6 * lbi + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && ubj - j >= 0 && -lbj + i >= 0 && -2 + N - ubi >= 0 && lbi >= 0) )
    {
        return (((((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + 2 * ubi - 3 * ubi*ubi + ubi*ubi*ubi) + ((9 - 18 * lbi + 3 * lbi*lbi) + 6 * ubi - 3 * ubi*ubi) * ubj + ((3 - 3 * lbi) + 3 * ubi) * ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -3 - ubi + k >= 0 && 1 + ubj - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -2 + N - ubi >= 0 && -1 + N - k >= 0 && lbi >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0 && lbi >= 0 && -2 + N - ubi >= 0)) )
    {
        return ((((((6 - 5 * lbi - lbi*lbi*lbi) + 2 * ubi + 3 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi*lbi) - 6 * ubi - 3 * ubi*ubi) * k + ((3 - 3 * lbi) + 3 * ubi) * k*k) + 6 * j))/6) ;
    }
    if((-11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -i + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbj + i >= 0 && -1 + N - k >= 0 && lbi >= 0) )
    {
        return ((((((6 - 2 * lbi + 3 * lbi*lbi - lbi*lbi*lbi) + (-1 - 6 * lbi + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + (-3 + 6 * k) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if((-2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -1 - lbi + i >= 0 && -i + j >= 0 && ubj - j >= 0 && ubi - i >= 0 && -lbj + i >= 0 && lbi >= 0) )
    {
        return ((((((12 - 20 * lbi + 9 * lbi*lbi - lbi*lbi*lbi) + (11 - 18 * lbi + 3 * lbi*lbi) * ubj + (6 - 3 * lbi) * ubj*ubj + ubj*ubj*ubj) + (3 + 6 * ubj) * i - 3 * i*i) + 6 * j))/6) ;
    }
    if(((-lbi + i == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 + N - ubj >= 0 && -2 - lbi + k >= 0 && 1 + ubj - k >= 0 && 2 + ubi - k >= 0 && -lbi + j >= 0 && -1 + k - j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -1 + N - k >= 0 && lbi >= 0) || (-lbi + i == 0 && -2 - ubj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -3 + N - ubj >= 0 && -lbi + j >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && lbi >= 0)) )
    {
        return (((((6 - 5 * lbi - lbi*lbi*lbi) + (-1 + 3 * lbi*lbi) * k + -3 * lbi * k*k + k*k*k) + 6 * j))/6) ;
    }
    if(((-lbj + j == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) || (-lbj + j == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0)) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if(((-lbj + j == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0) || (-lbj + j == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 + ubi - lbj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0) || (-ubi + j == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + i >= 0 && -1 + ubi - i >= 0)) )
    {
        return (((1 - lbi) + i)) ;
    }
    if(((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) || (-ubi + j == 0 && -ubi + i == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0)) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if(((-lbj + j == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -2 + N - ubi >= 0 && -1 + lbj - i >= 0 && -2 + N - lbj >= 0) || (-lbj + j == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + i >= 0 && -1 + lbj - i >= 0 && -2 + N - lbj >= 0 && ubi - i >= 0)) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && ubi - lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0 && -1 - lbi + lbj >= 0 && -2 + N - lbj >= 0 && lbj >= 0) )
    {
        return (((1 - lbi) + lbj)) ;
    }
    if(((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + ubi - ubj >= 0) || (-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) || (-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + M - ubj >= 0) || (-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0) || (-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -lbj + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -1 + M - lbj >= 0) || (-ubi + j == 0 && -lbi + i == 0 && -1 - ubi + k == 0 && -ubi + ubj == 0 && -ubi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0)) )
    {
        return (((1 - lbj) + j)) ;
    }
    if(((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - ubi >= 0 && -1 - lbi + ubj >= 0 && -1 + ubi - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - lbi + ubj >= 0 && -ubi + ubj >= 0 && -1 + M - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 + M - ubi >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && -1 + M - lbi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + ubj == 0 && -lbi + lbj == 0 && -lbi + ubi == 0 && -101 + M >= 0 && -1 + N - M >= 0 && lbi >= 0 && -1 + M - lbi >= 0)) )
    {
        return (((1 - i) + j)) ;
    }
    if(((-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && -1 + ubi - ubj >= 0) || (-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) || (-lbj + j == 0 && -lbi + i == 0 && -1 - lbj + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -1 - ubi + lbj >= 0 && -lbj + ubj >= 0 && -2 + N - ubj >= 0)) )
    {
        return (((1 - lbj) + j)) ;
    }
    if(((-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -2 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -2 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + ubi - ubj >= 0) || (-lbi + j == 0 && -lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && -11 + N >= 0 && -N + M >= 0 && -101 + M >= 0 && lbi >= 0 && -lbi + ubi >= 0 && -ubi + ubj >= 0 && -2 + N - ubj >= 0)) )
    {
        return (((1 - i) + j)) ;
    }
    fprintf(stderr,"Error k_Ranking: no corresponding domain: (k,i,j,N,M,lbi,ubi,lbj,ubj) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",k,i,j,N,M,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ranking */

/************************************** k_trahrhe_k **************************************/
static inline long int k_trahrhe_k(long int pc,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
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
