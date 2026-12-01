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
    if((j == 0 && i == 0 && M - k >= 0 && -1 + N >= 0 && k >= 0) )
    {
        return ((1 + k)) ;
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

    upper_bound = N - 1;
    fixed_upper_bound = N - 1;

	while (i+1 < upper_bound)
	{
		m = (i + upper_bound)/2;

    j = 0;
    k = 0;

		rank = i_Ranking(m, j, k, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = 0;
    k = 0;
		rank = i_Ranking(m, j, k, N, M);
		if (rank<=pc) i++;
	}
	return i;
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
    if((lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0 && -lbi + i >= 0 && j >= 0) )
    {
        return ((((((2 + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((1 + M) + (2 + 2 * M) * ubi) * j + (-1 - M) * j*j) + (2 + 2 * M) * i) + 2 * k))/2) ;
    }
    if((-j + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0 && k >= 0 && M - k >= 0 && j >= 0) )
    {
        return (((((2 + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + ((3 + 3 * M) + (2 + 2 * M) * ubi) * j + (-1 - M) * j*j) + 2 * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0 && lbi >= 0 && -j + i >= 0) )
    {
        return (((((1 + (-1 - M) * lbi) + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if((-1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + j >= 0 && 1 + lbi - j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0 && lbi >= 0 && -lbi + i >= 0) )
    {
        return ((((1 + ((-1 - M) * lbi + (1 + M) * ubi) * j) + (1 + M) * i) + k)) ;
    }
    if(((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && k >= 0 && M - k >= 0 && lbi >= 0) || (-j + i == 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + j >= 0 && ubi - j >= 0 && 1 + lbi - j >= 0 && k >= 0 && M - k >= 0 && lbi >= 0)) )
    {
        return (((1 + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * j) + k)) ;
    }
    if((j == 0 && -1 + lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0 && i >= 0) )
    {
        return ((((1 + (-1 - M) * lbi) + (1 + M) * i) + k)) ;
    }
    if((j == 0 && lbi == 0 && -1 + N - ubi >= 0 && -1 + i >= 0 && ubi - i >= 0 && k >= 0 && M - k >= 0) )
    {
        return (((1 + (1 + M) * i) + k)) ;
    }
    if(((-lbi + i == 0 && j == 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && k >= 0 && M - k >= 0) || (i == 0 && j == 0 && lbi == 0 && -1 + N - ubi >= 0 && M - k >= 0 && ubi >= 0 && k >= 0)) )
    {
        return ((1 + k)) ;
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

    j = 0;

    upper_bound = ubi;
    fixed_upper_bound = ubi;

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;

    if(lbi >= m ){
        i =  lbi ;
    }else{
        i =  m;
}
    k = 0;

		rank = j_Ranking(m, i, k, N, M, lbi, ubi);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    if(lbi >= m ){
        i =  lbi ;
    }else{
        i =  m;
}
    k = 0;
		rank = j_Ranking(m, i, k, N, M, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
/******************************** k_Ehrhart Polynomials ********************************/
static inline long int k_Ehrhart(long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && M >= 0 && lbj >= 0 && -1 + N - ubi >= 0) )
    {
        return (((((2 + 2 * M) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && M >= 0 && -1 + N - ubj >= 0 && lbj >= 0) )
    {
        return ((((((2 + 2 * M) + (2 + 2 * M) * ubi) + ((-3 - 3 * M) + (-2 - 2 * M) * ubi) * lbj + (1 + M) * lbj*lbj) + ((1 + M) + (2 + 2 * M) * ubi) * ubj + (-1 - M) * ubj*ubj))/2) ;
    }
    if((-lbi + ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0) )
    {
        return ((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (3 + 3 * M) * ubi + (1 + M) * ubi*ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && M >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 + 2 * M) + (-1 - M) * lbi + (-1 - M) * lbi*lbi) + (2 + 2 * M) * ubi) + (((-2 - 2 * M) + (2 + 2 * M) * lbi) + (-2 - 2 * M) * ubi) * lbj) + ((1 + M) + (2 + 2 * M) * ubi) * ubj + (-1 - M) * ubj*ubj))/2) ;
    }
    if((-lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0 && -1 + lbi - ubj >= 0 && M >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) + (((-1 - M) + (1 + M) * lbi) + (-1 - M) * ubi) * lbj) + (((1 + M) + (-1 - M) * lbi) + (1 + M) * ubi) * ubj)) ;
    }
    fprintf(stderr,"Error k_Ehrhart: no corresponding domain: (,N,M,lbi,ubi,lbj,ubj) = (,%ld,%ld,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ehrhart */

/**************** k_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int k_Ehrhart_max(long int N,long int M)
{
    if((-2 + N >= 0 && M >= 0) )
    {
        return ((1 + M)) ;
    }
    if((-1 + N == 0 && M >= 0) )
    {
        return ((1 + M)) ;
    }
    fprintf(stderr,"Error k_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end k_Ehrhart_max */

/******************************** k_Ranking Polynomials ********************************/
static inline long int k_Ranking(long int k,long int i,long int j,long int N,long int M,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + k >= 0 && M - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && lbj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0 && lbj >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 + N - ubj >= 0 && ubi - lbj >= 0 && lbj >= 0) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((2 - 2 * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + i >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + ubj >= 0 && -1 + N - ubi >= 0 && lbj >= 0) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if((lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((2 - 2 * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && M - k >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && lbi - j >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((1 - lbj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if((k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && lbj >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if(((k == 0 && M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + i >= 0) || (k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0 && lbj >= 0)) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if(((k == 0 && M >= 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) || (k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0)) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if(((-lbi + i == 0 && k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -lbj + j >= 0) || (-lbi + i == 0 && k == 0 && M >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) || (-lbi + i == 0 && k == 0 && M >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -lbj + j >= 0 && lbi - j >= 0) || (-lbj + j == 0 && -lbj + i == 0 && k == 0 && M >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) || (-lbj + j == 0 && -lbj + i == 0 && k == 0 && M >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0)) )
    {
        return (((1 - lbj) + j)) ;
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

    k = 0;

    upper_bound = M;
    fixed_upper_bound = M;

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;

    if(lbi >= lbj ){
        i =  lbi ;
    }else{
        i =  lbj;
}
    j = lbj;

		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

    if(lbi >= lbj ){
        i =  lbi ;
    }else{
        i =  lbj;
}
    j = lbj;
		rank = k_Ranking(m, i, j, N, M, lbi, ubi, lbj, ubj);
		if (rank<=pc) k++;
	}
	return k;
}
