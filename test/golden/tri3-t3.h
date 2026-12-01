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
static inline long int i_Ehrhart(long int N)
{
    if((-1 + N >= 0) )
    {
        return (((2 * N + 3 * N*N + N*N*N))/6) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N) = (,%ld)\n",N);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int k,long int N)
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
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,k,N) = (%ld,%ld,%ld,%ld)\n",i,j,k,N);
    exit(1);
}  /* end i_Ranking */

/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N)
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

		rank = i_Ranking(m, j, k, N);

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
		rank = i_Ranking(m, j, k, N);
		if (rank<=pc) i++;
	}
	return i;
}
/******************************** j_Ehrhart Polynomials ********************************/
static inline long int j_Ehrhart(long int N,long int lbi,long int ubi)
{
    if((-1 + N - ubi >= 0 && -lbi + ubi >= 0 && lbi >= 0) )
    {
        return ((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi))/6) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,lbi,ubi) = (,%ld,%ld,%ld)\n",N,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N)
{
    if((-1 + N >= 0) )
    {
        return (((N + N*N))/2) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int k,long int N,long int lbi,long int ubi)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0 && -lbi + i >= 0) )
    {
        return ((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + (-1 + 3 * ubi) * j + (-3 + 3 * ubi) * j*j - 2 * j*j*j) + (6 + 6 * j) * i) + 6 * k))/6) ;
    }
    if((-j + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - lbi + j >= 0 && ubi - j >= 0 && k >= 0 && j - k >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + (5 + 3 * ubi) * j + (3 + 3 * ubi) * j*j - 2 * j*j*j) + 6 * k))/6) ;
    }
    if((-1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0 && lbi >= 0 && -j + i >= 0) )
    {
        return ((((((2 - 2 * lbi) + ((1 - 3 * lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + j >= 0 && 1 + lbi - j >= 0 && -1 - j + i >= 0 && ubi - i >= 0 && k >= 0 && j - k >= 0 && lbi >= 0 && -lbi + i >= 0) )
    {
        return (((((2 + ((-1 - lbi) + ubi) * j + ((-1 - lbi) + ubi) * j*j) + (2 + 2 * j) * i) + 2 * k))/2) ;
    }
    if(((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + lbi - j >= 0 && k >= 0 && j - k >= 0 && lbi >= 0) || (-j + i == 0 && -1 + N - ubi >= 0 && -lbi + j >= 0 && -1 + j >= 0 && ubi - j >= 0 && 1 + lbi - j >= 0 && k >= 0 && j - k >= 0 && lbi >= 0)) )
    {
        return ((((2 + ((1 - lbi) + ubi) * j + ((1 - lbi) + ubi) * j*j) + 2 * k))/2) ;
    }
    if((k == 0 && j == 0 && -1 + lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    if((k == 0 && j == 0 && lbi == 0 && -1 + N - ubi >= 0 && -1 + i >= 0 && ubi - i >= 0) )
    {
        return ((1 + i)) ;
    }
    if(((k == 0 && -lbi + i == 0 && j == 0 && -1 + lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0) || (k == 0 && i == 0 && j == 0 && lbi == 0 && -1 + N - ubi >= 0 && ubi >= 0)) )
    {
        return ((1 + k)) ;
    }
    fprintf(stderr,"Error j_Ranking: no corresponding domain: (j,i,k,N,lbi,ubi) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",j,i,k,N,lbi,ubi);
    exit(1);
}  /* end j_Ranking */

/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int lbi,long int ubi)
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

		rank = j_Ranking(m, i, k, N, lbi, ubi);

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
		rank = j_Ranking(m, i, k, N, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
/******************************** k_Ehrhart Polynomials ********************************/
static inline long int k_Ehrhart(long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((-1 + N - ubi >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -lbj + ubj >= 0) )
    {
        return (((((6 + 6 * ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((ubi - ubj >= 0 && -lbi + ubj >= 0 && lbi - lbj >= 0 && lbj >= 0 && -1 + N - ubi >= 0) )
    {
        return ((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 6 * ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (5 + 9 * ubi) * ubj + (-3 + 3 * ubi) * ubj*ubj - 2 * ubj*ubj*ubj))/6) ;
    }
    if((-1 + N - ubj >= 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0) )
    {
        return ((((6 + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj))/6) ;
    }
    if((-1 + N - ubj >= 0 && lbi - lbj >= 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && lbj >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + 11 * ubi + 6 * ubi*ubi + ubi*ubi*ubi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj))/6) ;
    }
    if((-1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -lbi + ubi >= 0 && lbj >= 0 && -lbj + ubj >= 0) )
    {
        return ((((((2 - 2 * lbi) + 2 * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((3 - 3 * lbi) + 3 * ubi) * ubj + ((1 - lbi) + ubi) * ubj*ubj))/2) ;
    }
    fprintf(stderr,"Error k_Ehrhart: no corresponding domain: (,N,lbi,ubi,lbj,ubj) = (,%ld,%ld,%ld,%ld,%ld)\n",N,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ehrhart */

/**************** k_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int k_Ehrhart_max(long int N)
{
    if((-2 + N >= 0) )
    {
        return (N) ;
    }
    if((-1 + N == 0) )
    {
        return (N) ;
    }
    fprintf(stderr,"Error k_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end k_Ehrhart_max */

/******************************** k_Ranking Polynomials ********************************/
static inline long int k_Ranking(long int k,long int i,long int j,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - lbj + k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && lbj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) - 3 * ubj - 3 * ubj*ubj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + ((6 + 6 * ubj) - 6 * k) * i) + 6 * j))/6) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && -1 - k + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0 && lbj >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && ubj - k >= 0 && -lbi + k >= 0 && ubi - k >= 0 && lbj >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + ((11 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && -2 - lbi + k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0 && -lbj + k >= 0) )
    {
        return ((((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) - 3 * ubj - 3 * ubj*ubj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + ((6 + 6 * ubj) - 6 * k) * i) + 6 * j))/6) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && -1 - k + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -lbi + i >= 0 && -lbj + k >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((2 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && -1 + N - ubi >= 0 && lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + k >= 0 && ubj - k >= 0 && lbi >= 0 && -lbj + k >= 0 && ubi - k >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + ((11 + 9 * ubi) + (3 + 6 * ubi) * ubj - 3 * ubj*ubj) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (lbi + (2 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj) + (-2 * lbi + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) - ubj - ubj*ubj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + ((2 + 2 * ubj) - 2 * k) * i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -2 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (2 + lbi - lbi*lbi) * ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -2 - lbj + k >= 0 && -k + j >= 0 && lbi - j >= 0 && lbi >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -1 + N - ubj >= 0) || (-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && lbi >= 0 && -1 + N - ubj >= 0 && -1 - lbi + ubi >= 0)) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 2 * lbi - lbi*lbi) + 3 * ubi) + (1 + 2 * ubi) * ubj - ubj*ubj) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -k + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - 2 * lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + -2 * lbi * ubj) + (((1 - lbi) + 3 * ubi) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k + ((-1 + lbi) - ubi) * k*k) + ((2 + 2 * ubj) - 2 * k) * i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -2 - lbj + k >= 0 && -k + j >= 0 && ubj - j >= 0 && lbi >= 0 && lbi - j >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 3 * lbi) + 3 * ubi) + ((2 - 2 * lbi) + 2 * ubi) * ubj) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 + lbj >= 0 && -lbi + i >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (-1 + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && lbj >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (2 * ubi + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj) + (-2 * lbj + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -2 - lbj + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0 && lbj >= 0) )
    {
        return (((((((2 + 2 * ubi) - 2 * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -1 + lbj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0) )
    {
        return ((((((2 + (-1 + 2 * ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 + N - ubj >= 0 && ubi - lbj >= 0) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if(((-lbj + j == 0 && -lbj + i == 0 && -lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + lbj >= 0 && -1 + N - ubj >= 0 && ubi - lbj >= 0) || (-1 - lbj + j == 0 && -1 - lbj + i == 0 && -1 - lbj + k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -1 - lbj + ubj >= 0 && ubi - ubj >= 0 && -1 + N - ubj >= 0 && -1 + ubi - lbj >= 0 && lbj >= 0)) )
    {
        return (((2 + (((2 + 2 * ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0 && -lbi + i >= 0) )
    {
        return ((((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + lbj >= 0 && -lbi + i >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (-1 + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + (lbi + (2 + 2 * lbi) * ubi) * ubj + (-2 - lbi) * ubj*ubj) + (-2 * lbi + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (2 * ubi + (1 + 2 * ubi) * lbj) * ubj + (-2 - lbj) * ubj*ubj) + (-2 * lbj + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubi - ubj >= 0 && -2 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (2 - 2 * lbi*lbi) * ubi) + ((1 + lbi) + (2 + 2 * lbi) * ubi) * ubj + (-1 - lbi) * ubj*ubj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((((2 - 2 * lbi*lbi) + 2 * ubi) + (-2 + 3 * lbi - lbi*lbi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + ((1 + 2 * ubi) + (1 + 2 * ubi) * lbj) * ubj + (-1 - lbj) * ubj*ubj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -1 + lbj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 2 * ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 + 2 * ubi) * lbj * ubj + -lbj * ubj*ubj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && ubj - j >= 0 && -1 + N - ubj >= 0 && -lbi + ubi >= 0) )
    {
        return (((((2 - 2 * lbj) + ((((2 - lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && -lbj + k == 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + lbj >= 0 && -lbi + ubi >= 0 && -lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && ubj - j >= 0 && -1 + N - ubj >= 0) || (-lbi + i == 0 && -1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + ubj >= 0 && ubi - ubj >= 0 && -1 - lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -1 + N - ubj >= 0) || (-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0 && ubi - ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + ubi >= 0)) )
    {
        return ((((2 + ((((-lbi - lbi*lbi) + 2 * ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) + (1 + 2 * ubi) * ubj - ubj*ubj) * k) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + i >= 0) )
    {
        return ((((((2 + 3 * ubi + ubi*ubi) + (-2 + ubi + ubi*ubi) * lbj + (-1 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0 && -lbi + i >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + lbj >= 0 && -lbi + i >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0) )
    {
        return (((((2 + (-1 + 3 * ubi + ubi*ubi) * lbj + (-2 - 2 * ubi) * lbj*lbj + lbj*lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + j == 0 && -lbj + i == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + ubj >= 0 && -1 + N - ubi >= 0) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if(((-lbj + j == 0 && -lbj + i == 0 && -lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + lbj >= 0 && -1 + N - ubi >= 0 && -lbj + ubj >= 0) || (-1 - lbj + j == 0 && -1 - lbj + i == 0 && -1 - lbj + k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 + ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + ubj >= 0 && -1 + N - ubi >= 0 && lbj >= 0)) )
    {
        return (((2 + ((2 + 3 * ubi + ubi*ubi) + (-3 - 2 * ubi) * lbj + lbj*lbj) * k))/2) ;
    }
    if((-1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0) )
    {
        return ((((((2 - 2 * lbi - lbi*lbi + lbi*lbi*lbi) + (3 + lbi - 2 * lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((-1 - lbj + k == 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - 2 * lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 3 * lbi - lbi*lbi) + ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (-1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbj + k == 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + lbj >= 0 && -lbj + j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && ubj - j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) + ((lbi - lbi*lbi) + 3 * ubi + ubi*ubi) * lbj + ((-2 + 2 * lbi) - 2 * ubi) * lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((2 - 2 * lbj) + (((2 - lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && -lbj + k == 0 && -lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 + lbj >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0) || (-lbi + i == 0 && -1 - lbj + k == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + j >= 0 && lbi - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) || (-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -lbi + lbj == 0 && lbi >= 0 && -1 - lbi + ubi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + ubj >= 0 && -1 + N - ubi >= 0)) )
    {
        return ((((2 + (((-lbi - lbi*lbi) + 3 * ubi + ubi*ubi) + ((-2 + 2 * lbi) - 2 * ubi) * lbj) * k) + 2 * j))/2) ;
    }
    if((-1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-lbj + k == 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 + lbj >= 0 && -lbj + j >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 + N - ubj >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0) )
    {
        return ((((((1 - lbi) + ubi * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (-lbi + ((1 - lbi) + ubi) * lbj) * ubj) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((-1 - lbj + k == 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return (((((((1 - lbi) + ubi) + (-1 + lbi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (((1 - 2 * lbi) + ubi) + ((1 - lbi) + ubi) * lbj) * ubj) + (-lbj + ubj) * i) + j)) ;
    }
    if((-lbi + i == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 + k >= 0 && -1 + lbj - k >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && lbi - j >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((1 - lbj) + ((((1 - lbi) + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if(((-lbi + i == 0 && -lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && -1 + lbj >= 0 && -lbj + j >= 0 && -1 + N - ubj >= 0 && ubj - j >= 0 && lbi >= 0 && lbi - j >= 0) || (-lbi + i == 0 && -1 - lbj + k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && lbi - j >= 0 && -1 + N - ubj >= 0)) )
    {
        return (((1 + (((-lbi + ubi) + ((-1 + lbi) - ubi) * lbj) + ((1 - lbi) + ubi) * ubj) * k) + j)) ;
    }
    if((lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && -1 - k + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + i >= 0) )
    {
        return ((((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (2 + 12 * ubi + 3 * ubi*ubi) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && ubi - k >= 0 && ubj - k >= 0 && -1 + N - ubi >= 0 && lbj >= 0 && -lbi + k >= 0) )
    {
        return ((((6 + (-5 - 3 * ubi) * lbj + (-3 - 3 * ubi) * lbj*lbj + 2 * lbj*lbj*lbj) + (11 + 12 * ubi + 3 * ubi*ubi) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && -1 - k + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -lbj + k >= 0) )
    {
        return (((((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (2 + 12 * ubi + 3 * ubi*ubi) * k + (-3 - 3 * ubi) * k*k + k*k*k) + (3 - 6 * k) * i + 3 * i*i) + 6 * j))/6) ;
    }
    if((-k + j == 0 && -k + i == 0 && lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + k >= 0 && ubi - k >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - k >= 0 && -lbj + k >= 0) )
    {
        return (((((6 - 2 * lbi - 3 * lbi*lbi - lbi*lbi*lbi) + ((-3 + 3 * lbi) - 3 * ubi) * lbj + ((-3 + 3 * lbi) - 3 * ubi) * lbj*lbj) + (11 + 12 * ubi + 3 * ubi*ubi) * k + (-6 - 3 * ubi) * k*k + k*k*k))/6) ;
    }
    if((-1 - lbi + k == 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbi + i >= 0 && ubi - i >= 0 && -1 - lbi + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (3 + 2 * lbi - lbi*lbi) * ubi + (1 + lbi) * ubi*ubi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + (-1 - 2 * lbi) * i + i*i) + 2 * j))/2) ;
    }
    if((lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && lbi - k >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -k + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - lbi*lbi) + 4 * ubi + ubi*ubi) * k + ((-1 + lbi) - ubi) * k*k) + (1 - 2 * k) * i + i*i) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && -lbi + ubi >= 0 && lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -2 - lbj + k >= 0 && -k + j >= 0 && lbi - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) || (-1 - lbi + j == 0 && -1 - lbi + i == 0 && -1 - lbi + k == 0 && -1 - lbi + ubi >= 0 && lbj >= 0 && -1 + lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + ubj >= 0)) )
    {
        return (((((2 + ((-1 + lbi) - ubi) * lbj + ((-1 + lbi) - ubi) * lbj*lbj) + ((1 - 2 * lbi - lbi*lbi) + 4 * ubi + ubi*ubi) * k + ((-1 + lbi) - ubi) * k*k) + 2 * j))/2) ;
    }
    if((k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && i - j >= 0 && -lbi + i >= 0 && -1 + N - ubj >= 0 && -1 + lbj >= 0) )
    {
        return ((((((2 - 3 * lbj + lbj*lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0 && -lbi + i >= 0) )
    {
        return (((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) - ubj - ubj*ubj) + ((2 - 2 * lbj) + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && lbj == 0 && -1 + N - ubi >= 0 && -lbi + i >= 0 && lbi >= 0 && -lbi + ubj >= 0 && -2 - ubj + i >= 0 && ubi - i >= 0 && j >= 0 && ubj - j >= 0 && -1 + N - ubj >= 0 && i - j >= 0) )
    {
        return ((((((2 - lbi - lbi*lbi) - ubj - ubj*ubj) + (2 + 2 * ubj) * i) + 2 * j))/2) ;
    }
    if((k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0 && -1 + N - ubj >= 0) )
    {
        return ((((((1 - lbi) + (-1 + lbi) * lbj) + -lbi * ubj) + ((1 - lbj) + ubj) * i) + j)) ;
    }
    if((k == 0 && lbj == 0 && -1 + N - ubi >= 0 && -1 + N - ubj >= 0 && -1 + lbi - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && j >= 0 && ubj - j >= 0 && lbi >= 0 && i - j >= 0) )
    {
        return (((((1 - lbi) + -lbi * ubj) + (1 + ubj) * i) + j)) ;
    }
    if(((k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbj + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -1 + N - ubi >= 0 && -lbi + i >= 0 && -1 + lbj >= 0) || (k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && ubi - ubj >= 0 && -1 - lbj + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && -lbi + i >= 0 && -1 + lbj >= 0 && -1 + N - ubj >= 0)) )
    {
        return (((((2 - 3 * lbj + lbj*lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if(((k == 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubj - j >= 0) || (k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && -lbj + j >= 0 && i - j >= 0 && ubj - j >= 0 && lbi >= 0 && -1 + N - ubj >= 0)) )
    {
        return ((((((2 - lbi - lbi*lbi) + (-2 + 2 * lbi) * lbj) + (1 - 2 * lbj) * i + i*i) + 2 * j))/2) ;
    }
    if(((k == 0 && lbj == 0 && j >= 0 && lbi >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0 && -1 - lbi + i >= 0 && ubi - i >= 0 && ubj - j >= 0 && i - j >= 0 && -1 + N - ubi >= 0) || (k == 0 && lbj == 0 && -1 + N - ubi >= 0 && -1 + N - ubj >= 0 && lbi >= 0 && ubi - ubj >= 0 && -1 - lbi + i >= 0 && 1 + ubj - i >= 0 && ubi - i >= 0 && j >= 0 && i - j >= 0 && ubj - j >= 0)) )
    {
        return (((((2 - lbi - lbi*lbi) + i + i*i) + 2 * j))/2) ;
    }
    if(((-lbi + i == 0 && k == 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + N - ubj >= 0 && ubi - ubj >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && -lbj + j >= 0 && lbi - j >= 0) || (-lbi + i == 0 && k == 0 && -lbj + j >= 0 && -1 + lbj >= 0 && lbi - lbj >= 0 && -lbi + ubj >= 0 && -1 + N - ubj >= 0 && lbi - j >= 0 && -1 - ubi + ubj >= 0 && -lbi + ubi >= 0) || (-lbi + i == 0 && k == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbj >= 0 && -1 + lbi - ubj >= 0 && -lbj + j >= 0 && ubj - j >= 0) || (-lbj + j == 0 && -lbj + i == 0 && k == 0 && lbi >= 0 && -1 - lbi + lbj >= 0 && ubi - lbj >= 0 && -1 - ubi + ubj >= 0 && -1 + N - ubj >= 0) || (-lbj + j == 0 && -lbj + i == 0 && k == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -1 - lbi + lbj >= 0 && -lbj + ubj >= 0 && ubi - ubj >= 0)) )
    {
        return (((1 - lbj) + j)) ;
    }
    if(((-lbi + i == 0 && k == 0 && lbj == 0 && lbi >= 0 && -1 + N - ubi >= 0 && -lbi + ubj >= 0 && -1 + N - ubj >= 0 && ubi - ubj >= 0 && ubj - j >= 0 && -lbi + ubi >= 0 && j >= 0 && lbi - j >= 0) || (-lbi + i == 0 && k == 0 && lbj == 0 && lbi >= 0 && j >= 0 && -lbi + ubj >= 0 && -1 + N - ubj >= 0 && lbi - j >= 0 && -1 - ubi + ubj >= 0 && -lbi + ubi >= 0) || (-lbi + i == 0 && k == 0 && lbj == 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + lbi - ubj >= 0 && j >= 0 && ubj - j >= 0)) )
    {
        return (((1 - k) + j)) ;
    }
    fprintf(stderr,"Error k_Ranking: no corresponding domain: (k,i,j,N,lbi,ubi,lbj,ubj) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",k,i,j,N,lbi,ubi,lbj,ubj);
    exit(1);
}  /* end k_Ranking */

/************************************** k_trahrhe_k **************************************/
static inline long int k_trahrhe_k(long int pc,long int N,long int lbi,long int ubi,long int lbj,long int ubj)
{
	long int k, i, j;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    k = 0;

    if(ubj >= ubi + 1 ){
        upper_bound =  ubi ;
    }else{
        upper_bound =  ubj;
}
    if(ubj >= ubi + 1 ){
        fixed_upper_bound =  ubi ;
    }else{
        fixed_upper_bound =  ubj;
}

	while (k+1 < upper_bound)
	{
		m = (k + upper_bound)/2;

    if(lbi >= lbj && lbi >= m ){
        i =  lbi ;
    }else{
    if( lbj >= lbi + 1 && lbj >= m ){
        i =  lbj ;
    }else{
        i =  m;
}}
    if(lbj >= m ){
        j =  lbj ;
    }else{
        j =  m;
}

		rank = k_Ranking(m, i, j, N, lbi, ubi, lbj, ubj);

		if (rank <= pc) {
			k = m;
		} else {
			upper_bound = m;
		}
	}
	if (k+1==fixed_upper_bound) {
		m=k+1;

    if(lbi >= lbj && lbi >= m ){
        i =  lbi ;
    }else{
    if( lbj >= lbi + 1 && lbj >= m ){
        i =  lbj ;
    }else{
        i =  m;
}}
    if(lbj >= m ){
        j =  lbj ;
    }else{
        j =  m;
}
		rank = k_Ranking(m, i, j, N, lbi, ubi, lbj, ubj);
		if (rank<=pc) k++;
	}
	return k;
}
