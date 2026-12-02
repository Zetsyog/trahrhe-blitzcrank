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
