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
    if((-1 + N >= 0 && -1 + M >= 0) )
    {
        return (N * M) ;
    }
    fprintf(stderr,"Error i_Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end i_Ehrhart */

/******************************** i_Ranking Polynomials ********************************/
static inline long int i_Ranking(long int i,long int j,long int N,long int M)
{
    if((-1 + i >= 0 && -1 + N - i >= 0 && j >= 0 && -1 + M - j >= 0) )
    {
        return (((1 + M * i) + j)) ;
    }
    if((i == 0 && -1 + M - j >= 0 && -1 + N >= 0 && j >= 0) )
    {
        return ((1 + j)) ;
    }
    fprintf(stderr,"Error i_Ranking: no corresponding domain: (i,j,N,M) = (%ld,%ld,%ld,%ld)\n",i,j,N,M);
    exit(1);
}  /* end i_Ranking */

/************************************** i_trahrhe_i **************************************/
static inline long int i_trahrhe_i(long int pc,long int N,long int M)
{
	long int i, j;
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

		rank = i_Ranking(m, j, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = 0;
		rank = i_Ranking(m, j, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
/******************************** j_Ehrhart Polynomials ********************************/
static inline long int j_Ehrhart(long int N,long int M,long int lbi,long int ubi)
{
    if((lbi >= 0 && -lbi + ubi >= 0 && -1 + N - ubi >= 0 && -1 + M >= 0) )
    {
        return (((M + -M * lbi) + M * ubi)) ;
    }
    fprintf(stderr,"Error j_Ehrhart: no corresponding domain: (,N,M,lbi,ubi) = (,%ld,%ld,%ld,%ld)\n",N,M,lbi,ubi);
    exit(1);
}  /* end j_Ehrhart */

/**************** j_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int j_Ehrhart_max(long int N,long int M)
{
    if((-1 + N >= 0 && -1 + M >= 0) )
    {
        return (M) ;
    }
    fprintf(stderr,"Error j_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end j_Ehrhart_max */

/******************************** j_Ranking Polynomials ********************************/
static inline long int j_Ranking(long int j,long int i,long int N,long int M,long int lbi,long int ubi)
{
    if((lbi >= 0 && -1 + N - ubi >= 0 && -1 + j >= 0 && -1 + M - j >= 0 && -lbi + i >= 0 && ubi - i >= 0) )
    {
        return ((((1 - lbi) + ((1 - lbi) + ubi) * j) + i)) ;
    }
    if((j == 0 && lbi >= 0 && -1 + N - ubi >= 0 && ubi - i >= 0 && -1 + M >= 0 && -lbi + i >= 0) )
    {
        return (((1 - lbi) + i)) ;
    }
    fprintf(stderr,"Error j_Ranking: no corresponding domain: (j,i,N,M,lbi,ubi) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",j,i,N,M,lbi,ubi);
    exit(1);
}  /* end j_Ranking */

/************************************** j_trahrhe_j **************************************/
static inline long int j_trahrhe_j(long int pc,long int N,long int M,long int lbi,long int ubi)
{
	long int j, i;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = 0;

    upper_bound = M - 1;
    fixed_upper_bound = M - 1;

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;

    i = lbi;

		rank = j_Ranking(m, i, N, M, lbi, ubi);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

    i = lbi;
		rank = j_Ranking(m, i, N, M, lbi, ubi);
		if (rank<=pc) j++;
	}
	return j;
}
