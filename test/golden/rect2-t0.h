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
    if((-1 + N >= 0 && -1 + M >= 0) )
    {
        return (N * M) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,N,M) = (,%ld,%ld)\n",N,M);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int i,long int j,long int N,long int M)
{
    if((-1 + i >= 0 && -1 + N - i >= 0 && j >= 0 && -1 + M - j >= 0) )
    {
        return (((1 + M * i) + j)) ;
    }
    if((i == 0 && -1 + M - j >= 0 && -1 + N >= 0 && j >= 0) )
    {
        return ((1 + j)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (i,j,N,M) = (%ld,%ld,%ld,%ld)\n",i,j,N,M);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_i **************************************/
static inline long int trahrhe_i(long int pc,long int N,long int M)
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

		rank = Ranking(m, j, N, M);

		if (rank <= pc) {
			i = m;
		} else {
			upper_bound = m;
		}
	}
	if (i+1==fixed_upper_bound) {
		m=i+1;

    j = 0;
		rank = Ranking(m, j, N, M);
		if (rank<=pc) i++;
	}
	return i;
}
/************************************** trahrhe_j **************************************/
static inline long int trahrhe_j(long int pc,long int i,long int N,long int M)
{
	long int j;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    j = 0;

    upper_bound = M - 1;
    fixed_upper_bound = M - 1;

	while (j+1 < upper_bound)
	{
		m = (j + upper_bound)/2;


		rank = Ranking(i, m, N, M);

		if (rank <= pc) {
			j = m;
		} else {
			upper_bound = m;
		}
	}
	if (j+1==fixed_upper_bound) {
		m=j+1;

		rank = Ranking(i, j+1, N, M);
		if (rank<=pc) j++;
	}
	return j;
}
