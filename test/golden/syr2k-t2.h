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

/******************************** t1_Ehrhart Polynomials ********************************/
static inline long int t1_Ehrhart(long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_M >= 0 && -1 + _PB_N >= 0) )
    {
        return (((_PB_N + _PB_N*_PB_N))/2) ;
    }
    fprintf(stderr,"Error t1_Ehrhart: no corresponding domain: (,_PB_N,_PB_M) = (,%ld,%ld)\n",_PB_N,_PB_M);
    exit(1);
}  /* end t1_Ehrhart */

/******************************** t1_Ranking Polynomials ********************************/
static inline long int t1_Ranking(long int t1,long int t2,long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_M >= 0 && -1 + t1 >= 0 && -1 + _PB_N - t1 >= 0 && t2 >= 0 && t1 - t2 >= 0) )
    {
        return ((((2 + t1 + t1*t1) + 2 * t2))/2) ;
    }
    if((-1 + _PB_M >= 0 && -1 + _PB_N - t1 >= 0 && t2 >= 0 && t1 - t2 >= 0 && -t1 >= 0) )
    {
        return ((1 + t2)) ;
    }
    fprintf(stderr,"Error t1_Ranking: no corresponding domain: (t1,t2,_PB_N,_PB_M) = (%ld,%ld,%ld,%ld)\n",t1,t2,_PB_N,_PB_M);
    exit(1);
}  /* end t1_Ranking */

/************************************** t1_trahrhe_t1 **************************************/
static inline long int t1_trahrhe_t1(long int pc,long int _PB_N,long int _PB_M)
{
	long int t1, t2;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t1 = 0;

    upper_bound = _PB_N - 1;
    fixed_upper_bound = _PB_N - 1;

	while (t1+1 < upper_bound)
	{
		m = (t1 + upper_bound)/2;

    t2 = 0;

		rank = t1_Ranking(m, t2, _PB_N, _PB_M);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    t2 = 0;
		rank = t1_Ranking(m, t2, _PB_N, _PB_M);
		if (rank<=pc) t1++;
	}
	return t1;
}
/******************************** t2_Ehrhart Polynomials ********************************/
static inline long int t2_Ehrhart(long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
    if((-1 + _PB_M >= 0 && -lbt1 + ubt1 >= 0 && lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0) )
    {
        return ((((2 - lbt1 - lbt1*lbt1) + 3 * ubt1 + ubt1*ubt1))/2) ;
    }
    fprintf(stderr,"Error t2_Ehrhart: no corresponding domain: (,_PB_N,_PB_M,lbt1,ubt1) = (,%ld,%ld,%ld,%ld)\n",_PB_N,_PB_M,lbt1,ubt1);
    exit(1);
}  /* end t2_Ehrhart */

/**************** t2_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t2_Ehrhart_max(long int _PB_N,long int _PB_M)
{
    if((-1 + _PB_N >= 0 && -1 + _PB_M >= 0) )
    {
        return (_PB_N) ;
    }
    fprintf(stderr,"Error t2_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t2_Ehrhart_max */

/******************************** t2_Ranking Polynomials ********************************/
static inline long int t2_Ranking(long int t2,long int t1,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
    if((-1 + _PB_M >= 0 && lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -2 - lbt1 + t2 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return (((((2 - lbt1 - lbt1*lbt1) + (1 + 2 * ubt1) * t2 - t2*t2) + 2 * t1))/2) ;
    }
    if((-1 + _PB_M >= 0 && -1 + _PB_N - ubt1 >= 0 && -1 + t2 >= 0 && -1 + lbt1 - t2 >= 0 && -lbt1 + t1 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0) )
    {
        return ((((1 - lbt1) + ((1 - lbt1) + ubt1) * t2) + t1)) ;
    }
    if((-1 + _PB_M >= 0 && -1 + _PB_N - ubt1 >= 0 && -1 + t2 >= 0 && 1 + lbt1 - t2 >= 0 && -lbt1 + t1 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0 && -lbt1 + t2 >= 0 && lbt1 >= 0) )
    {
        return (((1 + (-lbt1 + ubt1) * t2) + t1)) ;
    }
    if((t2 == 0 && -1 + _PB_M >= 0 && -1 + _PB_N - ubt1 >= 0 && ubt1 - t1 >= 0 && -1 + lbt1 >= 0 && -lbt1 + t1 >= 0) )
    {
        return (((1 - lbt1) + t1)) ;
    }
    if((-1 + _PB_M >= 0 && lbt1 >= 0 && -1 + _PB_N - ubt1 >= 0 && -lbt1 + t2 >= 0 && 1 + lbt1 - t2 >= 0 && -t2 + t1 >= 0 && ubt1 - t1 >= 0 && -t2 >= 0) )
    {
        return (((1 - t2) + t1)) ;
    }
    fprintf(stderr,"Error t2_Ranking: no corresponding domain: (t2,t1,_PB_N,_PB_M,lbt1,ubt1) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",t2,t1,_PB_N,_PB_M,lbt1,ubt1);
    exit(1);
}  /* end t2_Ranking */

/************************************** t2_trahrhe_t2 **************************************/
static inline long int t2_trahrhe_t2(long int pc,long int _PB_N,long int _PB_M,long int lbt1,long int ubt1)
{
	long int t2, t1;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = ubt1;
    fixed_upper_bound = ubt1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    if(lbt1 >= m ){
        t1 =  lbt1 ;
    }else{
        t1 =  m;
}

		rank = t2_Ranking(m, t1, _PB_N, _PB_M, lbt1, ubt1);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    if(lbt1 >= m ){
        t1 =  lbt1 ;
    }else{
        t1 =  m;
}
		rank = t2_Ranking(m, t1, _PB_N, _PB_M, lbt1, ubt1);
		if (rank<=pc) t2++;
	}
	return t2;
}
