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

/******************************** t0_Ehrhart Polynomials ********************************/
static inline long int t0_Ehrhart(long int _PB_TSTEPS,long int _PB_N)
{
    if((-1 + _PB_TSTEPS >= 0 && -3 + _PB_N >= 0) )
    {
        return ((-8 * _PB_TSTEPS + 12 * _PB_TSTEPS * _PB_N + -6 * _PB_TSTEPS * _PB_N*_PB_N + _PB_TSTEPS * _PB_N*_PB_N*_PB_N)) ;
    }
    fprintf(stderr,"Error t0_Ehrhart: no corresponding domain: (,_PB_TSTEPS,_PB_N) = (,%ld,%ld)\n",_PB_TSTEPS,_PB_N);
    exit(1);
}  /* end t0_Ehrhart */

/******************************** t0_Ranking Polynomials ********************************/
static inline long int t0_Ranking(long int t0,long int t1,long int t2,long int t3,long int _PB_TSTEPS,long int _PB_N)
{
    if((-2 + t0 >= 0 && _PB_TSTEPS - t0 >= 0 && -3 - 2*t0 + t1 >= 0 && -1 + _PB_N + 2*t0 - t1 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0) )
    {
        return ((((((3 - 6 * _PB_N + 4 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) + (-14 + 18 * _PB_N - 8 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) * t0) + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -2 + t0 >= 0 && _PB_TSTEPS - t0 >= 0 && -3 - 2*t0 + t1 >= 0 && -1 + _PB_N + 2*t0 - t1 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0) )
    {
        return (((((-1 - 4 * _PB_N + 4 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) + (-18 + 20 * _PB_N - 8 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) * t0) + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1) + t3)) ;
    }
    if((-2 - 2*t0 + t1 == 0 && -2 + t0 >= 0 && _PB_TSTEPS - t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0) )
    {
        return (((((11 - 14 * _PB_N + 6 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) + (-6 + 10 * _PB_N - 6 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) * t0) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -2 - 2*t0 + t1 == 0 && -2 + t0 >= 0 && _PB_TSTEPS - t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0) )
    {
        return ((((7 - 12 * _PB_N + 6 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) + (-10 + 12 * _PB_N - 6 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) * t0) + t3)) ;
    }
    if((-1 + t0 == 0 && -1 + _PB_TSTEPS >= 0 && -5 + t1 >= 0 && 1 + _PB_N - t1 >= 0 && -5 + t2 >= 0 && 1 + _PB_N - t2 >= 0 && -4 + t3 >= 0 && 1 + _PB_N - t3 >= 0) )
    {
        return (((((-11 + 12 * _PB_N - 4 * _PB_N*_PB_N) + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-4 + t2 == 0 && -1 + t0 == 0 && -1 + _PB_TSTEPS >= 0 && -5 + t1 >= 0 && 1 + _PB_N - t1 >= 0 && -4 + t3 >= 0 && 1 + _PB_N - t3 >= 0 && -3 + _PB_N >= 0) )
    {
        return ((((-19 + 16 * _PB_N - 4 * _PB_N*_PB_N) + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1) + t3)) ;
    }
    if((-4 + t1 == 0 && -1 + t0 == 0 && -1 + _PB_TSTEPS >= 0 && -5 + t2 >= 0 && 1 + _PB_N - t2 >= 0 && -4 + t3 >= 0 && 1 + _PB_N - t3 >= 0 && -3 + _PB_N >= 0) )
    {
        return ((((5 - 4 * _PB_N) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-4 + t2 == 0 && -4 + t1 == 0 && -1 + t0 == 0 && -1 + _PB_TSTEPS >= 0 && 1 + _PB_N - t3 >= 0 && -3 + _PB_N >= 0 && -4 + t3 >= 0) )
    {
        return (((-1 - 2 * t0) + t3)) ;
    }
    fprintf(stderr,"Error t0_Ranking: no corresponding domain: (t0,t1,t2,t3,_PB_TSTEPS,_PB_N) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",t0,t1,t2,t3,_PB_TSTEPS,_PB_N);
    exit(1);
}  /* end t0_Ranking */

/************************************** t0_trahrhe_t0 **************************************/
static inline long int t0_trahrhe_t0(long int pc,long int _PB_TSTEPS,long int _PB_N)
{
	long int t0, t1, t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t0 = 1;

    upper_bound = _PB_TSTEPS;
    fixed_upper_bound = _PB_TSTEPS;

	while (t0+1 < upper_bound)
	{
		m = (t0 + upper_bound)/2;

    t1 = 2 * m + 2;
    t2 = 2 * m + 2;
    t3 = 2 * m + 2;

		rank = t0_Ranking(m, t1, t2, t3, _PB_TSTEPS, _PB_N);

		if (rank <= pc) {
			t0 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t0+1==fixed_upper_bound) {
		m=t0+1;

    t1 = 2 * m + 2;
    t2 = 2 * m + 2;
    t3 = 2 * m + 2;
		rank = t0_Ranking(m, t1, t2, t3, _PB_TSTEPS, _PB_N);
		if (rank<=pc) t0++;
	}
	return t0;
}
/******************************** t1_Ehrhart Polynomials ********************************/
static inline long int t1_Ehrhart(long int _PB_TSTEPS,long int _PB_N,long int lbt0,long int ubt0)
{
    if((-3 + _PB_N >= 0 && -1 + lbt0 >= 0 && -lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0) )
    {
        return ((((-8 + 12 * _PB_N - 6 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) + (8 - 12 * _PB_N + 6 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) * lbt0) + (-8 + 12 * _PB_N - 6 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) * ubt0)) ;
    }
    fprintf(stderr,"Error t1_Ehrhart: no corresponding domain: (,_PB_TSTEPS,_PB_N,lbt0,ubt0) = (,%ld,%ld,%ld,%ld)\n",_PB_TSTEPS,_PB_N,lbt0,ubt0);
    exit(1);
}  /* end t1_Ehrhart */

/**************** t1_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t1_Ehrhart_max(long int _PB_TSTEPS,long int _PB_N)
{
    if((-1 + _PB_TSTEPS >= 0 && -3 + _PB_N >= 0) )
    {
        return ((-8 + 12 * _PB_N - 6 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N)) ;
    }
    fprintf(stderr,"Error t1_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t1_Ehrhart_max */

/******************************** t1_Ranking Polynomials ********************************/
static inline long int t1_Ranking(long int t1,long int t0,long int t2,long int t3,long int _PB_TSTEPS,long int _PB_N,long int lbt0,long int ubt0)
{
    if((-1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && -4 - 2*ubt0 + t1 >= 0 && ubt0 - t0 >= 0 && -3 + _PB_N - t1 + 2*t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -2 + t1 - 2*t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return ((((((((((-36 + 60 * _PB_N - 36 * _PB_N*_PB_N + 9 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-48 + 48 * _PB_N - 12 * _PB_N*_PB_N) * ubt0 + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * ubt0*ubt0) + ((4 + 4 * _PB_N - 7 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * ubt0) * t1 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * t1*t1) + (24 - 24 * _PB_N + 4 * _PB_N*_PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(_PB_N + t1, 2)))/4) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && -4 - 2*ubt0 + t1 >= 0 && ubt0 - t0 >= 0 && -3 + _PB_N - t1 + 2*t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && -2 + t1 - 2*t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return (((((((((-52 + 68 * _PB_N - 36 * _PB_N*_PB_N + 9 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-48 + 48 * _PB_N - 12 * _PB_N*_PB_N) * ubt0 + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * ubt0*ubt0) + ((4 + 4 * _PB_N - 7 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * ubt0) * t1 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * t1*t1) + (8 - 16 * _PB_N + 4 * _PB_N*_PB_N) * t0) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(_PB_N + t1, 2)))/4) ;
    }
    if((-1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && -4 - 2*ubt0 + t1 >= 0 && ubt0 - t0 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0 && 2 - _PB_N + t1 - 2*t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -2 + t1 - 2*t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return (((((((((-28 + 44 * _PB_N - 26 * _PB_N*_PB_N + 7 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-48 + 48 * _PB_N - 12 * _PB_N*_PB_N) * ubt0 + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * ubt0*ubt0) + ((4 + 4 * _PB_N - 7 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * ubt0) * t1 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * t1*t1) + (16 - 16 * _PB_N + 2 * _PB_N*_PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3))/4) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && -4 - 2*ubt0 + t1 >= 0 && ubt0 - t0 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0 && 2 - _PB_N + t1 - 2*t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && -2 + t1 - 2*t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return ((((((((-44 + 52 * _PB_N - 26 * _PB_N*_PB_N + 7 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-48 + 48 * _PB_N - 12 * _PB_N*_PB_N) * ubt0 + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * ubt0*ubt0) + ((4 + 4 * _PB_N - 7 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * ubt0) * t1 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * t1*t1) + (-8 * _PB_N + 2 * _PB_N*_PB_N) * t0) + 4 * t3))/4) ;
    }
    if((-_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 + _PB_N + 2*lbt0 - 2*ubt0 >= 0 && -2 - lbt0 + t0 >= 0 && ubt0 - t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -2 + _PB_N + 2*lbt0 - 2*t0 >= 0) )
    {
        return (((((((-9 + 14 * _PB_N - 7 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) + (8 - 12 * _PB_N + 6 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) * lbt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * lbt0*lbt0) + ((-12 + 16 * _PB_N - 7 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) + (8 - 8 * _PB_N + 2 * _PB_N*_PB_N) * lbt0) * ubt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * ubt0*ubt0) + (6 - 6 * _PB_N + _PB_N*_PB_N) * t0) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 + _PB_N + 2*lbt0 - 2*ubt0 >= 0 && -2 - lbt0 + t0 >= 0 && ubt0 - t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && -2 + _PB_N + 2*lbt0 - 2*t0 >= 0) )
    {
        return ((((((-13 + 16 * _PB_N - 7 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) + (8 - 12 * _PB_N + 6 * _PB_N*_PB_N - _PB_N*_PB_N*_PB_N) * lbt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * lbt0*lbt0) + ((-12 + 16 * _PB_N - 7 * _PB_N*_PB_N + _PB_N*_PB_N*_PB_N) + (8 - 8 * _PB_N + 2 * _PB_N*_PB_N) * lbt0) * ubt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * ubt0*ubt0) + (2 - 4 * _PB_N + _PB_N*_PB_N) * t0) + t3)) ;
    }
    if((-1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 - 2*ubt0 + t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -1 - lbt0 + t0 >= 0 && ubt0 - t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -2 + t1 - 2*t0 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0) )
    {
        return ((((((((-5 + 6 * _PB_N - 2 * _PB_N*_PB_N) + (4 - 4 * _PB_N + _PB_N*_PB_N) * lbt0*lbt0) + (-12 + 12 * _PB_N - 3 * _PB_N*_PB_N) * ubt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * ubt0*ubt0) + (((4 - 4 * _PB_N + _PB_N*_PB_N) + (-4 + 4 * _PB_N - _PB_N*_PB_N) * lbt0) + (4 - 4 * _PB_N + _PB_N*_PB_N) * ubt0) * t1) + (6 - 6 * _PB_N + _PB_N*_PB_N) * t0) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 - 2*ubt0 + t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -1 - lbt0 + t0 >= 0 && ubt0 - t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0 && -2 + t1 - 2*t0 >= 0) )
    {
        return (((((((-9 + 8 * _PB_N - 2 * _PB_N*_PB_N) + (4 - 4 * _PB_N + _PB_N*_PB_N) * lbt0*lbt0) + (-12 + 12 * _PB_N - 3 * _PB_N*_PB_N) * ubt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * ubt0*ubt0) + (((4 - 4 * _PB_N + _PB_N*_PB_N) + (-4 + 4 * _PB_N - _PB_N*_PB_N) * lbt0) + (4 - 4 * _PB_N + _PB_N*_PB_N) * ubt0) * t1) + (2 - 4 * _PB_N + _PB_N*_PB_N) * t0) + t3)) ;
    }
    if(((-lbt0 + t0 == 0 && -1 + lbt0 >= 0 && -lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 - 2*ubt0 + t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -3 - 2*lbt0 + t2 >= 0 && -1 + _PB_N + 2*lbt0 - t2 >= 0 && -2 - 2*lbt0 + t3 >= 0 && -1 + _PB_N + 2*lbt0 - t3 >= 0 && -2 - 2*lbt0 + t1 >= 0) || (-1 - lbt0 + t0 == 0 && -_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && -1 - lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 + _PB_N + 2*lbt0 - 2*ubt0 >= 0 && -5 - 2*lbt0 + t2 >= 0 && 1 + _PB_N + 2*lbt0 - t2 >= 0 && -4 - 2*lbt0 + t3 >= 0 && 1 + _PB_N + 2*lbt0 - t3 >= 0 && -4 + _PB_N >= 0)) )
    {
        return ((((((((-5 + 6 * _PB_N - 2 * _PB_N*_PB_N) + (4 - 4 * _PB_N + _PB_N*_PB_N) * lbt0 + (4 - 4 * _PB_N + _PB_N*_PB_N) * lbt0*lbt0) + (-12 + 12 * _PB_N - 3 * _PB_N*_PB_N) * ubt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * ubt0*ubt0) + (((4 - 4 * _PB_N + _PB_N*_PB_N) + (-4 + 4 * _PB_N - _PB_N*_PB_N) * lbt0) + (4 - 4 * _PB_N + _PB_N*_PB_N) * ubt0) * t1) + (2 - 2 * _PB_N) * t0) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if(((-2 - 2*lbt0 + t2 == 0 && -lbt0 + t0 == 0 && -1 + lbt0 >= 0 && -lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 - 2*ubt0 + t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -2 - 2*lbt0 + t3 >= 0 && -1 + _PB_N + 2*lbt0 - t3 >= 0 && -3 + _PB_N >= 0 && -2 - 2*lbt0 + t1 >= 0) || (-4 - 2*lbt0 + t2 == 0 && -1 - lbt0 + t0 == 0 && -_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && -1 - lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -4 + _PB_N + 2*lbt0 - 2*ubt0 >= 0 && -4 - 2*lbt0 + t3 >= 0 && 1 + _PB_N + 2*lbt0 - t3 >= 0 && -4 + _PB_N >= 0)) )
    {
        return (((((((-9 + 8 * _PB_N - 2 * _PB_N*_PB_N) + (4 - 4 * _PB_N + _PB_N*_PB_N) * lbt0 + (4 - 4 * _PB_N + _PB_N*_PB_N) * lbt0*lbt0) + (-12 + 12 * _PB_N - 3 * _PB_N*_PB_N) * ubt0 + (-4 + 4 * _PB_N - _PB_N*_PB_N) * ubt0*ubt0) + (((4 - 4 * _PB_N + _PB_N*_PB_N) + (-4 + 4 * _PB_N - _PB_N*_PB_N) * lbt0) + (4 - 4 * _PB_N + _PB_N*_PB_N) * ubt0) * t1) - 2 * t0) + t3)) ;
    }
    if((-1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -3 + _PB_N - t1 + 2*t0 >= 0 && -2 + t1 - 2*t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && ubt0 - t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return ((((((((((-4 + 28 * _PB_N - 28 * _PB_N*_PB_N + 9 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-16 + 24 * _PB_N - 12 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) * t1) + (24 - 24 * _PB_N + 4 * _PB_N*_PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(_PB_N + t1, 2)))/4) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -3 + _PB_N - t1 + 2*t0 >= 0 && -2 + t1 - 2*t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && ubt0 - t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return (((((((((-20 + 36 * _PB_N - 28 * _PB_N*_PB_N + 9 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-16 + 24 * _PB_N - 12 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) * t1) + (8 - 16 * _PB_N + 4 * _PB_N*_PB_N) * t0) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(_PB_N + t1, 2)))/4) ;
    }
    if((-1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0 && 2 - _PB_N + t1 - 2*t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -2 + t1 - 2*t0 >= 0 && ubt0 - t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return (((((((((4 + 12 * _PB_N - 18 * _PB_N*_PB_N + 7 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-16 + 24 * _PB_N - 12 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) * t1) + (16 - 16 * _PB_N + 2 * _PB_N*_PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)))/4) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 - _PB_N - 2*lbt0 + t1 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0 && 2 - _PB_N + t1 - 2*t0 >= 0 && -2 + t1 - 2*t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && ubt0 - t0 >= 0 && -lbt0 + t0 >= 0) )
    {
        return ((((((((-12 + 20 * _PB_N - 18 * _PB_N*_PB_N + 7 * _PB_N*_PB_N*_PB_N - _PB_N*_PB_N*_PB_N*_PB_N) + (32 - 48 * _PB_N + 24 * _PB_N*_PB_N - 4 * _PB_N*_PB_N*_PB_N) * lbt0) + (-16 + 24 * _PB_N - 12 * _PB_N*_PB_N + 2 * _PB_N*_PB_N*_PB_N) * t1) + (-8 * _PB_N + 2 * _PB_N*_PB_N) * t0) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)))/4) ;
    }
    if((-_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && 3 - _PB_N - 2*lbt0 + 2*ubt0 >= 0 && -2 - lbt0 + t0 >= 0 && -2 + _PB_N + 2*lbt0 - 2*t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && ubt0 - t0 >= 0) )
    {
        return ((((((((-4 + 4 * _PB_N + 4 * _PB_N*_PB_N - 5 * _PB_N*_PB_N*_PB_N + _PB_N*_PB_N*_PB_N*_PB_N) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * lbt0) + (24 - 24 * _PB_N + 4 * _PB_N*_PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(_PB_N + 2*lbt0, 2)))/4) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && 3 - _PB_N - 2*lbt0 + 2*ubt0 >= 0 && -2 - lbt0 + t0 >= 0 && -2 + _PB_N + 2*lbt0 - 2*t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && ubt0 - t0 >= 0) )
    {
        return (((((((-20 + 12 * _PB_N + 4 * _PB_N*_PB_N - 5 * _PB_N*_PB_N*_PB_N + _PB_N*_PB_N*_PB_N*_PB_N) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * lbt0) + (8 - 16 * _PB_N + 4 * _PB_N*_PB_N) * t0) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(_PB_N + 2*lbt0, 2)))/4) ;
    }
    if((-1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -1 - lbt0 + t0 >= 0 && -2 + t1 - 2*t0 >= 0 && -3 - 2*t0 + t2 >= 0 && -1 + _PB_N + 2*t0 - t2 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0 && ubt0 - t0 >= 0) )
    {
        return (((((((((12 - 8 * _PB_N) + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * lbt0*lbt0) + ((-4 + 4 * _PB_N - _PB_N*_PB_N) + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * lbt0) * t1 + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1*t1) + (24 - 24 * _PB_N + 4 * _PB_N*_PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)))/4) ;
    }
    if((-2 - 2*t0 + t2 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -1 - lbt0 + t0 >= 0 && -2 + t1 - 2*t0 >= 0 && -2 - 2*t0 + t3 >= 0 && -1 + _PB_N + 2*t0 - t3 >= 0 && -3 + _PB_N >= 0 && ubt0 - t0 >= 0 && -1 + _PB_N - t1 + 2*t0 >= 0) )
    {
        return (((((((-4 + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * lbt0*lbt0) + ((-4 + 4 * _PB_N - _PB_N*_PB_N) + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * lbt0) * t1 + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1*t1) + (8 - 16 * _PB_N + 4 * _PB_N*_PB_N) * t0) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)))/4) ;
    }
    if(((-lbt0 + t0 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -3 - 2*lbt0 + t1 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -3 - 2*lbt0 + t2 >= 0 && -1 + _PB_N + 2*lbt0 - t2 >= 0 && -2 - 2*lbt0 + t3 >= 0 && -1 + _PB_N + 2*lbt0 - t3 >= 0 && -lbt0 + ubt0 >= 0) || (-1 - lbt0 + t0 == 0 && -_PB_N - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && 3 - _PB_N - 2*lbt0 + 2*ubt0 >= 0 && -5 - 2*lbt0 + t2 >= 0 && 1 + _PB_N + 2*lbt0 - t2 >= 0 && -4 - 2*lbt0 + t3 >= 0 && 1 + _PB_N + 2*lbt0 - t3 >= 0 && -4 + _PB_N >= 0 && -1 - lbt0 + ubt0 >= 0)) )
    {
        return (((((((((12 - 8 * _PB_N) + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * lbt0 + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * lbt0*lbt0) + ((-4 + 4 * _PB_N - _PB_N*_PB_N) + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * lbt0) * t1 + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1*t1) + (8 - 8 * _PB_N) * t0) + (-8 + 4 * _PB_N) * t2) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)))/4) ;
    }
    if(((-2 - 2*lbt0 + t2 == 0 && -lbt0 + t0 == 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -3 - 2*lbt0 + t1 >= 0 && 3 + 2*ubt0 - t1 >= 0 && -1 + _PB_N + 2*lbt0 - t1 >= 0 && -2 - 2*lbt0 + t3 >= 0 && -1 + _PB_N + 2*lbt0 - t3 >= 0 && -3 + _PB_N >= 0 && -lbt0 + ubt0 >= 0) || (-4 - 2*lbt0 + t2 == 0 && -1 - lbt0 + t0 == 0 && -_PB_N - 2*lbt0 + t1 == 0 && -4 + _PB_N >= 0 && -1 + lbt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && 3 - _PB_N - 2*lbt0 + 2*ubt0 >= 0 && -4 - 2*lbt0 + t3 >= 0 && 1 + _PB_N + 2*lbt0 - t3 >= 0 && -1 - lbt0 + ubt0 >= 0)) )
    {
        return (((((((-4 + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * lbt0 + (16 - 16 * _PB_N + 4 * _PB_N*_PB_N) * lbt0*lbt0) + ((-4 + 4 * _PB_N - _PB_N*_PB_N) + (-16 + 16 * _PB_N - 4 * _PB_N*_PB_N) * lbt0) * t1 + (4 - 4 * _PB_N + _PB_N*_PB_N) * t1*t1) - 8 * t0) + 4 * t3) + (-8 + 8 * _PB_N - 2 * _PB_N*_PB_N) * floord(t1, 2)))/4) ;
    }
    if((-lbt0 + t0 == 0 && -2 - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && -lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -3 - 2*lbt0 + t2 >= 0 && -1 + _PB_N + 2*lbt0 - t2 >= 0 && -2 - 2*lbt0 + t3 >= 0 && -1 + _PB_N + 2*lbt0 - t3 >= 0 && -3 + _PB_N >= 0) )
    {
        return (((((3 - 2 * _PB_N) + (2 - 2 * _PB_N) * lbt0) + (-2 + _PB_N) * t2) + t3)) ;
    }
    if((-2 - 2*lbt0 + t2 == 0 && -lbt0 + t0 == 0 && -2 - 2*lbt0 + t1 == 0 && -1 + lbt0 >= 0 && -lbt0 + ubt0 >= 0 && _PB_TSTEPS - ubt0 >= 0 && -1 + _PB_N + 2*lbt0 - t3 >= 0 && -3 + _PB_N >= 0 && -2 - 2*lbt0 + t3 >= 0) )
    {
        return (((-1 - 2 * t0) + t3)) ;
    }
    fprintf(stderr,"Error t1_Ranking: no corresponding domain: (t1,t0,t2,t3,_PB_TSTEPS,_PB_N,lbt0,ubt0) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",t1,t0,t2,t3,_PB_TSTEPS,_PB_N,lbt0,ubt0);
    exit(1);
}  /* end t1_Ranking */

/************************************** t1_trahrhe_t1 **************************************/
static inline long int t1_trahrhe_t1(long int pc,long int _PB_TSTEPS,long int _PB_N,long int lbt0,long int ubt0)
{
	long int t1, t0, t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t1 = 2 * lbt0 + 2;

    upper_bound = _PB_N + 2 * ubt0 - 1;
    fixed_upper_bound = _PB_N + 2 * ubt0 - 1;

	while (t1+1 < upper_bound)
	{
		m = (t1 + upper_bound)/2;

    if(_PB_N + 2 * lbt0 >= m + 1 ){
        t0 =  lbt0 ;
    }else{
        t0 =  -_PB_N + (_PB_N + m) / 2 + 1;
}
    if(_PB_N + 2 * lbt0 >= m + 1 ){
        t2 =  2 * lbt0 + 2 ;
    }else{
        t2 =  ((_PB_N + m + 1) % 2) - _PB_N + m + 3;
}
    if(_PB_N + 2 * lbt0 >= m + 1 ){
        t3 =  2 * lbt0 + 2 ;
    }else{
        t3 =  ((_PB_N + m + 1) % 2) - _PB_N + m + 3;
}

		rank = t1_Ranking(m, t0, t2, t3, _PB_TSTEPS, _PB_N, lbt0, ubt0);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    if(_PB_N + 2 * lbt0 >= m + 1 ){
        t0 =  lbt0 ;
    }else{
        t0 =  -_PB_N + (_PB_N + m) / 2 + 1;
}
    if(_PB_N + 2 * lbt0 >= m + 1 ){
        t2 =  2 * lbt0 + 2 ;
    }else{
        t2 =  ((_PB_N + m + 1) % 2) - _PB_N + m + 3;
}
    if(_PB_N + 2 * lbt0 >= m + 1 ){
        t3 =  2 * lbt0 + 2 ;
    }else{
        t3 =  ((_PB_N + m + 1) % 2) - _PB_N + m + 3;
}
		rank = t1_Ranking(m, t0, t2, t3, _PB_TSTEPS, _PB_N, lbt0, ubt0);
		if (rank<=pc) t1++;
	}
	return t1;
}
