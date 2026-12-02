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
static inline long int Ehrhart(long int _PB_TSTEPS,long int _PB_N)
{
    if((-1 + _PB_TSTEPS >= 0 && -3 + _PB_N >= 0) )
    {
        return ((-8 * _PB_TSTEPS + 12 * _PB_TSTEPS * _PB_N + -6 * _PB_TSTEPS * _PB_N*_PB_N + _PB_TSTEPS * _PB_N*_PB_N*_PB_N)) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,_PB_TSTEPS,_PB_N) = (,%ld,%ld)\n",_PB_TSTEPS,_PB_N);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int t0,long int t1,long int t2,long int t3,long int _PB_TSTEPS,long int _PB_N)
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
    fprintf(stderr,"Error Ranking: no corresponding domain: (t0,t1,t2,t3,_PB_TSTEPS,_PB_N) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",t0,t1,t2,t3,_PB_TSTEPS,_PB_N);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_t0 **************************************/
static inline long int trahrhe_t0(long int pc,long int _PB_TSTEPS,long int _PB_N)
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

		rank = Ranking(m, t1, t2, t3, _PB_TSTEPS, _PB_N);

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
		rank = Ranking(m, t1, t2, t3, _PB_TSTEPS, _PB_N);
		if (rank<=pc) t0++;
	}
	return t0;
}
/************************************** trahrhe_t1 **************************************/
static inline long int trahrhe_t1(long int pc,long int t0,long int _PB_TSTEPS,long int _PB_N)
{
	long int t1, t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t1 = 2 * t0 + 2;

    upper_bound = _PB_N + 2 * t0 - 1;
    fixed_upper_bound = _PB_N + 2 * t0 - 1;

	while (t1+1 < upper_bound)
	{
		m = (t1 + upper_bound)/2;

    t2 = 2 * t0 + 2;
    t3 = 2 * t0 + 2;

		rank = Ranking(t0, m, t2, t3, _PB_TSTEPS, _PB_N);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    t2 = 2 * t0 + 2;
    t3 = 2 * t0 + 2;
		rank = Ranking(t0, t1+1, t2, t3, _PB_TSTEPS, _PB_N);
		if (rank<=pc) t1++;
	}
	return t1;
}
/************************************** trahrhe_t2 **************************************/
static inline long int trahrhe_t2(long int pc,long int t0,long int t1,long int _PB_TSTEPS,long int _PB_N)
{
	long int t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 2 * t0 + 2;

    upper_bound = _PB_N + 2 * t0 - 1;
    fixed_upper_bound = _PB_N + 2 * t0 - 1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    t3 = 2 * t0 + 2;

		rank = Ranking(t0, t1, m, t3, _PB_TSTEPS, _PB_N);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    t3 = 2 * t0 + 2;
		rank = Ranking(t0, t1, t2+1, t3, _PB_TSTEPS, _PB_N);
		if (rank<=pc) t2++;
	}
	return t2;
}
/************************************** trahrhe_t3 **************************************/
static inline long int trahrhe_t3(long int pc,long int t0,long int t1,long int t2,long int _PB_TSTEPS,long int _PB_N)
{
	long int t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t3 = 2 * t0 + 2;

    upper_bound = _PB_N + 2 * t0 - 1;
    fixed_upper_bound = _PB_N + 2 * t0 - 1;

	while (t3+1 < upper_bound)
	{
		m = (t3 + upper_bound)/2;


		rank = Ranking(t0, t1, t2, m, _PB_TSTEPS, _PB_N);

		if (rank <= pc) {
			t3 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t3+1==fixed_upper_bound) {
		m=t3+1;

		rank = Ranking(t0, t1, t2, t3+1, _PB_TSTEPS, _PB_N);
		if (rank<=pc) t3++;
	}
	return t3;
}
