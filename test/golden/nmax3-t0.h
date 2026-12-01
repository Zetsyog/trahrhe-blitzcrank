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
static inline long int Ehrhart(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ;
    }
    fprintf(stderr,"Error Ehrhart: no corresponding domain: (,NMAX) = (,%ld)\n",NMAX);
    exit(1);
}  /* end Ehrhart */

/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int t1,long int t2,long int t3,long int NMAX)
{
    if((-1 + t1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((((2 + (-2 + NMAX + 2 * NMAX*NMAX) * t1 + -NMAX * t1*t1) + (2 * NMAX - 2 * t1) * t2) + 2 * t3))/2) ;
    }
    if((t2 == 0 && -1 + t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -1 + NMAX >= 0) )
    {
        return ((((2 + (-2 + NMAX + 2 * NMAX*NMAX) * t1 + -NMAX * t1*t1) + 2 * t3))/2) ;
    }
    if((t1 == 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((1 + NMAX * t2) + t3)) ;
    }
    if((t2 == 0 && t1 == 0 && -1 + NMAX - t3 >= 0 && -1 + NMAX >= 0 && t3 >= 0) )
    {
        return (((1 - t1) + t3)) ;
    }
    fprintf(stderr,"Error Ranking: no corresponding domain: (t1,t2,t3,NMAX) = (%ld,%ld,%ld,%ld)\n",t1,t2,t3,NMAX);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_t1 **************************************/
static inline long int trahrhe_t1(long int pc,long int NMAX)
{
	long int t1, t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t1 = 0;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t1+1 < upper_bound)
	{
		m = (t1 + upper_bound)/2;

    t2 = 0;
    t3 = m;

		rank = Ranking(m, t2, t3, NMAX);

		if (rank <= pc) {
			t1 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t1+1==fixed_upper_bound) {
		m=t1+1;

    t2 = 0;
    t3 = m;
		rank = Ranking(m, t2, t3, NMAX);
		if (rank<=pc) t1++;
	}
	return t1;
}
/************************************** trahrhe_t2 **************************************/
static inline long int trahrhe_t2(long int pc,long int t1,long int NMAX)
{
	long int t2, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    t3 = t1;

		rank = Ranking(t1, m, t3, NMAX);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    t3 = t1;
		rank = Ranking(t1, t2+1, t3, NMAX);
		if (rank<=pc) t2++;
	}
	return t2;
}
/************************************** trahrhe_t3 **************************************/
static inline long int trahrhe_t3(long int pc,long int t1,long int t2,long int NMAX)
{
	long int t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t3 = t1;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t3+1 < upper_bound)
	{
		m = (t3 + upper_bound)/2;


		rank = Ranking(t1, t2, m, NMAX);

		if (rank <= pc) {
			t3 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t3+1==fixed_upper_bound) {
		m=t3+1;

		rank = Ranking(t1, t2, t3+1, NMAX);
		if (rank<=pc) t3++;
	}
	return t3;
}
