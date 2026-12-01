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
static inline long int t1_Ehrhart(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (((NMAX*NMAX + NMAX*NMAX*NMAX))/2) ;
    }
    fprintf(stderr,"Error t1_Ehrhart: no corresponding domain: (,NMAX) = (,%ld)\n",NMAX);
    exit(1);
}  /* end t1_Ehrhart */

/******************************** t1_Ranking Polynomials ********************************/
static inline long int t1_Ranking(long int t1,long int t2,long int t3,long int NMAX)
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
    fprintf(stderr,"Error t1_Ranking: no corresponding domain: (t1,t2,t3,NMAX) = (%ld,%ld,%ld,%ld)\n",t1,t2,t3,NMAX);
    exit(1);
}  /* end t1_Ranking */

/************************************** t1_trahrhe_t1 **************************************/
static inline long int t1_trahrhe_t1(long int pc,long int NMAX)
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

		rank = t1_Ranking(m, t2, t3, NMAX);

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
		rank = t1_Ranking(m, t2, t3, NMAX);
		if (rank<=pc) t1++;
	}
	return t1;
}
/******************************** t2_Ehrhart Polynomials ********************************/
static inline long int t2_Ehrhart(long int NMAX,long int lbt1,long int ubt1)
{
    if((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + NMAX >= 0) )
    {
        return ((((2 * NMAX*NMAX + (-NMAX - 2 * NMAX*NMAX) * lbt1 + NMAX * lbt1*lbt1) + (-NMAX + 2 * NMAX*NMAX) * ubt1 + -NMAX * ubt1*ubt1))/2) ;
    }
    fprintf(stderr,"Error t2_Ehrhart: no corresponding domain: (,NMAX,lbt1,ubt1) = (,%ld,%ld,%ld)\n",NMAX,lbt1,ubt1);
    exit(1);
}  /* end t2_Ehrhart */

/**************** t2_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t2_Ehrhart_max(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (NMAX*NMAX) ;
    }
    fprintf(stderr,"Error t2_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t2_Ehrhart_max */

/******************************** t2_Ranking Polynomials ********************************/
static inline long int t2_Ranking(long int t2,long int t1,long int t3,long int NMAX,long int lbt1,long int ubt1)
{
    if((lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -1 - lbt1 + t1 >= 0 && ubt1 - t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return ((((((2 + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * t2) + (-1 + 2 * NMAX) * t1 - t1*t1) + 2 * t3))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + t2 >= 0 && -1 + NMAX - t2 >= 0 && -lbt1 + t3 >= 0 && -1 + NMAX - t3 >= 0) )
    {
        return (((((2 - 2 * lbt1) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * t2) + 2 * t3))/2) ;
    }
    if((t2 == 0 && lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 - lbt1 + t1 >= 0 && ubt1 - t1 >= 0 && -t1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -1 + NMAX >= 0) )
    {
        return (((((2 + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * t1 - t1*t1) + 2 * t3))/2) ;
    }
    if((-lbt1 + t1 == 0 && t2 == 0 && lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && -1 + NMAX - t3 >= 0 && -lbt1 + ubt1 >= 0 && -lbt1 + t3 >= 0) )
    {
        return (((1 - t1) + t3)) ;
    }
    fprintf(stderr,"Error t2_Ranking: no corresponding domain: (t2,t1,t3,NMAX,lbt1,ubt1) = (%ld,%ld,%ld,%ld,%ld,%ld)\n",t2,t1,t3,NMAX,lbt1,ubt1);
    exit(1);
}  /* end t2_Ranking */

/************************************** t2_trahrhe_t2 **************************************/
static inline long int t2_trahrhe_t2(long int pc,long int NMAX,long int lbt1,long int ubt1)
{
	long int t2, t1, t3;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t2 = 0;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t2+1 < upper_bound)
	{
		m = (t2 + upper_bound)/2;

    t1 = lbt1;
    t3 = lbt1;

		rank = t2_Ranking(m, t1, t3, NMAX, lbt1, ubt1);

		if (rank <= pc) {
			t2 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t2+1==fixed_upper_bound) {
		m=t2+1;

    t1 = lbt1;
    t3 = lbt1;
		rank = t2_Ranking(m, t1, t3, NMAX, lbt1, ubt1);
		if (rank<=pc) t2++;
	}
	return t2;
}
/******************************** t3_Ehrhart Polynomials ********************************/
static inline long int t3_Ehrhart(long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
    if((lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -lbt2 + ubt2 >= 0) )
    {
        return ((((((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) + ((-2 * NMAX + (1 + 2 * NMAX) * lbt1 - lbt1*lbt1) + (1 - 2 * NMAX) * ubt1 + ubt1*ubt1) * lbt2) + ((2 * NMAX + (-1 - 2 * NMAX) * lbt1 + lbt1*lbt1) + (-1 + 2 * NMAX) * ubt1 - ubt1*ubt1) * ubt2))/2) ;
    }
    fprintf(stderr,"Error t3_Ehrhart: no corresponding domain: (,NMAX,lbt1,ubt1,lbt2,ubt2) = (,%ld,%ld,%ld,%ld,%ld)\n",NMAX,lbt1,ubt1,lbt2,ubt2);
    exit(1);
}  /* end t3_Ehrhart */

/**************** t3_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int t3_Ehrhart_max(long int NMAX)
{
    if((-1 + NMAX >= 0) )
    {
        return (NMAX) ;
    }
    fprintf(stderr,"Error t3_Ehrhart_max: no corresponding domain\n");
    exit(1);
}  /* end t3_Ehrhart_max */

/******************************** t3_Ranking Polynomials ********************************/
static inline long int t3_Ranking(long int t3,long int t1,long int t2,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
    if((lbt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -2 - ubt1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -1 - lbt1 + t1 >= 0 && ubt1 - t1 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0 && t3 - t1 >= 0 && -1 + NMAX - ubt1 >= 0) )
    {
        return (((((((((2 - 3 * lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) + ((-2 + 3 * lbt1 - lbt1*lbt1) + ubt1 + ubt1*ubt1) * lbt2) + ((-3 * lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) * ubt2) + ((((2 - 2 * lbt1) + 2 * ubt1) + ((-2 + 2 * lbt1) - 2 * ubt1) * lbt2) + ((2 - 2 * lbt1) + 2 * ubt1) * ubt2) * t3) + ((2 - 2 * lbt2) + 2 * ubt2) * t1) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -2 - ubt1 + t3 >= 0 && -1 + NMAX - t3 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0 && -lbt1 + t3 >= 0 && -1 + NMAX - ubt1 >= 0) )
    {
        return ((((((((2 - lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) + ((-2 + lbt1 - lbt1*lbt1) + ubt1 + ubt1*ubt1) * lbt2) + ((-lbt1 + lbt1*lbt1) - ubt1 - ubt1*ubt1) * ubt2) + ((((2 - 2 * lbt1) + 2 * ubt1) + ((-2 + 2 * lbt1) - 2 * ubt1) * lbt2) + ((2 - 2 * lbt1) + 2 * ubt1) * ubt2) * t3) + 2 * t2))/2) ;
    }
    if((lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && 1 + ubt1 - t3 >= 0 && -1 + NMAX - t3 >= 0 && -1 - lbt1 + t1 >= 0 && t3 - t1 >= 0 && ubt1 - t1 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0) )
    {
        return ((((((((2 - 3 * lbt1 + lbt1*lbt1) + (-2 + 3 * lbt1 - lbt1*lbt1) * lbt2) + (-3 * lbt1 + lbt1*lbt1) * ubt2) + (((1 - 2 * lbt1) + (-1 + 2 * lbt1) * lbt2) + (1 - 2 * lbt1) * ubt2) * t3 + ((1 - lbt2) + ubt2) * t3*t3) + ((2 - 2 * lbt2) + 2 * ubt2) * t1) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && lbt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && -1 - lbt1 + t3 >= 0 && 1 + ubt1 - t3 >= 0 && -1 + NMAX - t3 >= 0 && -lbt2 + t2 >= 0 && ubt2 - t2 >= 0 && -lbt1 + ubt1 >= 0) )
    {
        return (((((((2 - lbt1 + lbt1*lbt1) + (-2 + lbt1 - lbt1*lbt1) * lbt2) + (-lbt1 + lbt1*lbt1) * ubt2) + (((1 - 2 * lbt1) + (-1 + 2 * lbt1) * lbt2) + (1 - 2 * lbt1) * ubt2) * t3 + ((1 - lbt2) + ubt2) * t3*t3) + 2 * t2))/2) ;
    }
    if((-lbt1 + t1 == 0 && -lbt1 + t3 == 0 && lbt1 >= 0 && -lbt1 + ubt1 >= 0 && -1 + NMAX - ubt1 >= 0 && lbt2 >= 0 && -1 + NMAX - ubt2 >= 0 && ubt2 - t2 >= 0 && -lbt2 + t2 >= 0 && -1 + NMAX - lbt1 >= 0) )
    {
        return (((1 - lbt2) + t2)) ;
    }
    fprintf(stderr,"Error t3_Ranking: no corresponding domain: (t3,t1,t2,NMAX,lbt1,ubt1,lbt2,ubt2) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",t3,t1,t2,NMAX,lbt1,ubt1,lbt2,ubt2);
    exit(1);
}  /* end t3_Ranking */

/************************************** t3_trahrhe_t3 **************************************/
static inline long int t3_trahrhe_t3(long int pc,long int NMAX,long int lbt1,long int ubt1,long int lbt2,long int ubt2)
{
	long int t3, t1, t2;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    t3 = lbt1;

    upper_bound = NMAX - 1;
    fixed_upper_bound = NMAX - 1;

	while (t3+1 < upper_bound)
	{
		m = (t3 + upper_bound)/2;

    t1 = lbt1;
    t2 = lbt2;

		rank = t3_Ranking(m, t1, t2, NMAX, lbt1, ubt1, lbt2, ubt2);

		if (rank <= pc) {
			t3 = m;
		} else {
			upper_bound = m;
		}
	}
	if (t3+1==fixed_upper_bound) {
		m=t3+1;

    t1 = lbt1;
    t2 = lbt2;
		rank = t3_Ranking(m, t1, t2, NMAX, lbt1, ubt1, lbt2, ubt2);
		if (rank<=pc) t3++;
	}
	return t3;
}
