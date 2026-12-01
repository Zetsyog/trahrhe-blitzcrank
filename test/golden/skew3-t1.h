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

/******************************** x_Ehrhart Polynomials ********************************/
static inline long int x_Ehrhart()
{
    return 9950;
}
/******************************** x_Ranking Polynomials ********************************/
static inline long int x_Ranking(long int x,long int y,long int z)
{
    if((-1 + x >= 0 && 19 - x >= 0 && -2 - x + 2*y >= 0 && 50 + x - 2*y >= 0 && -x + 2*z >= 0 && 38 + x - 2*z >= 0) )
    {
        return (((((1 + 499 * x + x*x) + (20 - x) * y) + z) + ((-24 - 3 * x) + 2 * y) * floord(x, 2) + 2 * floord(x, 2)*floord(x, 2))) ;
    }
    if((-1 + x >= 0 && 19 - x >= 0 && -x + 2*y >= 0 && 1 + x - 2*y >= 0 && -x + 2*z >= 0 && 38 + x - 2*z >= 0) )
    {
        return ((((1 + 475 * x) + 44 * y) + z)) ;
    }
    if((x == 0 && -1 + y >= 0 && 25 - y >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((1 + 20 * y) + z)) ;
    }
    if((y == 0 && x == 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((1 - x) + z) + floord(x, 2))) ;
    }
    fprintf(stderr,"Error x_Ranking: no corresponding domain: (x,y,z) = (%ld,%ld,%ld)\n",x,y,z);
    exit(1);
}  /* end x_Ranking */

/************************************** x_trahrhe_x **************************************/
static inline long int x_trahrhe_x(long int pc)
{
	long int x, y, z;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    x = 0;

    upper_bound = 19;
    fixed_upper_bound = 19;

	while (x+1 < upper_bound)
	{
		m = (x + upper_bound)/2;

    y = (m + 1) / 2;
    z = (m + 1) / 2;

		rank = x_Ranking(m, y, z);

		if (rank <= pc) {
			x = m;
		} else {
			upper_bound = m;
		}
	}
	if (x+1==fixed_upper_bound) {
		m=x+1;

    y = (m + 1) / 2;
    z = (m + 1) / 2;
		rank = x_Ranking(m, y, z);
		if (rank<=pc) x++;
	}
	return x;
}
