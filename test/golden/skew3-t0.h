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
static inline long int Ehrhart()
{
    return 9950;
}
/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int x,long int y,long int z)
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
    fprintf(stderr,"Error Ranking: no corresponding domain: (x,y,z) = (%ld,%ld,%ld)\n",x,y,z);
    exit(1);
}  /* end Ranking */

/************************************** trahrhe_x **************************************/
static inline long int trahrhe_x(long int pc)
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

    y = m - m / 2;
    z = m - m / 2;

		rank = Ranking(m, y, z);

		if (rank <= pc) {
			x = m;
		} else {
			upper_bound = m;
		}
	}
	if (x+1==fixed_upper_bound) {
		m=x+1;

    y = m - m / 2;
    z = m - m / 2;
		rank = Ranking(m, y, z);
		if (rank<=pc) x++;
	}
	return x;
}
/************************************** trahrhe_y **************************************/
static inline long int trahrhe_y(long int pc,long int x)
{
	long int y, z;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    y = x - x / 2;

    upper_bound = x / 2 + 25;
    fixed_upper_bound = x / 2 + 25;

	while (y+1 < upper_bound)
	{
		m = (y + upper_bound)/2;

    z = x - x / 2;

		rank = Ranking(x, m, z);

		if (rank <= pc) {
			y = m;
		} else {
			upper_bound = m;
		}
	}
	if (y+1==fixed_upper_bound) {
		m=y+1;

    z = x - x / 2;
		rank = Ranking(x, y+1, z);
		if (rank<=pc) y++;
	}
	return y;
}
/************************************** trahrhe_z **************************************/
static inline long int trahrhe_z(long int pc,long int x,long int y)
{
	long int z;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    z = x - x / 2;

    upper_bound = x / 2 + 19;
    fixed_upper_bound = x / 2 + 19;

	while (z+1 < upper_bound)
	{
		m = (z + upper_bound)/2;


		rank = Ranking(x, y, m);

		if (rank <= pc) {
			z = m;
		} else {
			upper_bound = m;
		}
	}
	if (z+1==fixed_upper_bound) {
		m=z+1;

		rank = Ranking(x, y, z+1);
		if (rank<=pc) z++;
	}
	return z;
}
