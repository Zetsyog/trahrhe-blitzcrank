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
    return 5202596701;
}
/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int x,long int y,long int z)
{
    if((-1501 + x >= 0 && 1997 - 2*x + y >= 0 && 5199 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 3999 + 2*x - y - 2*z >= 0) )
    {
        return ((((((((-31480407000 + 44771988 * x) + 12000 * y) + 6 * z) + (6001 - 24000 * x) * floord(x, 3) + 18000 * floord(x, 3)*floord(x, 3) - floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((5999 - 24000 * x) + 36000 * floord(x, 3) + 3 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + (18000 - 3 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) + floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((1998 - 2*x + y == 0 && -1501 + x >= 0 && 2798 - x >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((-31504388994 + 44795994 * x) + 6 * z) + (6001 - 24000 * x) * floord(x, 3) + 18000 * floord(x, 3)*floord(x, 3) - floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((5999 - 24000 * x) + 36000 * floord(x, 3) + 3 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + (18000 - 3 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) + floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1003 + y >= 0 && 2733 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((2947262500 + 2000 * y) + z) + floord(y, 2))) ;
    }
    if((-1002 + y == 0 && -1500 + x == 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((2949267001 + z)) ;
    }
    if((-1 + x >= 0 && 1298 - x >= 0 && 1 + 2*x - y >= 0 && -3 - 2*x + 3*y >= 0 && -2*x + y + 2*z >= 0 && 3999 + 2*x - y - 2*z >= 0) )
    {
        return ((((((((6 + 11993 * x - 3 * x*x + 4 * x*x*x) + 12000 * y) + 6 * z) + (-5995 + 24003 * x - 18 * x*x) * floord(x, 3) + (-17997 + 27 * x) * floord(x, 3)*floord(x, 3) - 14 * floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((-18002 + 24015 * x - 18 * x*x) + (-36015 + 54 * x) * floord(x, 3) - 39 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + ((-18015 + 27 * x) - 42 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) - 13 * floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 + x >= 0 && 1298 - x >= 0 && -2*x + 3*y >= 0 && 2 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 3999 + 2*x - y - 2*z >= 0) )
    {
        return ((((((6 + 5992 * x + 5997 * x*x - x*x*x) + (11 + 9 * x + 3 * x*x) * y + (-9 - 6 * x) * y*y + 4 * y*y*y) + 6 * z) + ((17990 + 12000 * x + 3 * x*x) + (9 + 6 * x) * y - 6 * y*y) * floord(2 + x, 3) + ((-18009 - 15 * x) + 3 * y) * floord(2 + x, 3)*floord(2 + x, 3) + 13 * floord(2 + x, 3)*floord(2 + x, 3)*floord(2 + x, 3)))/6) ;
    }
    if((-1300 + x >= 0 && 1499 - x >= 0 && -3 - 2*x + 3*y >= 0 && 5199 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 3999 + 2*x - y - 2*z >= 0) )
    {
        return ((((((((-13504403994 + 20795993 * x - 3 * x*x + 4 * x*x*x) + 12000 * y) + 6 * z) + (6 + 3 * x - 18 * x*x) * floord(x, 3) + (3 + 27 * x) * floord(x, 3)*floord(x, 3) - 15 * floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((-12003 + 15 * x - 18 * x*x) + (-15 + 54 * x) * floord(x, 3) - 36 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + ((-15 + 27 * x) - 45 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) - 12 * floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1300 + x >= 0 && 1499 - x >= 0 && -2*x + 3*y >= 0 && 2 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 3999 + 2*x - y - 2*z >= 0) )
    {
        return ((((((-13504403994 + 20795993 * x - 3 * x*x - 2 * x*x*x) + (12000 + 9 * x + 9 * x*x) * y + (-9 - 18 * x) * y*y + 15 * y*y*y) + 6 * z) + (-11991 + (9 + 18 * x) * y - 36 * y*y) * floord(1 + x, 3) + ((-9 - 18 * x) + 45 * y) * floord(1 + x, 3)*floord(1 + x, 3) - 12 * floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)))/6) ;
    }
    if((-1299 + x == 0 && -867 + y >= 0 && 2599 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return ((((2250732702 + 2000 * y) + z) + floord(y, 2))) ;
    }
    if((-866 + y == 0 && -1299 + x == 0 && -866 + z >= 0 && 2865 - z >= 0) )
    {
        return ((2252465135 + z)) ;
    }
    if((-1 + y == 0 && x == 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((2001 + z)) ;
    }
    if((1999 - 2*x + y == 0 && -1501 + x >= 0 && 2798 - x >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((-31504400994 + 44795994 * x) + 6 * z) + (6001 - 24000 * x) * floord(x, 3) + 18000 * floord(x, 3)*floord(x, 3) - floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((5999 - 24000 * x) + 36000 * floord(x, 3) + 3 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + (18000 - 3 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) + floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)))/6) ;
    }
    if((-1001 + y == 0 && -1500 + x == 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((2949265001 + z)) ;
    }
    if((y == 0 && x == 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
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

    upper_bound = 2798;
    fixed_upper_bound = 2798;

	while (x+1 < upper_bound)
	{
		m = (x + upper_bound)/2;

    if(m >= 1500 ){
        y =  2 * m - 1999 ;
    }else{
        y =  m - m / 3;
}
    z = m - y / 2;

		rank = Ranking(m, y, z);

		if (rank <= pc) {
			x = m;
		} else {
			upper_bound = m;
		}
	}
	if (x+1==fixed_upper_bound) {
		m=x+1;

    if(m >= 1500 ){
        y =  2 * m - 1999 ;
    }else{
        y =  m - m / 3;
}
    z = m - y / 2;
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

    if(x >= 1500 ){
        y =  2 * x - 1999 ;
    }else{
        y =  x - x / 3;
}

    if(x <= 1298 ){
        upper_bound =  2 * x + 1 ;
    }else{
        upper_bound =  2 * x / 3 + 1733;
}
    if(x <= 1298 ){
        fixed_upper_bound =  2 * x + 1 ;
    }else{
        fixed_upper_bound =  2 * x / 3 + 1733;
}

	while (y+1 < upper_bound)
	{
		m = (y + upper_bound)/2;

    z = x - m / 2;

		rank = Ranking(x, m, z);

		if (rank <= pc) {
			y = m;
		} else {
			upper_bound = m;
		}
	}
	if (y+1==fixed_upper_bound) {
		m=y+1;

    z = x - m / 2;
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

    z = x - y / 2;

    if(y + 1999 == 2 * x ){
        upper_bound =  2998 ;
    }else{
        upper_bound =  x - y + (y + 1) / 2 + 1999;
}
    if(y + 1999 == 2 * x ){
        fixed_upper_bound =  2998 ;
    }else{
        fixed_upper_bound =  x - y + (y + 1) / 2 + 1999;
}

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
