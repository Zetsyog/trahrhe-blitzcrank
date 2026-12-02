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
    return 5428;
}
/******************************** Ranking Polynomials ********************************/
static inline long int Ranking(long int x,long int y,long int z)
{
    if((-16 + x >= 0 && 17 - 2*x + y >= 0 && 51 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 39 + 2*x - y - 2*z >= 0) )
    {
        return ((((((((-27630 + 4188 * x) + 120 * y) + 6 * z) + (61 - 240 * x) * floord(x, 3) + 180 * floord(x, 3)*floord(x, 3) - floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((59 - 240 * x) + 360 * floord(x, 3) + 3 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + (180 - 3 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) + floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((18 - 2*x + y == 0 && -16 + x >= 0 && 26 - x >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((-29844 + 4434 * x) + 6 * z) + (61 - 240 * x) * floord(x, 3) + 180 * floord(x, 3)*floord(x, 3) - floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((59 - 240 * x) + 360 * floord(x, 3) + 3 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + (180 - 3 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) + floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)))/6) ;
    }
    if((-15 + x == 0 && -13 + y >= 0 && 27 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((2965 + 20 * y) + z) + floord(y, 2))) ;
    }
    if((-12 + y == 0 && -15 + x == 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((3211 + z)) ;
    }
    if((-1 + x >= 0 && 11 - x >= 0 && 1 + 2*x - y >= 0 && -3 - 2*x + 3*y >= 0 && -2*x + y + 2*z >= 0 && 39 + 2*x - y - 2*z >= 0) )
    {
        return ((((((((6 + 113 * x - 3 * x*x + 4 * x*x*x) + 120 * y) + 6 * z) + (-55 + 243 * x - 18 * x*x) * floord(x, 3) + (-177 + 27 * x) * floord(x, 3)*floord(x, 3) - 14 * floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((-182 + 255 * x - 18 * x*x) + (-375 + 54 * x) * floord(x, 3) - 39 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + ((-195 + 27 * x) - 42 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) - 13 * floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 + x >= 0 && 11 - x >= 0 && -2*x + 3*y >= 0 && 2 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 39 + 2*x - y - 2*z >= 0) )
    {
        return ((((((6 + 52 * x + 57 * x*x - x*x*x) + (11 + 9 * x + 3 * x*x) * y + (-9 - 6 * x) * y*y + 4 * y*y*y) + 6 * z) + ((170 + 120 * x + 3 * x*x) + (9 + 6 * x) * y - 6 * y*y) * floord(2 + x, 3) + ((-189 - 15 * x) + 3 * y) * floord(2 + x, 3)*floord(2 + x, 3) + 13 * floord(2 + x, 3)*floord(2 + x, 3)*floord(2 + x, 3)))/6) ;
    }
    if((-13 + x >= 0 && 14 - x >= 0 && -3 - 2*x + 3*y >= 0 && 51 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 39 + 2*x - y - 2*z >= 0) )
    {
        return ((((((-6004 + 1171 * x - 40 * x*x + x*x*x) + 40 * y) + 2 * z) + 2 * floord(y, 2)))/2) ;
    }
    if((-13 + x >= 0 && 14 - x >= 0 && -2*x + 3*y >= 0 && 2 + 2*x - 3*y >= 0 && -2*x + y + 2*z >= 0 && 39 + 2*x - y - 2*z >= 0) )
    {
        return ((((-6546 + 1267 * x - 42 * x*x + x*x*x) + 2 * z))/2) ;
    }
    if((-12 + x == 0 && -9 + y >= 0 && 25 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((1989 + 20 * y) + z) + floord(y, 2))) ;
    }
    if((-8 + y == 0 && -12 + x == 0 && -8 + z >= 0 && 27 - z >= 0) )
    {
        return ((2153 + z)) ;
    }
    if((-1 + y == 0 && x == 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((21 + z)) ;
    }
    if((19 - 2*x + y == 0 && -16 + x >= 0 && 26 - x >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((-29964 + 4434 * x) + 6 * z) + (61 - 240 * x) * floord(x, 3) + 180 * floord(x, 3)*floord(x, 3) - floord(x, 3)*floord(x, 3)*floord(x, 3)) + ((59 - 240 * x) + 360 * floord(x, 3) + 3 * floord(x, 3)*floord(x, 3)) * floord(1 + x, 3) + (180 - 3 * floord(x, 3)) * floord(1 + x, 3)*floord(1 + x, 3) + floord(1 + x, 3)*floord(1 + x, 3)*floord(1 + x, 3)))/6) ;
    }
    if((-11 + y == 0 && -15 + x == 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((3191 + z)) ;
    }
    if((y == 0 && x == 0 && z >= 0 && 19 - z >= 0) )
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

    upper_bound = 26;
    fixed_upper_bound = 26;

	while (x+1 < upper_bound)
	{
		m = (x + upper_bound)/2;

    if(m >= 15 ){
        y =  2 * m - 19 ;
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

    if(m >= 15 ){
        y =  2 * m - 19 ;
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

    if(x >= 15 ){
        y =  2 * x - 19 ;
    }else{
        y =  x - x / 3;
}

    if(x <= 11 ){
        upper_bound =  2 * x + 1 ;
    }else{
        upper_bound =  2 * x / 3 + 17;
}
    if(x <= 11 ){
        fixed_upper_bound =  2 * x + 1 ;
    }else{
        fixed_upper_bound =  2 * x / 3 + 17;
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

    if(y + 19 == 2 * x ){
        upper_bound =  28 ;
    }else{
        upper_bound =  x - y + (y + 1) / 2 + 19;
}
    if(y + 19 == 2 * x ){
        fixed_upper_bound =  28 ;
    }else{
        fixed_upper_bound =  x - y + (y + 1) / 2 + 19;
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
