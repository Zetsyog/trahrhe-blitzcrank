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
    return 5428;
}
/******************************** x_Ranking Polynomials ********************************/
static inline long int x_Ranking(long int x,long int y,long int z)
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

    upper_bound = 26;
    fixed_upper_bound = 26;

	while (x+1 < upper_bound)
	{
		m = (x + upper_bound)/2;

    if(m >= 15 ){
        y =  2 * m - 19 ;
    }else{
        y =  m - (m + 3) / 3 + 1;
}
    if(m >= 15 ){
        z =  10 ;
    }else{
        z =  (m + 2) / 3 + m / 3;
}

		rank = x_Ranking(m, y, z);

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
        y =  m - (m + 3) / 3 + 1;
}
    if(m >= 15 ){
        z =  10 ;
    }else{
        z =  (m + 2) / 3 + m / 3;
}
		rank = x_Ranking(m, y, z);
		if (rank<=pc) x++;
	}
	return x;
}
/******************************** y_Ehrhart Polynomials ********************************/
static inline long int y_Ehrhart(long int lbx,long int ubx)
{
    if((-16 + lbx >= 0 && -lbx + ubx >= 0 && 26 - ubx >= 0) )
    {
        return ((((((((4434 - 4434 * lbx) + 4194 * ubx) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (182 - 240 * ubx) * floord(ubx, 3) + 183 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((178 - 240 * ubx) + 354 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (183 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-15 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0) )
    {
        return (((((-44676 + 4194 * ubx) + (182 - 240 * ubx) * floord(ubx, 3) + 183 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((178 - 240 * ubx) + 354 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (183 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0) )
    {
        return (((((-23880 + 4080 * ubx) + (182 - 240 * ubx) * floord(ubx, 3) + 183 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((178 - 240 * ubx) + 354 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (183 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0) )
    {
        return ((((((((-25476 - 240 * lbx) + 4194 * ubx) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (182 - 240 * ubx) * floord(ubx, 3) + 183 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((178 - 240 * ubx) + 354 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (183 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0) )
    {
        return (((((((-11472 - 2619 * lbx + 27 * lbx*lbx) + 4194 * ubx) + (456 + 48 * lbx - 6 * lbx*lbx) * floord(1 + lbx, 3) + (-150 + 12 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (182 - 240 * ubx) * floord(ubx, 3) + 183 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((178 - 240 * ubx) + 354 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (183 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -27 + ubx >= 0) )
    {
        return (5200) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0) )
    {
        return (((((31200 - 240 * lbx) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0) )
    {
        return ((((15068 - 873 * lbx + 9 * lbx*lbx) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-15 + lbx >= 0 && 26 - lbx >= 0 && -27 + ubx >= 0) )
    {
        return ((((((59400 - 4383 * lbx + 57 * lbx*lbx) + (1 + 3 * lbx - 3 * lbx*lbx) * floord(lbx, 3) + (-3 + 6 * lbx) * floord(lbx, 3)*floord(lbx, 3) - 4 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (5 + 9 * lbx + 3 * lbx*lbx) * floord(1 + lbx, 3) + (-9 - 6 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 4 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (((63 + 126 * lbx) + (-3 + 6 * lbx) * floord(lbx, 3) - 6 * floord(lbx, 3)*floord(lbx, 3)) + (-9 - 6 * lbx) * floord(1 + lbx, 3) + 6 * floord(1 + lbx, 3)*floord(1 + lbx, 3)) * floord(2 + lbx, 3) + ((-183 - 3 * floord(lbx, 3)) + 3 * floord(1 + lbx, 3)) * floord(2 + lbx, 3)*floord(2 + lbx, 3)))/6) ;
    }
    if((-14 + ubx == 0 && -1 - lbx >= 0) )
    {
        return (3200) ;
    }
    if((-1 - lbx >= 0 && -12 + ubx >= 0 && 13 - ubx >= 0) )
    {
        return (((-9516 + 1705 * ubx - 41 * ubx*ubx))/2) ;
    }
    if((-14 + ubx == 0 && lbx >= 0 && 11 - lbx >= 0) )
    {
        return (((((19200 - 240 * lbx) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && -12 + ubx >= 0 && 13 - ubx >= 0) )
    {
        return ((((((-28548 - 240 * lbx) + 5115 * ubx - 123 * ubx*ubx) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && ubx >= 0 && 11 - ubx >= 0) )
    {
        return (((((240 + 300 * ubx + 60 * ubx*ubx) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && -lbx + ubx >= 0 && 11 - ubx >= 0) )
    {
        return (((((((((240 - 60 * lbx - 60 * lbx*lbx) + 300 * ubx + 60 * ubx*ubx) + (1 - 3 * lbx - 3 * lbx*lbx) * floord(lbx, 3) + (3 + 6 * lbx) * floord(lbx, 3)*floord(lbx, 3) - 4 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (-1 + 3 * lbx + 3 * lbx*lbx) * floord(1 + lbx, 3) + (-3 - 6 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 4 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (((-180 - 120 * lbx) + (3 + 6 * lbx) * floord(lbx, 3) - 6 * floord(lbx, 3)*floord(lbx, 3)) + (-3 - 6 * lbx) * floord(1 + lbx, 3) + 6 * floord(1 + lbx, 3)*floord(1 + lbx, 3)) * floord(2 + lbx, 3) + ((180 - 3 * floord(lbx, 3)) + 3 * floord(1 + lbx, 3)) * floord(2 + lbx, 3)*floord(2 + lbx, 3)) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-14 + ubx == 0 && -12 + lbx >= 0 && 14 - lbx >= 0) )
    {
        return (((((10012 - 537 * lbx - 9 * lbx*lbx) + (88 - 32 * lbx + 2 * lbx*lbx) * floord(1 + lbx, 3)) + ((-264 + 18 * lbx) + (50 - 4 * lbx) * floord(1 + lbx, 3)) * floord(2 + lbx, 3)))/2) ;
    }
    if((-12 + lbx >= 0 && -lbx + ubx >= 0 && 13 - ubx >= 0) )
    {
        return ((((((-1504 - 665 * lbx - lbx*lbx) + 863 * ubx + ubx*ubx) + (-64 + 2 * lbx) * floord(2 + lbx, 3)) + (506 - 42 * ubx) * floord(2 + ubx, 3)))/2) ;
    }
    fprintf(stderr,"Error y_Ehrhart: no corresponding domain: (,lbx,ubx) = (,%ld,%ld)\n",lbx,ubx);
    exit(1);
}  /* end y_Ehrhart */

/**************** y_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int y_Ehrhart_max(void)
{
    return 360;
}  /* end y_Ehrhart_max */

/******************************** y_Ranking Polynomials ********************************/
static inline long int y_Ranking(long int y,long int x,long int z,long int lbx,long int ubx)
{
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-2339 + 340 * ubx - 20 * ubx*ubx) + (25 + 20 * ubx) * y - 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((-2339 + 340 * ubx - 20 * ubx*ubx) + (25 + 20 * ubx) * y - 5 * y*y) + 10 * x) + z)) ;
    }
    if((lbx >= 0 && -15 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 17 - 2*ubx + y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-15630 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -15 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 17 - 2*ubx + y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((((((-15630 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 60 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -15 + ubx >= 0 && 9 + lbx - ubx >= 0 && -2 - lbx + x >= 0 && 11 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return ((((((((-15504 - 234 * lbx - 120 * lbx*lbx) + (2394 + 240 * lbx) * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-15630 - 240 * lbx + 120 * lbx*lbx) + 2154 * ubx - 120 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && 10 - lbx >= 0 && -15 + ubx >= 0 && 9 + lbx - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return ((((((((((-15630 - 120 * lbx + 120 * lbx*lbx) + 2154 * ubx - 120 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-899 + 200 * y) + 19 * x) + z) - 19 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((-899 + 200 * y) + z)) ;
    }
    if((lbx >= 0 && 26 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-5964 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -27 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5394 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 26 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((((-5964 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -27 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((((-5394 - 240 * lbx) + 1200 * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -6 + lbx >= 0 && -10 - lbx + ubx >= 0 && 26 - ubx >= 0 && -2 - lbx + x >= 0 && 11 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return (((((((-3564 + 2160 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -6 + lbx >= 0 && -27 + ubx >= 0 && -2 - lbx + x >= 0 && 11 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return (((((((-3108 + 2046 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((26 - ubx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5964 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 60 * floord(y, 2)))/6) ;
    }
    if((-27 + ubx >= 0 && -13 + y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5394 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -6 + lbx >= 0 && 10 - lbx >= 0 && -10 - lbx + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((((-5964 - 120 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 60 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -13 + y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -6 + lbx >= 0 && 10 - lbx >= 0 && -27 + ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((((-5394 - 120 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-2339 + 340 * ubx - 20 * ubx*ubx) + (25 + 20 * ubx) * y - 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-12 + x == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return (((((-2111 + 340 * ubx - 20 * ubx*ubx) + (25 + 20 * ubx) * y - 5 * y*y) + z) - 9 * floord(y, 2))) ;
    }
    if((-24 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 20 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((-4727 + 820 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 20 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((-4499 + 820 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((lbx >= 0 && -15 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-15630 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && lbx >= 0 && -15 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return (((((((((-14262 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -15 + ubx >= 0 && 20 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((((((-29958 - 240 * lbx) + 5034 * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -15 + ubx >= 0 && 20 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((((-28590 - 240 * lbx) + 5034 * ubx - 120 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 10 - lbx >= 0 && -15 + ubx >= 0 && 9 + lbx - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return ((((((((-15504 - 234 * lbx - 120 * lbx*lbx) + (2394 + 240 * lbx) * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -2 - 2*lbx + y == 0 && 10 - lbx >= 0 && -15 + ubx >= 0 && 9 + lbx - ubx >= 0 && -11 + lbx + z >= 0 && 30 - lbx - z >= 0) )
    {
        return (((((((-14136 - 234 * lbx - 120 * lbx*lbx) + (2394 + 240 * lbx) * ubx - 120 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((11 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-15630 - 240 * lbx + 120 * lbx*lbx) + 2154 * ubx - 120 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return (((((((((-14262 - 240 * lbx + 120 * lbx*lbx) + 2154 * ubx - 120 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-24 + y == 0 && -11 + lbx == 0 && -15 + ubx >= 0 && 20 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((-6833 + 839 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -11 + lbx == 0 && -15 + ubx >= 0 && 20 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((-6605 + 839 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((-25 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((-4947 + 840 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if(((-14 + x == 0 && -26 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-12 + x == 0 && -25 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return ((((806 + 340 * ubx - 20 * ubx*ubx) + (-221 + 20 * ubx) * y) + z)) ;
    }
    if((-25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((((((-31278 - 240 * lbx) + 5154 * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-14 + x == 0 && -26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-12 + x == 0 && -25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return ((((((((3240 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (-1326 + 120 * ubx) * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-14 + x == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 25 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) )
    {
        return (((((-1479 + 359 * ubx - 20 * ubx*ubx) + (-240 + 20 * ubx) * y) + z) + floord(y, 2))) ;
    }
    if((-12 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 25 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-1885 + 359 * ubx - 20 * ubx*ubx) + (-220 + 20 * ubx) * y) + 19 * x) + z) + floord(y, 2))) ;
    }
    if(((-14 + x == 0 && -14 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 26 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) || (-13 + x == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 25 - y >= 0 && -26 + y + 2*z >= 0 && 65 - y - 2*z >= 0) || (-12 + x == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 25 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-14 + x == 0 && -26 + y == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-14 + x == 0 && -26 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0)) )
    {
        return (((((((((-8122 + 592 * lbx - 16 * lbx*lbx) + 718 * ubx - 40 * ubx*ubx) + ((40 - 40 * lbx) + 40 * ubx) * y) - 2 * x) + 2 * z) + (-428 + 49 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-26 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 2 * floord(y, 2)))/2) ;
    }
    if((-1 - lbx >= 0 && -13 + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-899 + 200 * y) + 19 * x) + z) - 19 * floord(y, 2))) ;
    }
    if((-12 + x == 0 && -1 - lbx >= 0 && -13 + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((-671 + 200 * y) + z) - 19 * floord(y, 2))) ;
    }
    if((-24 + y == 0 && -1 - lbx >= 0 && -21 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((3673 + 19 * x) + z)) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -1 - lbx >= 0 && -21 + ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((3901 + z)) ;
    }
    if((lbx >= 0 && 26 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-5964 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -27 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5394 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && lbx >= 0 && 26 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return (((((((-4596 - 240 * lbx) + 1200 * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && lbx >= 0 && -27 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((((((-4026 - 240 * lbx) + 1200 * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((-24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -21 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((((22836 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -27 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((((22038 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -21 + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((24204 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -27 + ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((23406 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -6 + lbx >= 0 && 10 - lbx >= 0 && -10 - lbx + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return (((((((-3564 + 2160 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -6 + lbx >= 0 && 10 - lbx >= 0 && -27 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return (((((((-3108 + 2046 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -2 - 2*lbx + y == 0 && -6 + lbx >= 0 && 10 - lbx >= 0 && -10 - lbx + ubx >= 0 && 26 - ubx >= 0 && -11 + lbx + z >= 0 && 30 - lbx - z >= 0) )
    {
        return ((((((-2196 + 2160 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -2 - 2*lbx + y == 0 && -6 + lbx >= 0 && 10 - lbx >= 0 && -27 + ubx >= 0 && -11 + lbx + z >= 0 && 30 - lbx - z >= 0) )
    {
        return ((((((-1740 + 2046 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((11 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5964 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 60 * floord(y, 2)))/6) ;
    }
    if((11 - lbx >= 0 && -27 + ubx >= 0 && -13 + y >= 0 && 1 + 2*lbx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5394 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((((((-4596 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 60 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -13 + y >= 0 && 1 + 2*lbx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((((((-4026 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-24 + y == 0 && -11 + lbx == 0 && -21 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((1966 + 19 * x) + z)) ;
    }
    if((-24 + y == 0 && -11 + lbx == 0 && -27 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((1833 + 19 * x) + z)) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -11 + lbx == 0 && -21 + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((2194 + z)) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -11 + lbx == 0 && -27 + ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((2061 + z)) ;
    }
    if((-25 + y == 0 && -1 - lbx >= 0 && -22 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((3873 + 19 * x) + z)) ;
    }
    if(((-14 + x == 0 && -26 + y == 0 && -1 - lbx >= 0 && -22 + ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-12 + x == 0 && -25 + y == 0 && -1 - lbx >= 0 && -22 + ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((2376 - 56 * y + 5 * y*y) + z)) ;
    }
    if((-25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((((24036 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((((23238 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-14 + x == 0 && -26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-12 + x == 0 && -25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((12204 - 240 * lbx) - 222 * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-14 + x == 0 && -26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-12 + x == 0 && -25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((14256 - 240 * lbx) - 336 * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-14 + x == 0 && -13 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) )
    {
        return ((((132 - 65 * y + 5 * y*y) + z) + 10 * floord(y, 2))) ;
    }
    if((-14 + x == 0 && -13 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) )
    {
        return ((((227 - 65 * y + 5 * y*y) + z) - 9 * floord(y, 2))) ;
    }
    if((-12 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-274 - 45 * y + 5 * y*y) + 19 * x) + z) + 10 * floord(y, 2))) ;
    }
    if((-12 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-179 - 45 * y + 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if(((-14 + x == 0 && -14 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 26 - y >= 0 && -18 + 2*ubx - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) || (-13 + x == 0 && -13 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -26 + y + 2*z >= 0 && 65 - y - 2*z >= 0) || (-12 + x == 0 && -12 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-14 + x == 0 && -26 + y == 0 && -13 + lbx == 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-14 + x == 0 && -26 + y == 0 && -12 + lbx == 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -1 + z >= 0 && 20 - z >= 0)) )
    {
        return ((((((((-4900 + 592 * lbx - 16 * lbx*lbx) + (390 - 40 * lbx) * y + 10 * y*y) - 2 * x) + 2 * z) + (-428 + 49 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-26 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 20 * floord(y, 2)))/2) ;
    }
    if(((-14 + x == 0 && -14 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 26 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) || (-13 + x == 0 && -13 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -26 + y + 2*z >= 0 && 65 - y - 2*z >= 0) || (-12 + x == 0 && -12 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-14 + x == 0 && -26 + y == 0 && -13 + lbx == 0 && -27 + ubx >= 0 && -1 + z >= 0 && 20 - z >= 0) || (-14 + x == 0 && -26 + y == 0 && -12 + lbx == 0 && -27 + ubx >= 0 && -1 + z >= 0 && 20 - z >= 0)) )
    {
        return ((((((((-4710 + 592 * lbx - 16 * lbx*lbx) + (390 - 40 * lbx) * y + 10 * y*y) - 2 * x) + 2 * z) + (-428 + 49 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-26 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 18 * floord(y, 2)))/2) ;
    }
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((-1445 + 296 * y - 5 * y*y) + 19 * x) + z)) ;
    }
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((-1559 + 315 * y - 5 * y*y) + z)) ;
    }
    if((-12 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -7 + x >= 0 && 11 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((((((8436 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((lbx >= 0 && 4 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-11 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -6 + x >= 0 && 11 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0)) )
    {
        return ((((((((-8670 - 240 * lbx) + 1776 * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-6 + x == 0 && -12 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((9120 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((lbx >= 0 && 4 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) || (-5 + x == 0 && -11 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((-9354 - 240 * lbx) + 1890 * y - 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + y == 0 && -5 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -7 + x >= 0 && 11 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((966 + 19 * x) + z)) ;
    }
    if((-12 + y == 0 && -5 + lbx == 0 && -27 + ubx >= 0 && -7 + x >= 0 && 11 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((947 + 19 * x) + z)) ;
    }
    if((-12 + y == 0 && -6 + lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((((((12756 - 1680 * lbx + 120 * lbx*lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-11 + y == 0 && -5 + lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0)) )
    {
        return ((((((((-9030 - 240 * lbx + 120 * lbx*lbx) + (1806 - 120 * lbx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-lbx + x == 0 && -12 + y == 0 && -6 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && 6 - lbx + z >= 0 && 13 + lbx - z >= 0) || (-6 + x == 0 && -12 + y == 0 && -5 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((12756 - 1560 * lbx + 120 * lbx*lbx) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-lbx + x == 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && -11 + y == 0 && -5 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && 5 - lbx + z >= 0 && 14 + lbx - z >= 0) || (-6 + x == 0 && -12 + y == 0 && -5 + lbx == 0 && -27 + ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return ((((((((-9030 - 120 * lbx + 120 * lbx*lbx) + (1806 - 120 * lbx) * y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-198 + 24 * ubx - 16 * ubx*ubx) + (50 + 40 * ubx) * y - 10 * y*y) + 38 * x) + 2 * z) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)) - 18 * floord(y, 2)))/2) ;
    }
    if((-1 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((((-198 + 24 * ubx - 16 * ubx*ubx) + (50 + 40 * ubx) * y - 10 * y*y) + 20 * x) + 2 * z) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)))/2) ;
    }
    if((lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((((-594 - 240 * lbx) + 72 * ubx - 48 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && 11 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((((((-594 - 240 * lbx) + 72 * ubx - 48 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 60 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -2 - lbx + x >= 0 && 11 - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return (((((((((-468 - 234 * lbx - 120 * lbx*lbx) + (312 + 240 * lbx) * ubx - 48 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)))/6) ;
    }
    if((-12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((((-594 - 240 * lbx + 120 * lbx*lbx) + 72 * ubx - 48 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 11 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && 10 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((((((-594 - 120 * lbx + 120 * lbx*lbx) + 72 * ubx - 48 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -9 + y >= 0 && 10 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((96 - 9 * y + 10 * y*y) + 19 * x) + z)) ;
    }
    if((-1 - lbx >= 0 && -9 + y >= 0 && 10 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((1 + 10 * y + 10 * y*y) + z)) ;
    }
    if((lbx >= 0 && 3 - lbx >= 0 && -9 + y >= 0 && 10 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 11 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((576 - 240 * lbx) - 54 * y + 60 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 3 - lbx >= 0 && -9 + y >= 0 && 10 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((((6 - 240 * lbx) + 60 * y + 60 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-10 + y == 0 && -4 + lbx == 0 && -14 + ubx >= 0 && -6 + x >= 0 && 11 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0) )
    {
        return (((706 + 19 * x) + z)) ;
    }
    if((-9 + y >= 0 && 10 - y >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((276 - 240 * lbx + 120 * lbx*lbx) + (-24 - 120 * lbx) * y + 90 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-lbx + x == 0 && 11 - lbx >= 0 && -9 + y >= 0 && 10 - y >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-5 + x == 0 && -10 + y == 0 && -4 + lbx == 0 && -14 + ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return ((((((((276 - 120 * lbx + 120 * lbx*lbx) + (-24 - 120 * lbx) * y + 90 * y*y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-2339 + 340 * ubx - 20 * ubx*ubx) + (25 + 20 * ubx) * y - 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-15 + x == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return (((((-2054 + 340 * ubx - 20 * ubx*ubx) + (25 + 20 * ubx) * y - 5 * y*y) + z) - 9 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-899 + 200 * y) + 19 * x) + z) - 19 * floord(y, 2))) ;
    }
    if((-15 + x == 0 && -1 - lbx >= 0 && -13 + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((-614 + 200 * y) + z) - 19 * floord(y, 2))) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((1672 + z)) ;
    }
    if((lbx >= 0 && -2 - 2*lbx + y >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-15630 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && lbx >= 0 && -15 + ubx >= 0 && -2 - 2*lbx + y >= 0 && 17 - 2*ubx + y >= 0 && 23 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return (((((((((-13920 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 26 - ubx >= 0 && -2 - 2*lbx + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-5964 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -27 + ubx >= 0 && -2 - 2*lbx + y >= 0 && 23 - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5394 - 240 * lbx) + 1200 * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && lbx >= 0 && 26 - ubx >= 0 && -2 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -18 + 2*ubx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return (((((((-4254 - 240 * lbx) + 1200 * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && lbx >= 0 && -27 + ubx >= 0 && -2 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((((((-3684 - 240 * lbx) + 1200 * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && lbx >= 0 && 5 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((10146 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && lbx >= 0 && 5 - lbx >= 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((10032 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((11 - lbx >= 0 && 17 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-15528 - 240 * lbx + 120 * lbx*lbx) + 2154 * ubx - 120 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 114 * x) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return (((((((((-13818 - 240 * lbx + 120 * lbx*lbx) + 2154 * ubx - 120 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((11 - lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5862 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 114 * x) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 60 * floord(y, 2)))/6) ;
    }
    if((11 - lbx >= 0 && -27 + ubx >= 0 && 1 + 2*lbx - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5292 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 114 * x) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((((((-4152 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 60 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -13 + y >= 0 && 1 + 2*lbx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((((((-3582 - 240 * lbx + 120 * lbx*lbx) + (1170 - 120 * lbx) * y + 30 * y*y) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -6 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((14568 - 1680 * lbx + 120 * lbx*lbx) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -6 + lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((14454 - 1680 * lbx + 120 * lbx*lbx) + 6 * z) + (84 - 240 * lbx) * floord(lbx, 3) + 207 * floord(lbx, 3)*floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((143 - 240 * lbx) + 390 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-27 + y == 0 && -1 - lbx >= 0 && 22 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((-5486 + 880 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 22 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((-5201 + 880 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((-27 + y == 0 && -1 - lbx >= 0 && -23 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((4194 + 19 * x) + z)) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -1 - lbx >= 0 && -23 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((4479 + z)) ;
    }
    if((-26 + y == 0 && -1 - lbx >= 0 && 21 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((-5206 + 860 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-1 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -24 + y >= 0 && 25 - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((553 + 340 * ubx - 20 * ubx*ubx) + (-220 + 20 * ubx) * y) + 19 * x) + z)) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((-4921 + 860 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((-15 + x == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && -24 + y >= 0 && 25 - y >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return ((((838 + 340 * ubx - 20 * ubx*ubx) + (-220 + 20 * ubx) * y) + z)) ;
    }
    if((-26 + y == 0 && -1 - lbx >= 0 && -22 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((4034 + 19 * x) + z)) ;
    }
    if((-1 - lbx >= 0 && -24 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -16 + x >= 0 && 21 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((1873 - 45 * y + 5 * y*y) + 19 * x) + z)) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && -1 - lbx >= 0 && -22 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((4319 + z)) ;
    }
    if((-15 + x == 0 && -1 - lbx >= 0 && -24 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((2158 - 45 * y + 5 * y*y) + z)) ;
    }
    if((-1 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 49 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-8339 + 340 * ubx - 20 * ubx*ubx) + (515 + 20 * ubx) * y - 15 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-8564 + 340 * ubx - 20 * ubx*ubx) + (524 + 20 * ubx) * y - 15 * y*y) + 10 * x) + z)) ;
    }
    if((-28 + y == 0 && -1 - lbx >= 0 && 22 - ubx >= 0 && -18 + x >= 0 && ubx - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return ((((-5805 + 900 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && -1 - lbx >= 0 && -17 + ubx >= 0 && 22 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((-5482 + 900 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((-28 + y == 0 && -1 - lbx >= 0 && -23 + ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return (((4315 + 19 * x) + z)) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && -1 - lbx >= 0 && -23 + ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return ((4638 + z)) ;
    }
    if((-1 - lbx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-6899 + 690 * y - 10 * y*y) + 19 * x) + z) - 19 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 51 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((-7374 + 709 * y - 10 * y*y) + z)) ;
    }
    if((-27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && 22 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((((((-34512 - 240 * lbx) + 5394 * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 22 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((((((-32802 - 240 * lbx) + 5394 * ubx - 120 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((((26076 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((((25164 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((((27786 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((((26874 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && 21 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((((((-32832 - 240 * lbx) + 5274 * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -24 + y >= 0 && 25 - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((((((1722 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (-1320 + 120 * ubx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((((((-31122 - 240 * lbx) + 5274 * ubx - 120 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && -24 + y >= 0 && 25 - y >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return ((((((((3432 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (-1320 + 120 * ubx) * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((((25116 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((((24204 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -24 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -16 + x >= 0 && 21 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((((((12036 - 240 * lbx) - 270 * y + 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -24 + y >= 0 && 25 - y >= 0 && -16 + x >= 0 && 21 - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((((((11238 - 240 * lbx) - 270 * y + 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((((26826 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((((25914 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && lbx >= 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -24 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((((((13746 - 240 * lbx) - 270 * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -24 + y >= 0 && 25 - y >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((((((12948 - 240 * lbx) - 270 * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 49 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-51630 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (3090 + 120 * ubx) * y - 90 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-52980 - 240 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (3144 + 120 * ubx) * y - 90 * y*y) + 60 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-28 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && 22 - ubx >= 0 && -18 + x >= 0 && ubx - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return ((((((((-36426 - 240 * lbx) + 5514 * ubx - 120 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -17 + ubx >= 0 && 22 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((((((-34488 - 240 * lbx) + 5514 * ubx - 120 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-28 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return (((((((26916 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-28 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return (((((((25890 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return ((((((28854 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return ((((((27828 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-41964 - 240 * lbx) + 4140 * y - 60 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -29 + y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-41394 - 240 * lbx) + 4140 * y - 60 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-41964 - 240 * lbx) + 4140 * y - 60 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -29 + y >= 0 && 51 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-44244 - 240 * lbx) + 4254 * y - 60 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-27 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && 22 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((((-7028 - 745 * lbx + lbx*lbx) + 1798 * ubx - 40 * ubx*ubx) + 38 * x) + 2 * z))/2) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -15 + ubx >= 0 && 22 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((((-6458 - 745 * lbx + lbx*lbx) + 1798 * ubx - 40 * ubx*ubx) + 2 * z))/2) ;
    }
    if((-27 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((13168 - 745 * lbx + lbx*lbx) + 38 * x) + 2 * z))/2) ;
    }
    if((-27 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -27 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((12864 - 745 * lbx + lbx*lbx) + 38 * x) + 2 * z))/2) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((13738 - 745 * lbx + lbx*lbx) + 2 * z))/2) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -27 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((13434 - 745 * lbx + lbx*lbx) + 2 * z))/2) ;
    }
    if((-26 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && 21 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((((-4872 - 110 * lbx - 10 * lbx*lbx) + 879 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-13 + lbx >= 0 && 14 - lbx >= 0 && 17 - 2*ubx + y >= 0 && 51 + 2*lbx - 3*y >= 0 && -16 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-6376 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + 718 * ubx - 40 * ubx*ubx) + ((40 - 40 * lbx) + 40 * ubx) * y) + 38 * x) + 2 * z) + 2 * floord(y, 2)))/2) ;
    }
    if((-12 + lbx == 0 && 17 - 2*ubx + y >= 0 && 25 - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-1885 + 359 * ubx - 20 * ubx*ubx) + (-220 + 20 * ubx) * y) + 19 * x) + z) + floord(y, 2))) ;
    }
    if((-27 + y == 0 && -14 + lbx == 0 && 22 - ubx >= 0 && -16 + x >= 0 && ubx - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((-8612 + 899 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -15 + ubx >= 0 && 21 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((((-4587 - 110 * lbx - 10 * lbx*lbx) + 879 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((-15 + x == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 51 + 2*lbx - 3*y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return (((((((-5806 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + 718 * ubx - 40 * ubx*ubx) + ((40 - 40 * lbx) + 40 * ubx) * y) + 2 * z) + 2 * floord(y, 2)))/2) ;
    }
    if((-15 + x == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 25 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return (((((-1600 + 359 * ubx - 20 * ubx*ubx) + (-220 + 20 * ubx) * y) + z) + floord(y, 2))) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -14 + lbx == 0 && -15 + ubx >= 0 && 22 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((-8327 + 899 * ubx - 20 * ubx*ubx) + z)) ;
    }
    if((-26 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((4786 - 110 * lbx - 10 * lbx*lbx) + 19 * x) + z)) ;
    }
    if((-26 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -27 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return ((((4634 - 110 * lbx - 10 * lbx*lbx) + 19 * x) + z)) ;
    }
    if((-13 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && 51 + 2*lbx - 3*y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-3154 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + (390 - 40 * lbx) * y + 10 * y*y) + 38 * x) + 2 * z) + 20 * floord(y, 2)))/2) ;
    }
    if((-13 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && 51 + 2*lbx - 3*y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-2964 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + (390 - 40 * lbx) * y + 10 * y*y) + 38 * x) + 2 * z) - 18 * floord(y, 2)))/2) ;
    }
    if((-12 + lbx == 0 && 26 - ubx >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-274 - 45 * y + 5 * y*y) + 19 * x) + z) + 10 * floord(y, 2))) ;
    }
    if((-12 + lbx == 0 && -27 + ubx >= 0 && 25 - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-179 - 45 * y + 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-27 + y == 0 && -14 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((1486 + 19 * x) + z)) ;
    }
    if((-27 + y == 0 && -14 + lbx == 0 && -27 + ubx >= 0 && -16 + x >= 0 && 22 - x >= 0 && 13 - x + z >= 0 && 6 + x - z >= 0) )
    {
        return (((1334 + 19 * x) + z)) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((5071 - 110 * lbx - 10 * lbx*lbx) + z)) ;
    }
    if((-15 + x == 0 && -26 + y == 0 && -12 + lbx >= 0 && 13 - lbx >= 0 && -27 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return (((4919 - 110 * lbx - 10 * lbx*lbx) + z)) ;
    }
    if((-15 + x == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && -18 + 2*ubx - y >= 0 && 51 + 2*lbx - 3*y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((((-2584 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + (390 - 40 * lbx) * y + 10 * y*y) + 2 * z) + 20 * floord(y, 2)))/2) ;
    }
    if((-15 + x == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && -13 + y >= 0 && 51 + 2*lbx - 3*y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((((-2394 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + (390 - 40 * lbx) * y + 10 * y*y) + 2 * z) - 18 * floord(y, 2)))/2) ;
    }
    if((-15 + x == 0 && -12 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -18 + 2*ubx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((11 - 45 * y + 5 * y*y) + z) + 10 * floord(y, 2))) ;
    }
    if((-15 + x == 0 && -12 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) )
    {
        return ((((106 - 45 * y + 5 * y*y) + z) - 9 * floord(y, 2))) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -14 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((1771 + z)) ;
    }
    if((-15 + x == 0 && -27 + y == 0 && -14 + lbx == 0 && -27 + ubx >= 0 && -2 + z >= 0 && 21 - z >= 0) )
    {
        return ((1619 + z)) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((3656 - 167 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + 2 * z))/2) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((((3618 - 167 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + 2 * z))/2) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((251 + z)) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -12 + lbx == 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((232 + z)) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 49 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-12542 - 873 * lbx + 9 * lbx*lbx) + 718 * ubx - 40 * ubx*ubx) + (1030 + 40 * ubx) * y - 30 * y*y) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 18 * floord(y, 2)))/2) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-12992 - 873 * lbx + 9 * lbx*lbx) + 718 * ubx - 40 * ubx*ubx) + (1048 + 40 * ubx) * y - 30 * y*y) + 20 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-28 + y == 0 && -12 + lbx >= 0 && 14 - lbx >= 0 && 22 - ubx >= 0 && -18 + x >= 0 && ubx - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return (((((((-7474 - 873 * lbx + 9 * lbx*lbx) + 1838 * ubx - 40 * ubx*ubx) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && -12 + lbx >= 0 && 14 - lbx >= 0 && -17 + ubx >= 0 && 22 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return ((((((-6828 - 873 * lbx + 9 * lbx*lbx) + 1838 * ubx - 40 * ubx*ubx) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-28 + y == 0 && -12 + lbx >= 0 && 14 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return ((((((13640 - 873 * lbx + 9 * lbx*lbx) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-28 + y == 0 && -12 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return ((((((13298 - 873 * lbx + 9 * lbx*lbx) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && -12 + lbx >= 0 && 14 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((((14286 - 873 * lbx + 9 * lbx*lbx) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-17 + x == 0 && -28 + y == 0 && -12 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && -3 + z >= 0 && 22 - z >= 0) )
    {
        return (((((13944 - 873 * lbx + 9 * lbx*lbx) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-9320 - 873 * lbx + 9 * lbx*lbx) + 1380 * y - 20 * y*y) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && -29 + y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-9130 - 873 * lbx + 9 * lbx*lbx) + 1380 * y - 20 * y*y) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 38 * floord(y, 2)))/2) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-9320 - 873 * lbx + 9 * lbx*lbx) + 1380 * y - 20 * y*y) + 38 * x) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-12 + lbx >= 0 && 14 - lbx >= 0 && -27 + ubx >= 0 && -29 + y >= 0 && 51 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-10080 - 873 * lbx + 9 * lbx*lbx) + 1418 * y - 20 * y*y) + 2 * z) + (152 + 16 * lbx - 2 * lbx*lbx) * floord(1 + lbx, 3) + (-50 + 4 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-1 - lbx >= 0 && -15 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((-1445 + 296 * y - 5 * y*y) + 19 * x) + z)) ;
    }
    if((-12 + x == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return (((-1217 + 296 * y - 5 * y*y) + z)) ;
    }
    if((-1 - lbx >= 0 && 14 - ubx >= 0 && 23 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((1692 - 447 * ubx + 22 * ubx*ubx - ubx*ubx*ubx) + (50 + 40 * ubx) * y - 10 * y*y) + 38 * x) + 2 * z) - 18 * floord(y, 2)))/2) ;
    }
    if((-12 + x == 0 && -1 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 23 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return (((((((258 + 24 * ubx - 16 * ubx*ubx) + (50 + 40 * ubx) * y - 10 * y*y) + 2 * z) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)) - 18 * floord(y, 2)))/2) ;
    }
    if((-24 + y == 0 && -1 - lbx >= 0 && 14 - ubx >= 0 && -13 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((-3084 + 513 * ubx + 22 * ubx*ubx - ubx*ubx*ubx) + 38 * x) + 2 * z))/2) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -1 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((-4518 + 984 * ubx - 16 * ubx*ubx) + 2 * z) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)))/2) ;
    }
    if(((-1 - lbx >= 0 && -15 + ubx >= 0 && 10 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-1 - lbx >= 0 && 14 - ubx >= 0 && 2 + 2*ubx - 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0)) )
    {
        return ((((96 - 9 * y + 10 * y*y) + 19 * x) + z)) ;
    }
    if(((-12 + x == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && -9 + y >= 0 && 10 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-12 + x == 0 && -1 - lbx >= 0 && 14 - ubx >= 0 && -9 + y >= 0 && 2 + 2*ubx - 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0)) )
    {
        return (((324 - 9 * y + 10 * y*y) + z)) ;
    }
    if((-12 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((((((8436 - 240 * lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((lbx >= 0 && 4 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-11 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0)) )
    {
        return ((((((((-8670 - 240 * lbx) + 1776 * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -12 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -6 + z >= 0 && 25 - z >= 0) )
    {
        return ((((((9804 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-12 + x == 0 && lbx >= 0 && 4 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-12 + x == 0 && -11 + y == 0 && lbx >= 0 && 4 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -7 + z >= 0 && 26 - z >= 0)) )
    {
        return (((((((-7302 - 240 * lbx) + 1776 * y - 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 14 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 23 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((5076 - 240 * lbx) - 1341 * ubx + 66 * ubx*ubx - 3 * ubx*ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 23 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((((((((774 - 240 * lbx) + 72 * ubx - 48 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && 14 - ubx >= 0 && -13 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((((((-9252 - 240 * lbx) + 1539 * ubx + 66 * ubx*ubx - 3 * ubx*ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && lbx >= 0 && 10 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((((-13554 - 240 * lbx) + 2952 * ubx - 48 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)))/6) ;
    }
    if(((lbx >= 0 && 3 - lbx >= 0 && -15 + ubx >= 0 && 10 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (lbx >= 0 && 3 - lbx >= 0 && 14 - ubx >= 0 && 2 + 2*ubx - 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0)) )
    {
        return ((((((((576 - 240 * lbx) - 54 * y + 60 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-12 + x == 0 && lbx >= 0 && 3 - lbx >= 0 && -15 + ubx >= 0 && -9 + y >= 0 && 10 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-12 + x == 0 && lbx >= 0 && 3 - lbx >= 0 && 14 - ubx >= 0 && -9 + y >= 0 && 2 + 2*ubx - 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0)) )
    {
        return (((((((1944 - 240 * lbx) - 54 * y + 60 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + y == 0 && -5 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((966 + 19 * x) + z)) ;
    }
    if((-12 + y == 0 && -5 + lbx == 0 && -27 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((947 + 19 * x) + z)) ;
    }
    if((-12 + x == 0 && -12 + y == 0 && -5 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -6 + z >= 0 && 25 - z >= 0) )
    {
        return ((1194 + z)) ;
    }
    if((-12 + x == 0 && -12 + y == 0 && -5 + lbx == 0 && -27 + ubx >= 0 && -6 + z >= 0 && 25 - z >= 0) )
    {
        return ((1175 + z)) ;
    }
    if((-12 + y == 0 && -6 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((((((12756 - 1680 * lbx + 120 * lbx*lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((11 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 1 + 2*lbx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-11 + y == 0 && -5 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0)) )
    {
        return ((((((((-9030 - 240 * lbx + 120 * lbx*lbx) + (1806 - 120 * lbx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -12 + y == 0 && -6 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -6 + z >= 0 && 25 - z >= 0) )
    {
        return ((((((14124 - 1680 * lbx + 120 * lbx*lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-12 + x == 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && 1 + 2*lbx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-12 + x == 0 && -11 + y == 0 && -5 + lbx >= 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -7 + z >= 0 && 26 - z >= 0)) )
    {
        return (((((((-7662 - 240 * lbx + 120 * lbx*lbx) + (1806 - 120 * lbx) * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 10 - lbx >= 0 && 14 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -13 + x >= 0 && ubx - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return ((((((((5202 - 234 * lbx - 120 * lbx*lbx) + (-1101 + 240 * lbx) * ubx + 66 * ubx*ubx - 3 * ubx*ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -2 - 2*lbx + y == 0 && 10 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -11 + lbx + z >= 0 && 30 - lbx - z >= 0) )
    {
        return ((((((((900 - 234 * lbx - 120 * lbx*lbx) + (312 + 240 * lbx) * ubx - 48 * ubx*ubx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)))/6) ;
    }
    if((11 - lbx >= 0 && 14 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((5076 - 240 * lbx + 120 * lbx*lbx) - 1341 * ubx + 66 * ubx*ubx - 3 * ubx*ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-12 + x == 0 && 11 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) )
    {
        return ((((((((((774 - 240 * lbx + 120 * lbx*lbx) + 72 * ubx - 48 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-24 + y == 0 && -11 + lbx == 0 && 14 - ubx >= 0 && -13 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((-6764 + 513 * ubx + 22 * ubx*ubx - ubx*ubx*ubx) + 38 * x) + 2 * z))/2) ;
    }
    if((-12 + x == 0 && -24 + y == 0 && -11 + lbx == 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((-8198 + 984 * ubx - 16 * ubx*ubx) + 2 * z) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)))/2) ;
    }
    if(((-10 + y == 0 && -4 + lbx == 0 && -15 + ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0) || (-10 + y == 0 && -14 + ubx == 0 && -4 + lbx == 0 && -13 + x >= 0 && 14 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0)) )
    {
        return (((706 + 19 * x) + z)) ;
    }
    if(((-12 + x == 0 && -10 + y == 0 && -4 + lbx == 0 && -15 + ubx >= 0 && -7 + z >= 0 && 26 - z >= 0) || (-12 + x == 0 && -10 + y == 0 && -14 + ubx == 0 && -4 + lbx == 0 && -7 + z >= 0 && 26 - z >= 0)) )
    {
        return ((934 + z)) ;
    }
    if(((11 - lbx >= 0 && -15 + ubx >= 0 && 10 - y >= 0 && 1 + 2*lbx - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (11 - lbx >= 0 && 14 - ubx >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0)) )
    {
        return ((((((((276 - 240 * lbx + 120 * lbx*lbx) + (-24 - 120 * lbx) * y + 90 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-12 + x == 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && -9 + y >= 0 && 10 - y >= 0 && 1 + 2*lbx - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-12 + x == 0 && 11 - lbx >= 0 && 14 - ubx >= 0 && -9 + y >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0)) )
    {
        return (((((((1644 - 240 * lbx + 120 * lbx*lbx) + (-24 - 120 * lbx) * y + 90 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-12 + x == 0 && -8 + y == 0 && -3 + lbx == 0 && -12 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) )
    {
        return ((693 + z)) ;
    }
    if((-12 + x == 0 && -8 + y == 0 && -4 + lbx >= 0 && 10 - lbx >= 0 && -12 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) )
    {
        return ((((((7158 - 1200 * lbx + 120 * lbx*lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-25 + y == 0 && -1 - lbx >= 0 && 14 - ubx >= 0 && -13 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return (((((-3524 + 553 * ubx + 22 * ubx*ubx - ubx*ubx*ubx) + 38 * x) + 2 * z))/2) ;
    }
    if(((-12 + x == 0 && -25 + y == 0 && -1 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && z >= 0 && 19 - z >= 0) || (-14 + x == 0 && -26 + y == 0 && -14 + ubx == 0 && -1 - lbx >= 0 && -1 + z >= 0 && 20 - z >= 0)) )
    {
        return ((((((6092 + 24 * ubx - 16 * ubx*ubx) + (-442 + 40 * ubx) * y) + 2 * z) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)))/2) ;
    }
    if((-25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && 14 - ubx >= 0 && -13 + x >= 0 && ubx - x >= 0 && 12 - x + z >= 0 && 7 + x - z >= 0) )
    {
        return ((((((((-10572 - 240 * lbx) + 1659 * ubx + 66 * ubx*ubx - 3 * ubx*ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-12 + x == 0 && -25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && z >= 0 && 19 - z >= 0) || (-14 + x == 0 && -26 + y == 0 && -14 + ubx == 0 && lbx >= 0 && 11 - lbx >= 0 && -1 + z >= 0 && 20 - z >= 0)) )
    {
        return (((((((((18276 - 240 * lbx) + 72 * ubx - 48 * ubx*ubx) + (-1326 + 120 * ubx) * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-630 + 87 * ubx - 3 * ubx*ubx) * floord(1 + ubx, 3)))/6) ;
    }
    if((-12 + x == 0 && -8 + y == 0 && lbx >= 0 && 2 - lbx >= 0 && -12 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) )
    {
        return (((((1746 - 20 * lbx - 60 * lbx*lbx) + 2 * z) + (41 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-2 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-12 + x == 0 && -8 + y == 0 && -1 - lbx >= 0 && -12 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) )
    {
        return ((873 + z)) ;
    }
    if((-16 + lbx >= 0 && 17 - 2*ubx + y >= 0 && -55 - 2*lbx + 3*y >= 0 && ubx - x >= 0 && 49 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-21720 - 4434 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (3090 + 120 * ubx) * y - 90 * y*y) + 114 * x) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-15 + lbx == 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 49 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-11805 + 359 * ubx - 20 * ubx*ubx) + (515 + 20 * ubx) * y - 15 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-16 + lbx >= 0 && 17 - 2*ubx + y >= 0 && -55 - 2*lbx + 3*y >= 0 && ubx - x >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-23070 - 4434 * lbx) + 2154 * ubx - 120 * ubx*ubx) + (3144 + 120 * ubx) * y - 90 * y*y) + 60 * x) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + lbx == 0 && 17 - 2*ubx + y >= 0 && -29 + y >= 0 && ubx - x >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((-12030 + 359 * ubx - 20 * ubx*ubx) + (524 + 20 * ubx) * y - 15 * y*y) + 10 * x) + z)) ;
    }
    if((-16 + lbx >= 0 && 17 - 2*ubx + y >= 0 && -52 - 2*lbx + 3*y >= 0 && 54 + 2*lbx - 3*y >= 0 && ubx - x >= 0 && 49 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((880 - 399 * lbx + 20 * lbx*lbx) + 359 * ubx - 20 * ubx*ubx) + (-20 * lbx + 20 * ubx) * y) + 19 * x) + z) - 19 * floord(y, 2))) ;
    }
    if((-28 + y == 0 && -15 + lbx == 0 && 22 - ubx >= 0 && -18 + x >= 0 && ubx - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return ((((-9271 + 919 * ubx - 20 * ubx*ubx) + 19 * x) + z)) ;
    }
    if((-16 + lbx >= 0 && 17 - 2*ubx + y >= 0 && 51 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((380 - 419 * lbx + 20 * lbx*lbx) + 359 * ubx - 20 * ubx*ubx) + ((20 - 20 * lbx) + 20 * ubx) * y) + 19 * x) + z) + floord(y, 2))) ;
    }
    if((-15 + lbx == 0 && 17 - 2*ubx + y >= 0 && 27 - y >= 0 && -16 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-1405 + 359 * ubx - 20 * ubx*ubx) + (-280 + 20 * ubx) * y) + 19 * x) + z) + floord(y, 2))) ;
    }
    if(((-16 + lbx >= 0 && 17 - 2*ubx + y >= 0 && -52 - 2*lbx + 3*y >= 0 && 54 + 2*lbx - 3*y >= 0 && ubx - x >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -16 + lbx >= 0 && -lbx + ubx >= 0 && 17 - 2*ubx + y >= 0 && 51 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0)) )
    {
        return (((((((380 - 399 * lbx + 20 * lbx*lbx) + 359 * ubx - 20 * ubx*ubx) + ((20 - 20 * lbx) + 20 * ubx) * y) - x) + z) + floord(y, 2))) ;
    }
    if(((-15 + x == 0 && -15 + lbx == 0 && -15 + ubx >= 0 && 17 - 2*ubx + y >= 0 && 27 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) || (-17 + x == 0 && -28 + y == 0 && -15 + lbx == 0 && -17 + ubx >= 0 && 22 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0)) )
    {
        return ((((((-1105 + 359 * ubx - 20 * ubx*ubx) + (-280 + 20 * ubx) * y) - x) + z) + floord(y, 2))) ;
    }
    if((-16 + lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && -52 - 2*lbx + 3*y >= 0 && 54 + 2*lbx - 3*y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((2491 - 399 * lbx + 20 * lbx*lbx) + (175 - 20 * lbx) * y + 5 * y*y) + 19 * x) + z) - 10 * floord(y, 2))) ;
    }
    if((-28 + y == 0 && -15 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0) )
    {
        return (((1286 + 19 * x) + z)) ;
    }
    if(((-16 + lbx >= 0 && -27 + ubx >= 0 && -52 - 2*lbx + 3*y >= 0 && 54 + 2*lbx - 3*y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-28 + y == 0 && -15 + lbx == 0 && -27 + ubx >= 0 && -18 + x >= 0 && 23 - x >= 0 && 14 - x + z >= 0 && 5 + x - z >= 0)) )
    {
        return ((((((2301 - 380 * lbx + 20 * lbx*lbx) + (175 - 20 * lbx) * y + 5 * y*y) + 19 * x) + z) - 29 * floord(y, 2))) ;
    }
    if((-16 + lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && 51 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((1991 - 419 * lbx + 20 * lbx*lbx) + (195 - 20 * lbx) * y + 5 * y*y) + 19 * x) + z) + 10 * floord(y, 2))) ;
    }
    if((-16 + lbx >= 0 && -27 + ubx >= 0 && 51 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((1801 - 400 * lbx + 20 * lbx*lbx) + (195 - 20 * lbx) * y + 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if((-15 + lbx == 0 && 26 - ubx >= 0 && 27 - y >= 0 && -18 + 2*ubx - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((206 - 105 * y + 5 * y*y) + 19 * x) + z) + 10 * floord(y, 2))) ;
    }
    if((-15 + lbx == 0 && -27 + ubx >= 0 && 27 - y >= 0 && -16 + x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((301 - 105 * y + 5 * y*y) + 19 * x) + z) - 9 * floord(y, 2))) ;
    }
    if(((-16 + lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && -52 - 2*lbx + 3*y >= 0 && 54 + 2*lbx - 3*y >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -16 + lbx >= 0 && 26 - ubx >= 0 && 17 - 2*lbx + y >= 0 && -18 + 2*ubx - y >= 0 && 51 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0)) )
    {
        return ((((((1991 - 399 * lbx + 20 * lbx*lbx) + (195 - 20 * lbx) * y + 5 * y*y) - x) + z) + 10 * floord(y, 2))) ;
    }
    if(((-15 + x == 0 && -15 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 27 - y >= 0 && -18 + 2*ubx - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) || (-17 + x == 0 && -28 + y == 0 && -15 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -3 + z >= 0 && 22 - z >= 0)) )
    {
        return (((((506 - 105 * y + 5 * y*y) - x) + z) + 10 * floord(y, 2))) ;
    }
    if(((-16 + lbx >= 0 && -27 + ubx >= 0 && -52 - 2*lbx + 3*y >= 0 && 54 + 2*lbx - 3*y >= 0 && 51 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -16 + lbx >= 0 && -27 + ubx >= 0 && 17 - 2*lbx + y >= 0 && 51 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-15 + x == 0 && -15 + lbx == 0 && -27 + ubx >= 0 && -13 + y >= 0 && 27 - y >= 0 && -30 + y + 2*z >= 0 && 69 - y - 2*z >= 0) || (-17 + x == 0 && -28 + y == 0 && -15 + lbx == 0 && -27 + ubx >= 0 && -3 + z >= 0 && 22 - z >= 0)) )
    {
        return ((((((1801 - 380 * lbx + 20 * lbx*lbx) + (195 - 20 * lbx) * y + 5 * y*y) - x) + z) - 9 * floord(y, 2))) ;
    }
    if((-16 + lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && -55 - 2*lbx + 3*y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-12054 - 4434 * lbx) + 4140 * y - 60 * y*y) + 114 * x) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + lbx == 0 && 26 - ubx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((-10194 + 690 * y - 10 * y*y) + 19 * x) + z)) ;
    }
    if(((-16 + lbx >= 0 && -27 + ubx >= 0 && -55 - 2*lbx + 3*y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-15 + lbx == 0 && -27 + ubx >= 0 && -29 + y >= 0 && 49 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((((-13194 - 4320 * lbx) + 4140 * y - 60 * y*y) + 114 * x) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 114 * floord(y, 2)))/6) ;
    }
    if((-16 + lbx >= 0 && 26 - ubx >= 0 && -18 + 2*ubx - y >= 0 && -55 - 2*lbx + 3*y >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-12054 - 4434 * lbx) + 4140 * y - 60 * y*y) + 114 * x) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + lbx == 0 && 26 - ubx >= 0 && -29 + y >= 0 && -18 + 2*ubx - y >= 0 && 51 - 3*y + 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((-10194 + 690 * y - 10 * y*y) + 19 * x) + z)) ;
    }
    if(((-16 + lbx >= 0 && -27 + ubx >= 0 && -55 - 2*lbx + 3*y >= 0 && 51 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-15 + lbx == 0 && -27 + ubx >= 0 && -29 + y >= 0 && 51 - 3*y + 2*x >= 0 && 18 + y - 2*x >= 0 && -50 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((-16044 - 4320 * lbx) + 4254 * y - 60 * y*y) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && 11 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 60 * ubx - 60 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && 11 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((((6 - 60 * ubx - 60 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 60 * x) + 6 * z) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && 11 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 240 * lbx) - 60 * ubx - 60 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 11 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((((((((((6 - 240 * lbx) - 60 * ubx - 60 * ubx*ubx) + (150 + 120 * ubx) * y - 30 * y*y) + 60 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 11 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -2 - lbx + x >= 0 && ubx - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return ((((((((((132 - 234 * lbx - 120 * lbx*lbx) + (180 + 240 * lbx) * ubx - 60 * ubx*ubx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((11 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 240 * lbx + 120 * lbx*lbx) - 60 * ubx - 60 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && -lbx + ubx >= 0 && 11 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -1 - lbx + ubx >= 0 && 11 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return ((((((((((((6 - 120 * lbx + 120 * lbx*lbx) - 60 * ubx - 60 * ubx*ubx) + ((120 - 120 * lbx) + 120 * ubx) * y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-55 + 111 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-162 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 3 - lbx >= 0 && -2 - 3*lbx + ubx >= 0 && -2 - lbx + x >= 0 && 11 - x >= 0 && ubx - x >= 0 && 3 + 3*lbx - x >= 0 && 1 + lbx - x + z >= 0 && 18 - lbx + x - z >= 0) )
    {
        return (((((((252 + 246 * lbx + 240 * lbx*lbx) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((8 - y >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*lbx + 3*y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1 - lbx + x >= 0 && 11 - x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 240 * lbx + 120 * lbx*lbx) + (30 - 120 * lbx) * y + 90 * y*y) + 114 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 8 - y >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*lbx + 3*y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && lbx >= 0 && 3 - lbx >= 0 && -2 - 3*lbx + ubx >= 0 && z >= 0 && 19 - z >= 0)) )
    {
        return (((((((((6 - 120 * lbx + 120 * lbx*lbx) + (30 - 120 * lbx) * y + 90 * y*y) - 6 * x) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 54 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && 8 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 11 - x >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((2 - 20 * lbx - 60 * lbx*lbx) + 20 * y + 20 * y*y) + 38 * x) + 2 * z) + (41 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-2 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 38 * floord(y, 2)))/2) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && 8 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return ((((((2 - 20 * lbx - 60 * lbx*lbx) + 20 * y + 20 * y*y) + 2 * z) + (41 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-2 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-1 - lbx >= 0 && 8 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 11 - x >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((1 + 10 * y + 10 * y*y) + 19 * x) + z) - 19 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -1 + y >= 0 && 8 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 19 - z >= 0) )
    {
        return (((1 + 10 * y + 10 * y*y) + z)) ;
    }
    if((-14 + x == 0 && -12 + y == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) )
    {
        return ((132 + z)) ;
    }
    if(((-14 + x == 0 && -13 + lbx == 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) || (-14 + x == 0 && -11 + y == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0)) )
    {
        return (((-379 + 41 * y) + z)) ;
    }
    if((-12 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 6 - x + z >= 0 && 13 + x - z >= 0) )
    {
        return (((-34 + 19 * x) + z)) ;
    }
    if(((-12 + lbx == 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -13 + x >= 0 && 14 - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) || (-11 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -13 + x >= 0 && 14 - x >= 0 && 5 - x + z >= 0 && 14 + x - z >= 0)) )
    {
        return ((((-785 + 61 * y) + 19 * x) + z)) ;
    }
    if(((-14 + x == 0 && -12 + y == 0 && -14 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) || (-13 + x == 0 && -12 + y == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -7 + z >= 0 && 26 - z >= 0) || (-12 + x == 0 && -12 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -6 + z >= 0 && 25 - z >= 0)) )
    {
        return (((((1340 + 110 * lbx - 16 * lbx*lbx) + 2 * z) + (-428 + 49 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-26 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if(((-14 + x == 0 && -14 + lbx == 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) || (-13 + x == 0 && -13 + lbx == 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -26 + y + 2*z >= 0 && 65 - y - 2*z >= 0) || (-12 + x == 0 && -12 + lbx == 0 && -27 + ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-14 + x == 0 && -11 + y == 0 && -14 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-13 + x == 0 && -11 + y == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) || (-12 + x == 0 && -11 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -7 + z >= 0 && 26 - z >= 0)) )
    {
        return ((((((-5922 + 590 * lbx - 16 * lbx*lbx) + (602 - 40 * lbx) * y) + 2 * z) + (-428 + 49 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-26 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)))/2) ;
    }
    if((-14 + x == 0 && -14 + ubx == 0 && -13 + lbx == 0 && -11 + y >= 0 && 25 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) )
    {
        return ((((-373 + 40 * y) + z) + floord(y, 2))) ;
    }
    if((-12 + lbx == 0 && 14 - ubx >= 0 && 25 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -13 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return (((((((3132 - 447 * ubx + 22 * ubx*ubx - ubx*ubx*ubx) + (-440 + 40 * ubx) * y) + 38 * x) + 2 * z) + 2 * floord(y, 2)))/2) ;
    }
    if(((-13 + x == 0 && -13 + lbx == 0 && -13 + ubx >= 0 && 14 - ubx >= 0 && 25 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -26 + y + 2*z >= 0 && 65 - y - 2*z >= 0) || (-12 + x == 0 && -12 + lbx == 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 25 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-14 + x == 0 && -14 + ubx == 0 && -14 + lbx == 0 && -11 + y >= 0 && 26 - y >= 0 && -28 + y + 2*z >= 0 && 67 - y - 2*z >= 0) || (-14 + x == 0 && -26 + y == 0 && -14 + ubx == 0 && -13 + lbx == 0 && -1 + z >= 0 && 20 - z >= 0) || (-14 + x == 0 && -26 + y == 0 && -14 + ubx == 0 && -12 + lbx == 0 && -1 + z >= 0 && 20 - z >= 0)) )
    {
        return ((((((((((-3110 + 592 * lbx - 16 * lbx*lbx) + 24 * ubx - 16 * ubx*ubx) + ((40 - 40 * lbx) + 40 * ubx) * y) - 2 * x) + 2 * z) + (-428 + 49 * lbx - lbx*lbx) * floord(1 + lbx, 3) + (-26 + 2 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-210 + 29 * ubx - ubx*ubx) * floord(1 + ubx, 3)) + 2 * floord(y, 2)))/2) ;
    }
    if((-14 + x == 0 && -10 + y == 0 && -13 + lbx == 0 && -14 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((32 + z)) ;
    }
    if((-12 + lbx == 0 && 10 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -13 + x >= 0 && 14 - x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 39 - y + 2*x - 2*z >= 0) )
    {
        return ((((766 - 244 * y + 15 * y*y) + 19 * x) + z)) ;
    }
    if(((-12 + x == 0 && -12 + lbx == 0 && -9 + y >= 0 && 10 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -24 + y + 2*z >= 0 && 63 - y - 2*z >= 0) || (-13 + x == 0 && -10 + y == 0 && -13 + lbx == 0 && -14 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0)) )
    {
        return ((((-2474 + 409 * lbx - 10 * lbx*lbx) + (-4 - 20 * lbx) * y + 15 * y*y) + z)) ;
    }
    if(((-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && lbx >= 0 && -1 - lbx + ubx >= 0 && 11 - ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 60 + 2*lbx - 3*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && lbx >= 0 && 10 - lbx >= 0 && -15 + ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 60 + 2*lbx - 3*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && lbx >= 0 && 10 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 60 + 2*lbx - 3*z >= 0)) )
    {
        return ((((61 - 2 * lbx) + 3 * z))/3) ;
    }
    if(((-12 + x == 0 && -8 + y == 0 && -11 + lbx == 0 && -15 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) || (-12 + x == 0 && -8 + y == 0 && -11 + lbx == 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -8 + z >= 0 && 27 - z >= 0)) )
    {
        return ((13 + z)) ;
    }
    if((-19 - y + 2*x == 0 && lbx >= 0 && 26 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -13 + y >= 0 && 23 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return (((((((-4881 - 240 * lbx) + 1257 * y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-19 - y + 2*x == 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && -19 + 2*ubx - y >= 0 && -1 + 2*lbx - y >= 0 && -10 + z >= 0 && 28 - z >= 0 && lbx >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return (((((((-4911 - 240 * lbx + 120 * lbx*lbx) + (1257 - 120 * lbx) * y + 30 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-10 - lbx + x == 0 && -1 - 2*lbx + y == 0 && -6 + lbx >= 0 && 11 - lbx >= 0 && -10 - lbx + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((-3624 + 2274 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-23 + x == 0 && -27 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((28698 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-22 + x == 0 && -25 + y == 0 && lbx >= 0 && 11 - lbx >= 0 && -22 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((26544 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-23 + x == 0 && -27 + y == 0 && -13 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((2263 + z)) ;
    }
    if((-23 + x == 0 && -27 + y == 0 && -12 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((2623 + z)) ;
    }
    if((-19 - y + 2*x == 0 && -12 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((-197 - 61 * y + 10 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -13 + y >= 0 && 25 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return (((((-2803 + 313 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + (419 - 40 * lbx) * y + 10 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -26 + y >= 0 && -19 + 2*ubx - y >= 0 && 53 + 2*lbx - 3*y >= 0 && -10 + z >= 0 && 28 - z >= 0 && lbx >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return ((1923 + z)) ;
    }
    if(((-19 - y + 2*x == 0 && -15 + lbx == 0 && 26 - ubx >= 0 && -13 + y >= 0 && 26 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) || (-23 + x == 0 && -27 + y == 0 && -15 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0)) )
    {
        return ((((763 - 181 * y + 10 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && -16 + lbx >= 0 && 26 - ubx >= 0 && 17 - 2*lbx + y >= 0 && -19 + 2*ubx - y >= 0 && 49 + 2*lbx - 3*y >= 0 && -10 + z >= 0 && 28 - z >= 0 && -11 + y >= 0) )
    {
        return (((((4333 - 838 * lbx + 40 * lbx*lbx) + (419 - 40 * lbx) * y + 10 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && 26 - ubx >= 0 && -29 + y >= 0 && -19 + 2*ubx - y >= 0 && -51 - 2*lbx + 3*y >= 0 && 53 + 2*lbx - 3*y >= 0 && -10 + z >= 0 && 28 - z >= 0 && lbx >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return (((((5353 - 798 * lbx + 40 * lbx*lbx) + (359 - 40 * lbx) * y + 10 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && lbx >= 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -29 + y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return (((((((-40881 - 240 * lbx) + 4197 * y - 60 * y*y) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-19 - y + 2*x == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -29 + y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return (((((-14377 + 359 * lbx - 79 * lbx*lbx + 2 * lbx*lbx*lbx) + 1399 * y - 20 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && -12 + lbx == 0 && 26 - ubx >= 0 && -29 + y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((-17947 + 1399 * y - 20 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && -15 + lbx == 0 && 26 - ubx >= 0 && -29 + y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((-20027 + 1399 * y - 20 * y*y) + 2 * z))/2) ;
    }
    if((-19 - y + 2*x == 0 && -16 + lbx >= 0 && 26 - ubx >= 0 && -19 + 2*ubx - y >= 0 && -55 - 2*lbx + 3*y >= 0 && -10 + z >= 0 && 28 - z >= 0 && -11 + y >= 0 && 19 - 2*lbx + y >= 0) )
    {
        return (((((((-10971 - 4434 * lbx) + 4197 * y - 60 * y*y) + 6 * z) + (-62 + 240 * lbx) * floord(lbx, 3) - 183 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-58 + 240 * lbx) - 354 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-183 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-19 - y + 2*x == 0 && lbx >= 0 && 4 - lbx >= 0 && 26 - ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((((8946 - 240 * lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-19 - y + 2*x == 0 && 11 - lbx >= 0 && 26 - ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -19 + 2*ubx - y >= 0 && -1 + 2*lbx - y >= 0 && -10 + z >= 0 && 28 - z >= 0 && lbx >= 0) )
    {
        return ((((((12546 - 1560 * lbx + 120 * lbx*lbx) + 6 * z) + (181 - 240 * lbx) * floord(lbx, 3) + 180 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((179 - 240 * lbx) + 360 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (180 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-15 + x == 0 && -11 + y == 0 && -5 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((1051 + z)) ;
    }
    if((-15 + x == 0 && -11 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((171 + z)) ;
    }
    if((-19 - y + 2*x == 0 && -13 + lbx >= 0 && 14 - lbx >= 0 && 26 - ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) )
    {
        return ((((3016 - 127 * lbx - 20 * lbx*lbx + lbx*lbx*lbx) + 2 * z))/2) ;
    }
    if((-lbx + x == 0 && 18 - 2*lbx + y == 0 && -16 + lbx >= 0 && -lbx + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((11 + z)) ;
    }
    if((-15 + x == 0 && -12 + y == 0 && -15 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) )
    {
        return ((11 + z)) ;
    }
    if(((-lbx + x == 0 && 18 - 2*lbx + y == 0 && -23 + lbx >= 0 && 26 - lbx >= 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-lbx + x == 0 && 18 - 2*lbx + y == 0 && -16 + lbx >= 0 && 21 - lbx >= 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-22 + x == 0 && -26 + y == 0 && -22 + lbx == 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-15 + x == 0 && -12 + y == 0 && -15 + lbx == 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0)) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
    }
    if(((y == 0 && -1 - lbx >= 0 && -15 + ubx >= 0 && -x >= 0 && 1 + 2*x >= 0 && z >= 0 && 19 - z >= 0) || (-lbx + x == 0 && -lbx + ubx >= 0 && 11 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && 11 - lbx >= 0 && -27 + ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (y == 0 && -1 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -x >= 0 && 1 + 2*x >= 0 && z >= 0 && 19 - z >= 0) || (y == 0 && -1 - lbx >= 0 && 11 - ubx >= 0 && -x >= 0 && ubx - x >= 0 && 1 + 2*x >= 0 && z >= 0 && 19 - z >= 0) || (-lbx + x == 0 && 11 - lbx >= 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && 11 - lbx >= 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 39 + 2*lbx - y - 2*z >= 0)) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
    }
    if(((-14 + x == 0 && -10 + y == 0 && -14 + lbx == 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-13 + x == 0 && -9 + y == 0 && -13 + lbx == 0 && -27 + ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-12 + x == 0 && -8 + y == 0 && -12 + lbx == 0 && -27 + ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) || (-14 + x == 0 && -10 + y == 0 && -14 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-13 + x == 0 && -9 + y == 0 && -13 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-13 + x == 0 && -9 + y == 0 && -13 + lbx == 0 && -13 + ubx >= 0 && 14 - ubx >= 0 && -9 + z >= 0 && 28 - z >= 0) || (-12 + x == 0 && -8 + y == 0 && -12 + lbx == 0 && -15 + ubx >= 0 && 26 - ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) || (-12 + x == 0 && -8 + y == 0 && -12 + lbx == 0 && -12 + ubx >= 0 && 14 - ubx >= 0 && -8 + z >= 0 && 27 - z >= 0) || (-14 + x == 0 && -10 + y == 0 && -14 + ubx == 0 && -14 + lbx == 0 && -9 + z >= 0 && 28 - z >= 0)) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
    }
    if(((-19 - y + 2*x == 0 && 26 - ubx >= 0 && 19 - 2*lbx + y >= 0 && -28 + y >= 0 && -19 + 2*ubx - y >= 0 && -18 + 2*lbx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) || (-19 - y + 2*x == 0 && -16 + lbx >= 0 && 26 - ubx >= 0 && 19 - 2*lbx + y >= 0 && 25 - y >= 0 && -19 + 2*ubx - y >= 0 && -18 + 2*lbx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) || (-19 - y + 2*x == 0 && -15 + lbx == 0 && 26 - ubx >= 0 && -11 + y >= 0 && 12 - y >= 0 && -19 + 2*ubx - y >= 0 && -10 + z >= 0 && 28 - z >= 0) || (-23 + x == 0 && -27 + y == 0 && -23 + lbx == 0 && -23 + ubx >= 0 && 26 - ubx >= 0 && -10 + z >= 0 && 28 - z >= 0)) )
    {
        return ((-9 + z)) ;
    }
    fprintf(stderr,"Error y_Ranking: no corresponding domain: (y,x,z,lbx,ubx) = (%ld,%ld,%ld,%ld,%ld)\n",y,x,z,lbx,ubx);
    exit(1);
}  /* end y_Ranking */

/************************************** y_trahrhe_y **************************************/
static inline long int y_trahrhe_y(long int pc,long int lbx,long int ubx)
{
	long int y, x, z;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    if(lbx <= 0 ){
        y =  0 ;
    }else{
    if( lbx >= 11 && lbx <= 12 && ubx >= 12 ){
        y =  8 ;
    }else{
    if( lbx >= 15 && ubx <= 26 ){
        y =  2 * lbx - 19 ;
    }else{
    if( lbx >= 15 && ubx >= 27 ){
        y =  2 * lbx - 18 ;
    }else{
        y =  lbx - lbx / 3;
}}}}

    if(ubx == 11 ){
        upper_bound =  23 ;
    }else{
    if( ubx >= 12 && ubx <= 13 ){
        upper_bound =  25 ;
    }else{
    if( ubx == 14 ){
        upper_bound =  26 ;
    }else{
    if( ubx >= 26 ){
        upper_bound =  34 ;
    }else{
    if( ubx <= 10 ){
        upper_bound =  2 * ubx + 1 ;
    }else{
        upper_bound =  2 * ubx / 3 + 17;
}}}}}
    if(ubx == 11 ){
        fixed_upper_bound =  23 ;
    }else{
    if( ubx >= 12 && ubx <= 13 ){
        fixed_upper_bound =  25 ;
    }else{
    if( ubx == 14 ){
        fixed_upper_bound =  26 ;
    }else{
    if( ubx >= 26 ){
        fixed_upper_bound =  34 ;
    }else{
    if( ubx <= 10 ){
        fixed_upper_bound =  2 * ubx + 1 ;
    }else{
        fixed_upper_bound =  2 * ubx / 3 + 17;
}}}}}

	while (y+1 < upper_bound)
	{
		m = (y + upper_bound)/2;

    if(lbx <= 11 && m >= 24 && m <= 25 ){
        x =  12 ;
    }else{
    if( lbx <= 13 && m == 26 ){
        x =  14 ;
    }else{
    if( m >= 27 && 3 * m >= 2 * lbx + 51 ){
        x =  m + m / 2 - 25 ;
    }else{
    if( m >= 2 * lbx + 2 && m <= 23 ){
        x =  m / 2 ;
    }else{
        x =  lbx;
}}}}
    if(m >= 2 * lbx + 2 && m <= 25 ){
        z =  0 ;
    }else{
    if( lbx <= 13 && m == 26 ){
        z =  1 ;
    }else{
    if( ubx <= 26 && m + 19 == 2 * lbx ){
        z =  10 ;
    }else{
    if( m >= 27 && 3 * m >= 2 * lbx + 51 ){
        z =  m - 25 ;
    }else{
        z =  lbx - m + (m + 1) / 2;
}}}}

		rank = y_Ranking(m, x, z, lbx, ubx);

		if (rank <= pc) {
			y = m;
		} else {
			upper_bound = m;
		}
	}
	if (y+1==fixed_upper_bound) {
		m=y+1;

    if(lbx <= 11 && m >= 24 && m <= 25 ){
        x =  12 ;
    }else{
    if( lbx <= 13 && m == 26 ){
        x =  14 ;
    }else{
    if( m >= 27 && 3 * m >= 2 * lbx + 51 ){
        x =  m + m / 2 - 25 ;
    }else{
    if( m >= 2 * lbx + 2 && m <= 23 ){
        x =  m / 2 ;
    }else{
        x =  lbx;
}}}}
    if(m >= 2 * lbx + 2 && m <= 25 ){
        z =  0 ;
    }else{
    if( lbx <= 13 && m == 26 ){
        z =  1 ;
    }else{
    if( ubx <= 26 && m + 19 == 2 * lbx ){
        z =  10 ;
    }else{
    if( m >= 27 && 3 * m >= 2 * lbx + 51 ){
        z =  m - 25 ;
    }else{
        z =  lbx - m + (m + 1) / 2;
}}}}
		rank = y_Ranking(m, x, z, lbx, ubx);
		if (rank<=pc) y++;
	}
	return y;
}
