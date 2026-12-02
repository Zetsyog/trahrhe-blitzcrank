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
    return 5202596701;
}
/******************************** x_Ranking Polynomials ********************************/
static inline long int x_Ranking(long int x,long int y,long int z)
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

    upper_bound = 2798;
    fixed_upper_bound = 2798;

	while (x+1 < upper_bound)
	{
		m = (x + upper_bound)/2;

    if(m >= 1500 ){
        y =  2 * m - 1999 ;
    }else{
        y =  m - (m + 3) / 3 + 1;
}
    if(m >= 1500 ){
        z =  1000 ;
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

    if(m >= 1500 ){
        y =  2 * m - 1999 ;
    }else{
        y =  m - (m + 3) / 3 + 1;
}
    if(m >= 1500 ){
        z =  1000 ;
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
    if((-1501 + lbx >= 0 && -lbx + ubx >= 0 && 2798 - ubx >= 0) )
    {
        return ((((((((44795994 - 44795994 * lbx) + 44771994 * ubx) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (18002 - 24000 * ubx) * floord(ubx, 3) + 18003 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17998 - 24000 * ubx) + 35994 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (18003 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0) )
    {
        return (((((-49155195006 + 44771994 * ubx) + (18002 - 24000 * ubx) * floord(ubx, 3) + 18003 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17998 - 24000 * ubx) + 35994 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (18003 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0) )
    {
        return (((((-31441620000 + 44760000 * ubx) + (18002 - 24000 * ubx) * floord(ubx, 3) + 18003 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17998 - 24000 * ubx) + 35994 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (18003 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0) )
    {
        return ((((((((-31459599006 - 24000 * lbx) + 44771994 * ubx) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (18002 - 24000 * ubx) * floord(ubx, 3) + 18003 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17998 - 24000 * ubx) + 35994 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (18003 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0) )
    {
        return ((((((((-17955195006 - 20808000 * lbx) + 44771994 * ubx) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (18002 - 24000 * ubx) * floord(ubx, 3) + 18003 * floord(ubx, 3)*floord(ubx, 3) + floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17998 - 24000 * ubx) + 35994 * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + (18003 + 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -2799 + ubx >= 0) )
    {
        return (5200000000) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0) )
    {
        return (((((31200000000 - 24000 * lbx) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0) )
    {
        return (((((44704404000 - 20808000 * lbx) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + lbx >= 0 && 2798 - lbx >= 0 && -2799 + ubx >= 0) )
    {
        return ((((((62686404000 - 44790003 * lbx + 5997 * lbx*lbx) + (1 + 3 * lbx - 3 * lbx*lbx) * floord(lbx, 3) + (-3 + 6 * lbx) * floord(lbx, 3)*floord(lbx, 3) - 4 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (5 + 9 * lbx + 3 * lbx*lbx) * floord(1 + lbx, 3) + (-9 - 6 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 4 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (((6003 + 12006 * lbx) + (-3 + 6 * lbx) * floord(lbx, 3) - 6 * floord(lbx, 3)*floord(lbx, 3)) + (-9 - 6 * lbx) * floord(1 + lbx, 3) + 6 * floord(1 + lbx, 3)*floord(1 + lbx, 3)) * floord(2 + lbx, 3) + ((-18003 - 3 * floord(lbx, 3)) + 3 * floord(1 + lbx, 3)) * floord(2 + lbx, 3)*floord(2 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0) )
    {
        return (((((-13483596000 + 20790000 * ubx + 6000 * ubx*ubx) + (12007 - 12009 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (21 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 14 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17993 - 23991 * ubx - 3 * ubx*ubx) + (35985 + 6 * ubx) * floord(ubx, 3) - 6 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((17994 + 6 * ubx) - 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 5 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0) )
    {
        return ((((((((-13483596000 - 24000 * lbx) + 20790000 * ubx + 6000 * ubx*ubx) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (12007 - 12009 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (21 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 14 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((17993 - 23991 * ubx - 3 * ubx*ubx) + (35985 + 6 * ubx) * floord(ubx, 3) - 6 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((17994 + 6 * ubx) - 3 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 5 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && ubx >= 0 && 1298 - ubx >= 0) )
    {
        return (((((24000 + 30000 * ubx + 6000 * ubx*ubx) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && -lbx + ubx >= 0 && 1298 - ubx >= 0) )
    {
        return (((((((((24000 - 6000 * lbx - 6000 * lbx*lbx) + 30000 * ubx + 6000 * ubx*ubx) + (1 - 3 * lbx - 3 * lbx*lbx) * floord(lbx, 3) + (3 + 6 * lbx) * floord(lbx, 3)*floord(lbx, 3) - 4 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (-1 + 3 * lbx + 3 * lbx*lbx) * floord(1 + lbx, 3) + (-3 - 6 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 4 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (((-18000 - 12000 * lbx) + (3 + 6 * lbx) * floord(lbx, 3) - 6 * floord(lbx, 3)*floord(lbx, 3)) + (-3 - 6 * lbx) * floord(1 + lbx, 3) + 6 * floord(1 + lbx, 3)*floord(1 + lbx, 3)) * floord(2 + lbx, 3) + ((18000 - 3 * floord(lbx, 3)) + 3 * floord(1 + lbx, 3)) * floord(2 + lbx, 3)*floord(2 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && -lbx + ubx >= 0 && 1499 - ubx >= 0) )
    {
        return ((((((((((20808000 - 20796003 * lbx - 3 * lbx*lbx) + 20807997 * ubx + 3 * ubx*ubx) + (2 - 6 * lbx*lbx) * floord(lbx, 3) + 12 * lbx * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (4 + 12 * lbx + 6 * lbx*lbx) * floord(1 + lbx, 3) + (-12 - 12 * lbx) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 8 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (((-11997 + 6 * lbx) + 12 * lbx * floord(lbx, 3) - 12 * floord(lbx, 3)*floord(lbx, 3)) + (-12 - 12 * lbx) * floord(1 + lbx, 3) + 12 * floord(1 + lbx, 3)*floord(1 + lbx, 3)) * floord(2 + lbx, 3) + ((-3 - 6 * floord(lbx, 3)) + 6 * floord(1 + lbx, 3)) * floord(2 + lbx, 3)*floord(2 + lbx, 3)) + (-5990 + 11982 * ubx + 6 * ubx*ubx) * floord(ubx, 3) + (-17973 - 18 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 17 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-4 + 6 * ubx - 6 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-6 + 12 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 8 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + (((-17997 - 12006 * ubx) + (9 - 6 * ubx) * floord(ubx, 3) + 6 * floord(ubx, 3)*floord(ubx, 3)) + (3 + 6 * ubx) * floord(1 + ubx, 3) - 6 * floord(1 + ubx, 3)*floord(1 + ubx, 3)) * floord(2 + ubx, 3) + ((18003 + 3 * floord(ubx, 3)) - 3 * floord(1 + ubx, 3)) * floord(2 + ubx, 3)*floord(2 + ubx, 3)))/6) ;
    }
    fprintf(stderr,"Error y_Ehrhart: no corresponding domain: (,lbx,ubx) = (,%ld,%ld)\n",lbx,ubx);
    exit(1);
}  /* end y_Ehrhart */

/**************** y_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int y_Ehrhart_max(void)
{
    return (31212998)/9;
}  /* end y_Ehrhart_max */

/******************************** y_Ranking Polynomials ********************************/
static inline long int y_Ranking(long int y,long int x,long int z,long int lbx,long int ubx)
{
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-2993003999 + 3994000 * ubx - 2000 * ubx*ubx) + (2500 + 2000 * ubx) * y - 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((-2993003999 + 3994000 * ubx - 2000 * ubx*ubx) + (2500 + 2000 * ubx) * y - 500 * y*y) + 1000 * x) + z)) ;
    }
    if((lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((((-17976003000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6000 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -1500 + ubx >= 0 && 999 + lbx - ubx >= 0 && -2 - lbx + x >= 0 && 1298 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return ((((((((-17975990994 - 23994 * lbx - 12000 * lbx*lbx) + (23999994 + 24000 * lbx) * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 999 + lbx - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((((((((-17976003000 - 12000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-998999999 + 2000000 * y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((-998999999 + 2000000 * y) + z)) ;
    }
    if((lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-5999996994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((((-5999996994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((-5993999994 - 24000 * lbx) + 12000000 * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -501 + lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && -2 - lbx + x >= 0 && 1298 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((-5975996994 + 23976000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -501 + lbx >= 0 && -2799 + ubx >= 0 && -2 - lbx + x >= 0 && 1298 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((-5970011988 + 23964006 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5999996994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((-2799 + ubx >= 0 && -1003 + y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((((-5999996994 - 12000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((((-5993999994 - 12000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-2993003999 + 3994000 * ubx - 2000 * ubx*ubx) + (2500 + 2000 * ubx) * y - 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1299 + x == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((((-2990407298 + 3994000 * ubx - 2000 * ubx*ubx) + (2500 + 2000 * ubx) * y - 500 * y*y) + z) - 999 * floord(y, 2))) ;
    }
    if((-2598 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((-6362608700 + 9190000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((-6360011999 + 9190000 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((((((((-17960422794 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((((((-38193631206 - 24000 * lbx) + 55151994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((-38178051000 - 24000 * lbx) + 55151994 * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 999 + lbx - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return ((((((((-17975990994 - 23994 * lbx - 12000 * lbx*lbx) + (23999994 + 24000 * lbx) * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 999 + lbx - ubx >= 0 && -1298 + lbx + z >= 0 && 3297 - lbx - z >= 0) )
    {
        return (((((((-17960410788 - 23994 * lbx - 12000 * lbx*lbx) + (23999994 + 24000 * lbx) * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((((((((-17960422794 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((-8614607201 + 9191999 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((-8612010500 + 9191999 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-9745205999 + 3994000 * ubx - 2000 * ubx*ubx) + (5199500 + 2000 * ubx) * y - 1500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-9747802400 + 3994000 * ubx - 2000 * ubx*ubx) + (5200499 + 2000 * ubx) * y - 1500 * y*y) + 1000 * x) + z)) ;
    }
    if((-2600 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -1302 + x >= 0 && 1499 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return ((((-6367804699 + 9194000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-2599 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((-6365204700 + 9192000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((384398600 + 3994000 * ubx - 2000 * ubx*ubx) + (-2596001 + 2000 * ubx) * y) + z)) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-58489215000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-58504793406 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -1302 + x >= 0 && 1499 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return ((((((((-38224807200 - 24000 * lbx) + 55175994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((((((-38209207206 - 24000 * lbx) + 55163994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((((((2288412594 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (-15576006 + 12000 * ubx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1299 + lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return ((((((((((-44984811000 - 20808000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if(((-1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1299 + lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((((-45000389406 - 20808000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((30921469032 + 41604000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((-53385733 - 36000 * lbx) + 12000 * ubx) * y + 12798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18052528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1300 + lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx == 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2599 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-1873664500 + 3995999 * ubx - 2000 * ubx*ubx) + (-2596000 + 2000 * ubx) * y) + 1999 * x) + z) + floord(y, 2))) ;
    }
    if(((-1299 + lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2599 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return ((((((((((-17976003000 - 12000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-998999999 + 2000000 * y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1299 + x == 0 && -1 - lbx >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return ((((-996403298 + 2000000 * y) + z) - 1999 * floord(y, 2))) ;
    }
    if((-2598 + y == 0 && -1 - lbx >= 0 && -2298 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((4194403300 + 1999 * x) + z)) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1 - lbx >= 0 && -2298 + ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((4197000001 + z)) ;
    }
    if((lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-5999996994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((((((-5984416788 - 24000 * lbx) + 12000000 * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return ((((((((-5978419788 - 24000 * lbx) + 12000000 * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25176003006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25166419800 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((25191583212 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((25182000006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((-5975996994 + 23976000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((-5970011988 + 23964006 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && -1298 + lbx + z >= 0 && 3297 - lbx - z >= 0) )
    {
        return ((((((-5960416788 + 23976000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -1298 + lbx + z >= 0 && 3297 - lbx - z >= 0) )
    {
        return ((((((-5954431782 + 23964006 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((1298 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5999996994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((1298 - lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 1 + 2*lbx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return ((((((((-5984416788 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 1 + 2*lbx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return ((((((((-5978419788 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((1946998501 + 1999 * x) + z)) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && -2799 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((1945401300 + 1999 * x) + z)) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((1949595202 + z)) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -2799 + ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((1947998001 + z)) ;
    }
    if((-1 - lbx >= 0 && -2601 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-7751201999 + 7197000 * y - 1000 * y*y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -2601 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((-7756397400 + 7198999 * y - 1000 * y*y) + z)) ;
    }
    if((-2600 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -1302 + x >= 0 && 1499 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((4198399301 + 1999 * x) + z)) ;
    }
    if((-2599 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((4196403300 + 1999 * x) + z)) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((2379702600 - 599501 * y + 500 * y*y) + z)) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-46513208994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -2601 + y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-46507211994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-46513208994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -2601 + y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-46538384400 - 24000 * lbx) + 43193994 * y - 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -1302 + x >= 0 && 1499 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((((((25199991006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1302 + x >= 0 && 1499 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((((((25190395806 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25188003006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25178419800 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((14256626400 - 24000 * lbx) - 3585012 * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((14278215600 - 24000 * lbx) - 3597006 * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1299 + lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1998 + 2*ubx - y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return ((((((((-33008804994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-2799 + ubx >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1299 + lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((((-33002807994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if(((-1299 + lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1998 + 2*ubx - y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return ((((((((-33008804994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-2799 + ubx >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1299 + lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((-33033980400 - 20808000 * lbx) + 43193994 * y - 6000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((42902671836 + 41604000 * lbx + 12000 * lbx*lbx) + (-41400733 - 36000 * lbx) * y + 15798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18046534 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && -2799 + ubx >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 1499 - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((42898270038 + 41604000 * lbx + 12000 * lbx*lbx) + (-41400733 - 36000 * lbx) * y + 15798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18058528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1300 + lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5999996994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((-1300 + lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx == 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((122336501 - 598500 * y + 500 * y*y) + 1999 * x) + z) + 1000 * floord(y, 2))) ;
    }
    if((-1299 + lbx == 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((123336001 - 598500 * y + 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if(((-1299 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -1299 + lbx == 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -1998 + 2*ubx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return (((((((((-5999996994 - 12000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if(((-1299 + lbx >= 0 && -2799 + ubx >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 1499 - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -1299 + lbx == 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return (((((((((-5993999994 - 12000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((-1499499500 + 2999501 * y - 500 * y*y) + 1999 * x) + z)) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((-1500500999 + 3001500 * y - 500 * y*y) + z)) ;
    }
    if((-1002 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -502 + x >= 0 && 1298 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((((((6024003006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((lbx >= 0 && 499 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1001 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -501 + x >= 0 && 1298 - x >= 0 && 500 - x + z >= 0 && 1499 + x - z >= 0)) )
    {
        return ((((((((-8996997000 - 24000 * lbx) + 17997006 * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-501 + x == 0 && -1002 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((6030012000 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((lbx >= 0 && 499 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) || (-500 + x == 0 && -1001 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((-9003005994 - 24000 * lbx) + 18009000 * y - 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1002 + y == 0 && -500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -502 + x >= 0 && 1298 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((669666501 + 1999 * x) + z)) ;
    }
    if((-1002 + y == 0 && -500 + lbx == 0 && -2799 + ubx >= 0 && -502 + x >= 0 && 1298 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((669664502 + 1999 * x) + z)) ;
    }
    if((-1002 + y == 0 && -501 + lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((((((9036015006 - 12048000 * lbx + 12000 * lbx*lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1 + 2*lbx - y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1001 + y == 0 && -500 + lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && 500 - x + z >= 0 && 1499 + x - z >= 0)) )
    {
        return ((((((((-9000003000 - 24000 * lbx + 12000 * lbx*lbx) + (18000006 - 12000 * lbx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-lbx + x == 0 && -1002 + y == 0 && -501 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && 501 - lbx + z >= 0 && 1498 + lbx - z >= 0) || (-501 + x == 0 && -1002 + y == 0 && -500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((9036015006 - 12036000 * lbx + 12000 * lbx*lbx) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-lbx + x == 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && -1001 + y == 0 && -500 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && 500 - lbx + z >= 0 && 1499 + lbx - z >= 0) || (-501 + x == 0 && -1002 + y == 0 && -500 + lbx == 0 && -2799 + ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((((((-9000003000 - 12000 * lbx + 12000 * lbx*lbx) + (18000006 - 12000 * lbx) * y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((((6 - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6000 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && 1298 - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((((((6 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6000 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -2 - lbx + x >= 0 && 1298 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return ((((((((((12012 - 23994 * lbx - 12000 * lbx*lbx) + (18000 + 24000 * lbx) * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 1298 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((((((((((6 - 12000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && -867 + y >= 0 && 1000 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((1 + 1000 * y + 1000 * y*y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -867 + y >= 0 && 1000 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((1 + 1000 * y + 1000 * y*y) + z)) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && -867 + y >= 0 && 1000 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1298 - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 24000 * lbx) + 6000 * y + 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && -867 + y >= 0 && 1000 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((6 - 24000 * lbx) + 6000 * y + 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && -433 + lbx >= 0 && 499 - lbx >= 0 && -2 - 3*lbx + ubx >= 0 && -2 - lbx + x >= 0 && 1298 - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((24012 + 24006 * lbx + 24000 * lbx*lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-867 + y >= 0 && 1000 - y >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 24000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 1298 - lbx >= 0 && -867 + y >= 0 && 1000 - y >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -433 + lbx >= 0 && 499 - lbx >= 0 && -2 - 3*lbx + ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((((6 - 12000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-2993003999 + 3994000 * ubx - 2000 * ubx*ubx) + (2500 + 2000 * ubx) * y - 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((-2990005499 + 3994000 * ubx - 2000 * ubx*ubx) + (2500 + 2000 * ubx) * y - 500 * y*y) + z) - 999 * floord(y, 2))) ;
    }
    if((-2598 + y == 0 && -1 - lbx >= 0 && 2297 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((-6362608700 + 9190000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return (((-6359610200 + 9190000 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-1 - lbx >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-998999999 + 2000000 * y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -1 - lbx >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((-996001499 + 2000000 * y) + z) - 1999 * floord(y, 2))) ;
    }
    if((-2598 + y == 0 && -1 - lbx >= 0 && -2298 + ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((4194403300 + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && -1 - lbx >= 0 && -2298 + ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((4197401800 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((1006997002 + z)) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1997 - 2*ubx + y >= 0 && 2597 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((((-17958012000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && 2297 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((((((-38193631206 - 24000 * lbx) + 55151994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return (((((((-38175640206 - 24000 * lbx) + 55151994 * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-5999996994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 2597 - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx) + 12000000 * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1998 + 2*ubx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((-5982005994 - 24000 * lbx) + 12000000 * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && lbx >= 0 && -2799 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-5976008994 - 24000 * lbx) + 12000000 * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25176003006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25166419800 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((((((25193994006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((((((25184410800 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((6041994006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((6041982012 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && 999 + lbx - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return ((((((((-17975990994 - 23994 * lbx - 12000 * lbx*lbx) + (23999994 + 24000 * lbx) * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && 999 + lbx - ubx >= 0 && -1499 + lbx + z >= 0 && 3498 - lbx - z >= 0) )
    {
        return (((((((-17957999994 - 23994 * lbx - 12000 * lbx*lbx) + (23999994 + 24000 * lbx) * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((1298 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 1 + 2*lbx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((((-17958012000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && 2297 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((-8614607201 + 9191999 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -1500 + ubx >= 0 && 2297 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return (((-8611608701 + 9191999 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 1000 + lbx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((-5975996994 + 23976000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 1000 + lbx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((-5970011988 + 23964006 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && -1499 + lbx + z >= 0 && 3498 - lbx - z >= 0) )
    {
        return ((((((-5958005994 + 23976000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1297 - lbx >= 0 && -2799 + ubx >= 0 && -1499 + lbx + z >= 0 && 3498 - lbx - z >= 0) )
    {
        return ((((((-5952020988 + 23964006 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((1298 - lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5999996994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((1298 - lbx >= 0 && -2799 + ubx >= 0 && 1 + 2*lbx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 1 + 2*lbx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-5982005994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 1 + 2*lbx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-5976008994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((1946998501 + 1999 * x) + z)) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((1945401300 + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -2298 + ubx >= 0 && 2798 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((1949997001 + z)) ;
    }
    if((-1500 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -2799 + ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((1948399800 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((672665001 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -500 + lbx == 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((672663002 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -501 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((9054006006 - 12048000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -501 + lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((9053994012 - 12048000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-9745205999 + 3994000 * ubx - 2000 * ubx*ubx) + (5199500 + 2000 * ubx) * y - 1500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-2733 + y == 0 && -1 - lbx >= 0 && 2365 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return ((((-6740270633 + 9460000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((-9742207499 + 3994000 * ubx - 2000 * ubx*ubx) + (5199500 + 2000 * ubx) * y - 1500 * y*y) + z) - 999 * floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2365 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return (((-6737272133 + 9460000 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-1 - lbx >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-7751201999 + 7197000 * y - 1000 * y*y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-2733 + y == 0 && -1 - lbx >= 0 && -2366 + ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((4446179367 + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -1 - lbx >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((-7748203499 + 7197000 * y - 1000 * y*y) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1 - lbx >= 0 && -2366 + ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((4449177867 + z)) ;
    }
    if((-2600 + y == 0 && -1 - lbx >= 0 && 2298 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return ((((-6367804699 + 9194000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-2599 + y == 0 && -1 - lbx >= 0 && 2298 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((-6365204700 + 9192000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -2600 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -200 + z >= 0 && 2199 - z >= 0) )
    {
        return (((-6364806199 + 9194000 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-1500 + x == 0 && -2599 + y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return (((-6362206200 + 9192000 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-2600 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -1501 + x >= 0 && 2299 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((4198399301 + 1999 * x) + z)) ;
    }
    if((-2599 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((4196403300 + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -2600 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -200 + z >= 0 && 2199 - z >= 0) )
    {
        return ((4201397801 + z)) ;
    }
    if((-1500 + x == 0 && -2599 + y == 0 && -1 - lbx >= 0 && -2299 + ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((4199401800 + z)) ;
    }
    if((-1 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-9745205999 + 3994000 * ubx - 2000 * ubx*ubx) + (5199500 + 2000 * ubx) * y - 1500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-9747802400 + 3994000 * ubx - 2000 * ubx*ubx) + (5200499 + 2000 * ubx) * y - 1500 * y*y) + 1000 * x) + z)) ;
    }
    if((-2734 + y == 0 && -1 - lbx >= 0 && 2365 - ubx >= 0 && -1503 + x >= 0 && ubx - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return ((((-6743272632 + 9462000 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && -1 - lbx >= 0 && -1502 + ubx >= 0 && 2365 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return (((-6740270134 + 9462000 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-2734 + y == 0 && -1 - lbx >= 0 && -2366 + ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return (((4447907368 + 1999 * x) + z)) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && -1 - lbx >= 0 && -2366 + ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return ((4450909866 + z)) ;
    }
    if((-1 - lbx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-7751201999 + 7197000 * y - 1000 * y*y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((-7756397400 + 7198999 * y - 1000 * y*y) + z)) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-58489215000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2733 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2365 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return ((((((((-40459602804 - 24000 * lbx) + 56771994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((((-58471224000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2365 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return (((((((-40441611804 - 24000 * lbx) + 56771994 * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-46513208994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-46507211994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-2733 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((((((26687463006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2733 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((((((26677076202 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((-46495217994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -2601 + y >= 0 && 2732 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-46489220994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((((((26705454006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((((((26695067202 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2298 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return ((((((((-38224807200 - 24000 * lbx) + 55175994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2298 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((((((-38209207206 - 24000 * lbx) + 55163994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -200 + z >= 0 && 2199 - z >= 0) )
    {
        return (((((((-38206816200 - 24000 * lbx) + 55175994 * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2298 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return (((((((-38191216206 - 24000 * lbx) + 55163994 * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2299 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((((((25199991006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2299 - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((((((25190395806 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25188003006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2298 - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((25178419800 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -200 + z >= 0 && 2199 - z >= 0) )
    {
        return ((((((25217982006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -200 + z >= 0 && 2199 - z >= 0) )
    {
        return ((((((25208386806 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((((((25205994006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -201 + z >= 0 && 2200 - z >= 0) )
    {
        return ((((((25196410800 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-58489215000 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-58504793406 - 24000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2734 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2365 - ubx >= 0 && -1503 + x >= 0 && ubx - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return ((((((((-40477614798 - 24000 * lbx) + 56783994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1502 + ubx >= 0 && 2365 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return (((((((-40459599810 - 24000 * lbx) + 56783994 * ubx - 12000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2734 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return (((((((26697843006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2734 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return (((((((26687444208 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return ((((((26715857994 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return ((((((26705459196 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-46513208994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -2735 + y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-46507211994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-46513208994 - 24000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -2735 + y >= 0 && 5199 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-46538384400 - 24000 * lbx) + 43193994 * y - 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && 2732 - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-44984811000 - 20808000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2733 + y == 0 && -1299 + lbx >= 0 && 1498 - lbx >= 0 && 2365 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return ((((((((-26955198804 - 20808000 * lbx) + 56771994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1299 + lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2732 - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((((-44966820000 - 20808000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1299 + lbx >= 0 && 1498 - lbx >= 0 && -1500 + ubx >= 0 && 2365 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return (((((((-26937207804 - 20808000 * lbx) + 56771994 * ubx - 12000 * ubx*ubx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 2798 - ubx >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-33008804994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && -2799 + ubx >= 0 && 2732 - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-33002807994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-2733 + y == 0 && -1299 + lbx >= 0 && 1498 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((((((40191867006 - 20808000 * lbx) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2733 + y == 0 && -1299 + lbx >= 0 && 1498 - lbx >= 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((((((40181480202 - 20808000 * lbx) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1299 + lbx >= 0 && 2798 - ubx >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((-32990813994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1299 + lbx >= 0 && -2799 + ubx >= 0 && 2732 - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-32984816994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1299 + lbx >= 0 && 1498 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((((((40209858006 - 20808000 * lbx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1299 + lbx >= 0 && 1498 - lbx >= 0 && -2799 + ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((((((40199471202 - 20808000 * lbx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && 2732 - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((30921469032 + 41604000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((-53385733 - 36000 * lbx) + 12000 * ubx) * y + 12798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18052528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1300 + lbx >= 0 && 1499 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-17976003000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx == 0 && 1997 - 2*ubx + y >= 0 && 2599 - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-1873664500 + 3995999 * ubx - 2000 * ubx*ubx) + (-2596000 + 2000 * ubx) * y) + 1999 * x) + z) + floord(y, 2))) ;
    }
    if((-2733 + y == 0 && -1499 + lbx == 0 && 2365 - ubx >= 0 && -1501 + x >= 0 && ubx - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return ((((-9689067134 + 9461999 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -1299 + lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2732 - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((30939460032 + 41604000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((-53385733 - 36000 * lbx) + 12000 * ubx) * y + 12798 * y*y + y*y*y) + 6 * z) + (-18052528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((((((-17958012000 - 24000 * lbx + 12000 * lbx*lbx) + 23975994 * ubx - 12000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2599 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return (((((-1870666000 + 3995999 * ubx - 2000 * ubx*ubx) + (-2596000 + 2000 * ubx) * y) + z) + floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1499 + lbx == 0 && -1500 + ubx >= 0 && 2365 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return (((-9686068634 + 9461999 * ubx - 2000 * ubx*ubx) + z)) ;
    }
    if((-1299 + lbx >= 0 && 2798 - ubx >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((42902671836 + 41604000 * lbx + 12000 * lbx*lbx) + (-41400733 - 36000 * lbx) * y + 15798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18046534 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && -2799 + ubx >= 0 && 2732 - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((42898270038 + 41604000 * lbx + 12000 * lbx*lbx) + (-41400733 - 36000 * lbx) * y + 15798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18058528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1300 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5999996994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((-1300 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-5993999994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx == 0 && 2798 - ubx >= 0 && 2599 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((122336501 - 598500 * y + 500 * y*y) + 1999 * x) + z) + 1000 * floord(y, 2))) ;
    }
    if((-1299 + lbx == 0 && -2799 + ubx >= 0 && 2599 - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((123336001 - 598500 * y + 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-2733 + y == 0 && -1499 + lbx == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((1502110501 + 1999 * x) + z)) ;
    }
    if((-2733 + y == 0 && -1499 + lbx == 0 && -2799 + ubx >= 0 && -1501 + x >= 0 && 2365 - x >= 0 && 1366 - x + z >= 0 && 633 + x - z >= 0) )
    {
        return (((1500379367 + 1999 * x) + z)) ;
    }
    if((-1500 + x == 0 && -1299 + lbx >= 0 && 2798 - ubx >= 0 && 2732 - y >= 0 && -1998 + 2*ubx - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((42920662836 + 41604000 * lbx + 12000 * lbx*lbx) + (-41400733 - 36000 * lbx) * y + 15798 * y*y + y*y*y) + 6 * z) + (-18046534 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1299 + lbx >= 0 && -2799 + ubx >= 0 && 2732 - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((42916261038 + 41604000 * lbx + 12000 * lbx*lbx) + (-41400733 - 36000 * lbx) * y + 15798 * y*y + y*y*y) + 6 * z) + (-18058528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-5982005994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + 6000 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((((((-5976008994 - 24000 * lbx + 12000 * lbx*lbx) + (11997000 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1500 + x == 0 && -1299 + lbx == 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -1998 + 2*ubx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((125335001 - 598500 * y + 500 * y*y) + z) + 1000 * floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -1299 + lbx == 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) )
    {
        return ((((126334501 - 598500 * y + 500 * y*y) + z) - 999 * floord(y, 2))) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1499 + lbx == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((1505109001 + z)) ;
    }
    if((-1500 + x == 0 && -2733 + y == 0 && -1499 + lbx == 0 && -2799 + ubx >= 0 && -134 + z >= 0 && 2133 - z >= 0) )
    {
        return ((1503377867 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((9054006006 - 12048000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((9053994012 - 12048000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((28141001 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -1299 + lbx == 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((28139002 + z)) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-44984811000 - 20808000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-45000389406 - 20808000 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2734 + y == 0 && -1299 + lbx >= 0 && 1499 - lbx >= 0 && 2365 - ubx >= 0 && -1503 + x >= 0 && ubx - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return ((((((((-26973210798 - 20808000 * lbx) + 56783994 * ubx - 12000 * ubx*ubx) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && -1299 + lbx >= 0 && 1499 - lbx >= 0 && -1502 + ubx >= 0 && 2365 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return (((((((-26955195810 - 20808000 * lbx) + 56783994 * ubx - 12000 * ubx*ubx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2734 + y == 0 && -1299 + lbx >= 0 && 1499 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return (((((((40202247006 - 20808000 * lbx) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2734 + y == 0 && -1299 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return (((((((40191848208 - 20808000 * lbx) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && -1299 + lbx >= 0 && 1499 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return ((((((40220261994 - 20808000 * lbx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1502 + x == 0 && -2734 + y == 0 && -1299 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0) )
    {
        return ((((((40209863196 - 20808000 * lbx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-33008804994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -2735 + y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-33002807994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-33008804994 - 20808000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -2735 + y >= 0 && 5199 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((-33033980400 - 20808000 * lbx) + 43193994 * y - 6000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && -1500 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((-1499499500 + 2999501 * y - 500 * y*y) + 1999 * x) + z)) ;
    }
    if((-1299 + x == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((-1496902799 + 2999501 * y - 500 * y*y) + z)) ;
    }
    if((-1 - lbx >= 0 && 1499 - ubx >= 0 && 2597 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && -1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 2597 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return ((((((((15580212 - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && -1 - lbx >= 0 && 1499 - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((-20217628200 + 31170000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((-20202047994 + 31170000 * ubx - 6000 * ubx*ubx) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if(((-1 - lbx >= 0 && -1500 + ubx >= 0 && 1000 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1 - lbx >= 0 && 1499 - ubx >= 0 && 2 + 2*ubx - 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((1 + 1000 * y + 1000 * y*y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if(((-1299 + x == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && -867 + y >= 0 && 1000 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) || (-1299 + x == 0 && -1 - lbx >= 0 && 1499 - ubx >= 0 && -867 + y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return ((((2596702 + 1000 * y + 1000 * y*y) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1002 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((((((6024003006 - 24000 * lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((lbx >= 0 && 499 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1001 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 500 - x + z >= 0 && 1499 + x - z >= 0)) )
    {
        return ((((((((-8996997000 - 24000 * lbx) + 17997006 * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -1002 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -798 + z >= 0 && 2797 - z >= 0) )
    {
        return ((((((6039583212 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1299 + x == 0 && lbx >= 0 && 499 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) || (-1299 + x == 0 && -1001 + y == 0 && lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -799 + z >= 0 && 2798 - z >= 0)) )
    {
        return (((((((-8981416794 - 24000 * lbx) + 17997006 * y - 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((lbx >= 0 && 1499 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 2597 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 2597 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((((((((((15580212 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && 1499 - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((((((((-20217628200 - 24000 * lbx) + 31170000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((((-20202047994 - 24000 * lbx) + 31170000 * ubx - 6000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if(((lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && 1000 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (lbx >= 0 && 1499 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((((6 - 24000 * lbx) + 6000 * y + 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if(((-1299 + x == 0 && lbx >= 0 && -1500 + ubx >= 0 && -3 - 2*lbx + y >= 0 && -867 + y >= 0 && 1000 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) || (-1299 + x == 0 && lbx >= 0 && 1499 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -867 + y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return ((((((((15580212 - 24000 * lbx) + 6000 * y + 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1002 + y == 0 && -500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((669666501 + 1999 * x) + z)) ;
    }
    if((-1002 + y == 0 && -500 + lbx == 0 && -2799 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((669664502 + 1999 * x) + z)) ;
    }
    if((-1299 + x == 0 && -1002 + y == 0 && -500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -798 + z >= 0 && 2797 - z >= 0) )
    {
        return ((672263202 + z)) ;
    }
    if((-1299 + x == 0 && -1002 + y == 0 && -500 + lbx == 0 && -2799 + ubx >= 0 && -798 + z >= 0 && 2797 - z >= 0) )
    {
        return ((672261203 + z)) ;
    }
    if((-1002 + y == 0 && -501 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((((((9036015006 - 12048000 * lbx + 12000 * lbx*lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((1298 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1 + 2*lbx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1001 + y == 0 && -500 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 500 - x + z >= 0 && 1499 + x - z >= 0)) )
    {
        return ((((((((-9000003000 - 24000 * lbx + 12000 * lbx*lbx) + (18000006 - 12000 * lbx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -1002 + y == 0 && -501 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -798 + z >= 0 && 2797 - z >= 0) )
    {
        return ((((((9051595212 - 12048000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1299 + x == 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && 1 + 2*lbx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) || (-1299 + x == 0 && -1001 + y == 0 && -500 + lbx >= 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -799 + z >= 0 && 2798 - z >= 0)) )
    {
        return (((((((-8984422794 - 24000 * lbx + 12000 * lbx*lbx) + (18000006 - 12000 * lbx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && 1499 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return ((((((((((12012 - 23994 * lbx - 12000 * lbx*lbx) + (18000 + 24000 * lbx) * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2 - 2*lbx + y == 0 && 1297 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -1298 + lbx + z >= 0 && 3297 - lbx - z >= 0) )
    {
        return (((((((((15592218 - 23994 * lbx - 12000 * lbx*lbx) + (18000 + 24000 * lbx) * ubx - 6000 * ubx*ubx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((1298 - lbx >= 0 && 1499 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && 1298 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) )
    {
        return (((((((((((15580212 - 24000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-2598 + y == 0 && -1298 + lbx == 0 && 1499 - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((-33711640200 + 31170000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -2598 + y == 0 && -1298 + lbx == 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((-33696059994 + 31170000 * ubx - 6000 * ubx*ubx) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if(((-2 - 2*lbx + y == 0 && -2 - 3*lbx + ubx >= 0 && 1499 - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 3 + 3*lbx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) || (-2 - 2*lbx + y == 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 3 + 3*lbx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0)) )
    {
        return (((((((24012 + 24006 * lbx + 24000 * lbx*lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1299 + x == 0 && -2 - 2*lbx + y == 0 && -433 + lbx >= 0 && -2 - 3*lbx + ubx >= 0 && 1499 - ubx >= 0 && -1298 + lbx + z >= 0 && 3297 - lbx - z >= 0) || (-1299 + x == 0 && -2 - 2*lbx + y == 0 && -433 + lbx >= 0 && 499 - lbx >= 0 && -1500 + ubx >= 0 && -1298 + lbx + z >= 0 && 3297 - lbx - z >= 0)) )
    {
        return ((((((15604218 + 24006 * lbx + 24000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((1298 - lbx >= 0 && -1500 + ubx >= 0 && 1000 - y >= 0 && 1 + 2*lbx - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (1298 - lbx >= 0 && 1499 - ubx >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((((6 - 24000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if(((-1299 + x == 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && -867 + y >= 0 && 1000 - y >= 0 && 1 + 2*lbx - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) || (-1299 + x == 0 && 1298 - lbx >= 0 && 1499 - ubx >= 0 && -867 + y >= 0 && 1 + 2*lbx - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return ((((((((15580212 - 24000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + x == 0 && -866 + y == 0 && -432 + lbx == 0 && -1299 + ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) )
    {
        return ((502857135 + z)) ;
    }
    if((-1299 + x == 0 && -866 + y == 0 && -433 + lbx >= 0 && 1297 - lbx >= 0 && -1299 + ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) )
    {
        return ((((((6765186810 - 10416000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2600 + y == 0 && -1 - lbx >= 0 && 1499 - ubx >= 0 && -1302 + x >= 0 && ubx - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return (((((((-20248804194 + 31194000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-2599 + y == 0 && -1 - lbx >= 0 && 1499 - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return (((((((-20233204200 + 31182000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && -1 - lbx >= 0 && -1301 + ubx >= 0 && 1499 - ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && -1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((20264415600 - 6000 * ubx - 6000 * ubx*ubx) + (-15576006 + 12000 * ubx) * y) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && 1499 - ubx >= 0 && -2601 + y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-40513211994 - 6000 * ubx - 6000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && 1499 - ubx >= 0 && -2601 + y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-40528790400 - 6000 * ubx - 6000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && 1499 - ubx >= 0 && -1302 + x >= 0 && ubx - x >= 0 && 1300 - x + z >= 0 && 699 + x - z >= 0) )
    {
        return ((((((((((-20248804194 - 24000 * lbx) + 31194000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && 1499 - ubx >= 0 && -1300 + x >= 0 && ubx - x >= 0 && 1299 - x + z >= 0 && 700 + x - z >= 0) )
    {
        return ((((((((((-20233204200 - 24000 * lbx) + 31182000 * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if(((-1301 + x == 0 && -2600 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1301 + ubx >= 0 && 1499 - ubx >= 0 && -1 + z >= 0 && 2000 - z >= 0) || (-1299 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((((((((20264415600 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (-15576006 + 12000 * ubx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 1499 - ubx >= 0 && -2601 + y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((-40513211994 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 1298 - lbx >= 0 && 1499 - ubx >= 0 && -2601 + y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((((-40528790400 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -866 + y == 0 && lbx >= 0 && 431 - lbx >= 0 && -1299 + ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) )
    {
        return ((((((4515318810 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + x == 0 && -866 + y == 0 && -1 - lbx >= 0 && -1299 + ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) )
    {
        return ((752553135 + z)) ;
    }
    if((-1501 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && -5203 - 2*lbx + 3*y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((-26984820000 - 44795994 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1500 + lbx == 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-12697468500 + 3995999 * ubx - 2000 * ubx*ubx) + (5199500 + 2000 * ubx) * y - 1500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1501 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && -5203 - 2*lbx + 3*y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((-27000398406 - 44795994 * lbx) + 23975994 * ubx - 12000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + lbx == 0 && 1997 - 2*ubx + y >= 0 && -2735 + y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((-12700064901 + 3995999 * ubx - 2000 * ubx*ubx) + (5200499 + 2000 * ubx) * y - 1500 * y*y) + 1000 * x) + z)) ;
    }
    if((-1501 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((9196000 - 3999999 * lbx + 2000 * lbx*lbx) + 3995999 * ubx - 2000 * ubx*ubx) + (-2000 * lbx + 2000 * ubx) * y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-2734 + y == 0 && -1500 + lbx == 0 && 2365 - ubx >= 0 && -1503 + x >= 0 && ubx - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return ((((-9695535133 + 9463999 * ubx - 2000 * ubx*ubx) + 1999 * x) + z)) ;
    }
    if((-1501 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((3998000 - 4001999 * lbx + 2000 * lbx*lbx) + 3995999 * ubx - 2000 * ubx*ubx) + ((2000 - 2000 * lbx) + 2000 * ubx) * y) + 1999 * x) + z) + floord(y, 2))) ;
    }
    if((-1500 + lbx == 0 && 1997 - 2*ubx + y >= 0 && 2733 - y >= 0 && -1501 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((-1499000500 + 3995999 * ubx - 2000 * ubx*ubx) + (-2998000 + 2000 * ubx) * y) + 1999 * x) + z) + floord(y, 2))) ;
    }
    if(((-1501 + lbx >= 0 && 1997 - 2*ubx + y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1501 + lbx >= 0 && -lbx + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0)) )
    {
        return (((((((3998000 - 3999999 * lbx + 2000 * lbx*lbx) + 3995999 * ubx - 2000 * ubx*ubx) + ((2000 - 2000 * lbx) + 2000 * ubx) * y) - x) + z) + floord(y, 2))) ;
    }
    if(((-1500 + x == 0 && -1500 + lbx == 0 && -1500 + ubx >= 0 && 1997 - 2*ubx + y >= 0 && 2733 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) || (-1502 + x == 0 && -2734 + y == 0 && -1500 + lbx == 0 && -1502 + ubx >= 0 && 2365 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0)) )
    {
        return ((((((-1496000500 + 3995999 * ubx - 2000 * ubx*ubx) + (-2998000 + 2000 * ubx) * y) - x) + z) + floord(y, 2))) ;
    }
    if((-1501 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((2005197001 - 3999999 * lbx + 2000 * lbx*lbx) + (1997500 - 2000 * lbx) * y + 500 * y*y) + 1999 * x) + z) - 1000 * floord(y, 2))) ;
    }
    if((-2734 + y == 0 && -1500 + lbx == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0) )
    {
        return (((1500374501 + 1999 * x) + z)) ;
    }
    if(((-1501 + lbx >= 0 && -2799 + ubx >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-2734 + y == 0 && -1500 + lbx == 0 && -2799 + ubx >= 0 && -1503 + x >= 0 && 2366 - x >= 0 && 1367 - x + z >= 0 && 632 + x - z >= 0)) )
    {
        return ((((((2003198001 - 3998000 * lbx + 2000 * lbx*lbx) + (1997500 - 2000 * lbx) * y + 500 * y*y) + 1999 * x) + z) - 2999 * floord(y, 2))) ;
    }
    if((-1501 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((1999999001 - 4001999 * lbx + 2000 * lbx*lbx) + (1999500 - 2000 * lbx) * y + 500 * y*y) + 1999 * x) + z) + 1000 * floord(y, 2))) ;
    }
    if((-1501 + lbx >= 0 && -2799 + ubx >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((1998000001 - 4000000 * lbx + 2000 * lbx*lbx) + (1999500 - 2000 * lbx) * y + 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1500 + lbx == 0 && 2798 - ubx >= 0 && 2733 - y >= 0 && -1998 + 2*ubx - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((497000501 - 1000500 * y + 500 * y*y) + 1999 * x) + z) + 1000 * floord(y, 2))) ;
    }
    if((-1500 + lbx == 0 && -2799 + ubx >= 0 && 2733 - y >= 0 && -1501 + x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((498000001 - 1000500 * y + 500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if(((-1501 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1501 + lbx >= 0 && 2798 - ubx >= 0 && 1997 - 2*lbx + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0)) )
    {
        return ((((((1999999001 - 3999999 * lbx + 2000 * lbx*lbx) + (1999500 - 2000 * lbx) * y + 500 * y*y) - x) + z) + 1000 * floord(y, 2))) ;
    }
    if(((-1500 + x == 0 && -1500 + lbx == 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && 2733 - y >= 0 && -1998 + 2*ubx - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) || (-1502 + x == 0 && -2734 + y == 0 && -1500 + lbx == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0)) )
    {
        return (((((500000501 - 1000500 * y + 500 * y*y) - x) + z) + 1000 * floord(y, 2))) ;
    }
    if(((-1501 + lbx >= 0 && -2799 + ubx >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && 5199 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1501 + lbx >= 0 && -2799 + ubx >= 0 && 1997 - 2*lbx + y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1500 + x == 0 && -1500 + lbx == 0 && -2799 + ubx >= 0 && -1003 + y >= 0 && 2733 - y >= 0 && -3000 + y + 2*z >= 0 && 6999 - y - 2*z >= 0) || (-1502 + x == 0 && -2734 + y == 0 && -1500 + lbx == 0 && -2799 + ubx >= 0 && -135 + z >= 0 && 2134 - z >= 0)) )
    {
        return ((((((1998000001 - 3998000 * lbx + 2000 * lbx*lbx) + (1999500 - 2000 * lbx) * y + 500 * y*y) - x) + z) - 999 * floord(y, 2))) ;
    }
    if((-1501 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-15008813994 - 44795994 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + lbx == 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((-10701467499 + 7197000 * y - 1000 * y*y) + 1999 * x) + z)) ;
    }
    if(((-1501 + lbx >= 0 && -2799 + ubx >= 0 && -5203 - 2*lbx + 3*y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1500 + lbx == 0 && -2799 + ubx >= 0 && -2735 + y >= 0 && 5197 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((((-15020807994 - 44784000 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((-1501 + lbx >= 0 && 2798 - ubx >= 0 && -1998 + 2*ubx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((-15008813994 - 44795994 * lbx) + 43182000 * y - 6000 * y*y) + 11994 * x) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + lbx == 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1998 + 2*ubx - y >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((-10701467499 + 7197000 * y - 1000 * y*y) + 1999 * x) + z)) ;
    }
    if(((-1501 + lbx >= 0 && -2799 + ubx >= 0 && -5203 - 2*lbx + 3*y >= 0 && 5199 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1500 + lbx == 0 && -2799 + ubx >= 0 && -2735 + y >= 0 && 5199 - 3*y + 2*x >= 0 && 1998 + y - 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0)) )
    {
        return (((((((-15051980400 - 44784000 * lbx) + 43193994 * y - 6000 * y*y) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && 1298 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1 - lbx >= 0 && 1298 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return ((((((((6 - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6000 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((lbx >= 0 && 1298 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && 1298 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -3 - 2*ubx + 3*y >= 0 && ubx - x >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((((((6 - 24000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (15000 + 12000 * ubx) * y - 3000 * y*y) + 6000 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 1298 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && -2 - lbx + x >= 0 && ubx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return ((((((((((12012 - 23994 * lbx - 12000 * lbx*lbx) + (18000 + 24000 * lbx) * ubx - 6000 * ubx*ubx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((1298 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && -lbx + ubx >= 0 && 1298 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && -1 - lbx + ubx >= 0 && 1298 - ubx >= 0 && 1 + 3*lbx - ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return ((((((((((((6 - 12000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-2 - 2*lbx + y == 0 && 432 - lbx >= 0 && -2 - 3*lbx + ubx >= 0 && -2 - lbx + x >= 0 && 1298 - x >= 0 && ubx - x >= 0 && 3 + 3*lbx - x >= 0 && 1 + lbx - x + z >= 0 && 1998 - lbx + x - z >= 0) )
    {
        return (((((((24012 + 24006 * lbx + 24000 * lbx*lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((866 - y >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*lbx + 3*y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1 - lbx + x >= 0 && 1298 - x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 24000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if(((-lbx + x == 0 && 866 - y >= 0 && 1 + 2*lbx - y >= 0 && -3 - 2*lbx + 3*y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + y == 0 && lbx >= 0 && 432 - lbx >= 0 && -2 - 3*lbx + ubx >= 0 && z >= 0 && 1999 - z >= 0)) )
    {
        return (((((((((6 - 12000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && 866 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1298 - x >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 24000 * lbx) + 6000 * y + 6000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 11994 * floord(y, 2)))/6) ;
    }
    if((lbx >= 0 && -3 - 2*lbx + y >= 0 && 866 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((((((6 - 24000 * lbx) + 6000 * y + 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1 - lbx >= 0 && 866 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1298 - x >= 0 && ubx - x >= 0 && -1 - y + 2*x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((1 + 1000 * y + 1000 * y*y) + 1999 * x) + z) - 1999 * floord(y, 2))) ;
    }
    if((-1 - lbx >= 0 && -1 + y >= 0 && 866 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && 1 - y + 2*x >= 0 && y - 2*x >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((1 + 1000 * y + 1000 * y*y) + z)) ;
    }
    if((-1002 + y == 0 && -1300 + lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((((((9036015006 - 12048000 * lbx + 12000 * lbx*lbx) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1300 + lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1001 + y == 0 && -1300 + lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && 500 - x + z >= 0 && 1499 + x - z >= 0)) )
    {
        return ((((((((-9000003000 - 24000 * lbx + 12000 * lbx*lbx) + (18000006 - 12000 * lbx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1002 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 501 - x + z >= 0 && 1498 + x - z >= 0) )
    {
        return (((25142501 + 1999 * x) + z)) ;
    }
    if(((-1299 + lbx == 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-1001 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && 500 - x + z >= 0 && 1499 + x - z >= 0)) )
    {
        return ((((-377664500 + 402001 * y) + 1999 * x) + z)) ;
    }
    if(((-lbx + x == 0 && -1002 + y == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && 501 - lbx + z >= 0 && 1498 + lbx - z >= 0) || (-1299 + x == 0 && -1002 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -798 + z >= 0 && 2797 - z >= 0)) )
    {
        return ((((((9036015006 - 12036006 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-lbx + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -1299 + lbx == 0 && -2799 + ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0) || (-lbx + x == 0 && -1001 + y == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && 500 - lbx + z >= 0 && 1499 + lbx - z >= 0) || (-1299 + x == 0 && -1001 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -799 + z >= 0 && 2798 - z >= 0)) )
    {
        return (((((((-9000003000 - 12006 * lbx + 12000 * lbx*lbx) + (18000006 - 12000 * lbx) * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - ubx >= 0 && -5203 - 2*lbx + 3*y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((-27008807994 - 20808000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (31197000 + 12000 * ubx) * y - 9000 * y*y) + 11994 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - ubx >= 0 && -5203 - 2*lbx + 3*y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((((-27024386400 - 20808000 * lbx) - 6000 * ubx - 6000 * ubx*ubx) + (31202994 + 12000 * ubx) * y - 9000 * y*y) + 6000 * x) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1299 + lbx >= 0 && 1499 - ubx >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && ubx - x >= 0 && 5197 - 3*y + 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((48897472038 + 41604000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((-53385733 - 36000 * lbx) + 12000 * ubx) * y + 12798 * y*y + y*y*y) + 11994 * x) + 6 * z) + (-18052528 + 20808 * y - 6 * y*y) * floord(lbx, 3) + (-20808 + 12 * y) * floord(lbx, 3)*floord(lbx, 3) - 8 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)))/6) ;
    }
    if((-1300 + lbx >= 0 && 1499 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return ((((((((((((6 - 24000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx == 0 && 1499 - ubx >= 0 && 2599 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -1300 + x >= 0 && ubx - x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6734016006 - 6000 * ubx - 6000 * ubx*ubx) + (-15576000 + 12000 * ubx) * y) + 11994 * x) + 6 * z) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if(((-1299 + lbx >= 0 && 1499 - ubx >= 0 && -5200 - 2*lbx + 3*y >= 0 && 5202 + 2*lbx - 3*y >= 0 && ubx - x >= 0 && 5199 - 3*y + 2*x >= 0 && -5198 + 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) || (-lbx + x == 0 && -1300 + lbx >= 0 && -lbx + ubx >= 0 && 1499 - ubx >= 0 && -3 - 2*ubx + 3*y >= 0 && 5199 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -1299 + lbx == 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 2599 - y >= 0 && -3 - 2*ubx + 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return ((((((((((((6 - 12000 * lbx + 12000 * lbx*lbx) - 6000 * ubx - 6000 * ubx*ubx) + ((12000 - 12000 * lbx) + 12000 * ubx) * y) - 6 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) + (-5995 + 11991 * ubx + 3 * ubx*ubx) * floord(ubx, 3) + (-17982 - 12 * ubx) * floord(ubx, 3)*floord(ubx, 3) + 13 * floord(ubx, 3)*floord(ubx, 3)*floord(ubx, 3)) + ((-5 + 9 * ubx - 3 * ubx*ubx) + (-9 + 6 * ubx) * floord(ubx, 3) - 3 * floord(ubx, 3)*floord(ubx, 3)) * floord(1 + ubx, 3) + ((-9 + 6 * ubx) - 6 * floord(ubx, 3)) * floord(1 + ubx, 3)*floord(1 + ubx, 3) - 4 * floord(1 + ubx, 3)*floord(1 + ubx, 3)*floord(1 + ubx, 3)) + 6 * floord(y, 2)))/6) ;
    }
    if((-1300 + lbx >= 0 && 1000 - y >= 0 && -3 - 2*lbx + 3*y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1 - lbx + x >= 0 && 1499 - x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((((((6 - 24000 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) + 11994 * x) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if((-1299 + lbx == 0 && 1000 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -1300 + x >= 0 && 1499 - x >= 0 && ubx - x >= 0 && 3*y - 2*x >= 0 && y - 2*x + 2*z >= 0 && 3999 - y + 2*x - 2*z >= 0) )
    {
        return (((((1122336001 - 2597500 * y + 1500 * y*y) + 1999 * x) + z) - 999 * floord(y, 2))) ;
    }
    if(((-lbx + x == 0 && -1300 + lbx >= 0 && 1000 - y >= 0 && -3 - 2*lbx + 3*y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -1299 + lbx == 0 && -867 + y >= 0 && 1000 - y >= 0 && 2 + 2*ubx - 3*y >= 0 && -2598 + y + 2*z >= 0 && 6597 - y - 2*z >= 0)) )
    {
        return ((((((((6 - 12006 * lbx + 12000 * lbx*lbx) + (3000 - 12000 * lbx) * y + 9000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)) - 5994 * floord(y, 2)))/6) ;
    }
    if(((-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && lbx >= 0 && -1 - lbx + ubx >= 0 && 1298 - ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 6000 + 2*lbx - 3*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -1500 + ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 6000 + 2*lbx - 3*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && lbx >= 0 && 1297 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 6000 + 2*lbx - 3*z >= 0)) )
    {
        return ((((6001 - 2 * lbx) + 3 * z))/3) ;
    }
    if(((-1299 + x == 0 && -866 + y == 0 && -1298 + lbx == 0 && -1500 + ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) || (-1299 + x == 0 && -866 + y == 0 && -1298 + lbx == 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0)) )
    {
        return ((1135 + z)) ;
    }
    if(((-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && -1300 + lbx >= 0 && -1 - lbx + ubx >= 0 && 1499 - ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 6000 + 2*lbx - 3*z >= 0) || (-1 - lbx + x == 0 && -2 - 2*lbx + 3*y == 0 && -1300 + lbx >= 0 && 1498 - lbx >= 0 && -1500 + ubx >= 0 && -2 - 2*lbx + 3*z >= 0 && 6000 + 2*lbx - 3*z >= 0)) )
    {
        return ((((6001 - 2 * lbx) + 3 * z))/3) ;
    }
    if((-1999 - y + 2*x == 0 && lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -1003 + y >= 0 && 2597 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return (((((((-5988008991 - 24000 * lbx) + 12005997 * y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1999 + 2*ubx - y >= 0 && -1 + 2*lbx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((((-5988011991 - 24000 * lbx + 12000 * lbx*lbx) + (12005997 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1000 - lbx + x == 0 && -1 - 2*lbx + y == 0 && -501 + lbx >= 0 && 1298 - lbx >= 0 && -1000 - lbx + ubx >= 0 && 2798 - ubx >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((-5976002994 + 23987994 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && 2731 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((((-46501220991 - 24000 * lbx) + 43187997 * y - 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -2732 + y >= 0 && 2733 - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return ((((((26715840810 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-2299 + x == 0 && -2599 + y == 0 && lbx >= 0 && 1298 - lbx >= 0 && -2299 + ubx >= 0 && 2798 - ubx >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((25215577212 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1999 - y + 2*x == 0 && -1300 + lbx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && 2731 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && -1001 + y >= 0) || (-1999 - y + 2*x == 0 && 2798 - ubx >= 0 && 2731 - y >= 0 && -1999 + 2*ubx - y >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0 && -1001 + y >= 0 && 1999 - 2*lbx + y >= 0)) )
    {
        return (((((((-32996816991 - 20808000 * lbx) + 43187997 * y - 6000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if(((-1999 - y + 2*x == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -2732 + y >= 0 && 2733 - y >= 0 && 2 + 2*lbx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0 && 1999 - 2*lbx + y >= 0) || (-1999 - y + 2*x == 0 && -1300 + lbx >= 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -3 - 2*lbx + y >= 0 && -2732 + y >= 0 && 2733 - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0)) )
    {
        return ((((((40220244810 - 20808000 * lbx) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && -1299 + lbx == 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && 2731 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((-20005338997 + 14395999 * y - 2000 * y*y) + 2 * z))/2) ;
    }
    if((-2366 + x == 0 && -2733 + y == 0 && -1299 + lbx == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((2200174135 + z)) ;
    }
    if((-1999 - y + 2*x == 0 && -1299 + lbx == 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && 2599 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((248668003 - 1194001 * y + 1000 * y*y) + 2 * z))/2) ;
    }
    if((-1999 - y + 2*x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && -1999 + 2*ubx - y >= 0 && 5197 + 2*lbx - 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((((-5988011991 - 24000 * lbx + 12000 * lbx*lbx) + (12005997 - 12000 * lbx) * y + 3000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && 2798 - ubx >= 0 && -2601 + y >= 0 && 2731 - y >= 0 && -1999 + 2*ubx - y >= 0 && -5199 - 2*lbx + 3*y >= 0 && 5201 + 2*lbx - 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((-79938238731 - 78945598 * lbx - 14388 * lbx*lbx - 8 * lbx*lbx*lbx) + (214322373 + 43164 * lbx + 36 * lbx*lbx) * y + (-80373 - 54 * lbx) * y*y + 27 * y*y*y) + 48 * z))/48) ;
    }
    if((-1999 - y + 2*x == 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -2732 + y >= 0 && -1999 + 2*ubx - y >= 0 && 5201 + 2*lbx - 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return ((1506840135 + z)) ;
    }
    if((-1999 - y + 2*x == 0 && -1500 + lbx == 0 && 2798 - ubx >= 0 && -1003 + y >= 0 && 2733 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((997996003 - 1998001 * y + 1000 * y*y) + 2 * z))/2) ;
    }
    if((-1999 - y + 2*x == 0 && -1501 + lbx >= 0 && 2798 - ubx >= 0 && 1997 - 2*lbx + y >= 0 && -1999 + 2*ubx - y >= 0 && 5197 + 2*lbx - 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && -1001 + y >= 0) )
    {
        return (((((4003993003 - 8003998 * lbx + 4000 * lbx*lbx) + (4001999 - 4000 * lbx) * y + 1000 * y*y) + 2 * z))/2) ;
    }
    if((-1999 - y + 2*x == 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1999 + 2*ubx - y >= 0 && -5199 - 2*lbx + 3*y >= 0 && 5201 + 2*lbx - 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((4014391003 - 7999998 * lbx + 4000 * lbx*lbx) + (3995999 - 4000 * lbx) * y + 1000 * y*y) + 2 * z))/2) ;
    }
    if((-1999 - y + 2*x == 0 && lbx >= 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((((-46501220991 - 24000 * lbx) + 43187997 * y - 6000 * y*y) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((((-32996816991 - 20808000 * lbx) + 43187997 * y - 6000 * y*y) + 6 * z) + 11999 * floord(lbx, 3) - 3 * floord(lbx, 3)*floord(lbx, 3) - 2 * floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + (12001 + 6 * floord(lbx, 3) + 6 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-3 - 6 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + 2 * floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && -1299 + lbx == 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((-20005338997 + 14395999 * y - 2000 * y*y) + 2 * z))/2) ;
    }
    if((-1999 - y + 2*x == 0 && -1500 + lbx == 0 && 2798 - ubx >= 0 && -2735 + y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((-21398938997 + 14395999 * y - 2000 * y*y) + 2 * z))/2) ;
    }
    if((-1999 - y + 2*x == 0 && -1501 + lbx >= 0 && 2798 - ubx >= 0 && -1999 + 2*ubx - y >= 0 && -5203 - 2*lbx + 3*y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && -1001 + y >= 0 && 1999 - 2*lbx + y >= 0) )
    {
        return (((((((-14996825991 - 44795994 * lbx) + 43187997 * y - 6000 * y*y) + 6 * z) + (-6002 + 24000 * lbx) * floord(lbx, 3) - 18003 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((-5998 + 24000 * lbx) - 35994 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (-18003 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && lbx >= 0 && 499 - lbx >= 0 && 2798 - ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((6029994006 - 24000 * lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1999 - y + 2*x == 0 && 1298 - lbx >= 0 && 2798 - ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1 + 2*lbx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0 && lbx >= 0) )
    {
        return ((((((9035994006 - 12036000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-1500 + x == 0 && -1001 + y == 0 && -500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((670665001 + z)) ;
    }
    if((-1500 + x == 0 && -1001 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((27737001 + z)) ;
    }
    if((-1999 - y + 2*x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && 2798 - ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) )
    {
        return ((((((9035994006 - 12036000 * lbx + 12000 * lbx*lbx) + 6 * z) + (18001 - 24000 * lbx) * floord(lbx, 3) + 18000 * floord(lbx, 3)*floord(lbx, 3) - floord(lbx, 3)*floord(lbx, 3)*floord(lbx, 3)) + ((17999 - 24000 * lbx) + 36000 * floord(lbx, 3) + 3 * floord(lbx, 3)*floord(lbx, 3)) * floord(1 + lbx, 3) + (18000 - 3 * floord(lbx, 3)) * floord(1 + lbx, 3)*floord(1 + lbx, 3) + floord(1 + lbx, 3)*floord(1 + lbx, 3)*floord(1 + lbx, 3)))/6) ;
    }
    if((-lbx + x == 0 && 1998 - 2*lbx + y == 0 && -1501 + lbx >= 0 && -lbx + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((1001 + z)) ;
    }
    if((-1500 + x == 0 && -1002 + y == 0 && -1500 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) )
    {
        return ((1001 + z)) ;
    }
    if(((-lbx + x == 0 && 1998 - 2*lbx + y == 0 && -2367 + lbx >= 0 && 2798 - lbx >= 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) || (-lbx + x == 0 && 1998 - 2*lbx + y == 0 && -1501 + lbx >= 0 && 2365 - lbx >= 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) || (-2366 + x == 0 && -2734 + y == 0 && -2366 + lbx == 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0) || (-1500 + x == 0 && -1002 + y == 0 && -1500 + lbx == 0 && -2799 + ubx >= 0 && -999 + z >= 0 && 2998 - z >= 0)) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
    }
    if(((y == 0 && -1 - lbx >= 0 && -1500 + ubx >= 0 && -x >= 0 && 1 + 2*x >= 0 && z >= 0 && 1999 - z >= 0) || (-lbx + x == 0 && -lbx + ubx >= 0 && 1298 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && 1298 - lbx >= 0 && -2799 + ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (y == 0 && -1 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -x >= 0 && 1 + 2*x >= 0 && z >= 0 && 1999 - z >= 0) || (y == 0 && -1 - lbx >= 0 && 1298 - ubx >= 0 && -x >= 0 && ubx - x >= 0 && 1 + 2*x >= 0 && z >= 0 && 1999 - z >= 0) || (-lbx + x == 0 && 1298 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && 1298 - lbx >= 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && 1 + 2*lbx - y >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0)) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
    }
    if(((-lbx + x == 0 && -1300 + lbx >= 0 && -lbx + ubx >= 0 && 1499 - ubx >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -2799 + ubx >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-lbx + x == 0 && -1300 + lbx >= 0 && 1499 - lbx >= 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -2*lbx + 3*y >= 0 && 2 + 2*lbx - 3*y >= 0 && -2*lbx + y + 2*z >= 0 && 3999 + 2*lbx - y - 2*z >= 0) || (-1299 + x == 0 && -866 + y == 0 && -1299 + lbx == 0 && -2799 + ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) || (-1299 + x == 0 && -866 + y == 0 && -1299 + lbx == 0 && -1500 + ubx >= 0 && 2798 - ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0) || (-1299 + x == 0 && -866 + y == 0 && -1299 + lbx == 0 && -1299 + ubx >= 0 && 1499 - ubx >= 0 && -866 + z >= 0 && 2865 - z >= 0)) )
    {
        return ((((1 - x) + z) + floord(y, 2))) ;
    }
    if(((-1999 - y + 2*x == 0 && 2798 - ubx >= 0 && 1999 - 2*lbx + y >= 0 && -2734 + y >= 0 && -1999 + 2*ubx - y >= 0 && -1998 + 2*lbx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) || (-1999 - y + 2*x == 0 && -2366 + ubx >= 0 && 2798 - ubx >= 0 && 1999 - 2*lbx + y >= 0 && -2732 + y >= 0 && 2733 - y >= 0 && -1998 + 2*lbx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) || (-1999 - y + 2*x == 0 && -1501 + lbx >= 0 && 2798 - ubx >= 0 && 1999 - 2*lbx + y >= 0 && 2731 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1998 + 2*lbx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0) || (-1999 - y + 2*x == 0 && -1500 + lbx == 0 && 2798 - ubx >= 0 && -1001 + y >= 0 && 1002 - y >= 0 && -1999 + 2*ubx - y >= 0 && -1000 + z >= 0 && 2998 - z >= 0)) )
    {
        return ((-999 + z)) ;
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
    if( lbx >= 1298 && lbx <= 1299 && ubx >= 1299 ){
        y =  866 ;
    }else{
    if( lbx >= 1500 && ubx <= 2798 ){
        y =  2 * lbx - 1999 ;
    }else{
    if( lbx >= 1500 && ubx >= 2799 ){
        y =  2 * lbx - 1998 ;
    }else{
        y =  lbx - lbx / 3;
}}}}

    if(ubx == 1298 ){
        upper_bound =  2597 ;
    }else{
    if( ubx == 1499 ){
        upper_bound =  2732 ;
    }else{
    if( ubx >= 2798 ){
        upper_bound =  3598 ;
    }else{
    if( ubx <= 1297 ){
        upper_bound =  2 * ubx + 1 ;
    }else{
        upper_bound =  2 * ubx / 3 + 1733;
}}}}
    if(ubx == 1298 ){
        fixed_upper_bound =  2597 ;
    }else{
    if( ubx == 1499 ){
        fixed_upper_bound =  2732 ;
    }else{
    if( ubx >= 2798 ){
        fixed_upper_bound =  3598 ;
    }else{
    if( ubx <= 1297 ){
        fixed_upper_bound =  2 * ubx + 1 ;
    }else{
        fixed_upper_bound =  2 * ubx / 3 + 1733;
}}}}

	while (y+1 < upper_bound)
	{
		m = (y + upper_bound)/2;

    if(lbx <= 1298 && m >= 2598 && m <= 2599 ){
        x =  1299 ;
    }else{
    if( m >= 2 * lbx + 2 && m <= 2597 ){
        x =  m / 2 ;
    }else{
    if( (m >= 2733 && 3 * m >= 2 * lbx + 5199) || (m >= 2600 && m <= 2732 && 3 * m >= 2 * lbx + 5200) ){
        x =  m + m / 2 - 2599 ;
    }else{
        x =  lbx;
}}}
    if(m >= 2 * lbx + 2 && m <= 2599 ){
        z =  0 ;
    }else{
    if( ubx <= 2798 && m + 1999 == 2 * lbx ){
        z =  1000 ;
    }else{
    if( (m >= 2733 && 3 * m >= 2 * lbx + 5199) || (m >= 2600 && m <= 2732 && 3 * m >= 2 * lbx + 5200) ){
        z =  m - 2599 ;
    }else{
        z =  lbx - m + (m + 1) / 2;
}}}

		rank = y_Ranking(m, x, z, lbx, ubx);

		if (rank <= pc) {
			y = m;
		} else {
			upper_bound = m;
		}
	}
	if (y+1==fixed_upper_bound) {
		m=y+1;

    if(lbx <= 1298 && m >= 2598 && m <= 2599 ){
        x =  1299 ;
    }else{
    if( m >= 2 * lbx + 2 && m <= 2597 ){
        x =  m / 2 ;
    }else{
    if( (m >= 2733 && 3 * m >= 2 * lbx + 5199) || (m >= 2600 && m <= 2732 && 3 * m >= 2 * lbx + 5200) ){
        x =  m + m / 2 - 2599 ;
    }else{
        x =  lbx;
}}}
    if(m >= 2 * lbx + 2 && m <= 2599 ){
        z =  0 ;
    }else{
    if( ubx <= 2798 && m + 1999 == 2 * lbx ){
        z =  1000 ;
    }else{
    if( (m >= 2733 && 3 * m >= 2 * lbx + 5199) || (m >= 2600 && m <= 2732 && 3 * m >= 2 * lbx + 5200) ){
        z =  m - 2599 ;
    }else{
        z =  lbx - m + (m + 1) / 2;
}}}
		rank = y_Ranking(m, x, z, lbx, ubx);
		if (rank<=pc) y++;
	}
	return y;
}
