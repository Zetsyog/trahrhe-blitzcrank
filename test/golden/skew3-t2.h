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
/******************************** y_Ehrhart Polynomials ********************************/
static inline long int y_Ehrhart(long int lbx,long int ubx)
{
    if((lbx >= 0 && -lbx + ubx >= 0 && 19 - ubx >= 0) )
    {
        return (((((520 - 520 * lbx) + 475 * ubx) + 45 * floord(lbx, 2)) + 45 * floord(ubx, 2))) ;
    }
    fprintf(stderr,"Error y_Ehrhart: no corresponding domain: (,lbx,ubx) = (,%ld,%ld)\n",lbx,ubx);
    exit(1);
}  /* end y_Ehrhart */

/**************** y_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int y_Ehrhart_max(void)
{
    return 520;
}  /* end y_Ehrhart_max */

/******************************** y_Ranking Polynomials ********************************/
static inline long int y_Ranking(long int y,long int x,long int z,long int lbx,long int ubx)
{
    if((lbx >= 0 && 19 - ubx >= 0 && -53 - lbx + 2*y >= 0 && 49 - 2*y + x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 38 + x - 2*z >= 0 && 2*y - x >= 0 && -lbx + x >= 0) )
    {
        return (((((((((-93592 - 4160 * lbx) - 115 * ubx - 37 * ubx*ubx) + (7804 + 152 * ubx) * y - 156 * y*y) + 152 * x) + 8 * z) + 360 * floord(lbx, 2)) + ((74 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if((50 - 2*y + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -53 - lbx + 2*y >= 0 && 50 + ubx - 2*y >= 0 && 25 - y + z >= 0 && -6 + y - z >= 0) )
    {
        return ((((((((-101192 - 4160 * lbx) - 115 * ubx - 37 * ubx*ubx) + (8108 + 152 * ubx) * y - 156 * y*y) + 8 * z) + 360 * floord(lbx, 2)) + ((74 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -2 - ubx + 2*y >= 0 && 50 + lbx - 2*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 38 + x - 2*z >= 0 && 2*y - x >= 0 && 50 - 2*y + x >= 0) )
    {
        return (((((((((8 - 201 * lbx + 41 * lbx*lbx) - 115 * ubx - 37 * ubx*ubx) + ((160 - 160 * lbx) + 152 * ubx) * y) + 152 * x) + 8 * z) + ((86 - 4 * lbx) + 8 * y) * floord(lbx, 2)) + ((74 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*y >= 0 && 52 + lbx - 2*y >= 0 && 49 - 2*y + x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 38 + x - 2*z >= 0 && 2*y - x >= 0 && -lbx + x >= 0) )
    {
        return ((((((((5780 + 63 * lbx + 41 * lbx*lbx) - 115 * ubx - 37 * ubx*ubx) + ((-282 - 164 * lbx) + 152 * ubx) * y + 8 * y*y) + 152 * x) + 8 * z) + ((74 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && -lbx + ubx >= 0 && 19 - ubx >= 0 && -2 - ubx + 2*y >= 0 && 50 + lbx - 2*y >= 0 && -lbx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*y >= 0) || (50 - 2*y + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*y >= 0 && 50 + ubx - 2*y >= 0 && 52 + lbx - 2*y >= 0 && 25 - y + z >= 0 && -6 + y - z >= 0)) )
    {
        return ((((((((((8 - 41 * lbx + 41 * lbx*lbx) - 115 * ubx - 37 * ubx*ubx) + ((160 - 160 * lbx) + 152 * ubx) * y) - 8 * x) + 8 * z) + ((78 - 4 * lbx) + 8 * y) * floord(lbx, 2)) + ((74 - 4 * ubx) + 8 * y) * floord(ubx, 2)) + 8 * floord(x, 2)))/8) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -2 - lbx + 2*y >= 0 && 1 + ubx - 2*y >= 0 && -1 - lbx + x >= 0 && 2*y - x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 38 + x - 2*z >= 0 && 50 - 2*y + x >= 0) )
    {
        return (((((((8 - 201 * lbx + 41 * lbx*lbx) + (4 - 160 * lbx) * y + 156 * y*y) + 152 * x) + 8 * z) + ((86 - 4 * lbx) + 8 * y) * floord(lbx, 2)))/8) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -2 - lbx + 2*y >= 0 && 1 + ubx - 2*y >= 0 && -lbx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + ubx >= 0 && 50 + lbx - 2*y >= 0) )
    {
        return ((((((8 - 49 * lbx + 41 * lbx*lbx) + (4 - 160 * lbx) * y + 156 * y*y) + 8 * z) + ((86 - 4 * lbx) + 8 * y) * floord(lbx, 2)))/8) ;
    }
    if((-1 - lbx + x == 0 && -1 - lbx + 2*y == 0 && lbx >= 0 && -1 - lbx + ubx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*z >= 0 && 39 + lbx - 2*z >= 0) )
    {
        return ((((39 - lbx) + 2 * z))/2) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && 1 + lbx - 2*y >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*y >= 0 && -lbx + ubx >= 0 && -lbx + 2*z >= 0) )
    {
        return ((((1 - x) + z) + floord(x, 2))) ;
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

    y = lbx - lbx / 2;

    upper_bound = ubx / 2 + 25;
    fixed_upper_bound = ubx / 2 + 25;

	while (y+1 < upper_bound)
	{
		m = (y + upper_bound)/2;

    if(lbx + 50 >= 2 * m ){
        x =  lbx ;
    }else{
        x =  2 * m - 50;
}
    if(2 * m >= lbx + 51 ){
        z =  m - 25 ;
    }else{
        z =  (lbx + 1) / 2;
}

		rank = y_Ranking(m, x, z, lbx, ubx);

		if (rank <= pc) {
			y = m;
		} else {
			upper_bound = m;
		}
	}
	if (y+1==fixed_upper_bound) {
		m=y+1;

    if(lbx + 50 >= 2 * m ){
        x =  lbx ;
    }else{
        x =  2 * m - 50;
}
    if(2 * m >= lbx + 51 ){
        z =  m - 25 ;
    }else{
        z =  (lbx + 1) / 2;
}
		rank = y_Ranking(m, x, z, lbx, ubx);
		if (rank<=pc) y++;
	}
	return y;
}
