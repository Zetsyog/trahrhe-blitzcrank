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
    return 10395401000;
}
/******************************** x_Ranking Polynomials ********************************/
static inline long int x_Ranking(long int x,long int y,long int z)
{
    if((-1 + x >= 0 && 1999 - x >= 0 && -2 - x + 2*y >= 0 && 5198 + x - 2*y >= 0 && -x + 2*z >= 0 && 3998 + x - 2*z >= 0) )
    {
        return (((((1 + 5197999 * x + x*x) + (2000 - x) * y) + z) + ((-2598 - 3 * x) + 2 * y) * floord(x, 2) + 2 * floord(x, 2)*floord(x, 2))) ;
    }
    if((-1 + x >= 0 && 1999 - x >= 0 && -x + 2*y >= 0 && 1 + x - 2*y >= 0 && -x + 2*z >= 0 && 3998 + x - 2*z >= 0) )
    {
        return ((((1 + 5195401 * x) + 4598 * y) + z)) ;
    }
    if((x == 0 && -1 + y >= 0 && 2599 - y >= 0 && z >= 0 && 1999 - z >= 0) )
    {
        return (((1 + 2000 * y) + z)) ;
    }
    if((y == 0 && x == 0 && z >= 0 && 1999 - z >= 0) )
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

    upper_bound = 1999;
    fixed_upper_bound = 1999;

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
    if((lbx >= 0 && -lbx + ubx >= 0 && 1999 - ubx >= 0) )
    {
        return (((((5200000 - 5200000 * lbx) + 5195401 * ubx) + 4599 * floord(lbx, 2)) + 4599 * floord(ubx, 2))) ;
    }
    fprintf(stderr,"Error y_Ehrhart: no corresponding domain: (,lbx,ubx) = (,%ld,%ld)\n",lbx,ubx);
    exit(1);
}  /* end y_Ehrhart */

/**************** y_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int y_Ehrhart_max(void)
{
    return 5200000;
}  /* end y_Ehrhart_max */

/******************************** y_Ranking Polynomials ********************************/
static inline long int y_Ranking(long int y,long int x,long int z,long int lbx,long int ubx)
{
    if((lbx >= 0 && 1999 - ubx >= 0 && -5201 - lbx + 2*y >= 0 && 5197 - 2*y + x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 3998 + x - 2*z >= 0 && 2*y - x >= 0 && -lbx + x >= 0) )
    {
        return (((((((((-108008223184 - 41600000 * lbx) - 11995 * ubx - 3997 * ubx*ubx) + (83147212 + 15992 * ubx) * y - 15996 * y*y) + 15992 * x) + 8 * z) + 36792 * floord(lbx, 2)) + ((7994 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if((5198 - 2*y + x == 0 && lbx >= 0 && 1999 - ubx >= 0 && -5201 - lbx + 2*y >= 0 && 5198 + ubx - 2*y >= 0 && 2599 - y + z >= 0 && -600 + y - z >= 0) )
    {
        return ((((((((-108091349600 - 41600000 * lbx) - 11995 * ubx - 3997 * ubx*ubx) + (83179196 + 15992 * ubx) * y - 15996 * y*y) + 8 * z) + 36792 * floord(lbx, 2)) + ((7994 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && 1999 - ubx >= 0 && -2 - ubx + 2*y >= 0 && 5198 + lbx - 2*y >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 3998 + x - 2*z >= 0 && 2*y - x >= 0 && 5198 - 2*y + x >= 0) )
    {
        return (((((((((8 - 20001 * lbx + 4001 * lbx*lbx) - 11995 * ubx - 3997 * ubx*ubx) + ((16000 - 16000 * lbx) + 15992 * ubx) * y) + 15992 * x) + 8 * z) + ((8006 - 4 * lbx) + 8 * y) * floord(lbx, 2)) + ((7994 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && 1999 - ubx >= 0 && -5199 - lbx + 2*y >= 0 && 5200 + lbx - 2*y >= 0 && 5197 - 2*y + x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 3998 + x - 2*z >= 0 && 2*y - x >= 0 && -lbx + x >= 0) )
    {
        return ((((((((62352416 + 6399 * lbx + 4001 * lbx*lbx) - 11995 * ubx - 3997 * ubx*ubx) + ((-28794 - 16004 * lbx) + 15992 * ubx) * y + 8 * y*y) + 15992 * x) + 8 * z) + ((7994 - 4 * ubx) + 8 * y) * floord(ubx, 2)))/8) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && -lbx + ubx >= 0 && 1999 - ubx >= 0 && -2 - ubx + 2*y >= 0 && 5198 + lbx - 2*y >= 0 && -lbx + 2*z >= 0 && 3998 + lbx - 2*z >= 0 && -lbx + 2*y >= 0) || (5198 - 2*y + x == 0 && lbx >= 0 && 1999 - ubx >= 0 && -5199 - lbx + 2*y >= 0 && 5198 + ubx - 2*y >= 0 && 5200 + lbx - 2*y >= 0 && 2599 - y + z >= 0 && -600 + y - z >= 0)) )
    {
        return ((((((((((8 - 4001 * lbx + 4001 * lbx*lbx) - 11995 * ubx - 3997 * ubx*ubx) + ((16000 - 16000 * lbx) + 15992 * ubx) * y) - 8 * x) + 8 * z) + ((7998 - 4 * lbx) + 8 * y) * floord(lbx, 2)) + ((7994 - 4 * ubx) + 8 * y) * floord(ubx, 2)) + 8 * floord(x, 2)))/8) ;
    }
    if((lbx >= 0 && 1999 - ubx >= 0 && -2 - lbx + 2*y >= 0 && 1 + ubx - 2*y >= 0 && -1 - lbx + x >= 0 && 2*y - x >= 0 && ubx - x >= 0 && -x + 2*z >= 0 && 3998 + x - 2*z >= 0 && 5198 - 2*y + x >= 0) )
    {
        return (((((((8 - 20001 * lbx + 4001 * lbx*lbx) + (4 - 16000 * lbx) * y + 15996 * y*y) + 15992 * x) + 8 * z) + ((8006 - 4 * lbx) + 8 * y) * floord(lbx, 2)))/8) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 1999 - ubx >= 0 && -2 - lbx + 2*y >= 0 && 1 + ubx - 2*y >= 0 && -lbx + 2*z >= 0 && 3998 + lbx - 2*z >= 0 && -lbx + ubx >= 0 && 5198 + lbx - 2*y >= 0) )
    {
        return ((((((8 - 4009 * lbx + 4001 * lbx*lbx) + (4 - 16000 * lbx) * y + 15996 * y*y) + 8 * z) + ((8006 - 4 * lbx) + 8 * y) * floord(lbx, 2)))/8) ;
    }
    if((-1 - lbx + x == 0 && -1 - lbx + 2*y == 0 && lbx >= 0 && -1 - lbx + ubx >= 0 && 1999 - ubx >= 0 && -1 - lbx + 2*z >= 0 && 3999 + lbx - 2*z >= 0) )
    {
        return ((((3999 - lbx) + 2 * z))/2) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 1999 - ubx >= 0 && 1 + lbx - 2*y >= 0 && 3998 + lbx - 2*z >= 0 && -lbx + 2*y >= 0 && -lbx + ubx >= 0 && -lbx + 2*z >= 0) )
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

    upper_bound = ubx / 2 + 2599;
    fixed_upper_bound = ubx / 2 + 2599;

	while (y+1 < upper_bound)
	{
		m = (y + upper_bound)/2;

    if(lbx + 5198 >= 2 * m ){
        x =  lbx ;
    }else{
        x =  2 * m - 5198;
}
    if(2 * m >= lbx + 5199 ){
        z =  m - 2599 ;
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

    if(lbx + 5198 >= 2 * m ){
        x =  lbx ;
    }else{
        x =  2 * m - 5198;
}
    if(2 * m >= lbx + 5199 ){
        z =  m - 2599 ;
    }else{
        z =  (lbx + 1) / 2;
}
		rank = y_Ranking(m, x, z, lbx, ubx);
		if (rank<=pc) y++;
	}
	return y;
}
