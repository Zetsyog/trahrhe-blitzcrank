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
/******************************** z_Ehrhart Polynomials ********************************/
static inline long int z_Ehrhart(long int lbx,long int ubx,long int lby,long int uby)
{
    if((-1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && 19 - ubx >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((-93440 - 4160 * lbx) + 37 * ubx - 37 * ubx*ubx) + (7804 + 152 * ubx) * uby - 156 * uby*uby) + 360 * floord(lbx, 2)) + ((82 - 4 * ubx) + 8 * uby) * floord(ubx, 2)))/8) ;
    }
    if((-1 + lbx - 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -lbx + ubx >= 0 && -ubx + 2*uby >= 0 && 19 - ubx >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((160 - 201 * lbx + 41 * lbx*lbx) + 37 * ubx - 37 * ubx*ubx) + ((160 - 160 * lbx) + 152 * ubx) * uby) + ((86 - 4 * lbx) + 8 * uby) * floord(lbx, 2)) + ((82 - 4 * ubx) + 8 * uby) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && -lbx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && 19 - ubx >= 0 && 34 - uby >= 0) )
    {
        return ((((((((-93440 - 4119 * lbx - 41 * lbx*lbx) + 37 * ubx - 37 * ubx*ubx) + (-4 + 160 * lbx) * lby - 156 * lby*lby) + (7804 + 152 * ubx) * uby - 156 * uby*uby) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((82 - 4 * ubx) + 8 * uby) * floord(ubx, 2)))/8) ;
    }
    if((50 + lbx - 2*uby >= 0 && lbx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 19 - ubx >= 0) )
    {
        return ((((((((160 - 160 * lbx) + 37 * ubx - 37 * ubx*ubx) + (-4 + 160 * lbx) * lby - 156 * lby*lby) + ((160 - 160 * lbx) + 152 * ubx) * uby) + ((8 - 8 * lby) + 8 * uby) * floord(lbx, 2)) + ((82 - 4 * ubx) + 8 * uby) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && 19 - ubx >= 0 && -lby + uby >= 0 && 34 - uby >= 0) )
    {
        return ((((((1990 + 38 * ubx) + (-2029 - 38 * ubx) * lby + 39 * lby*lby) + (1951 + 38 * ubx) * uby - 39 * uby*uby) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/2) ;
    }
    if((50 + lbx - 2*lby >= 0 && lbx >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -ubx + 2*lby >= 0 && 19 - ubx >= 0 && 34 - uby >= 0) )
    {
        return ((((((((-93440 - 4119 * lbx - 41 * lbx*lbx) + 152 * ubx) + ((-160 + 160 * lbx) - 152 * ubx) * lby) + (7804 + 152 * ubx) * uby - 156 * uby*uby) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((8 - 8 * lby) + 8 * uby) * floord(ubx, 2)))/8) ;
    }
    if((-lbx + ubx >= 0 && 19 - ubx >= 0 && -lby + uby >= 0 && 34 - uby >= 0 && lbx >= 0 && 50 + lbx - 2*uby >= 0 && -ubx + 2*lby >= 0) )
    {
        return (((((((20 - 20 * lbx) + 19 * ubx) + ((-20 + 20 * lbx) - 19 * ubx) * lby) + ((20 - 20 * lbx) + 19 * ubx) * uby) + ((1 - lby) + uby) * floord(lbx, 2)) + ((1 - lby) + uby) * floord(ubx, 2))) ;
    }
    if((lbx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*lby >= 0 && -51 - ubx + 2*uby >= 0 && 34 - uby >= 0) )
    {
        return (((((105560 + 3915 * ubx + 37 * ubx*ubx) + (-8116 - 152 * ubx) * lby + 156 * lby*lby) + ((286 + 4 * ubx) - 8 * lby) * floord(ubx, 2)))/8) ;
    }
    if((50 + lbx - 2*lby >= 0 && lbx >= 0 && -lbx + ubx >= 0 && -ubx + 2*lby >= 0 && -51 - ubx + 2*uby >= 0 && 34 - uby >= 0) )
    {
        return (((((((4160 - 4119 * lbx - 41 * lbx*lbx) + 3915 * ubx + 37 * ubx*ubx) + ((-160 + 160 * lbx) - 152 * ubx) * lby) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((286 + 4 * ubx) - 8 * lby) * floord(ubx, 2)))/8) ;
    }
    if((-1 + lbx - 2*lby >= 0 && -lbx + 2*uby >= 0 && -1 + ubx - 2*uby >= 0 && 19 - ubx >= 0 && lby >= 0) )
    {
        return (((((160 - 201 * lbx + 41 * lbx*lbx) + (316 - 160 * lbx) * uby + 156 * uby*uby) + ((86 - 4 * lbx) + 8 * uby) * floord(lbx, 2)))/8) ;
    }
    if((lbx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && 19 - ubx >= 0 && -lby + uby >= 0) )
    {
        return ((((((40 - 40 * lbx) + (-1 + 40 * lbx) * lby - 39 * lby*lby) + (79 - 40 * lbx) * uby + 39 * uby*uby) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)))/2) ;
    }
    if((lbx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -51 - ubx + 2*uby >= 0 && 34 - uby >= 0) )
    {
        return (((((((4160 - 4119 * lbx - 41 * lbx*lbx) + 3800 * ubx) + (-4 + 160 * lbx) * lby - 156 * lby*lby) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + 360 * floord(ubx, 2)))/8) ;
    }
    if((-1 + lbx - 2*lby >= 0 && -lbx + ubx >= 0 && -51 - ubx + 2*uby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((520 - 520 * lbx) + 475 * ubx) + 45 * floord(lbx, 2)) + 45 * floord(ubx, 2))) ;
    }
    fprintf(stderr,"Error z_Ehrhart: no corresponding domain: (,lbx,ubx,lby,uby) = (,%ld,%ld,%ld,%ld)\n",lbx,ubx,lby,uby);
    exit(1);
}  /* end z_Ehrhart */

/**************** z_Ehrhart_max : max Ehrhart over width-1 bands (lb == ub at every enclosing level) ****************/
static inline long int z_Ehrhart_max(void)
{
    return 20;
}  /* end z_Ehrhart_max */

/******************************** z_Ranking Polynomials ********************************/
static inline long int z_Ranking(long int z,long int x,long int y,long int lbx,long int ubx,long int lby,long int uby)
{
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((((-169800 - 6240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (7362 - 9 * ubx - 3 * ubx*ubx) * uby - 234 * uby*uby) + ((4562 + 3 * ubx - 3 * ubx*ubx) + (456 + 12 * ubx) * uby) * z + (-234 - 12 * uby) * z*z + 4 * z*z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + 540 * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 38 + ubx - 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && lbx >= 0 && 6 + z - y >= 0 && -20 - lby + z >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return (((((((((-174360 - 6240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (6906 - 9 * ubx - 3 * ubx*ubx) * uby - 234 * uby*uby) + ((5030 + 3 * ubx - 3 * ubx*ubx) + (480 + 12 * ubx) * uby) * z + (-246 - 12 * uby) * z*z + 4 * z*z*z) + 12 * y) + 540 * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((((-58800 - 603 * lbx + 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-8208 - 480 * lbx) - 18 * ubx - 6 * ubx*ubx) * uby) + ((9124 + 6 * ubx - 6 * ubx*ubx) + (912 + 24 * ubx) * uby) * z + (-468 - 24 * uby) * z*z + 8 * z*z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((258 - 12 * lbx) + 24 * uby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && lbx >= 0 && 6 + z - y >= 0 && -20 - lby + z >= 0 && 34 - uby >= 0) )
    {
        return (((((((((-67920 - 603 * lbx + 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-9120 - 480 * lbx) - 18 * ubx - 6 * ubx*ubx) * uby) + ((10060 + 6 * ubx - 6 * ubx*ubx) + (960 + 24 * ubx) * uby) * z + (-492 - 24 * uby) * z*z + 8 * z*z*z) + 24 * y) + ((258 - 12 * lbx) + 24 * uby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -21 - lby + z >= 0 && 4 - uby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return ((((((((((((-339600 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-12 + 480 * lbx) * lby - 468 * lby*lby) + (14724 - 18 * ubx - 6 * ubx*ubx) * uby - 468 * uby*uby) + ((9124 + 6 * ubx - 6 * ubx*ubx) + (912 + 24 * ubx) * uby) * z + (-468 - 24 * uby) * z*z + 8 * z*z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -21 - lby + z >= 0 && 4 - uby + z >= 0 && 38 + ubx - 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && -38 - lbx + 2*z >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((((-348720 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-12 + 480 * lbx) * lby - 468 * lby*lby) + (13812 - 18 * ubx - 6 * ubx*ubx) * uby - 468 * uby*uby) + ((10060 + 6 * ubx - 6 * ubx*ubx) + (960 + 24 * ubx) * uby) * z + (-492 - 24 * uby) * z*z + 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -21 - lby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return ((((((((((((-29400 - 240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-6 + 240 * lbx) * lby - 234 * lby*lby) + ((-4104 - 240 * lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((4562 + 3 * ubx - 3 * ubx*ubx) + (456 + 12 * ubx) * uby) * z + (-234 - 12 * uby) * z*z + 4 * z*z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -21 - lby + z >= 0 && 38 + ubx - 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && -38 - lbx + 2*z >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((((-33960 - 240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-6 + 240 * lbx) * lby - 234 * lby*lby) + ((-4560 - 240 * lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((5030 + 3 * ubx - 3 * ubx*ubx) + (480 + 12 * ubx) * uby) * z + (-246 - 12 * uby) * z*z + 4 * z*z*z) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -6 + uby - z >= 0 && -41 - lbx + 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((-170640 - 6240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (7790 - 9 * ubx - 3 * ubx*ubx) * uby - 306 * uby*uby + 4 * uby*uby*uby) + ((4134 + 3 * ubx - 3 * ubx*ubx) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z - 306 * z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + 540 * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((5 - uby + z == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 47 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && -10 + 2*uby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return ((((((((((-198960 - 6240 * lbx) - 19 * ubx + 18 * ubx*ubx + ubx*ubx*ubx) + (11984 - 66 * ubx - 6 * ubx*ubx) * uby + (48 + 12 * ubx) * uby*uby - 8 * uby*uby*uby) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + 540 * floord(lbx, 2)) + ((-30 - 6 * ubx) + 12 * uby) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((-163440 - 6240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (7202 - 9 * ubx - 3 * ubx*ubx) * uby - 294 * uby*uby + 4 * uby*uby*uby) + ((4134 + 3 * ubx - 3 * ubx*ubx) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z - 306 * z*z) + 300 * x) + 12 * y) + 540 * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if(((38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -6 + uby - z >= 0 && -41 - lbx + 2*z >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && lbx >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && -20 - lby + z >= 0) || (48 - 2*uby + x == 0 && 5 - uby + z == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 48 + ubx - 2*uby >= 0 && 24 - uby + y >= 0 && uby - y >= 0 && lbx >= 0 && 34 - uby >= 0 && -25 - lby + uby >= 0)) )
    {
        return (((((((((-174840 - 6240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (7202 - 9 * ubx - 3 * ubx*ubx) * uby - 294 * uby*uby + 4 * uby*uby*uby) + ((4734 + 3 * ubx - 3 * ubx*ubx) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z - 306 * z*z) + 12 * y) + 540 * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -21 - lby + z >= 0 && -6 + uby - z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((-341280 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-12 + 480 * lbx) * lby - 468 * lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((8268 + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 612 * z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -26 - lby + uby >= 0 && 47 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && -10 + 2*uby - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((((-397920 - 12357 * lbx - 123 * lbx*lbx) - 38 * ubx + 36 * ubx*ubx + 2 * ubx*ubx*ubx) + (-12 + 480 * lbx) * lby - 468 * lby*lby) + (23968 - 132 * ubx - 12 * ubx*ubx) * uby + (96 + 24 * ubx) * uby*uby - 16 * uby*uby*uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-60 - 12 * ubx) + 24 * uby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -21 - lby + z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-326880 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-12 + 480 * lbx) * lby - 468 * lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((8268 + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 612 * z*z) + 600 * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if(((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -21 - lby + z >= 0 && -6 + uby - z >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && lby >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0) || (48 - 2*uby + x == 0 && 5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -26 - lby + uby >= 0 && 48 + ubx - 2*uby >= 0 && 24 - uby + y >= 0 && uby - y >= 0 && -48 - lbx + 2*uby >= 0 && 34 - uby >= 0 && lby >= 0)) )
    {
        return ((((((((((-349680 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-12 + 480 * lbx) * lby - 468 * lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((9468 + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 612 * z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((-131976 - 783 * lbx + 159 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((-14376 - 624 * lbx) + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((330 - 12 * lbx) + 24 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((-114840 + 81 * lbx + 159 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((-15774 - 636 * lbx) + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + 24 * z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((-117576 - 783 * lbx + 159 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14376 - 624 * lbx) + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + 600 * x) + 24 * y) + ((330 - 12 * lbx) + 24 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((-100440 + 81 * lbx + 159 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-15774 - 636 * lbx) + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + 24 * z*z) + 600 * x) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if(((-lbx + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*y >= 0 && 50 + lbx - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -6 + uby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && lbx >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && -20 - lby + z >= 0)) )
    {
        return (((((((((((-117576 - 159 * lbx + 159 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14376 - 624 * lbx) + 6 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) - 24 * x) + 24 * y) + ((306 - 12 * lbx) + 24 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 24 * floord(x, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && 38 - 2*z + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((((12 - 20 * lbx + 9 * lbx*lbx - lbx*lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + ((-15 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + (((12 - 15 * lbx + 3 * lbx*lbx) + 3 * ubx - 3 * ubx*ubx) + ((12 - 12 * lbx) + 12 * ubx) * uby) * z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + (((12 - 6 * lbx) + 6 * uby) + 6 * z) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return ((((((((((4680 + 115 * lbx + 6 * lbx*lbx - lbx*lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + ((336 - 3 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + (((-582 - 21 * lbx + 3 * lbx*lbx) + 3 * ubx - 3 * ubx*ubx) + ((-6 - 12 * lbx) + 12 * ubx) * uby) * z + 18 * z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if(((-lbx + x == 0 && -lbx + ubx >= 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*y >= 0 && lbx >= 0 && 50 + lbx - 2*y >= 0 && -lbx + 2*z >= 0 && 34 - uby >= 0) || (38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && lbx >= 0 && 6 + z - y >= 0 && -20 - lby + z >= 0 && 34 - uby >= 0)) )
    {
        return (((((((((((12 - 5 * lbx + 6 * lbx*lbx - lbx*lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + ((-3 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + (((12 - 15 * lbx + 3 * lbx*lbx) + 3 * ubx - 3 * ubx*ubx) + ((12 - 12 * lbx) + 12 * ubx) * uby) * z) - 12 * x) + 12 * y) + (((6 - 6 * lbx) + 6 * uby) + 6 * z) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/12) ;
    }
    if((-20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && 24 + lby - uby >= 0 && -51 - lbx + 2*uby >= 0 && -3 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 40 + 2*lby - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0) )
    {
        return (((((((((((-280320 - 12357 * lbx - 123 * lbx*lbx) + 112 * ubx - 114 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-8 + 480 * lbx) + 6 * ubx - 6 * ubx*ubx) * lby - 456 * lby*lby + 8 * lby*lby*lby) + ((23364 + 462 * ubx - 6 * ubx*ubx) + (-48 + 24 * ubx) * lby - 24 * lby*lby) * uby - 468 * uby*uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + (((240 - 12 * ubx) + 12 * lby) + 12 * uby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 19 + lby - z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((-288984 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8200 + 480 * lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14724 - 18 * ubx - 6 * ubx*ubx) * uby - 468 * uby*uby) + (((912 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (912 + 24 * ubx) * uby) * z + ((-24 + 24 * lby) - 24 * uby) * z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && 1 - lbx + 2*lby >= 0 && lby >= 0) )
    {
        return ((((((((((-288984 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8200 + 480 * lbx) * lby - 48 * lby*lby + 8 * lby*lby*lby) + ((14748 - 18 * ubx - 6 * ubx*ubx) + 48 * lby) * uby - 468 * uby*uby) + (((912 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (912 + 24 * ubx) * uby) * z + ((-24 + 24 * lby) - 24 * uby) * z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-288984 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8176 + 480 * lbx) * lby + 8 * lby*lby*lby) + (14724 - 18 * ubx - 6 * ubx*ubx) * uby - 468 * uby*uby) + (((912 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (912 + 24 * ubx) * uby) * z + ((-24 + 24 * lby) - 24 * uby) * z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-2 - 2*lby + x == 0 && -20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -2 + ubx - 2*lby >= 0 && 24 + lby - uby >= 0 && -51 - lbx + 2*uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 26 + lby - y >= 0 && 2 - lbx + 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((((-280320 - 12357 * lbx - 123 * lbx*lbx) + 112 * ubx - 114 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-32 + 480 * lbx) + 6 * ubx - 6 * ubx*ubx) * lby - 480 * lby*lby + 8 * lby*lby*lby) + ((23412 + 462 * ubx - 6 * ubx*ubx) + 24 * ubx * lby - 24 * lby*lby) * uby - 468 * uby*uby) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + (((240 - 12 * ubx) + 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 19 + lby - z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return ((((((((((-289896 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (9088 + 480 * lbx) * lby + 8 * lby*lby*lby) + (13812 - 18 * ubx - 6 * ubx*ubx) * uby - 468 * uby*uby) + (((960 + 6 * ubx - 6 * ubx*ubx) - 936 * lby - 24 * lby*lby) + (960 + 24 * ubx) * uby) * z + ((-24 + 24 * lby) - 24 * uby) * z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -3 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 40 + 2*lby - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0) )
    {
        return (((((((((((240 - 240 * lbx) + 56 * ubx - 57 * ubx*ubx + ubx*ubx*ubx) + ((-4 + 240 * lbx) + 3 * ubx - 3 * ubx*ubx) * lby - 228 * lby*lby + 4 * lby*lby*lby) + (((216 - 240 * lbx) + 231 * ubx - 3 * ubx*ubx) + (-24 + 12 * ubx) * lby - 12 * lby*lby) * uby) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + (((120 - 6 * ubx) + 6 * lby) + 6 * uby) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((-4092 - 240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (4100 + 240 * lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + ((-4104 - 240 * lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + (((456 + 3 * ubx - 3 * ubx*ubx) - 444 * lby - 12 * lby*lby) + (456 + 12 * ubx) * uby) * z + ((-12 + 12 * lby) - 12 * uby) * z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && 1 - lbx + 2*lby >= 0 && lby >= 0) )
    {
        return ((((((((((-4092 - 240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (4100 + 240 * lbx) * lby - 24 * lby*lby + 4 * lby*lby*lby) + (((-4092 - 240 * lbx) - 9 * ubx - 3 * ubx*ubx) + 24 * lby) * uby) + (((456 + 3 * ubx - 3 * ubx*ubx) - 444 * lby - 12 * lby*lby) + (456 + 12 * ubx) * uby) * z + ((-12 + 12 * lby) - 12 * uby) * z*z) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-4092 - 240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (4088 + 240 * lbx) * lby + 4 * lby*lby*lby) + ((-4104 - 240 * lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + (((456 + 3 * ubx - 3 * ubx*ubx) - 444 * lby - 12 * lby*lby) + (456 + 12 * ubx) * uby) * z + ((-12 + 12 * lby) - 12 * uby) * z*z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((-2 - 2*lby + x == 0 && -20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -2 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 26 + lby - y >= 0 && 34 - uby >= 0 && lby >= 0) )
    {
        return (((((((((240 - 240 * lbx) + 56 * ubx - 57 * ubx*ubx + ubx*ubx*ubx) + ((-16 + 240 * lbx) + 3 * ubx - 3 * ubx*ubx) * lby - 240 * lby*lby + 4 * lby*lby*lby) + (((240 - 240 * lbx) + 231 * ubx - 3 * ubx*ubx) + 12 * ubx * lby - 12 * lby*lby) * uby) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + (((120 - 6 * ubx) + 6 * lby) + 6 * uby) * floord(ubx, 2)))/12) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0) )
    {
        return ((((((((((-4548 - 240 * lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (4544 + 240 * lbx) * lby + 4 * lby*lby*lby) + ((-4560 - 240 * lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + (((480 + 3 * ubx - 3 * ubx*ubx) - 468 * lby - 12 * lby*lby) + (480 + 12 * ubx) * uby) * z + ((-12 + 12 * lby) - 12 * uby) * z*z) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((-20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -26 - lby + uby >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 40 + 2*lby - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -2 - 2*lby + x >= 0) )
    {
        return (((((((((((-420720 - 12357 * lbx - 123 * lbx*lbx) + 112 * ubx - 114 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-16224 + 480 * lbx) + 6 * ubx - 6 * ubx*ubx) * lby - 1080 * lby*lby) + ((39580 + 462 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * lby) * uby + (-1092 - 24 * lby) * uby*uby + 8 * uby*uby*uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + (((240 - 12 * ubx) + 12 * lby) + 12 * uby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((-20 - lby + z == 0 && -25 - lby + uby == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -3 - 2*lby + x >= 0 && ubx - x >= 0 && 25 + lby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 40 + 2*lby - x >= 0 && lby >= 0 && 9 - lby >= 0 && -lbx + x >= 0) )
    {
        return ((((((((((11280 - 12357 * lbx - 123 * lbx*lbx) + 11662 * ubx - 264 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-1244 + 480 * lbx) + 1068 * ubx - 12 * ubx*ubx) * lby + (-1572 + 24 * ubx) * lby*lby - 16 * lby*lby*lby) + (606 + 24 * lby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((540 - 12 * ubx) + 24 * lby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -6 + uby - z >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -2 - 2*lby + x >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((-290664 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8200 + 480 * lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((56 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && 24 + lby - uby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && -10 + 2*uby - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 48 - 2*uby + x >= 0) )
    {
        return (((((((((((-294144 - 12357 * lbx - 123 * lbx*lbx) - 38 * ubx + 36 * ubx*ubx + 2 * ubx*ubx*ubx) + (13240 + 480 * lbx) * lby + 96 * lby*lby + 8 * lby*lby*lby) + ((10716 - 132 * ubx - 12 * ubx*ubx) - 1128 * lby - 24 * lby*lby) * uby + ((660 + 24 * ubx) + 24 * lby) * uby*uby - 24 * uby*uby*uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-60 - 12 * ubx) + 24 * uby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -6 + uby - z >= 0 && -41 - lbx + 2*z >= 0 && 25 + lby - uby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && -1 - lby + z >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((((-290664 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8200 + 480 * lbx) * lby - 48 * lby*lby + 8 * lby*lby*lby) + ((15604 - 18 * ubx - 6 * ubx*ubx) + 48 * lby) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((56 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -6 + uby - z >= 0 && -41 - lbx + 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-290664 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8176 + 480 * lbx) * lby + 8 * lby*lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((56 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 19 + lby - z >= 0 && -26 - lby + uby >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && lby >= 0) )
    {
        return ((((((((((-275664 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (9400 + 480 * lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((56 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((((-276264 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8176 + 480 * lbx) * lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((56 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + ubx - 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -2 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((-276264 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (8200 + 480 * lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((56 + 6 * ubx - 6 * ubx*ubx) - 888 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + 600 * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && 5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 24 + lby - uby >= 0 && -6 - lby + uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && 1 - lbx + 2*lby >= 0 && lby >= 0) )
    {
        return (((((((((-294144 - 12357 * lbx - 123 * lbx*lbx) - 38 * ubx + 36 * ubx*ubx + 2 * ubx*ubx*ubx) + (13240 + 480 * lbx) * lby + 72 * lby*lby + 8 * lby*lby*lby) + ((10740 - 132 * ubx - 12 * ubx*ubx) - 1080 * lby - 24 * lby*lby) * uby + ((660 + 24 * ubx) + 24 * lby) * uby*uby - 24 * uby*uby*uby) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-60 - 12 * ubx) + 24 * uby) * floord(ubx, 2)))/24) ;
    }
    if((5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 47 - 2*uby + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -10 + 2*uby - x >= 0) )
    {
        return ((((((((((-294144 - 12357 * lbx - 123 * lbx*lbx) - 38 * ubx + 36 * ubx*ubx + 2 * ubx*ubx*ubx) + (13216 + 480 * lbx) * lby + 120 * lby*lby + 8 * lby*lby*lby) + ((10716 - 132 * ubx - 12 * ubx*ubx) - 1128 * lby - 24 * lby*lby) * uby + ((660 + 24 * ubx) + 24 * lby) * uby*uby - 24 * uby*uby*uby) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-60 - 12 * ubx) + 24 * uby) * floord(ubx, 2)))/24) ;
    }
    if((-20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -3 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 40 + 2*lby - x >= 0) )
    {
        return ((((((((((-406320 - 12357 * lbx - 123 * lbx*lbx) + 112 * ubx - 114 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-16224 + 480 * lbx) + 6 * ubx - 6 * ubx*ubx) * lby - 1080 * lby*lby) + ((38404 + 462 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * lby) * uby + (-1068 - 24 * lby) * uby*uby + 8 * uby*uby*uby) + 600 * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + (((240 - 12 * ubx) + 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if(((-2 - 2*lby + x == 0 && -20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -26 - lby + uby >= 0 && 50 + ubx - 2*uby >= 0 && -1 - lby + y >= 0 && 26 + lby - y >= 0 && uby - y >= 0 && -2 + ubx - 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) || (-2 - 2*lby + x == 0 && -20 - lby + z == 0 && -25 - lby + uby == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -2 + ubx - 2*lby >= 0 && -1 - lby + y >= 0 && 25 + lby - y >= 0 && lby >= 0 && 9 - lby >= 0)) )
    {
        return (((((((((-405120 - 12357 * lbx - 123 * lbx*lbx) + 112 * ubx - 114 * ubx*ubx + 2 * ubx*ubx*ubx) + ((-15024 + 480 * lbx) + 6 * ubx - 6 * ubx*ubx) * lby - 1080 * lby*lby) + ((38404 + 462 * ubx - 6 * ubx*ubx) + (1200 + 24 * ubx) * lby) * uby + (-1068 - 24 * lby) * uby*uby + 8 * uby*uby*uby) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + (((240 - 12 * ubx) + 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if(((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -6 + uby - z >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0) || (48 - 2*uby + x == 0 && 5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 24 + lby - uby >= 0 && -51 - lbx + 2*uby >= 0 && -lby + y >= 0 && uby - y >= 0 && 48 + ubx - 2*uby >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((((-290856 - 12357 * lbx - 123 * lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (9088 + 480 * lbx) * lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((368 + 6 * ubx - 6 * ubx*ubx) - 936 * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-144 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 19 - ubx >= 0 && -52 - lbx + 2*uby >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 40 + lbx - x >= 0 && -2 - lbx + x >= 0 && 34 - uby >= 0) )
    {
        return (((((((((-420720 - 20046 * lbx - 153 * lbx*lbx) + (112 + 3 * lbx) * ubx + (-114 - 3 * lbx) * ubx*ubx + 2 * ubx*ubx*ubx) + ((39580 + 600 * lbx) + (462 + 12 * lbx) * ubx - 6 * ubx*ubx) * uby + (-1092 - 12 * lbx) * uby*uby + 8 * uby*uby*uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + (((240 + 6 * lbx) - 12 * ubx) + 12 * uby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((-123504 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-680 + 6 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && 25 + lby - uby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && -1 - lby + z >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 48 * lby*lby + 8 * lby*lby*lby) + ((15604 - 18 * ubx - 6 * ubx*ubx) + 48 * lby) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-32 + 30 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -6 + uby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 25 + lby - uby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && -1 - lby + z >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((((-123504 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-680 + 6 * lbx - 6 * lbx*lbx) * lby - 48 * lby*lby + 8 * lby*lby*lby) + ((15604 - 18 * ubx - 6 * ubx*ubx) + 48 * lby) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -6 + uby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((-123504 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-704 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*lby >= 0 && -26 - lby + uby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && -1 - lby + z >= 0 && lby >= 0) )
    {
        return ((((((((((-116976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (1192 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((-117576 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-32 + 30 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 + lby - z >= 0 && -26 - lby + uby >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && lby >= 0) )
    {
        return (((((((((-108504 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (520 + 6 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-109104 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-704 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((-117576 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + 600 * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + ubx - 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((-109104 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-680 + 6 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + 600 * x) + 24 * y) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 19 - ubx >= 0 && 50 + ubx - 2*uby >= 0 && -3 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 40 + lbx - x >= 0 && 34 - uby >= 0) )
    {
        return ((((((((-406320 - 20046 * lbx - 153 * lbx*lbx) + (112 + 3 * lbx) * ubx + (-114 - 3 * lbx) * ubx*ubx + 2 * ubx*ubx*ubx) + ((38404 + 600 * lbx) + (462 + 12 * lbx) * ubx - 6 * ubx*ubx) * uby + (-1068 - 12 * lbx) * uby*uby + 8 * uby*uby*uby) + 600 * x) + 24 * y) + (((240 + 6 * lbx) - 12 * ubx) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((-2 - lbx + x == 0 && -40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 19 - ubx >= 0 && -52 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - lbx + 2*y >= 0 && 52 + lbx - 2*y >= 0 && uby - y >= 0 && -2 - lbx + ubx >= 0 && 34 - uby >= 0) )
    {
        return (((((((-405120 - 19446 * lbx - 153 * lbx*lbx) + (112 + 3 * lbx) * ubx + (-114 - 3 * lbx) * ubx*ubx + 2 * ubx*ubx*ubx) + ((38404 + 600 * lbx) + (462 + 12 * lbx) * ubx - 6 * ubx*ubx) * uby + (-1068 - 12 * lbx) * uby*uby + 8 * uby*uby*uby) + 24 * y) + (((240 + 6 * lbx) - 12 * ubx) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -6 + uby - z >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((((-117576 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 8 * ubx + 6 * ubx*ubx + 2 * ubx*ubx*ubx) + (-32 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 6 * ubx - 6 * ubx*ubx) + 24 * lbx * lby - 24 * lby*lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((-12 * ubx + 12 * uby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((-40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -3 - lbx + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 40 + lbx - x >= 0 && 34 - uby >= 0) )
    {
        return (((((((((480 - 472 * lbx + 120 * lbx*lbx + lbx*lbx*lbx) + (112 + 3 * lbx) * ubx + (-114 - 3 * lbx) * ubx*ubx + 2 * ubx*ubx*ubx) + ((432 - 492 * lbx - 6 * lbx*lbx) + (462 + 12 * lbx) * ubx - 6 * ubx*ubx) * uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + (((240 + 6 * lbx) - 12 * ubx) + 12 * uby) * floord(ubx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((((12 - 15 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-4 + 15 * lbx - 3 * lbx*lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + ((-15 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((((12 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + 12 * lbx * lby - 12 * lby*lby) + ((12 - 12 * lbx) + 12 * ubx) * uby) * z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 2*z - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((348 - 3 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-340 + 3 * lbx - 3 * lbx*lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + ((336 - 3 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((((-6 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + (18 + 12 * lbx) * lby - 12 * lby*lby) + ((-6 - 12 * lbx) + 12 * ubx) * uby) * z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && 1 - lbx + 2*lby >= 0 && lby >= 0) )
    {
        return (((((((((348 - 3 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-340 + 3 * lbx - 3 * lbx*lbx) * lby - 24 * lby*lby + 4 * lby*lby*lby) + (((348 - 3 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) + 24 * lby) * uby) + ((((-6 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + (18 + 12 * lbx) * lby - 12 * lby*lby) + ((-6 - 12 * lbx) + 12 * ubx) * uby) * z) + 12 * y) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((348 - 3 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-352 + 3 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + ((336 - 3 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((((-6 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + (18 + 12 * lbx) * lby - 12 * lby*lby) + ((-6 - 12 * lbx) + 12 * ubx) * uby) * z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*lby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && -1 - lby + z >= 0 && lby >= 0) )
    {
        return ((((((((((12 - 15 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-4 + 15 * lbx - 3 * lbx*lbx) * lby - 24 * lby*lby + 4 * lby*lby*lby) + (((12 - 15 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) + 24 * lby) * uby) + ((((12 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + 12 * lbx * lby - 12 * lby*lby) + ((12 - 12 * lbx) + 12 * ubx) * uby) * z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((12 - 15 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-16 + 15 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + ((-15 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((((12 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + 12 * lbx * lby - 12 * lby*lby) + ((12 - 12 * lbx) + 12 * ubx) * uby) * z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((-2 - lbx + x == 0 && -40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && -2 - lbx + ubx >= 0 && 19 - ubx >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && uby - y >= 0 && -2 - lbx + 2*y >= 0 && 52 + lbx - 2*y >= 0 && 34 - uby >= 0) )
    {
        return (((((((480 - 484 * lbx + 114 * lbx*lbx + lbx*lbx*lbx) + (112 + 3 * lbx) * ubx + (-114 - 3 * lbx) * ubx*ubx + 2 * ubx*ubx*ubx) + ((480 - 468 * lbx - 6 * lbx*lbx) + (462 + 12 * lbx) * ubx - 6 * ubx*ubx) * uby) + 24 * y) + (((240 + 6 * lbx) - 12 * ubx) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + lbx - 2*y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((((12 - 3 * lbx + 3 * lbx*lbx) - 4 * ubx + 3 * ubx*ubx + ubx*ubx*ubx) + (-16 + 3 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + ((-3 * lbx + 3 * lbx*lbx) - 9 * ubx - 3 * ubx*ubx) * uby) + ((((12 - 12 * lbx) + 3 * ubx - 3 * ubx*ubx) + 12 * lbx * lby - 12 * lby*lby) + ((12 - 12 * lbx) + 12 * ubx) * uby) * z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)) + ((-6 * ubx + 6 * uby) + 6 * z) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 4 - uby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((2536 - 3 * ubx - ubx*ubx) + (-2614 + 3 * ubx + ubx*ubx) * lby + 78 * lby*lby) + (2454 - 3 * ubx - ubx*ubx) * uby - 78 * uby*uby) + (((152 + 4 * ubx) + (-152 - 4 * ubx) * lby) + (152 + 4 * ubx) * uby) * z + ((-4 + 4 * lby) - 4 * uby) * z*z) + ((4 - 4 * lby) + 4 * uby) * x) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 4 - uby + z >= 0 && 38 + ubx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 19 + lby - z >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return ((((((((2384 - 3 * ubx - ubx*ubx) + (-2462 + 3 * ubx + ubx*ubx) * lby + 78 * lby*lby) + (2302 - 3 * ubx - ubx*ubx) * uby - 78 * uby*uby) + (((160 + 4 * ubx) + (-160 - 4 * ubx) * lby) + (160 + 4 * ubx) * uby) * z + ((-4 + 4 * lby) - 4 * uby) * z*z) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-96328 - 4119 * lbx - 41 * lbx*lbx) - 6 * ubx - 2 * ubx*ubx) + ((2728 + 160 * lbx) + 6 * ubx + 2 * ubx*ubx) * lby) + (4908 - 6 * ubx - 2 * ubx*ubx) * uby - 156 * uby*uby) + (((304 + 8 * ubx) + (-304 - 8 * ubx) * lby) + (304 + 8 * ubx) * uby) * z + ((-8 + 8 * lby) - 8 * uby) * z*z) + ((8 - 8 * lby) + 8 * uby) * x) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((4 - 4 * lby) + 4 * uby) * floord(ubx, 2)))/8) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 4 - uby + z >= 0 && 38 + ubx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 19 + lby - z >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return ((((((((((-96632 - 4119 * lbx - 41 * lbx*lbx) - 6 * ubx - 2 * ubx*ubx) + ((3032 + 160 * lbx) + 6 * ubx + 2 * ubx*ubx) * lby) + (4604 - 6 * ubx - 2 * ubx*ubx) * uby - 156 * uby*uby) + (((320 + 8 * ubx) + (-320 - 8 * ubx) * lby) + (320 + 8 * ubx) * uby) * z + ((-8 + 8 * lby) - 8 * uby) * z*z) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((4 - 4 * lby) + 4 * uby) * floord(ubx, 2)))/8) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-1364 - 80 * lbx) - 3 * ubx - ubx*ubx) + ((1364 + 80 * lbx) + 3 * ubx + ubx*ubx) * lby) + ((-1368 - 80 * lbx) - 3 * ubx - ubx*ubx) * uby) + (((152 + 4 * ubx) + (-152 - 4 * ubx) * lby) + (152 + 4 * ubx) * uby) * z + ((-4 + 4 * lby) - 4 * uby) * z*z) + ((4 - 4 * lby) + 4 * uby) * x) + 4 * y) + ((4 - 4 * lby) + 4 * uby) * floord(lbx, 2)) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 19 + lby - z >= 0 && 34 - uby >= 0) )
    {
        return ((((((((((-1516 - 80 * lbx) - 3 * ubx - ubx*ubx) + ((1516 + 80 * lbx) + 3 * ubx + ubx*ubx) * lby) + ((-1520 - 80 * lbx) - 3 * ubx - ubx*ubx) * uby) + (((160 + 4 * ubx) + (-160 - 4 * ubx) * lby) + (160 + 4 * ubx) * uby) * z + ((-4 + 4 * lby) - 4 * uby) * z*z) + 4 * y) + ((4 - 4 * lby) + 4 * uby) * floord(lbx, 2)) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 5 - lby + z >= 0 && -6 + uby - z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((6768 - 9 * ubx - 3 * ubx*ubx) + (-7842 + 9 * ubx + 3 * ubx*ubx) * lby + 234 * lby*lby) + (7790 - 9 * ubx - 3 * ubx*ubx) * uby - 306 * uby*uby + 4 * uby*uby*uby) + (((28 + 12 * ubx) + (-456 - 12 * ubx) * lby) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z + (-84 + 12 * lby) * z*z - 4 * z*z*z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && 5 - lby + z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*lby - x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((13968 - 9 * ubx - 3 * ubx*ubx) + (-7842 + 9 * ubx + 3 * ubx*ubx) * lby + 234 * lby*lby) + (7202 - 9 * ubx - 3 * ubx*ubx) * uby - 294 * uby*uby + 4 * uby*uby*uby) + (((28 + 12 * ubx) + (-456 - 12 * ubx) * lby) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z + (-84 + 12 * lby) * z*z - 4 * z*z*z) + (309 - 12 * lby) * x + 3 * x*x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)) - 6 * floord(x, 2)))/12) ;
    }
    if((5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 47 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -10 + 2*uby - x >= 0) )
    {
        return ((((((((1676 - 23 * ubx - ubx*ubx) + (-1754 + 23 * ubx + ubx*ubx) * lby + 78 * lby*lby) + ((1786 - 19 * ubx - ubx*ubx) + (-192 - 4 * ubx) * lby) * uby + ((110 + 4 * ubx) + 4 * lby) * uby*uby - 4 * uby*uby*uby) + ((4 - 4 * lby) + 4 * uby) * x) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if(((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && 5 - lby + z >= 0 && -6 + uby - z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0 && 19 + lby - z >= 0) || (48 - 2*uby + x == 0 && 5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 48 + ubx - 2*uby >= 0 && -lby + y >= 0 && uby - y >= 0 && 24 + lby - uby >= 0 && -48 - lbx + 2*uby >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((6672 - 9 * ubx - 3 * ubx*ubx) + (-7386 + 9 * ubx + 3 * ubx*ubx) * lby + 234 * lby*lby) + (7202 - 9 * ubx - 3 * ubx*ubx) * uby - 294 * uby*uby + 4 * uby*uby*uby) + (((184 + 12 * ubx) + (-480 - 12 * ubx) * lby) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z + (-72 + 12 * lby) * z*z - 4 * z*z*z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -6 + uby - z >= 0 && -41 - lbx + 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-290664 - 12357 * lbx - 123 * lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((8184 + 480 * lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((56 + 24 * ubx) + (-912 - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*lby - x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((((-276264 - 12357 * lbx - 123 * lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((8184 + 480 * lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((56 + 24 * ubx) + (-912 - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 47 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -10 + 2*uby - x >= 0) )
    {
        return ((((((((((-98048 - 4119 * lbx - 41 * lbx*lbx) - 46 * ubx - 2 * ubx*ubx) + ((4448 + 160 * lbx) + 46 * ubx + 2 * ubx*ubx) * lby) + ((3572 - 38 * ubx - 2 * ubx*ubx) + (-384 - 8 * ubx) * lby) * uby + ((220 + 8 * ubx) + 8 * lby) * uby*uby - 8 * uby*uby*uby) + ((8 - 8 * lby) + 8 * uby) * x) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((4 - 4 * lby) + 4 * uby) * floord(ubx, 2)))/8) ;
    }
    if(((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -6 + uby - z >= 0 && -41 - lbx + 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && 19 + lby - z >= 0) || (48 - 2*uby + x == 0 && 5 - uby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 48 + ubx - 2*uby >= 0 && -lby + y >= 0 && uby - y >= 0 && 24 + lby - uby >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((((-290856 - 12357 * lbx - 123 * lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((9096 + 480 * lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((368 + 24 * ubx) + (-960 - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z + (-144 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && -7 + lby - z >= 0 && -2 - ubx + 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((8112 - 9 * ubx - 3 * ubx*ubx) + (-8426 + 9 * ubx + 3 * ubx*ubx) * lby + 318 * lby*lby - 4 * lby*lby*lby) + (7790 - 9 * ubx - 3 * ubx*ubx) * uby - 306 * uby*uby + 4 * uby*uby*uby) + (((612 + 12 * ubx) + (-624 - 12 * ubx) * lby + 12 * lby*lby) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)))/12) ;
    }
    if((6 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && -12 + 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 50 - 2*lby + x >= 0) )
    {
        return ((((((((4440 - 81 * ubx - 3 * ubx*ubx) + (-4070 + 93 * ubx + 3 * ubx*ubx) * lby + (-378 - 12 * ubx) * lby*lby + 8 * lby*lby*lby) + ((4190 - 81 * ubx - 3 * ubx*ubx) + (600 + 12 * ubx) * lby) * uby + (-234 - 12 * lby) * uby*uby + 4 * uby*uby*uby) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -7 + lby - z >= 0 && -2 - ubx + 2*z >= 0 && 49 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0 && 2*lby - x >= 0) )
    {
        return ((((((((((15312 - 9 * ubx - 3 * ubx*ubx) + (-8426 + 9 * ubx + 3 * ubx*ubx) * lby + 318 * lby*lby - 4 * lby*lby*lby) + (7202 - 9 * ubx - 3 * ubx*ubx) * uby - 294 * uby*uby + 4 * uby*uby*uby) + (((612 + 12 * ubx) + (-624 - 12 * ubx) * lby + 12 * lby*lby) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z) + (309 - 12 * lby) * x + 3 * x*x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)) - 6 * floord(x, 2)))/12) ;
    }
    if((6 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && 49 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -12 + 2*lby - x >= 0) )
    {
        return (((((((((11640 - 81 * ubx - 3 * ubx*ubx) + (-4070 + 93 * ubx + 3 * ubx*ubx) * lby + (-378 - 12 * ubx) * lby*lby + 8 * lby*lby*lby) + ((3602 - 81 * ubx - 3 * ubx*ubx) + (600 + 12 * ubx) * lby) * uby + (-222 - 12 * lby) * uby*uby + 4 * uby*uby*uby) + (309 - 12 * lby) * x + 3 * x*x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)) - 6 * floord(x, 2)))/12) ;
    }
    if(((-lby + y == 0 && 50 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && -lby + uby >= 0 && 50 + ubx - 2*uby >= 0 && -7 + lby - z >= 0 && -2 - ubx + 2*z >= 0 && 25 - lby + z >= 0 && 50 + ubx - 2*lby >= 0 && 34 - uby >= 0) || (-lby + y == 0 && 50 - 2*lby + x == 0 && 6 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && -lby + uby >= 0 && 50 + ubx - 2*uby >= 0 && 34 - uby >= 0 && 50 + ubx - 2*lby >= 0)) )
    {
        return (((((((7512 - 9 * ubx - 3 * ubx*ubx) + (-7802 + 9 * ubx + 3 * ubx*ubx) * lby + 306 * lby*lby - 4 * lby*lby*lby) + (7202 - 9 * ubx - 3 * ubx*ubx) * uby - 294 * uby*uby + 4 * uby*uby*uby) + (((612 + 12 * ubx) + (-624 - 12 * ubx) * lby + 12 * lby*lby) + (600 + 12 * ubx) * uby - 12 * uby*uby) * z) + ((6 - 6 * lby) + 6 * uby) * floord(ubx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((-24 + 30 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 24 * ubx) + ((-24 + 24 * lbx) - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -6 + uby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 49 - 2*uby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((-123504 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((-696 + 6 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (15580 - 18 * ubx - 6 * ubx*ubx) * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 24 * ubx) + ((12 + 24 * lbx) - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*lby - x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((((-117576 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((-24 + 30 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 24 * ubx) + ((-24 + 24 * lbx) - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*lby - x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-109104 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((-696 + 6 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14622 - 618 * lbx - 6 * lbx*lbx) + 24 * ubx) + ((12 + 24 * lbx) - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z - 12 * z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0 && -lbx + 2*lby >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 50 + ubx - 2*uby >= 0 && -6 + uby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && 19 + lby - z >= 0)) )
    {
        return ((((((((((-117576 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 18 * ubx - 6 * ubx*ubx) + ((-24 + 6 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (14404 - 18 * ubx - 6 * ubx*ubx) * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((((-14376 - 618 * lbx - 6 * lbx*lbx) + 24 * ubx) + ((-24 + 24 * lbx) - 24 * ubx) * lby) + (1200 + 24 * ubx) * uby - 24 * uby*uby) * z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((12 - 12 * lby) + 12 * uby) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((116 - lbx + lbx*lbx) - 3 * ubx - ubx*ubx) + ((-116 + lbx - lbx*lbx) + 3 * ubx + ubx*ubx) * lby) + ((112 - lbx + lbx*lbx) - 3 * ubx - ubx*ubx) * uby) + ((((-2 - 4 * lbx) + 4 * ubx) + ((2 + 4 * lbx) - 4 * ubx) * lby) + ((-2 - 4 * lbx) + 4 * ubx) * uby) * z) + ((4 - 4 * lby) + 4 * uby) * x) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((4 - 5 * lbx + lbx*lbx) - 3 * ubx - ubx*ubx) + ((-4 + 5 * lbx - lbx*lbx) + 3 * ubx + ubx*ubx) * lby) + ((-5 * lbx + lbx*lbx) - 3 * ubx - ubx*ubx) * uby) + ((((4 - 4 * lbx) + 4 * ubx) + ((-4 + 4 * lbx) - 4 * ubx) * lby) + ((4 - 4 * lbx) + 4 * ubx) * uby) * z) + ((4 - 4 * lby) + 4 * uby) * x) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && -lbx + ubx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + lbx - 2*y >= 0 && -lbx + 2*lby >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 19 + lby - z >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((((4 - lbx + lbx*lbx) - 3 * ubx - ubx*ubx) + ((-4 + lbx - lbx*lbx) + 3 * ubx + ubx*ubx) * lby) + ((-lbx + lbx*lbx) - 3 * ubx - ubx*ubx) * uby) + ((((4 - 4 * lbx) + 4 * ubx) + ((-4 + 4 * lbx) - 4 * ubx) * lby) + ((4 - 4 * lbx) + 4 * ubx) * uby) * z) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)) + ((2 - 2 * lby) + 2 * uby) * floord(ubx, 2)))/4) ;
    }
    if((lbx >= 0 && -51 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && 5 - lby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 2*lby - x >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((145536 - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + (-15684 + 18 * ubx + 6 * ubx*ubx) * lby + 468 * lby*lby) + ((15056 + 618 * ubx + 6 * ubx*ubx) + (-912 - 24 * ubx) * lby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && -51 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && 5 - lby + z >= 0 && 38 + ubx - 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 19 + lby - z >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return (((((((130944 - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + (-14772 + 18 * ubx + 6 * ubx*ubx) * lby + 468 * lby*lby) + ((15368 + 618 * ubx + 6 * ubx*ubx) + (-960 - 24 * ubx) * lby) * z + (-144 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 2*lby - x >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-158664 - 12357 * lbx - 123 * lbx*lbx) - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + ((8184 + 480 * lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + ((15056 + 618 * ubx + 6 * ubx*ubx) + (-912 - 24 * ubx) * lby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 19 + lby - z >= 0) )
    {
        return (((((((((-173256 - 12357 * lbx - 123 * lbx*lbx) - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + ((9096 + 480 * lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + ((15368 + 618 * ubx + 6 * ubx*ubx) + (-960 - 24 * ubx) * lby) * z + (-144 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && -51 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -7 + lby - z >= 0 && -2 - ubx + 2*z >= 0 && 49 - 2*lby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 2*lby - x >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((148224 - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + (-16852 + 18 * ubx + 6 * ubx*ubx) * lby + 636 * lby*lby - 8 * lby*lby*lby) + ((16224 + 618 * ubx + 6 * ubx*ubx) + (-1248 - 24 * ubx) * lby + 24 * lby*lby) * z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((6 - lby + z == 0 && lbx >= 0 && -51 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && 49 - 2*lby + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && -12 + 2*lby - x >= 0 && -lbx + x >= 0) )
    {
        return ((((((((50880 - 4171 * ubx - 195 * ubx*ubx - 2 * ubx*ubx*ubx) + (6860 + 780 * ubx + 12 * ubx*ubx) * lby + (-756 - 24 * ubx) * lby*lby + 16 * lby*lby*lby) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + 234 * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if(((-lby + y == 0 && 50 - 2*lby + x == 0 && lbx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -7 + lby - z >= 0 && -2 - ubx + 2*z >= 0 && 25 - lby + z >= 0 && 19 - ubx >= 0 && -lby + uby >= 0) || (-lby + y == 0 && 50 - 2*lby + x == 0 && 6 - lby + z == 0 && lbx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -lby + uby >= 0 && 19 - ubx >= 0)) )
    {
        return ((((((132624 - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + (-15604 + 18 * ubx + 6 * ubx*ubx) * lby + 612 * lby*lby - 8 * lby*lby*lby) + ((16224 + 618 * ubx + 6 * ubx*ubx) + (-1248 - 24 * ubx) * lby + 24 * lby*lby) * z) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 2*lby - x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((24 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + ((-24 + 30 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (((624 - 618 * lbx - 6 * lbx*lbx) + 618 * ubx + 6 * ubx*ubx) + ((-24 + 24 * lbx) - 24 * ubx) * lby) * z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 2*lby - x >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((8496 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + ((-696 + 6 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (((378 - 618 * lbx - 6 * lbx*lbx) + 618 * ubx + 6 * ubx*ubx) + ((12 + 24 * lbx) - 24 * ubx) * lby) * z - 12 * z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && -lbx + ubx >= 0 && -ubx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 19 + lby - z >= 0)) )
    {
        return (((((((((24 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 463 * ubx - 159 * ubx*ubx - 2 * ubx*ubx*ubx) + ((-24 + 6 * lbx - 6 * lbx*lbx) + 18 * ubx + 6 * ubx*ubx) * lby) + (((624 - 618 * lbx - 6 * lbx*lbx) + 618 * ubx + 6 * ubx*ubx) + ((-24 + 24 * lbx) - 24 * ubx) * lby) * z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((306 - 12 * lby) + 12 * z) * floord(ubx, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((-58800 - 603 * lbx + 123 * lbx*lbx) + (-8224 - 480 * lbx) * uby - 24 * uby*uby - 8 * uby*uby*uby) + (9124 + 936 * uby + 24 * uby*uby) * z + (-468 - 24 * uby) * z*z + 8 * z*z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((258 - 12 * lbx) + 24 * uby) * floord(lbx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && lbx >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && -20 - lby + z >= 0) )
    {
        return (((((((-67920 - 603 * lbx + 123 * lbx*lbx) + (-9136 - 480 * lbx) * uby - 24 * uby*uby - 8 * uby*uby*uby) + (10060 + 984 * uby + 24 * uby*uby) * z + (-492 - 24 * uby) * z*z + 8 * z*z*z) + 24 * y) + ((258 - 12 * lbx) + 24 * uby) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -21 - lby + z >= 0 && 37 - 2*z + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((-29400 - 240 * lbx) + (-6 + 240 * lbx) * lby - 234 * lby*lby) + (-4112 - 240 * lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (4562 + 468 * uby + 12 * uby*uby) * z + (-234 - 12 * uby) * z*z + 4 * z*z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -21 - lby + z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && lby >= 0 && 34 - uby >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return ((((((((-16980 - 120 * lbx) + (-3 + 120 * lbx) * lby - 117 * lby*lby) + (-2284 - 120 * lbx) * uby - 6 * uby*uby - 2 * uby*uby*uby) + (2515 + 246 * uby + 6 * uby*uby) * z + (-123 - 6 * uby) * z*z + 2 * z*z*z) + 6 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/6) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -2 - uby + z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((12 - 20 * lbx + 9 * lbx*lbx - lbx*lbx*lbx) + (-8 - 15 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + ((12 - 15 * lbx + 3 * lbx*lbx) + (24 - 12 * lbx) * uby + 12 * uby*uby) * z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + (((12 - 6 * lbx) + 6 * uby) + 6 * z) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((4680 + 115 * lbx + 6 * lbx*lbx - lbx*lbx*lbx) + (328 - 3 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + ((-582 - 21 * lbx + 3 * lbx*lbx) + (6 - 12 * lbx) * uby + 12 * uby*uby) * z + 18 * z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + 6 * floord(x, 2)))/12) ;
    }
    if(((-lbx + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -2 - uby + z >= 0 && 38 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*y >= 0 && lbx >= 0 && 50 + lbx - 2*y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 - z + y >= 0 && uby - y >= 0 && lbx >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0 && -20 - lby + z >= 0)) )
    {
        return (((((((((12 - 5 * lbx + 6 * lbx*lbx - lbx*lbx*lbx) + (-8 - 3 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + ((12 - 15 * lbx + 3 * lbx*lbx) + (24 - 12 * lbx) * uby + 12 * uby*uby) * z) - 12 * x) + 12 * y) + (((6 - 6 * lbx) + 6 * uby) + 6 * z) * floord(lbx, 2)) + 12 * floord(x, 2)))/12) ;
    }
    if((-20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -3 - 2*lby + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 40 + 2*lby - x >= 0) )
    {
        return (((((((((240 - 240 * lbx) + (-4 + 240 * lbx) * lby - 228 * lby*lby + 4 * lby*lby*lby) + ((448 - 240 * lbx) - 12 * lby - 12 * lby*lby) * uby + (228 + 12 * lby) * uby*uby - 4 * uby*uby*uby) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -2 - 2*lby + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((-4092 - 240 * lbx) + (4100 + 240 * lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + (-4112 - 240 * lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + ((456 - 444 * lby - 12 * lby*lby) + 468 * uby + 12 * uby*uby) * z + ((-12 + 12 * lby) - 12 * uby) * z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((12 - 12 * lby) + 12 * uby) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && -1 + ubx - 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((-1023 - 60 * lbx) + (1025 + 60 * lbx) * lby - 6 * lby*lby + lby*lby*lby) + ((-1025 - 60 * lbx) + 6 * lby) * uby - 3 * uby*uby - uby*uby*uby) + ((114 - 111 * lby - 3 * lby*lby) + 117 * uby + 3 * uby*uby) * z + ((-3 + 3 * lby) - 3 * uby) * z*z) + 3 * y) + ((3 - 3 * lby) + 3 * uby) * floord(lbx, 2)))/3) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((-1023 - 60 * lbx) + (1022 + 60 * lbx) * lby + lby*lby*lby) + (-1028 - 60 * lbx) * uby - 3 * uby*uby - uby*uby*uby) + ((114 - 111 * lby - 3 * lby*lby) + 117 * uby + 3 * uby*uby) * z + ((-3 + 3 * lby) - 3 * uby) * z*z) + ((3 - 3 * lby) + 3 * uby) * x) + 3 * y) + ((3 - 3 * lby) + 3 * uby) * floord(lbx, 2)))/3) ;
    }
    if((-2 - 2*lby + x == 0 && -20 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 26 + lby - y >= 0 && -2 + ubx - 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((60 - 60 * lbx) + (-4 + 60 * lbx) * lby - 60 * lby*lby + lby*lby*lby) + ((118 - 60 * lbx) + 3 * lby - 3 * lby*lby) * uby + (57 + 3 * lby) * uby*uby - uby*uby*uby) + 3 * y) + ((3 - 3 * lby) + 3 * uby) * floord(lbx, 2)))/3) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0) )
    {
        return ((((((((-1137 - 60 * lbx) + (1136 + 60 * lbx) * lby + lby*lby*lby) + (-1142 - 60 * lbx) * uby - 3 * uby*uby - uby*uby*uby) + ((120 - 117 * lby - 3 * lby*lby) + 123 * uby + 3 * uby*uby) * z + ((-3 + 3 * lby) - 3 * uby) * z*z) + 3 * y) + ((3 - 3 * lby) + 3 * uby) * floord(lbx, 2)))/3) ;
    }
    if((-40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -3 - lbx + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 40 + lbx - x >= 0 && 34 - uby >= 0) )
    {
        return (((((((480 - 472 * lbx + 120 * lbx*lbx + lbx*lbx*lbx) + (896 - 480 * lbx - 6 * lbx*lbx) * uby + (456 + 12 * lbx) * uby*uby - 8 * uby*uby*uby) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -2 - uby + z >= 0 && 38 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((12 - 15 * lbx + 3 * lbx*lbx) + (-4 + 15 * lbx - 3 * lbx*lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + (-8 - 15 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((12 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + (24 - 12 * lbx) * uby + 12 * uby*uby) * z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((348 - 3 * lbx + 3 * lbx*lbx) + (-340 + 3 * lbx - 3 * lbx*lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + (328 - 3 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((-6 - 12 * lbx) + (18 + 12 * lbx) * lby - 12 * lby*lby) + (6 - 12 * lbx) * uby + 12 * uby*uby) * z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + 6 * floord(x, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && -1 + ubx - 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((348 - 3 * lbx + 3 * lbx*lbx) + (-340 + 3 * lbx - 3 * lbx*lbx) * lby - 24 * lby*lby + 4 * lby*lby*lby) + ((340 - 3 * lbx + 3 * lbx*lbx) + 24 * lby) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((-6 - 12 * lbx) + (18 + 12 * lbx) * lby - 12 * lby*lby) + (6 - 12 * lbx) * uby + 12 * uby*uby) * z) + 12 * y))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((348 - 3 * lbx + 3 * lbx*lbx) + (-352 + 3 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + (328 - 3 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((-6 - 12 * lbx) + (18 + 12 * lbx) * lby - 12 * lby*lby) + (6 - 12 * lbx) * uby + 12 * uby*uby) * z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -2 - uby + z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*lby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && -1 - lby + z >= 0 && 25 + lby - y >= 0 && -1 + ubx - 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((12 - 15 * lbx + 3 * lbx*lbx) + (-4 + 15 * lbx - 3 * lbx*lbx) * lby - 24 * lby*lby + 4 * lby*lby*lby) + ((4 - 15 * lbx + 3 * lbx*lbx) + 24 * lby) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((12 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + (24 - 12 * lbx) * uby + 12 * uby*uby) * z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && -2 - uby + z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((12 - 15 * lbx + 3 * lbx*lbx) + (-16 + 15 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + (-8 - 15 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((12 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + (24 - 12 * lbx) * uby + 12 * uby*uby) * z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/12) ;
    }
    if((-2 - lbx + x == 0 && -40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && uby - y >= 0 && -2 - lbx + 2*y >= 0 && 52 + lbx - 2*y >= 0 && -2 - lbx + ubx >= 0 && 34 - uby >= 0) )
    {
        return (((((480 - 484 * lbx + 114 * lbx*lbx + lbx*lbx*lbx) + (944 - 456 * lbx - 6 * lbx*lbx) * uby + (456 + 12 * lbx) * uby*uby - 8 * uby*uby*uby) + 24 * y))/24) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -2 - uby + z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + lbx - 2*y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 6 + z - y >= 0 && 38 + ubx - 2*z >= 0 && 34 - uby >= 0)) )
    {
        return ((((((((12 - 3 * lbx + 3 * lbx*lbx) + (-16 + 3 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + (-8 - 3 * lbx + 3 * lbx*lbx) * uby - 12 * uby*uby - 4 * uby*uby*uby) + (((12 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + (24 - 12 * lbx) * uby + 12 * uby*uby) * z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && 34 - uby >= 0 && -2 - lby + z >= 0 && -25 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -lbx + 2*lby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && lby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && -1 + ubx - 2*lby >= 0) )
    {
        return (((((((624 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (1192 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + ((12 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) * z + 612 * z*z) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 34 - uby >= 0 && -2 - lby + z >= 0 && -25 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((24 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-32 + 30 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + ((12 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) * z + 612 * z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 34 - uby >= 0 && -2 - lby + z >= 0 && -25 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -2 - 2*lby + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 38 - 2*z + x >= 0 && lby >= 0 && -lbx + x >= 0) )
    {
        return ((((((((24 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + ((12 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) * z + 612 * z*z) + 600 * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 34 - uby >= 0 && -2 - lby + z >= 0 && -25 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && -lbx + 2*z >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return (((((((24 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) + (-32 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + ((12 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) * z + 612 * z*z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - lby + z >= 0 && 1 + ubx - 2*z >= 0 && -2 - 2*lby + x >= 0 && 49 - 2*uby + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 38 - 2*z + x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0) )
    {
        return ((((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + 15580 * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*uby >= 0 && -2 - lby + z >= 0 && 1 + ubx - 2*z >= 0 && 25 + lby - uby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && -1 + ubx - 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return ((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 48 * lby*lby + 8 * lby*lby*lby) + (15604 + 48 * lby) * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*uby >= 0 && -2 - lby + z >= 0 && 1 + ubx - 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-32 + 30 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + 15580 * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -2 - lby + z >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -lbx + 2*lby >= 0 && -26 - lby + uby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && -1 + ubx - 2*lby >= 0 && lby >= 0) )
    {
        return ((((((((-116976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (1192 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -2 - lby + z >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((-117576 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-32 + 30 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -2 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((-117576 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + 600 * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && -2 - lby + z >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return ((((((((-117576 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) + (-32 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14392 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby - 24 * lby*lby) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - lby + z >= 0 && 1 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -2 - 2*lby + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 38 - 2*z + x >= 0 && lby >= 0 && 34 - uby >= 0 && -lbx + x >= 0) )
    {
        return ((((((((((12 - 15 * lbx + 3 * lbx*lbx) + (-4 + 15 * lbx - 3 * lbx*lbx) * lby - 12 * lby*lby + 4 * lby*lby*lby) + (-15 * lbx + 3 * lbx*lbx) * uby) + (((4 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + -12 * lbx * uby) * z + (12 + 12 * uby) * z*z - 4 * z*z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*uby >= 0 && -2 - lby + z >= 0 && 1 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -lbx + 2*lby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 34 - uby >= 0 && 25 + lby - y >= 0 && -1 + ubx - 2*lby >= 0 && lby >= 0) )
    {
        return ((((((((12 - 15 * lbx + 3 * lbx*lbx) + (-4 + 15 * lbx - 3 * lbx*lbx) * lby - 24 * lby*lby + 4 * lby*lby*lby) + ((12 - 15 * lbx + 3 * lbx*lbx) + 24 * lby) * uby) + (((4 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + -12 * lbx * uby) * z + (12 + 12 * uby) * z*z - 4 * z*z*z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/12) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*uby >= 0 && -2 - lby + z >= 0 && 1 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((12 - 15 * lbx + 3 * lbx*lbx) + (-16 + 15 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + (-15 * lbx + 3 * lbx*lbx) * uby) + (((4 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + -12 * lbx * uby) * z + (12 + 12 * uby) * z*z - 4 * z*z*z) + ((12 - 12 * lby) + 12 * uby) * x) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/12) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -2 - lby + z >= 0 && 1 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + lbx - 2*y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*z >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return ((((((((12 - 3 * lbx + 3 * lbx*lbx) + (-16 + 3 * lbx - 3 * lbx*lbx) * lby + 4 * lby*lby*lby) + (-3 * lbx + 3 * lbx*lbx) * uby) + (((4 - 12 * lbx) + 12 * lbx * lby - 12 * lby*lby) + -12 * lbx * uby) * z + (12 + 12 * uby) * z*z - 4 * z*z*z) + 12 * y) + ((6 - 6 * lby) + 6 * uby) * floord(lbx, 2)))/12) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0) )
    {
        return (((((((((-158064 - 12357 * lbx - 123 * lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (9400 + 480 * lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + ((15056 + 600 * ubx) - 888 * lby - 24 * lby*lby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && ubx - x >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return (((((((((((-158664 - 12357 * lbx - 123 * lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (8176 + 480 * lbx) * lby + 8 * lby*lby*lby) + ((15056 + 600 * ubx) - 888 * lby - 24 * lby*lby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && 2*z - x >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((-158664 - 12357 * lbx - 123 * lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (8200 + 480 * lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + ((15056 + 600 * ubx) - 888 * lby - 24 * lby*lby) * z + (-168 + 24 * lby) * z*z - 8 * z*z*z) + 600 * x) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((-20 - lby + z == 0 && lbx >= 0 && -1 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -3 - 2*lby + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && 40 + 2*lby - x >= 0 && -lbx + x >= 0) )
    {
        return (((((((((3760 - 4119 * lbx - 41 * lbx*lbx) + 3849 * ubx - 49 * ubx*ubx) + ((-408 + 160 * lbx) + 200 * ubx) * lby - 360 * lby*lby) + 200 * x) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((258 - 4 * ubx) + 8 * lby) * floord(ubx, 2)))/8) ;
    }
    if((-2 - 2*lby + x == 0 && -20 - lby + z == 0 && lbx >= 0 && -2 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && lby >= 0 && -1 - lbx + 2*lby >= 0 && 19 - ubx >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 26 + lby - y >= 0) )
    {
        return ((((((((4160 - 4119 * lbx - 41 * lbx*lbx) + 3849 * ubx - 49 * ubx*ubx) + ((-8 + 160 * lbx) + 200 * ubx) * lby - 360 * lby*lby) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((258 - 4 * ubx) + 8 * lby) * floord(ubx, 2)))/8) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && 19 + lby - z >= 0 && -41 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && -lby + y >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0) )
    {
        return (((((((((-173256 - 12357 * lbx - 123 * lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (9088 + 480 * lbx) * lby + 8 * lby*lby*lby) + ((15368 + 600 * ubx) - 936 * lby - 24 * lby*lby) * z + (-144 + 24 * lby) * z*z - 8 * z*z*z) + 24 * y) + ((846 + 12 * lbx) - 24 * lby) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*lby >= 0 && 19 + lby - z >= 0 && -1 - lby + y >= 0 && -1 - lby + z >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0) )
    {
        return (((((((((624 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (1192 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (((624 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + 24 * lbx * lby - 24 * lby*lby) * z) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && ubx - x >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((((24 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (-32 + 30 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (((624 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + 24 * lbx * lby - 24 * lby*lby) * z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 + lby - z >= 0 && -1 - lby + z >= 0 && -1 - lby + y >= 0 && 1 - lbx + 2*lby >= 0 && 25 + lby - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0) )
    {
        return ((((((((9096 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (520 + 6 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (((378 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) * z - 12 * z*z) + 24 * y) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && 2*lby - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && ubx - x >= 0 && -lbx + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((8496 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (-704 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (((378 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) * z - 12 * z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((lbx >= 0 && -lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && 2*z - x >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((((24 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (-8 + 30 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (((624 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + 24 * lbx * lby - 24 * lby*lby) * z) + 600 * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((lbx >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && 19 + lby - z >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && -2 - 2*lby + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && 2*z - x >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((8496 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (-680 + 6 * lbx - 6 * lbx*lbx) * lby - 24 * lby*lby + 8 * lby*lby*lby) + (((378 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + (36 + 24 * lbx) * lby - 24 * lby*lby) * z - 12 * z*z) + 600 * x) + 24 * y) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((-40 - lbx + 2*z == 0 && -lbx + 2*lby == 0 && lbx >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -3 - lbx + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 40 + lbx - x >= 0) )
    {
        return (((((((3760 - 4182 * lbx - 51 * lbx*lbx) + (3849 + 100 * lbx) * ubx - 49 * ubx*ubx) + 200 * x) + 8 * y) + ((258 + 4 * lbx) - 4 * ubx) * floord(ubx, 2)))/8) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && -20 - lby + z >= 0) )
    {
        return ((((((4160 - 3982 * lbx - 51 * lbx*lbx) + (3849 + 100 * lbx) * ubx - 49 * ubx*ubx) + 8 * y) + ((258 + 4 * lbx) - 4 * ubx) * floord(ubx, 2)))/8) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && -lbx + ubx >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lbx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 40 + lbx - 2*z >= 0 && -lby + y >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && 19 + lby - z >= 0)) )
    {
        return (((((((((24 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) - 453 * ubx - 147 * ubx*ubx) + (-32 + 6 * lbx - 6 * lbx*lbx) * lby + 8 * lby*lby*lby) + (((624 - 618 * lbx - 6 * lbx*lbx) + 600 * ubx) + 24 * lbx * lby - 24 * lby*lby) * z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)) + ((294 - 12 * ubx) + 24 * z) * floord(ubx, 2)))/24) ;
    }
    if((lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0 && 2*z - x >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((-69760 - 4160 * lbx) - 151 * ubx - 49 * ubx*ubx) + (7756 + 200 * ubx) * z - 204 * z*z) + 200 * x) + 8 * y) + 360 * floord(lbx, 2)) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)))/8) ;
    }
    if((38 - 2*z + x == 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -41 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0 && -20 - lby + z >= 0) )
    {
        return ((((((((-77360 - 4160 * lbx) - 151 * ubx - 49 * ubx*ubx) + (8156 + 200 * ubx) * z - 204 * z*z) + 8 * y) + 360 * floord(lbx, 2)) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)))/8) ;
    }
    if((lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -1 - lbx + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0 && 2*z - x >= 0 && 38 - 2*z + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((8 - 261 * lbx + 53 * lbx*lbx) - 151 * ubx - 49 * ubx*ubx) + ((208 - 208 * lbx) + 200 * ubx) * z) + 200 * x) + 8 * y) + ((110 - 4 * lbx) + 8 * z) * floord(lbx, 2)) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)))/8) ;
    }
    if((lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 40 + lbx - 2*z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0 && 2*z - x >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return ((((((((5720 + 27 * lbx + 53 * lbx*lbx) - 151 * ubx - 49 * ubx*ubx) + ((-258 - 212 * lbx) + 200 * ubx) * z + 8 * z*z) + 200 * x) + 8 * y) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)))/8) ;
    }
    if(((-lbx + x == 0 && -lbx + ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -2 - ubx + 2*z >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*y >= 0 && 50 + lbx - 2*y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0 && -lbx + 2*z >= 0) || (38 - 2*z + x == 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -39 - lbx + 2*z >= 0 && 38 + ubx - 2*z >= 0 && 40 + lbx - 2*z >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0 && -20 - lby + z >= 0)) )
    {
        return ((((((((((8 - 53 * lbx + 53 * lbx*lbx) - 151 * ubx - 49 * ubx*ubx) + ((208 - 208 * lbx) + 200 * ubx) * z) - 8 * x) + 8 * y) + ((102 - 4 * lbx) + 8 * z) * floord(lbx, 2)) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)) + 8 * floord(x, 2)))/8) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && 1 + uby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 38 - 2*z + x >= 0 && 34 - uby >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((12 - 20 * lbx + 9 * lbx*lbx - lbx*lbx*lbx) + (-15 * lbx + 3 * lbx*lbx) * uby) + ((4 - 15 * lbx + 3 * lbx*lbx) + -12 * lbx * uby) * z + (12 + 12 * uby) * z*z - 4 * z*z*z) + (3 + 12 * uby) * x - 3 * x*x) + 12 * y) + (((12 - 6 * lbx) + 6 * uby) + 6 * z) * floord(lbx, 2)) + 6 * floord(x, 2)))/12) ;
    }
    if((-lbx + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && 1 + uby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*y >= 0 && lbx >= 0 && 50 + lbx - 2*y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return (((((((12 - 17 * lbx + 6 * lbx*lbx - lbx*lbx*lbx) + (-3 * lbx + 3 * lbx*lbx) * uby) + ((4 - 15 * lbx + 3 * lbx*lbx) + -12 * lbx * uby) * z + (12 + 12 * uby) * z*z - 4 * z*z*z) + 12 * y) + (((18 - 6 * lbx) + 6 * uby) + 6 * z) * floord(lbx, 2)))/12) ;
    }
    if((-2 - 2*lby + x == 0 && -1 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -2 + ubx - 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 26 + lby - y >= 0 && 34 - uby >= 0 && lby >= 0) )
    {
        return (((((((8 - 9 * lbx + lbx*lbx) + (5 * lbx - lbx*lbx) * lby + (-12 + 4 * lbx) * lby*lby - 4 * lby*lby*lby) + ((12 - 9 * lbx + lbx*lbx) + (16 - 4 * lbx) * lby + 4 * lby*lby) * uby) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)))/4) ;
    }
    if((-1 - 2*lby + x == 0 && -1 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*uby >= 0 && lby >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && uby - y >= 0 && 25 + lby - y >= 0 && 34 - uby >= 0 && -1 - lby + y >= 0) )
    {
        return (((((((8 - 9 * lbx + lbx*lbx) + (4 + 5 * lbx - lbx*lbx) * lby + (-12 + 4 * lbx) * lby*lby - 4 * lby*lby*lby) + ((8 - 9 * lbx + lbx*lbx) + (16 - 4 * lbx) * lby + 4 * lby*lby) * uby) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)))/4) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*uby >= 0 && 1 + lby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*z - x >= 0 && 2*lby - x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 38 - 2*z + x >= 0 && 34 - uby >= 0) )
    {
        return (((((((((4 - 5 * lbx + lbx*lbx) + (-4 + 5 * lbx - lbx*lbx) * lby) + (-5 * lbx + lbx*lbx) * uby) + ((-4 * lbx + 4 * lbx * lby) + -4 * lbx * uby) * z + ((4 - 4 * lby) + 4 * uby) * z*z) + ((4 - 4 * lby) + 4 * uby) * x) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)))/4) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*uby >= 0 && 1 + lby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + lbx - 2*y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*lby >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return ((((((((4 - lbx + lbx*lbx) + (-4 + lbx - lbx*lbx) * lby) + (-lbx + lbx*lbx) * uby) + ((-4 * lbx + 4 * lbx * lby) + -4 * lbx * uby) * z + ((4 - 4 * lby) + 4 * uby) * z*z) + 4 * y) + ((2 - 2 * lby) + 2 * uby) * floord(lbx, 2)))/4) ;
    }
    if((-1 - 2*lby + x == 0 && -1 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -26 - lby + uby >= 0 && uby - y >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -1 - lby + y >= 0 && 25 + lby - y >= 0 && lby >= 0) )
    {
        return ((((((1248 - 1391 * lbx + 141 * lbx*lbx + 2 * lbx*lbx*lbx) + (2428 - 564 * lbx - 12 * lbx*lbx) * lby + (564 + 24 * lbx) * lby*lby - 16 * lby*lby*lby) + 24 * y) + 330 * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -25 + uby - z >= 0 && 1 + lby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*z - x >= 0 && 2*lby - x >= 0 && ubx - x >= 0 && -lby + y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((((24 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-24 + 30 * lbx - 6 * lbx*lbx) * lby) + ((4 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby) * z + (612 - 24 * lby) * z*z + 8 * z*z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((-2 - 2*lby + x == 0 && -1 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -2 + ubx - 2*lby >= 0 && -26 - lby + uby >= 0 && 34 - uby >= 0 && -1 - lby + y >= 0 && 26 + lby - y >= 0 && uby - y >= 0 && lby >= 0) )
    {
        return ((((((1848 - 1391 * lbx + 141 * lbx*lbx + 2 * lbx*lbx*lbx) + (2428 - 564 * lbx - 12 * lbx*lbx) * lby + (564 + 24 * lbx) * lby*lby - 16 * lby*lby*lby) + 24 * y) + 330 * floord(lbx, 2)))/24) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && 34 - uby >= 0 && -25 + uby - z >= 0 && 1 + lby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && -lbx + 2*lby >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return (((((((24 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) + (-24 + 6 * lbx - 6 * lbx*lbx) * lby) + ((4 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby) * z + (612 - 24 * lby) * z*z + 8 * z*z*z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((-2 - 2*lby + x == 0 && -1 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -2 + ubx - 2*lby >= 0 && 25 + lby - uby >= 0 && -51 - lbx + 2*uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0 && 26 + lby - y >= 0 && 2 - lbx + 2*lby >= 0 && lby >= 0 && 34 - uby >= 0) )
    {
        return (((((((-146352 - 1391 * lbx + 141 * lbx*lbx + 2 * lbx*lbx*lbx) + (-14400 - 564 * lbx - 12 * lbx*lbx) * lby + (-72 + 24 * lbx) * lby*lby - 24 * lby*lby*lby) + (16828 + 1272 * lby + 24 * lby*lby) * uby + (-636 - 24 * lby) * uby*uby + 8 * uby*uby*uby) + 24 * y) + 330 * floord(lbx, 2)))/24) ;
    }
    if((-1 - 2*lby + x == 0 && -1 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 25 + lby - y >= 0 && -1 + ubx - 2*lby >= 0 && 25 + lby - uby >= 0 && lby >= 0 && 1 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -1 - lby + y >= 0 && uby - y >= 0) )
    {
        return (((((((-146352 - 1391 * lbx + 141 * lbx*lbx + 2 * lbx*lbx*lbx) + (-14376 - 564 * lbx - 12 * lbx*lbx) * lby + (-72 + 24 * lbx) * lby*lby - 24 * lby*lby*lby) + (16804 + 1272 * lby + 24 * lby*lby) * uby + (-636 - 24 * lby) * uby*uby + 8 * uby*uby*uby) + 24 * y) + 330 * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 1 + lby - z >= 0 && 1 + ubx - 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*z - x >= 0 && 2*lby - x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && 38 - 2*z + x >= 0 && 34 - uby >= 0 && -lbx + x >= 0) )
    {
        return (((((((((-131976 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-24 + 30 * lbx - 6 * lbx*lbx) * lby) + 15580 * uby - 612 * uby*uby + 8 * uby*uby*uby) + (((-14400 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby) + 1176 * uby - 24 * uby*uby) * z + ((24 - 24 * lby) + 24 * uby) * z*z) + ((24 - 24 * lby) + 24 * uby) * x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && 50 + lbx - 2*lby >= 0 && 24 - uby + z >= 0 && 1 + lby - z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*lby - x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0) )
    {
        return ((((((((((-117576 - 773 * lbx + 147 * lbx*lbx + 2 * lbx*lbx*lbx) + (-24 + 30 * lbx - 6 * lbx*lbx) * lby) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14400 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby) + 1176 * uby - 24 * uby*uby) * z + ((24 - 24 * lby) + 24 * uby) * z*z) + (618 - 24 * lby) * x + 6 * x*x) + 24 * y) + ((318 - 12 * lby) + 12 * z) * floord(lbx, 2)) - 12 * floord(x, 2)))/24) ;
    }
    if((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*uby >= 0 && 24 - uby + z >= 0 && 1 + lby - z >= 0 && 1 + ubx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && -lbx + 2*lby >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*z >= 0) )
    {
        return ((((((((-117576 - 155 * lbx + 153 * lbx*lbx + 2 * lbx*lbx*lbx) + (-24 + 6 * lbx - 6 * lbx*lbx) * lby) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + (((-14400 - 618 * lbx - 6 * lbx*lbx) + 24 * lbx * lby) + 1176 * uby - 24 * uby*uby) * z + ((24 - 24 * lby) + 24 * uby) * z*z) + 24 * y) + ((306 - 12 * lby) + 12 * z) * floord(lbx, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -25 + uby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && 38 - 2*z + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((8 - 261 * lbx + 53 * lbx*lbx) + (4 - 208 * lbx) * z + 204 * z*z) + 200 * x) + 8 * y) + ((110 - 4 * lbx) + 8 * z) * floord(lbx, 2)))/8) ;
    }
    if((-lbx + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -25 + uby - z >= 0 && -2 - lbx + 2*z >= 0 && 1 + ubx - 2*z >= 0 && -lbx + 2*y >= 0 && 50 + lbx - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 38 + lbx - 2*z >= 0) )
    {
        return ((((((8 - 61 * lbx + 53 * lbx*lbx) + (4 - 208 * lbx) * z + 204 * z*z) + 8 * y) + ((110 - 4 * lbx) + 8 * z) * floord(lbx, 2)))/8) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 1 + ubx - 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && uby - y >= 0 && -x + 2*y >= 0 && lbx >= 0 && 50 + x - 2*y >= 0 && 38 - 2*z + x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return (((((((((-131976 - 783 * lbx + 159 * lbx*lbx) + 15580 * uby - 612 * uby*uby + 8 * uby*uby*uby) + ((-14392 - 624 * lbx) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + (6 + 24 * uby) * x - 6 * x*x) + 24 * y) + ((330 - 12 * lbx) + 24 * z) * floord(lbx, 2)) + 12 * floord(x, 2)))/24) ;
    }
    if((19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -1 - lbx + x >= 0 && -50 + 2*uby - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && 2*z - x >= 0 && -1 - 2*lby + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return ((((((((-117576 - 783 * lbx + 159 * lbx*lbx) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((-14392 - 624 * lbx) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + 600 * x) + 24 * y) + ((330 - 12 * lbx) + 24 * z) * floord(lbx, 2)))/24) ;
    }
    if((-lbx + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -lbx + 2*y >= 0 && 50 + lbx - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && -lbx + ubx >= 0 && 34 - uby >= 0 && 38 + lbx - 2*z >= 0 && -lbx + 2*z >= 0) )
    {
        return (((((((-117576 - 183 * lbx + 159 * lbx*lbx) + 14404 * uby - 588 * uby*uby + 8 * uby*uby*uby) + ((-14392 - 624 * lbx) + 1176 * uby - 24 * uby*uby) * z + (24 + 24 * uby) * z*z - 8 * z*z*z) + 24 * y) + ((330 - 12 * lbx) + 24 * z) * floord(lbx, 2)))/24) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 1 + ubx - 2*z >= 0 && 49 - 2*uby + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && -lby + y >= 0 && uby - y >= 0 && 50 + x - 2*y >= 0 && 2*lby - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0) )
    {
        return (((((((4056 - 4213 * lby + 159 * lby*lby - 2 * lby*lby*lby) + 3895 * uby - 153 * uby*uby + 2 * uby*uby*uby) + ((300 - 306 * lby + 6 * lby*lby) + 294 * uby - 6 * uby*uby) * z + ((6 - 6 * lby) + 6 * uby) * z*z) + ((6 - 6 * lby) + 6 * uby) * x) + 6 * y))/6) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && 49 - 2*lby + x >= 0 && -50 + 2*uby - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && ubx - x >= 0 && 34 - uby >= 0 && -lbx + x >= 0 && 38 - 2*z + x >= 0 && 2*z - x >= 0 && 2*lby - x >= 0) )
    {
        return ((((((((15312 - 8426 * lby + 318 * lby*lby - 4 * lby*lby*lby) + 7202 * uby - 294 * uby*uby + 4 * uby*uby*uby) + ((600 - 612 * lby + 12 * lby*lby) + 588 * uby - 12 * uby*uby) * z + ((12 - 12 * lby) + 12 * uby) * z*z) + (309 - 12 * lby) * x + 3 * x*x) + 12 * y) - 6 * floord(x, 2)))/12) ;
    }
    if((-lby + y == 0 && 50 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && -lby + uby >= 0 && 24 - uby + z >= 0 && 1 + ubx - 2*z >= 0 && -6 + lby - z >= 0 && 50 + ubx - 2*lby >= 0 && 34 - uby >= 0 && 25 - lby + z >= 0) )
    {
        return (((((3756 - 3901 * lby + 153 * lby*lby - 2 * lby*lby*lby) + 3601 * uby - 147 * uby*uby + 2 * uby*uby*uby) + ((300 - 306 * lby + 6 * lby*lby) + 294 * uby - 6 * uby*uby) * z + ((6 - 6 * lby) + 6 * uby) * z*z))/6) ;
    }
    if((lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 34 - uby >= 0 && -25 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && 49 - 2*lby + x >= 0 && 2*z - x >= 0 && ubx - x >= 0 && -lby + y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 2*lby - x >= 0 && 38 - 2*z + x >= 0 && -lbx + x >= 0) )
    {
        return (((((((74112 - 8426 * lby + 318 * lby*lby - 4 * lby*lby*lby) + (7802 - 612 * lby + 12 * lby*lby) * z + (306 - 12 * lby) * z*z + 4 * z*z*z) + (309 - 12 * lby) * x + 3 * x*x) + 12 * y) - 6 * floord(x, 2)))/12) ;
    }
    if((-lby + y == 0 && 50 - 2*lby + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 34 - uby >= 0 && 24 - lby + z >= 0 && -25 + uby - z >= 0 && 1 + ubx - 2*z >= 0 && -6 + lby - z >= 0 && -lby + uby >= 0 && 50 + ubx - 2*lby >= 0) )
    {
        return ((((33156 - 3901 * lby + 153 * lby*lby - 2 * lby*lby*lby) + (3901 - 306 * lby + 6 * lby*lby) * z + (153 - 6 * lby) * z*z + 2 * z*z*z))/6) ;
    }
    if((lbx >= 0 && -lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -21 - lby + z >= 0 && 37 - 2*z + x >= 0 && ubx - x >= 0 && -x + 2*y >= 0 && 50 + x - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && 2*z - x >= 0 && -lbx + x >= 0 && -1 - 2*lby + x >= 0) )
    {
        return ((((((((((-69760 - 4119 * lbx - 41 * lbx*lbx) - 151 * ubx - 49 * ubx*ubx) + (-4 + 160 * lbx) * lby - 156 * lby*lby) + (7756 + 200 * ubx) * z - 204 * z*z) + 200 * x) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)))/8) ;
    }
    if((38 - 2*z + x == 0 && lbx >= 0 && -lbx + 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -21 - lby + z >= 0 && 38 + ubx - 2*z >= 0 && 19 - z + y >= 0 && 6 + z - y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && lby >= 0 && -38 - lbx + 2*z >= 0) )
    {
        return (((((((((-77360 - 4119 * lbx - 41 * lbx*lbx) - 151 * ubx - 49 * ubx*ubx) + (-4 + 160 * lbx) * lby - 156 * lby*lby) + (8156 + 200 * ubx) * z - 204 * z*z) + 8 * y) + ((282 + 4 * lbx) - 8 * lby) * floord(lbx, 2)) + ((98 - 4 * ubx) + 8 * z) * floord(ubx, 2)))/8) ;
    }
    if(((-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && uby - y >= 0 && -1 - lbx + 2*y >= 0 && lbx >= 0 && 51 + lbx - 2*y >= 0 && -1 - lbx + ubx >= 0 && 34 - uby >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && -1 - lbx + ubx >= 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && uby - y >= 0 && -1 - lbx + 2*y >= 0 && lbx >= 0 && 51 + lbx - 2*y >= 0 && 34 - uby >= 0)) )
    {
        return ((((1 - lbx) + uby) + y)) ;
    }
    if(((-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && -1 - lbx + ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -lby + y >= 0 && 51 + lbx - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && -1 - lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -lby + y >= 0 && -1 - lbx + 2*y >= 0 && 51 + lbx - 2*y >= 0 && uby - y >= 0 && 19 - ubx >= 0 && -1 - lbx + ubx >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -lby + y >= 0 && 51 + lbx - 2*y >= 0 && uby - y >= 0 && -1 - lbx + ubx >= 0 && 34 - uby >= 0 && -1 - lbx + 2*lby >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -lby + y >= 0 && -1 - lbx + 2*y >= 0 && 51 + lbx - 2*y >= 0 && uby - y >= 0 && -1 - lbx + ubx >= 0 && 34 - uby >= 0)) )
    {
        return (((((53 + lbx) - 4 * lby) + 2 * y))/2) ;
    }
    if(((-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && -1 - lbx + ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - ubx + 2*uby >= 0 && -1 - lbx + 2*y >= 0 && 51 + lbx - 2*y >= 0 && lbx >= 0 && 19 - ubx >= 0 && uby - y >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -51 - lbx + 2*uby >= 0 && 50 + ubx - 2*uby >= 0 && -1 - lbx + 2*y >= 0 && 51 + lbx - 2*y >= 0 && lbx >= 0 && uby - y >= 0 && -1 - lbx + ubx >= 0 && 34 - uby >= 0)) )
    {
        return ((((51 - lbx) + 2 * y))/2) ;
    }
    if(((-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && -1 - lbx + ubx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && -lby + y >= 0 && uby - y >= 0 && 51 + lbx - 2*y >= 0 && -1 - lbx + 2*lby >= 0 && 34 - uby >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -lby + y >= 0 && uby - y >= 0 && -1 - lbx + 2*y >= 0 && 51 + lbx - 2*y >= 0 && -1 - lbx + ubx >= 0 && 34 - uby >= 0) || (-1 - lbx + x == 0 && -1 - lbx + 2*z == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 - lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -lby + y >= 0 && uby - y >= 0 && -1 - lbx + 2*y >= 0 && 51 + lbx - 2*y >= 0 && -1 - lbx + ubx >= 0 && 34 - uby >= 0)) )
    {
        return ((((2 - 2 * lby) + uby) + y)) ;
    }
    if(((-lbx + x == 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -1 + ubx - 2*uby >= 0 && -lbx + 2*z >= 0 && 1 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*y >= 0) || (-lbx + x == 0 && -lbx + ubx >= 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && -lbx + 2*z >= 0 && 1 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*y >= 0) || (-lbx + x == 0 && -lbx + ubx >= 0 && 19 - ubx >= 0 && lby >= 0 && -1 + lbx - 2*lby >= 0 && 34 - uby >= 0 && -51 - lbx + 2*uby >= 0 && -lbx + 2*z >= 0 && 1 + lbx - 2*z >= 0 && -lbx + 2*y >= 0 && 50 + lbx - 2*y >= 0)) )
    {
        return ((((1 - x) + y) + floord(x, 2))) ;
    }
    if(((-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*uby >= 0 && 1 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*z >= 0 && -lbx + 2*lby >= 0 && -lby + y >= 0) || (-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 50 + lbx - 2*uby >= 0 && 1 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*z >= 0 && -lbx + ubx >= 0 && -lby + y >= 0) || (-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -1 + ubx - 2*lby >= 0 && -ubx + 2*uby >= 0 && 50 + lbx - 2*uby >= 0 && 1 + lbx - 2*z >= 0 && uby - y >= 0 && -lbx + 2*z >= 0 && -lbx + 2*lby >= 0 && -lby + y >= 0) || (-lbx + x == 0 && lbx >= 0 && -lbx + ubx >= 0 && 19 - ubx >= 0 && -ubx + 2*lby >= 0 && 34 - uby >= 0 && -51 - lbx + 2*uby >= 0 && -lbx + 2*z >= 0 && 1 + lbx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0) || (-lbx + x == 0 && lbx >= 0 && 19 - ubx >= 0 && -lbx + 2*lby >= 0 && -1 + ubx - 2*lby >= 0 && 34 - uby >= 0 && -51 - lbx + 2*uby >= 0 && -lbx + 2*z >= 0 && 1 + lbx - 2*z >= 0 && -lby + y >= 0 && 50 + lbx - 2*y >= 0) || (-lby + y == 0 && 50 - 2*lby + x == 0 && 25 - lby + z == 0 && lbx >= 0 && 19 - ubx >= 0 && -51 - lbx + 2*lby >= 0 && 50 + ubx - 2*lby >= 0 && -lby + uby >= 0 && 34 - uby >= 0)) )
    {
        return (((1 - lby) + y)) ;
    }
    fprintf(stderr,"Error z_Ranking: no corresponding domain: (z,x,y,lbx,ubx,lby,uby) = (%ld,%ld,%ld,%ld,%ld,%ld,%ld)\n",z,x,y,lbx,ubx,lby,uby);
    exit(1);
}  /* end z_Ranking */

/************************************** z_trahrhe_z **************************************/
static inline long int z_trahrhe_z(long int pc,long int lbx,long int ubx,long int lby,long int uby)
{
	long int z, x, y;
	long int upper_bound;
	long int fixed_upper_bound;
	long int m, rank;

    if(2 * lby >= lbx + 50 ){
        z =  lby - 25 ;
    }else{
        z =  lbx - lbx / 2;
}

    if(ubx >= 2 * uby ){
        upper_bound =  uby + 19 ;
    }else{
        upper_bound =  ubx / 2 + 19;
}
    if(ubx >= 2 * uby ){
        fixed_upper_bound =  uby + 19 ;
    }else{
        fixed_upper_bound =  ubx / 2 + 19;
}

	while (z+1 < upper_bound)
	{
		m = (z + upper_bound)/2;

    if(lbx + 50 >= 2 * lby && lbx + 38 >= 2 * m ){
        x =  lbx ;
    }else{
    if( 2 * lby >= lbx + 51 && lby >= m + 7 ){
        x =  2 * lby - 50 ;
    }else{
        x =  2 * m - 38;
}}
    if(2 * lby >= lbx && lby + 19 >= m ){
        y =  lby ;
    }else{
    if( m >= lby + 20 && 2 * m >= lbx + 39 ){
        y =  m - 19 ;
    }else{
        y =  (lbx + 1) / 2;
}}

		rank = z_Ranking(m, x, y, lbx, ubx, lby, uby);

		if (rank <= pc) {
			z = m;
		} else {
			upper_bound = m;
		}
	}
	if (z+1==fixed_upper_bound) {
		m=z+1;

    if(lbx + 50 >= 2 * lby && lbx + 38 >= 2 * m ){
        x =  lbx ;
    }else{
    if( 2 * lby >= lbx + 51 && lby >= m + 7 ){
        x =  2 * lby - 50 ;
    }else{
        x =  2 * m - 38;
}}
    if(2 * lby >= lbx && lby + 19 >= m ){
        y =  lby ;
    }else{
    if( m >= lby + 20 && 2 * m >= lbx + 39 ){
        y =  m - 19 ;
    }else{
        y =  (lbx + 1) / 2;
}}
		rank = z_Ranking(m, x, y, lbx, ubx, lby, uby);
		if (rank<=pc) z++;
	}
	return z;
}
