
#define _XOPEN_SOURCE 500

#include <stdlib.h>
#include <stdio.h>
#include <ctype.h>
#include <stdint.h>
#include "boolean.h"
#include "boolean.h"
#include <unistd.h>
#include <assert.h>
#include <string.h>
#include "mapping.h"
#include "code.h"
#include "stdint.h"
#include "math.h"
#include "distrib.h"

/* Boolean function are loaded sequentially
*  from a file, the degree and norme are printed.
*  dimension should be small!
*/
#define SIZE 256
int xvalue[32];
int rvalue[32];
int optsize = 0;
int card[ 1025  ] = { 0 };
int numero = 0;
int Xvalue[32];
int Rvalue[32];
int tfr[SIZE];
int cross[SIZE];
int linear;
int nonzero;
int stab = 0, optval = 0;
int optderive = 0;
int optalpha = 0, oplin = 0, optx = 0, optr = 0, optyp = 0, optdeg =
    0, optbal = 0, opres = 0, opwt = 0, optnum = 0, opt2c = 0, opt2w=0;
int triphase = 0;
int optX = 0, optR = 0;
int optmod = 0;
int degmin, degmax, optsha = 0, shamin, shamax;
int opdiv = 0, divmin = 0, divmax = 0;
int linmin = 0, linmax = 0;
int optz = 0;
int zmax = 1;
int optZ = 0;
int optW = 0;
int optC = 0;
int Rstr = 0, Rabs = 0;
int optnlh=0;
int verb = 0;
int histo=0;
int flagvalue;
int value;
int verbe  = 0;
int prime  = 0;
int opterm = 0;

typedef struct inter {
	int w;
	int min;
	int max;
} inter_t;

inter_t K[ 8 ];
int   item = 0;

inter_t C[ 8 ];
int   citem = 0;



typedef int64_t nombre;

nombre agsize, fixsize, total = 0;
float alphamin, alphamax;

int valcross[SIZE + 1] = { 0 };
int valtfr[SIZE + 1] = { 0 };

int optl = 2;
int valmin = 0, valmax = 0;

int balanced, nonzero;

int modulo(int x, int r)
{
    if (x >= 0)
	return x % r;
    x = (-x) % r;
    return (r - x) % r;
}

void test(boole f)
{
    int x, y, t, a, b;
    int *F = calloc(2 * ffsize, sizeof(int));
    for (x = 0; x < ffsize; x++)
	for (y = 0; y < ffsize; y++) {
	    a = x ^ y;
	    b = f[x] ^ f[y];
	    F[(a << 1) + b]++;
	}
    for (x = 0; x < 2 * ffsize; x++)
	for (y = x + 1; y < 2 * ffsize; y++)
	    if (F[x] > F[y]) {
		t = F[x];
		F[x] = F[y];
		F[y] = t;
	    }
    x = 0;
    printf("\ndis:");
    while (x < 2 * ffsize) {
	t = x;
	while (t < 2 * ffsize && F[x] == F[t])
	    t++;
	printf(" %2d [%d]", t - x, F[x]);
	x = t;
    }

}

void doit(boole f)
{
    galois x, y;
    for (x = 0; x < ffsize; x++)
	tfr[x] = 1 - 2 * f[x];

    for (x = 0; x < ffsize; x++)
	cross[x] = 0;
    for (x = 0; x < ffsize; x++)
	for (y = 0; y < ffsize; y++)
	    cross[x ^ y] += tfr[x] * tfr[y];

    Fourier(tfr, ffsize);
    nonzero = 0;
    for (x = 0; x < ffsize; x++)
	if (tfr[x])
	    nonzero++;
    balanced = nonzero < ffsize;
    linear = 0;
    for (x = 0; x < ffsize; x++) {
	if (abs(tfr[x]) > linear) {
	    linear = abs(tfr[x]);
	}
    }

}

int  loadflag = 0;
aglGroup grp = NULL;
uint64_t grpsize = 0;
#define ANFMAX 4096

boole myloadaglboolesize(FILE *src, aglGroup *g, uint64_t *size)
//-get the current object function
{
  boole f;
  char line[ ANFMAX  ];
  *g = NULL;
  *size = 0;
  while ( fgets( line, ANFMAX , src) )
    {
      switch ( line[0] )
        {
        case '#':
          break;
        case '[' :
          addgenstr( line, g);
	  break;
        case 'a' : 
        case 'h' :
          f = strtoboole ( line );
	  if ( loadflag ) 
		return f;
          break;
        case 's' :
          sscanf( line, "stabSize=%ld", size );
          return f;
          break;
        default:;
        }
    }
    return NULL;
}


int poweroftwow(boole f)
{
    galois x;
    for (x = 0; x < ffsize; x++) {
	if ((tfr[x] != 0)) {
	    int t = log(abs(tfr[x])) / log(2);
	    if (1 << t != abs(tfr[x]))
		return 0;
	}
    }
    return 1;
}

int poweroftwoc(boole f)
{
    galois x;
    for (x = 0; x < ffsize; x++) {
	if (( cross[ x ] != 0)) {
	    int t = log(abs( cross[x])) / log(2);
	    if (1 << t != abs(cross[x]))
		return 0;
	}
    }
    return 1;
}
int testphase(boole f)
{
    galois x = 0, y;
    while (tfr[x] == 0)
	x++;
    for (y = x; y < ffsize; y++)
	if (tfr[y] && (abs(tfr[y]) != abs(tfr[x])))
	    return 0;
    return 1;
}

int exclude(int t[], int k, int v[])
{
    galois x;
    for (int i = 0; i < k; i++) {
	for (x = 0; x < ffsize; x++)
	    if (abs(t[x]) == v[i])
		break;
	if (x < ffsize) {
	    return 0;
	}
    }
    return 1;
}

int inclus(int t[], int k, int v[])
{
    galois x;
    for (int i = 0; i < k; i++) {
	for (x = 0; x < ffsize; x++)
	    if (abs(t[x]) == v[i])
		break;
	if (x < ffsize) {
	    return 1;
	}
    }
    return 0;
}

int incluscross(int t[], int k, int v[])
{
    galois x;
    for (x = 1; x < ffsize; x++){
        int i, tmp = Rabs ? abs( t[x] ) : t[x];
	for ( i = 0; i < k; i++) {
	    if ( tmp == v[i]) 
		break;
	}	
	if ( i < k   ) return 1;
    }
    return  Rstr == 0;
}

int allin(int t[], int k, int v[])
{
    galois x;
    for (x = 0; x < ffsize; x++) {
	int i;
	for (i = 0; i < k; i++)
	    if (abs(t[x]) == v[i])
		break;
	if (i == k) {
//              printf("<%d>", t[x] );
	    return 0;
	}
    }
    return 1;
}

double moment( int r , int n)
{
    int64_t sum = 0;
    for (int a = 0; a < ffsize; a++) {
	int64_t tmp = 1;
	for (int i = 0; i < r; i++)
	    tmp *= tfr[a];
	sum += tmp;
    }
    double res = sum;
    while ( n-- ) res /= ffsize;
    return res;
}

void spectre( int r  )
{
    int * t = calloc( ffsize, sizeof(int) );
    for (int a = 0; a < ffsize; a++) {
	int64_t tmp = 1;
	for (int i = 0; i < r; i++)
	    tmp *= tfr[a];
	t[ a ] = tmp;
    }
    Fourier( t, ffsize );
    int a;
    for ( a = 0; a < ffsize; a++) {
	int tmp  = abs( t[a] );
	int flag = tmp & ( tmp - 1);
	if ( tmp > 0  &&  flag > 0  ) break;
	} 
    if ( a == ffsize )
    	 pdistrib("spc", t, ffsize );
    else 
	pdistrib("rare", t, ffsize );
    for (a = 0; a < ffsize; a++){ 
	if ( t[a] < 0 ) t[a] *= 1 - prime;
	t[a] =  t[a] % prime;
	}
    pdistrib("\nmod", t, ffsize );
    free( t );
}

int64_t  Moment( int r )
{
    int64_t sum = 0;
    for (int a = 0; a < ffsize; a++) {
	int64_t tmp = 1;
	for (int i = 0; i < r; i++)
	    tmp *= tfr[a];
	sum += tmp;
    }
    sum /= ffsize;
    return sum;
}

int sha(boole f)
{
    int res = 0, tmp;
    galois x, y, z, t;
    for (x = 0; x < ffsize; x++)
	for (y = x + 1; y < ffsize; y++)
	    for (z = y + 1; z < ffsize; z++) {
		t = x ^ y ^ z;
		tmp = f[x] ^ f[y] ^ f[z] ^ f[t];
		res += (1 - 2 * tmp);
	    }
    return res / 24;
}

int rank( int64_t  *x, int dim )
{
int i, j, l;
int64_t   bit;
i = 0;
while ( i < dim ) {
  if ( x[i] ) {
        bit = 1;
        for( j = 0; j < 64 && (( x[i] & bit ) == 0); j++, bit <<=1) ;
        for( l = 0; l < dim; l++)
          if ( l != i )
                if ( bit & x[l] ) x[l] ^= x[i];
        i++;
   } else {
        dim = dim - 1;
        x[i] = x[ dim ];
   }
 }
return dim;
}

int ranktfr( int mode )
{
int64_t  a[ ffsize ], n = 0;
for( int x = 0; x < ffsize; x++ )
	if ( 0 == ( abs(tfr[x]) % mode ) ) a[n++] = x;
return rank( a, n );
}

int derivecheck( boole f )
{
for( int u = 0; u < ffsize; u++ ) {
	int sum = 0;
	for( int x = 0; x < ffsize; x++)
		if  (  f[x^u] ^f[x] ) sum--;
				else sum ++;
	if ( sum != 0 && abs( sum ) != ffsize ) 
		return 0;
}
return 1;
}

code rmc;
int flag = 0;
int nlh( boole f  , int goal )
{
	if ( ! flag ) rmc = rmcode( 2, 2, ffdimen  );
        flag = 1;
	boole  t = getboolecpy( f );
	int wt = ( ffsize - linearity( f ) ) / 2;
        int res = wt;
	int  cpt=1, limite = 1 << rmc.nbl;
	while (  res >= goal && cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= rmc.fct[i][x];
		
		wt = ( ffsize - linearity( t ) ) / 2;;
		if ( wt < res ) res = wt;
		cpt++;
	}

	free( t );
	return res;
        return 0;
}

int nlq( boole f  , int* lead, int goal )
{
	if ( ! flag ) rmc = rmcode( 2, 2, ffdimen  );
        flag = 1;
	boole  t = getboolecpy( f );
	int wt = ( ffsize - linearity( f ) ) / 2;
        int res  = wt;
        *lead = 1;
	int  cpt=1, limite = 1 << rmc.nbl;
	while (  res >= goal && cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= rmc.fct[i][x];
		
		wt = ( ffsize - linearity( t ) ) / 2;;
		if ( wt < res ) {
			res  = wt;
			*lead = 0;
		} 
		if ( wt  == res ) *lead +=1;
		cpt++;
	}

	free( t );
	return res;
        return 0;
}
int accept(boole f )
{
    int ok = 1;
    int wt, x;
    int tmp;
    if (stab)
	if (fixsize % stab)
	    return 0;

    if ( opterm ) {
       ANFtoTT( f );
       galois u;
       for( u = 0 ; u < ffsize; u++ )
		if ( weight( u ) == opterm && f[u] ) break;
     
       ANFtoTT( f );
       if ( u < ffsize )
		return 0;
    }  
    if (  optnlh ) {
	ok = nlh( f , optnlh  ) >= optnlh;
    }

  
    if (ok && oplin) {
	int tmp = linear;
	ok = (linmin <= tmp) && (tmp <= linmax);

    }

    if ( ok && optW ) {
	for( int i = 0; i < item; i++ ) {
		int tmp  = 0;
		for( int w = 0; w < ffsize; w++)
			if ( abs( tfr[w] ) == K[i].w ) tmp++;
		if (K[i].min > tmp  ||  K[i].max < tmp ) return 0;
	}
    }
    if ( ok && optC ) {
	for( int i = 0; i < citem; i++ ) {
		int tmp  = 0;
		for( int w = 0; w < ffsize; w++)
			if ( abs( cross[w] ) == C[i].w ) tmp++;
		if (C[i].min > tmp  ||  C[i].max < tmp ) return 0;
	}
    }
    if (triphase && ok) {
	ok = testphase(f);
    }

    if (opwt && ok) {
	wt = 0;
	for (x = 0; x < ffsize; x++)
	    wt += f[x];
	if (wt != opwt)
	    ok = 0;
    }

    if (ok && optbal) {
	ok = balanced;
    }

    if (ok && optalpha) {
	double alfa = moment(4, 3);
	ok = (alphamin <= alfa) && (alfa <= alphamax);
    }

    if (ok && opt2c) {
	ok = poweroftwoc(f);
    }
    if (ok && opt2w) {
	ok = poweroftwow(f);

    }
    if (ok && optx) {
	ok = exclude(tfr, optx, xvalue);

    }
    if (ok && optr) {
	ok = inclus(tfr, optr, rvalue);

    }
    if (ok && optX) {
	ok = exclude(cross, optX, Xvalue);

    }
    if (ok && optR) {
	ok = incluscross( cross, optR, Rvalue);

    }
    if (ok && optdeg) {
	tmp = degree(f);
	ok = (degmin <= tmp) && (tmp <= degmax);
    }
    if (ok && optsha) {
	tmp = sha(f);
	ok = (shamin <= tmp) && (tmp <= shamax);
    }
    if (ok && optsize) {
	if ( optsize >0 )  ok = (fixsize >=   optsize );
	if ( optsize <0 )  ok = (fixsize <=  -optsize );
    }
    if (ok && optderive) {
	    ok = derivecheck(  f ) ;
    }
    if (ok && optZ != 0 ) {
	    int count  = 0;
	    for( int t = 0; t < ffsize; t++ )
		    if ( cross[t] == 0  ) count++;
	    if ( optZ < 0 )
		    return count <= -optZ ;
	    return count >=optZ;
    }
    if (ok && optz != 0 ) {
	    int count  = 0;
	    for( int t = 0; t < ffsize; t++ )
		    if ( tfr[t] == 0  ) count++;
	    if ( optz < 0 )
		    return count <= -optz ;
	    return count >=optz;
    }
    return ok;
}

int intcmp(const void *p1, const void *p2)
{
    return *((int *) p1) - *((int *) p2);
}

void absdistrib(char *msg, int *t, int n)
{
    int  f[ n ];
    for( int i= 0; i < n; i++ )
	    f[i] = abs( t[i] );
    int mult = 0;

    printf("%s", msg);
    qsort(f, n, sizeof(int), intcmp);

    int i = 0, j;
    while (i < n) {
	j = i;
	while (j < n && f[i] == f[j])
	    j++;
	printf(" %d [ %d ]", j - i, f[i]);
	i = j;
	mult++;
    }
    printf(" mult=%d", mult);
}
void distribmod(char *msg, int *t, int n, int r)
{
    int  f[ n ];
    for( int i= 0; i < n; i++ )
	    f[i] = ( t[i] < 0 ) ? (r - (- t[i] ) % r ) % r : t[i] % r;

    printf("%s/%d:", msg, r);
    qsort(f, n, sizeof(int), intcmp);

    int i = 0, j;
    while (i < n) {
	j = i;
	while (j < n && f[i] == f[j])
	    j++;
	printf(" %d [ %d ]", j - i, f[i]);
	i = j;
    }
}

void distribution(char *msg, int *f, int n)
{

    printf("%s", msg);
    qsort(f, n, sizeof(int), intcmp);

    int i = 0, j;
    while (i < n) {
	j = i;
	while (j < n && f[i] == f[j])
	    j++;
	printf(" %d [ %d ]", j - i, f[i]);
	i = j;
    }
}

void valdistribution(char *msg, int *f, int n)
{

    printf("%s", msg);
    qsort(f, n, sizeof(int), intcmp);

    int i = 0, j;
    while (i < n) {
	j = i;
	while (j < n && f[i] == f[j])
	    j++;
	int v = 0;
	int tmp = f[ i ];
	if ( tmp == 0 ) v = -1;
	while ( tmp != 0 && tmp % 2 == 0 ) {
		tmp /= 2;
		v++;
	}

	printf(" %d [ %d,v=%d ]", j - i, tmp, v  );

	i = j;
    }
}
void bigFourier(int64_t * f, unsigned int n)
// Transformation de Fourier sur place.
{
    int x, y;
    int64_t z;
    if (n > 1) {
	bigFourier(f, n >> 1);
	bigFourier(&(f[n >> 1]), n >> 1);
	for (x = 0, y = (n >> 1); x < (n >> 1); x++, y++) {
	    z = f[x];
	    f[x] = z + f[y];
	    f[y] = z - f[y];
	}
    };
}


void Vcor(boole f, int t)
{
    int *fct = calloc(ffsize, sizeof(int));
    int64_t *big = calloc(ffsize, sizeof(int64_t));
    galois x;
    for (x = 0; x < ffsize; x++)
	big[x] = f[x] ? -1 : +1;

    bigFourier(big, ffsize);
    for (x = 0; x < ffsize; x++) {
	int64_t tmp = 1;
	for (int j = 1; j <= t; j++)
	    tmp *= big[x];
	big[x] = tmp;
    }
    bigFourier(big, ffsize);

    for (x = 0; x < ffsize; x++)
	fct[x] = big[x] / ffsize;

    for (x = 0; x < ffsize; x++) {
	int tmp = fct[x];
	int v = 0;
	if (tmp < 0)
	    tmp = -tmp;
	if (tmp) {
	    while (0 == (tmp & 1)) {
		v++;
		tmp /= 2;
	    }
	} else
	    v = 1024;
	fct[x] = v;
    }
    fct[0] = 1024;
    distribution("val:", fct, ffsize);
    free(fct);
}


void correlation(boole f, int t)
{
    int64_t tmp;
    int *fct = calloc(ffsize, sizeof(int));
    int64_t *F = calloc(ffsize, sizeof(int64_t));
    galois x;
    for (x = 0; x < ffsize; x++)
	F[x] = f[x] ? -1 : +1;

    bigFourier(F, ffsize);
    for (x = 0; x < ffsize; x++) {
	tmp = 1;
	for (int j = 1; j <= t; j++)
	    tmp *= F[x];
	F[x] = tmp;
    }
    bigFourier(F, ffsize);
    for (x = 0; x < ffsize; x++) {
	fct[x] = F[x] / ffsize;
	//assert( fct[x] % ffsize  ==  0);
    }
    valdistribution("cor:", fct, ffsize);
    free(fct);
    free(F);
}



double alfa(boole f)
{
    long long int sum = 0, tmp;
    int *fct = calloc(ffsize, sizeof(int));
    galois x;
    for (x = 0; x < ffsize; x++)
	fct[x] = f[x] ? -1 : +1;

    Fourier(fct, ffsize);
    for (x = 0; x < ffsize; x++) {
	tmp = fct[x] * fct[x];
	sum += tmp * tmp;
    }
    free(fct);
    return (double) sum / ffsize / ffsize / ffsize;
}


void usage(char *str)
{
    puts("GENERAL:");
    puts("\td    :intervalle degree ");
    puts("\tm    :dimension");
    puts("\tf    :file of Boolean function");
    puts("SELECTION:");
    puts("\tb    :balanced");
    puts("\tN    : numero");
    puts("\tr tfr require one of the Walsh");
    puts("\tx tfr exclude Walsh");
    puts("\tX value exclude correlation value");
    puts("\tR value require one of the correlation");
    puts("\tz max:at most max non zero Walsh");
    puts("\ts [+-] size");
    puts("OUTPUT:");
    puts("\t%w    : Walsh distribution");
    puts("\t%N    : numero");
    puts("\t%wm8  : Walsh distribution modulo 8");
    puts("\t%c    : correlation distribution");
    puts("\t%c+   : correlation distribution absolute");
    puts("\t%d    : degree");
    puts("\t%l    : linearity");
    puts("\t%z    : number of non zero Walsh");
    puts("\t%n    : new line");
    puts("\t%s    : stabilizer size");
    puts("SAMPLES:");
    puts("./anfload.exe  -d3:4 -a1.75:2 '%d%a%x%n'");
    puts("./anfload.exe  -m 6  -b -z8  -p '%d %z %w%n'");
    puts("./anfload.exe  -m 8  -b -z15 -f /home/drmichko/web-docs/data/bst/ag-1-3-8.txt -p'%d %S%n%w%n%c%n'");
    puts("./anfload.exe  -m6 -d4 -b -p'%d %wm8 %n'");
    puts("./anfload.exe -m6 -Rs64,0 -p%d %c+%n");

}

void derivative ( boole f )
{ int x,u; 
  boole g = getboole();
  printf("\nD:");
  for( u = 1; u < ffsize; u++ ){
	  for ( x = 0; x < ffsize; x++ )
		  g[x] = f[x] ^ f[x^u];
	  float a = alpha( g );
	  printf(" %.2f", a );
  }
  free(g);
}

int xyzt( boole f )
{
int res = 0;
for( int x = 0; x < ffsize ; x++ )
for( int y = x+1; y < ffsize ; y++ )
for( int z = y+1; z < ffsize ; z++ ) {
	int t = x^y^z;
	if ( t > z && ( f[x]^f[y]^f[z]^f[t] ) == 0 ) res++;
			}
return res;
}



int systeme( boole F)
{
    int x, y, z, t, nbc = 0;

    int nbl = ffsize + ( ffsize -1) * ffsize / 2;
    int num[ 256 ][ 256 ];
    int k = 0;
    for( x = 0; x < ffsize; x++ )
    for( y = x; y < ffsize; y++ ) {
            num[x][y] = k++;
            if( x < y ) num[y][x] = k;
    }
    for( x = 0; x < ffsize; x++ )
    for( y = x+1; y < ffsize; y++ )
    for( z = y+1; z < ffsize; z++ ){
            t = x^y^z;
            if ( t > z && ( F[x]^F[y]^F[z]^F[t])  == 0 )
                    nbc++;
    }

    code G = getcode( nbl, nbc);

    nbc = 0;
    for( x = 0; x < ffsize; x++ )
    for( y = x+1; y < ffsize; y++ )
    for( z = y+1; z < ffsize; z++ ){
            t = x^y^z;
            if ( t > z && ( F[x]^F[y]^F[z]^F[t])  == 0 ){
                G.fct [ num[x][x] ][nbc] = 1;
                G.fct [ num[x][y] ][nbc] = 1;
                G.fct [ num[x][z] ][nbc] = 1;
                G.fct [ num[x][t] ][nbc] = 1;

                G.fct [ num[y][y] ][nbc] = 1;
                G.fct [ num[y][z] ][nbc] = 1;
                G.fct [ num[y][t] ][nbc] = 1;

                G.fct [ num[z][z] ][nbc] = 1;
                G.fct [ num[z][t] ][nbc] = 1;

                G.fct [ num[t][t] ][nbc] = 1;
                 nbc++;
            }
    }
    int res = pivotage( G );
    freecode(G);
    return res;
}


int * getwalsh( boole f )
{ int * res = calloc( ffsize, sizeof(int) );
  for( int x = 0; x < ffsize; x++ )
	  	res[x] = 1 - 2*f[x];
  Fourier( res, ffsize );
  return res;
}

int * getwalshabs( boole f )
{ int * res = calloc( ffsize, sizeof(int) );
  for( int x = 0; x < ffsize; x++ )
	  	res[x] = 1 - 2*f[x];
  Fourier( res, ffsize );
  for( int x = 0; x < ffsize; x++ )
	  res[x] = abs( res[x] );
  return res;
}
int bit( int w, int z )
{
	if ( w < 0 ) 
		w = (-w) * ( ffsize - 1 );
	return  (w  & (1<<z)) > 0 ;
}
void walsbithdeg( boole f, int z )
{
	int *w = getwalshabs( f );
	boole r = getboole( );
		for( int x = 0; x < ffsize; x++ )
			r[x] = bit( w[x], z );
		int d = degree( r );
		printf(" %d [%d]", d, z );
		//pwalsh(  r );
		free( r );
        free( w );
}

void walshvaldeg( boole f, int z )
{
	int *w = getwalshabs( f );
	boole r = getboole( );
		for( int x = 0; x < ffsize; x++ )
			r[x] = w[x] == z;
		int d = degree( r );
		printf(" d=%d [%d]", d, z );
		//pwalsh(  r );
		free( r );
        free( w );
}

void fullNL2( boole f , int goal)
{
	code   c = rmcode( 1 , 2, ffdimen  );
	boole  t = getboole( );
	int *  a = calloc( ffsize+1, sizeof( int ) );
	int wt ; 
	wt = weightBoole( f );
	a[ wt ]++;
	int  cpt=1, limite = 1 << c.nbl;
		for( int x = 0; x < ffsize; x++ )
			t[x] = f[x];
	while ( wt >= goal && cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= c.fct[i][x];
		
		wt = weightBoole( t );
		a[ wt ]++;
		cpt++;
	}

	if ( cpt == limite ) {
		printf("\nNL2 ( %d )  :", goal);
		for( int i = 0; i <=ffsize; i++ )
			if ( a[i] ) printf(" %d [ %d ]", a[ i ], i );
	}  ; // else printf("\ngoal : %d /%d\n", wt, goal );
	free( a );
	free( t );
	freecode( c );
}
int NQ( boole f  )
{
	code   c = rmcode( 2 , 2, ffdimen  );
	boole  t = getboole( );
	int *  a = calloc( ffsize+1, sizeof( int ) );
	int wt  = ( ffsize - linearity( f ) ) / 2;
	int res = wt;
	int  cpt=1, limite = 1 << c.nbl;
		for( int x = 0; x < ffsize; x++ )
			t[x] = f[x];
	while (  cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= c.fct[i][x];
		
		wt = weightBoole( t );
		if ( wt > res ) res = wt;
		cpt++;
	}

	free( a );
	free( t );
	freecode( c );
	return res;
}

void NL2( boole f , int goal )
{
	code   c = rmcode( 2, 2, ffdimen  );
	boole  t = getboolecpy( f );
	int *  a = calloc( ffsize+1, sizeof( int ) );
        int nlq =  NQ( f );
	int wt = ( ffsize - linearity( f ) ) / 2;
	a[ wt ]++;
	int  cpt=1, limite = 1 << c.nbl;
	while ( wt >= goal && cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= c.fct[i][x];
		
		wt = ( ffsize - linearity( t ) ) / 2;;
		if( wt == nlq ) a[ wt ]++;
		cpt++;
	}

	if ( cpt == limite ) {
		printf("NL2:");
		int sum=0;
		for( int i = 0; i <=ffsize; i++ ){
			if ( a[i] ) printf(" %d [ %d ]", a[ i ], i );
			sum+=a[i];
		}
		printf(" (%d)", sum);
	}
	free( a );
	free( t );
	freecode( c );
}
void fullNQ( boole f  )
{
	code   c = rmcode( 2, 2, ffdimen  );
	boole  t = getboolecpy( f );
	int *  a = calloc( ffsize+1, sizeof( int ) );
        int tfr[ffsize];
        for( int x = 0; x < ffsize; x++ )
		tfr[x] = 1 - 2*f[x];
	Fourier( tfr, ffsize );
	for( int x = 0; x < ffsize; x++ ){
		a[ ( ffsize-tfr[x]) / 2 ]++;
		a[ ( ffsize+tfr[x]) / 2 ]++;
	}
	int  cpt = 1,  limite = 1 << c.nbl;
	while ( cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= c.fct[i][x];
        	for( int x = 0; x < ffsize; x++ )
			tfr[x] = 1 - 2*t[x];
		Fourier( tfr, ffsize );
		for( int x = 0; x < ffsize; x++ ){
			a[ ( ffsize-tfr[x]) / 2 ]++;
			a[ ( ffsize+tfr[x]) / 2 ]++;
		}
		
		cpt++;
	}

		printf("W2:");
		int sum=0;
		for( int i = 0; i <=ffsize/2; i++ ){
			if ( a[i] ) printf(" %d [ %d ]", a[ i ], i );
			sum+=a[i];
		}
		printf(" (%d)", sum);
	free( a );
	free( t );
	freecode( c );
}
void partNQ( boole f  )
{
	code   c = rmcode( 2, 2, ffdimen  );
	boole  t = getboolecpy( f );
	int *  a = calloc( ffsize+1, sizeof( int ) );
	int  cpt = 1,  limite = 1 << c.nbl;
	a[ ( ffsize - linearity(f) ) / 2 ]++;
	while ( cpt < limite ) {
		int i = __builtin_ctz( cpt  );
		for( int x = 0; x < ffsize; x++ )
			t[x] ^= c.fct[i][x];
		a[ ( ffsize - linearity(t) ) / 2 ]++;
		cpt++;
	}

		printf("nhq:");
		int sum=0;
		for( int i = 0; i <=ffsize/2; i++ ){
			if ( a[i] ) printf(" %d [ %d ]", a[ i ], i );
			sum+=a[i];
		}
		printf(" (%d)", sum);
	free( a );
	free( t );
	freecode( c );
}
void pfboole(FILE * dst, char *format, boole f)
{
	int tempo;

    while (*format) {
	if (*format == '%') {
	    format++;
	    switch (*format) {
		    case '/' :
			    int z;
			    format++;
			    sscanf( format, "%d", &z);
			    while ( isdigit(*format) ) format++;
			    format--;
			    walshvaldeg( f, z );
		    break;
	    case 'N':
		printf("%d", numero );
		break;
	    case 'G' :
		panf( dst, f );
		paglGroup( dst, grp );
		fprintf( dst, "\nstabSize=%ld\n", grpsize );  
		break;
	    case 'x':
                int s, t;
		format++;
		if ( sscanf( format, ":%d:%d", &s, &t ) == 2 ) {
			boole tmp = getboolecpy( f );
			projboole( s, t, tmp ); 
			xprint( dst, tmp );
	
			free( tmp );
		} else xprint(dst, f);
		break;
	    case 't':
		format++;
		if ( sscanf( format, ":%d:%d", &s, &t ) == 2 ) {
			boole tmp = getboolecpy( f );
			projboole( s, t, tmp ); 
			pTT( dst, tmp );
			free( tmp );
		} else pTT(dst, f);
		break;
	    case 'd':
		fprintf(dst, "%d", degree(f));
		break;
	    case 'k':
		format++;
		fprintf(dst, "rank=%d", ranktfr( *format - '0'));
		break;
	    case 'a':
		if ( isdigit(format[1]) ){
			format++;
			int tmp = *format - '0';
			fprintf(dst, "%.4f", moment( tmp , tmp-1  ) );
		} else
			fprintf(dst, "%.4f", moment( 4, 3 ));
		break;
	    case 'A':
		fprintf(dst, "%ld", Moment( 4 ) );
		break;
	    case 'C':
		format++;
		correlation(f, *format - '0');
		break;
	    case 'V':
		format++;
		Vcor(f, *format - '0');
		break;
	    case 's':
		fprintf(dst, "size=%ld", grpsize);
		break;
	    case 'l':
		printf(" lin=%d (%d)", linear, (ffsize-linear)/2  );
		break;
	    case '?':
		format++;
		int cpt = 0;
		for (int i = 0; i < ffsize; i++)
		    if (cross[i] < 0)
			cpt++;
		printf(" neg=%d", cpt);
		break;
	    case 'E':
			 int * A= calloc( ffsize  , sizeof(int) );
			 for( int a = 0; a < ffsize; a++ )
				A[ a ] = ( ffsize -  abs( tfr[a] ) ) / 2;
			
		   	  distribution(" E=", A, ffsize );
                         free(A);
		break;
	    case 'w':
		switch ( format[1]  ) {
			case '+' :
				absdistrib( " walsh", tfr, ffsize);
				format++;
				break;
			case 'm' :
				format++;
				sscanf( format, "m%d", &tempo );
				distribmod( " walsh", tfr, ffsize, tempo);
				format++;
				while ( isdigit(*format) ) format++; 
				format--;
				break;
			default :
		   		distribution(" walsh", tfr, ffsize);
		};
		break;
	    case 'c':
		switch ( format[1]  ) {
			case '+' :
				absdistrib( " cross", &cross[1], ffsize - 1);
				format++;
				break;
			case 'm' :
				format++;
                                sscanf(format, "m%d", & tempo );
				distribmod( " cross", &cross[1], ffsize -1, tempo);
				format++;
                                while ( isdigit(*format) ) format++;
                                format--;
				break;
			default :
				distribution( " cross", &cross[1], ffsize - 1);
		};
		break;
	    case 'n':
		fprintf(dst, "\n" );
		break;
	    case 'v':
		if ( flagvalue ) fprintf(dst, "%d", value );
		else fprintf(dst, "none");
		break;
	    case 'z':
		printf(" nbnz=%d", nonzero);
		card[ nonzero ]++;
		break;
	    case 'D':
		derivative( f );
		break;
	    case 'Z' :
		printf("%d", xyzt( f  ) );
		break;
	    case 'S' :
		printf("%d", systeme(f)  );
		break;
	    case 'M':
		format++;
		int r =  *format - '0' ;
		format++;
		spectre( r );
		break;
	    case '2' :
		format++;
		int tmp;
		assert( 1 == sscanf( format, ":%d", &tmp ) ); 
		format++;
		while ( isdigit(*format) ) format++;
		format--;
		NL2( f , tmp );
		break;
	    case 'H' :
		partNQ( f );
		break;
	    case 'q' :
                int nb;
		int va = nlq( f, &nb , 0 );
		printf("nlq=%d lead=%d", va, nb   );
		break;
	    case 'Q' :
		fullNQ( f );
		break;
	    default:
		fprintf(dst, "?!");
		break;
	    }
	} else {
	    fprintf(dst, "%c", *format);
	}
            format++;
    }
}

void biftok( int t[], int* pos, char *s )
{
for (char *p = strtok(s,":"); p != NULL; p = strtok(NULL, ":")){
      t[ *pos ] = atoi( p );
      printf("%s\n", p );
      *pos = *pos + 1;
}
for( int i = 0; i < *pos; i++ )
	printf("value:%d\n", t[ i ] );

}
int main(int argc, char *argv[])
{
    FILE *src;
    boole f;
    int num = 0, count = 0;
    int opt;
    extern char *optarg;
    extern int optind, opterr, optopt;

    verbe = 1;
    int dim = 6;
    char *fn = NULL, *format = "%x%n%a%n";
    fprintf( stderr, "\n#command line : ");
    for (opt = 0; opt < argc; opt++)
	fprintf( stderr, " %s", argv[opt]);
    printf("\n");
    int optM = 0;
    while ((opt =
	    getopt(argc, argv,
		   "a:x:r:bt:d:i:m:f:hw:p:P:l:n:s:v:z:MS:2:3R:X:%:DZ:W:C:N:H:!T:")) !=
	   -1) {
	switch (opt) {
        case '!' :
		histo++;
        break;
	case 'a':
	    optalpha = 1;
	    if (1 == sscanf(optarg, "%f:%f", &alphamin, &alphamax))
		alphamax = alphamin;
	    break;
	case 'x':
	    xvalue[optx++] = atoi(optarg);
	    break;
	case 'r':
	    biftok( rvalue, &optr, optarg );
	    break;
	case 'X':
	    Xvalue[optX++] = atoi(optarg);
	    break;
	case 'R':
            int tmp = 1;
	        while ( tmp ) 
            	switch( *optarg) {
	    		case 'a'      : Rabs = 1; optarg++;
	    		break;
			case 's'      : Rstr = 1; optarg++;
			break;
			default       : tmp = 0;
            	}
	    char * strToken;
            strToken  = strtok ( optarg, "," );
            while ( strToken ) {
		 sscanf( strToken, "%d", &tmp );
		 if ( Rabs ) 
			 tmp = abs( tmp );
		 Rvalue[ optR++] = tmp;
		 printf("%d %d tmp=%d \n", Rabs, Rstr, tmp );
                 strToken = strtok ( NULL, "," );
             }
		break;
	case '2':
	    if ( *optarg == 'w' ) opt2w  = 1;
	    if ( *optarg == 'c' ) opt2c  = 1;
	    break;
	case '3':
	    triphase = 1;
	    break;
	case 'D':
	    optderive  = 1;
	    break;
	case 'b':
	    optbal = 1;
	    break;
	case 'M':
	    loadflag = 1;
	    break;
	case 'N':
	    optnum= atoi( optarg) ;
	    break;
	case 'P':
	    optl = atoi(optarg);
	    break;
	case 'm':
	    dim = atoi(optarg);
	    break;
	case 'n':
	    optnum = atoi(optarg);
	    break;
	case 'f':
	    fn = strdup(optarg);
	    break;
	case 'p':
	    format = strdup(optarg);
	    break;
	case 't':
	    optyp = atoi(optarg);
	    break;
	case 'T':
	    opterm= atoi(optarg);
	    break;
	case 'l':
	    oplin = atoi(optarg);
	    if (1 == sscanf(optarg, "%d:%d", &linmin, &linmax))
		linmax = linmin;
	    break;
	case 'S':
	    optsha = 1;
	    if (1 == sscanf(optarg, "%d:%d", &shamin, &shamax))
		shamax = shamin;
	    break;
	case 's':
	    optsize = atoi( optarg );
	    break;
	case 'W':
	    optW = 1;
	    if (2 == sscanf(optarg, "%d:%d:%d", & K[item].w, &K[item].min, &K[item].max))
		K[item].min = K[item].max;
	    item++;
	    break;
	case 'C':
	    optC = 1;
	    if (2 == sscanf(optarg, "%d:%d:%d", & C[citem].w, &C[citem].min, &C[citem].max))
		C[citem].min = C[citem].max;
	    citem++;
	    break;
	case 'd':
	    optdeg = 1;
	    if (1 == sscanf(optarg, "%d:%d", &degmin, &degmax))
		degmax = degmin;
	    break;
	case 'v':
	    optval = 1;
	    if (1 == sscanf(optarg, "%d:%d", &valmin, &valmax))
		valmax = valmin;
	    break;
	case 'w':
	    opwt = atoi(optarg);
	    break;
	case '%':
	    optmod = atoi(optarg);
	    break;
	case 'z':
	    optz = atoi(optarg);
	    break;
	case 'H':
	    optnlh = atoi(optarg);
	    break;
	    case 'h':
	    usage(argv[0]);
	    exit(0);
	    break;
	    case 'Z' :
		prime =  atoi( optarg );
		break;
	default:		/* '?' */
	    fprintf(stderr, "%s : check usage!\n", argv[0]);
	    exit(EXIT_FAILURE);
	}
    }
    if (!fn) {
	fn = malloc(64);
	sprintf(fn, "../boole/data/class-2-%d.txt", dim);
    }
    src = fopen(fn, "r");
    if (!src) {
	perror(fn);
	exit(1);
    }
    initboole(dim);
	initagldim( dim );

    if( histo) {
        FILE* histo=fopen( "tools.history", "a" );
    	for (opt = 0; opt < argc; opt++)
		if ( argv[opt][0] != '!' ) fprintf( histo, " %s", argv[opt]);
    	fprintf( histo, "\n");
        fclose(histo);
	}

    agsize = aglCardinality(ffdimen);
    fprintf( stderr,"\n#AG size = %ld\n", agsize);

    
    while ((f = myloadaglboolesize(src, &grp, &grpsize ))) {
	doit(f);
	if ( accept( f )) {
	    numero++;
	    if ( optnum == 0 || optnum == numero ) 
	    		pfboole(stdout, format, f);
	    for (int i = 0; i < ffsize; i++)
		valtfr[abs(tfr[i])] = 1;
	    for (int i = 0; i < ffsize; i++)
		valcross[abs(cross[i])] = 1;
	    count++;
	    if (fixsize)
		total += agsize / fixsize;
	}
        if ( grp )
		aglfreeGroup( grp );
	
	num++;
    }
    fclose(src);
    fprintf( stderr, "\n# %ld Boolean functions  in %d classes among %d\n", total,
	   count, num);

if ( verb <= 1 ) return 0;
    fprintf( stderr, "\n  cross:");
    for (int i = 0; i <= ffsize; i++)
	if (valcross[i])
	    fprintf(stderr, " %d", i);

    fprintf( stderr, "\nfourier:");
    for (int i = 0; i <= ffsize; i++)
	if (valtfr[i])
	    fprintf( stderr," %d", i);
    fprintf(stderr, "\n");
    fprintf(stderr, "\ncard:");
    for (int i = 0; i <= ffsize; i++)
	if (card[i] > 0  )
	    fprintf(stderr, " %d", i);
    fprintf(stderr, "\n");
    fprintf( stderr,"\n");
    fprintf( stderr,"\ncard:");
    for (int i = 0; i <= ffsize; i++)
	if (card[i] ==  0  )
	    fprintf( stderr," %d", i);
    fprintf( stderr,"\n");
    return 0;
}
