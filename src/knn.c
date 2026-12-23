/* knn.f -- translated by f2c (version 20090411).
   You must link the resulting object file with libf2c:
	on Microsoft Windows system, link with libf2c.lib;
	on Linux or Unix systems, link with .../path/to/libf2c.a -lm
	or, if you install libf2c.a in a standard place, with -lf2c -lm
	-- in that order, at the end of the command line, as in
		cc *.o -lf2c -lm
	Source for libf2c is in /netlib/f2c/libf2c.zip, e.g.,

		http://www.netlib.org/f2c/libf2c.zip
*/

#include "f2c.h"
#include <R.h>   /* R_alloc */

/* Subroutine */ int knn2_(integer *ntr, integer *nte, integer *p, doublereal 
	*train, integer *class__, doublereal *test, integer *res, doublereal *
	d__)
{
    /* System generated locals */
    integer train_dim1, train_offset, test_dim1, test_offset, i__1, i__2, 
	    i__3;
    doublereal d__1;

    /* Local variables */
    static integer j, k;
    static real dm, dm2;
    static integer npat;
    static real dist;
    static integer index, index2;

    /* Parameter adjustments */
    --d__;
    --res;
    --class__;
    test_dim1 = *nte;
    test_offset = 1 + test_dim1;
    test -= test_offset;
    train_dim1 = *ntr;
    train_offset = 1 + train_dim1;
    train -= train_offset;

    /* Function Body */
    i__1 = *nte;
    for (npat = 1; npat <= i__1; ++npat) {
	dm = 1e35f;
	dm2 = dm;
	index = 0;
	index2 = 0;
	i__2 = *ntr;
	for (j = 1; j <= i__2; ++j) {
	    dist = 0.f;
	    i__3 = *p;
	    for (k = 1; k <= i__3; ++k) {
/* L10: */
/* Computing 2nd power */
		d__1 = test[npat + k * test_dim1] - train[j + k * train_dim1];
		dist += d__1 * d__1;
	    }
	    if (dist < dm) {
		dm2 = dm;
		index2 = index;
		dm = dist;
		index = j;
	    } else if (dist < dm2) {
		dm2 = dist;
		index2 = j;
	    }
/* L50: */
	}
	d__[npat] = dm;
	if (class__[index] == class__[index2]) {
	    res[npat] = class__[index];
	} else {
	    res[npat] = 0;
	}
/* L100: */
    }
    return 0;
} /* knn2_ */

/* Subroutine */ int knn_(integer *kn, integer *ntr, integer *nte, integer *p,
	 doublereal *train, integer *class__, doublereal *test, integer *res, 
	real *u, doublereal *d__)
{
    /* System generated locals */
    integer train_dim1, train_offset, test_dim1, test_offset, i__1, i__2, 
	    i__3, i__4;
    doublereal d__1;

    /* Local variables */
    static integer j, k, l, k1, mm, ntie, npat;
    static doublereal dist;
    /* These were fixed-size stack arrays -- pos[50], votes[51], nndist[100] --
       while k was validated only against the number of training rows and the
       class codes only by convention. k > 50 wrote past pos, giving wrong
       neighbours for k >= 101 and a crash from k = 128. Sized from the actual
       arguments instead. R_alloc memory is released when knn_ returns to R. */
    integer *pos, *votes, nclass;
    doublereal *nndist;

    /* Parameter adjustments */
    --u;
    --d__;
    --res;
    --class__;
    test_dim1 = *nte;
    test_offset = 1 + test_dim1;
    test -= test_offset;
    train_dim1 = *ntr;
    train_offset = 1 + train_dim1;
    train -= train_offset;

    /* Function Body */
    nclass = 0;
    for (j = 1; j <= *ntr; ++j) {
	if (class__[j] > nclass) {
	    nclass = class__[j];
	}
    }
    if (nclass < 1) {
	nclass = 1;
    }
    pos = (integer *) R_alloc((size_t) *kn, sizeof(integer));
    nndist = (doublereal *) R_alloc((size_t) *kn, sizeof(doublereal));
    votes = (integer *) R_alloc((size_t) (nclass + 1), sizeof(integer));

    i__1 = *nte;
    for (npat = 1; npat <= i__1; ++npat) {
	i__2 = *ntr;
	for (j = 1; j <= i__2; ++j) {
	    dist = 0.f;
	    i__3 = *p;
	    for (k = 1; k <= i__3; ++k) {
/* L10: */
/* Computing 2nd power */
		d__1 = test[npat + k * test_dim1] - train[j + k * train_dim1];
		dist += d__1 * d__1;
	    }
	    if (j <= *kn) {
		i__3 = j - 1;
		for (k = 1; k <= i__3; ++k) {
		    if (dist < nndist[k - 1]) {
			i__4 = k;
			for (k1 = j - 1; k1 >= i__4; --k1) {
			    nndist[k1] = nndist[k1 - 1];
/* L20: */
			    pos[k1] = pos[k1 - 1];
			}
			nndist[k - 1] = dist;
			pos[k - 1] = j;
			goto L50;
		    }
/* L30: */
		}
		nndist[j - 1] = dist;
		pos[j - 1] = j;
	    } else {
		if (dist >= nndist[*kn - 1]) {
		    goto L50;
		}
		i__3 = *kn;
		for (k = 1; k <= i__3; ++k) {
		    if (dist < nndist[k - 1]) {
			i__4 = k;
			for (k1 = *kn - 1; k1 >= i__4; --k1) {
			    nndist[k1] = nndist[k1 - 1];
/* L35: */
			    pos[k1] = pos[k1 - 1];
			}
			nndist[k - 1] = dist;
			pos[k - 1] = j;
			goto L50;
		    }
/* L40: */
		}
	    }
L50:
	    ;
	}
	for (j = 0; j <= nclass; ++j) {
/* L60: */
	    votes[j] = 0;
	}
	ntie = 1;
	i__2 = *kn;
	for (j = 1; j <= i__2; ++j) {
/* L70: */
	    ++votes[class__[pos[j - 1]]];
	}
	mm = votes[0];
	l = 0;
	for (j = 1; j <= nclass; ++j) {
	    if (votes[j] > mm) {
		ntie = 1;
		mm = votes[j];
		l = j;
	    } else if (votes[j] == mm) {
		++ntie;
		if (ntie * u[npat] < 1.f) {
		    mm = votes[j];
		    l = j;
		    u[npat] = ntie * u[npat];
		} else {
		    u[npat] = (ntie * u[npat] - 1) / (ntie - 1);
		}
	    }
/* L80: */
	}
	d__[npat] = nndist[*kn - 1];
/* L100: */
	res[npat] = l;
    }
    return 0;
} /* knn_ */
