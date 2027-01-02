/*
 * Regression test for issue #371: large error for pow(x,y) when x is near 1.
 * https://github.com/JuliaMath/openlibm/issues/371
 *
 * For |y| > 2**31, pow() computes log2(x) from t = x-1 and needs ivln2_h*t
 * to be exact.  t can have 32 significant bits, but ivln2_h had 24 instead
 * of 21, so the product was rounded and the error multiplied by y.  The
 * result was off by up to about 700 ulp for |y| < 2**33.
 */
#include <math.h>
#include <stddef.h>

#include "regress-util.h"

/* Correctly rounded results, computed with 120 decimal digits. */
static const struct {
	double x, y, expect;
} cases[] = {
	{ 0x1.000002c5c8673p+0, 0x1.fffffd7ee60e9p+31, 0x1.ffffffff3b3d9p+1023 },
	{ 0x1.fffffd32127adp-1, 0x1.e965297b87e14p+32, 0x1.f816f9247f08ap-991 },
	{ 0x1.fffffa5a1c07ep-1, -0x1.f04b421234749p+31, 0x1.fe3f0a853729cp+1010 },
};

int
main(void)
{
	size_t i;

	for (i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
		volatile double x = cases[i].x, y = cases[i].y;
		volatile double z = pow(x, y);

		/* Allow 2 ulp (the expected values are just below a power of 2). */
		CHECK(fabs(z - cases[i].expect) <= cases[i].expect * 0x1p-52);
	}
	return 0;
}
