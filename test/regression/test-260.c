/*
 * Regression test for cbrt, replaced by the correctly rounded function of
 * CORE-MATH (https://github.com/JuliaMath/openlibm/issues/260).
 *
 * The function before rounded a first estimate to 23 bits and made one step
 * of Newton from it.  Where the estimate jumps, two neighbouring arguments
 * were rounded from different sides, and the smaller one got the larger
 * root: cbrt(1.3596751136194267) > cbrt(nextafter(1.3596751136194267, 2)).
 * Which pairs are wrong depends on the build: a compiler that fuses the
 * multiplications and additions of that step gets other roots.
 * A correctly rounded function keeps the order of its arguments.
 */
#include <float.h>
#include <math.h>

#include "regress-util.h"

/*
 * A sample of the 2224 pairs of neighbours found in [1, 8) whose roots stood
 * in the wrong order without fused operations, each given by its smaller
 * number.  With them (clang on AArch64) 12 of these pairs were wrong.
 */
static const double below[] = {
	0x1.152789a3b19d3p+0, 0x1.5c13ab122e36bp+0, 0x1.6d69b8882cc13p+0,
	0x1.7979aaa86f693p+0, 0x1.884d54d8fbeb8p+0, 0x1.92c916c4bfeep+0,
	0x1.99589dbce8231p+0, 0x1.9e246be19b23ap+0, 0x1.a4931e5e72ba5p+0,
	0x1.acb91b4e6dfe5p+0, 0x1.b488285019f67p+0, 0x1.ba07bffb5798ap+0,
	0x1.c12bb40146e87p+0, 0x1.c587d1ecbe546p+0, 0x1.cab5275ee19d6p+0,
	0x1.cfa4db092f159p+0, 0x1.d522133aea951p+0, 0x1.d993d015c32f8p+0,
	0x1.ddbed2d45bbap+0, 0x1.e253bad9cb7fep+0, 0x1.e662d4ded66c2p+0,
	0x1.eae734988a7e1p+0, 0x1.eed668d5828cdp+0, 0x1.f3e9788eb6951p+0,
	0x1.f7ba4f728b239p+0, 0x1.fb2baa44774c4p+0, 0x1.fe350dcab4f01p+0,
	0x1.c52590271df27p+1, 0x1.eac8f651165ccp+1, 0x1.ec3a0c42bad85p+1,
	0x1.f2c64348c4916p+1,
};

int
main(void)
{
	unsigned int i;
	int e;

	for (i = 0; i < sizeof(below) / sizeof(below[0]); i++) {
		/* The same holds in every binade three apart and for -x. */
		for (e = -999; e <= 999; e += 333) {
			volatile double x = ldexp(below[i], e);
			volatile double y = nextafter(x, ldexp(16.0, e));

			CHECK(cbrt(x) <= cbrt(y));
			CHECK(cbrt(-y) <= cbrt(-x));
		}
	}

	/* The values that are not rounded. */
	{
		volatile double zero = 0.0, inf = INFINITY, nan_value = NAN;

		CHECK(cbrt(zero) == 0.0 && !signbit(cbrt(zero)));
		CHECK(cbrt(-zero) == 0.0 && signbit(cbrt(-zero)));
		CHECK(cbrt(inf) == inf && cbrt(-inf) == -inf);
		CHECK(isnan(cbrt(nan_value)));
	}

	/* Exact cubes, down to the smallest subnormal numbers. */
	for (e = -358; e <= 339; e++) {
		volatile double x = ldexp(27.0, 3 * e);

		CHECK(cbrt(x) == ldexp(3.0, e));
		CHECK(cbrt(-x) == -ldexp(3.0, e));
	}

	return 0;
}
