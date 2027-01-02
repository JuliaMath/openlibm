/*
 * Regression test for issue #370: powl(-0x8p-16448,-1) yields +Inf instead
 * of -Inf.
 * https://github.com/JuliaMath/openlibm/issues/370
 *
 * When the result of powl() in ld80/e_powl.c overflowed or underflowed, the
 * sign was lost: an odd integer power of a negative number must be -Inf or
 * -0.  This affected both powl() itself and powil(), which is used if x and
 * y are integers.
 */
#include <float.h>
#include <math.h>

#include "regress-util.h"

#if LDBL_MANT_DIG != 64

int
main(void)
{
	return REGRESS_SKIP;	/* not the 80-bit long double powl */
}

#else

static long double
call_powl(volatile long double x, volatile long double y)
{
	return powl(x, y);
}

/*
 * Compare with INFINITY instead of using isinf(): on MinGW, isinf() may call
 * __fpclassifyl(), which is then the one of openlibm, but the constants in
 * <math.h> have other values.
 */
#define IS_ZERO(z, neg)	((z) == 0.0L && !signbit(z) == !(neg))

int
main(void)
{
	/* The case from the issue. */
	CHECK(call_powl(-0x8p-16448L, -1.0L) == -INFINITY);
	CHECK(call_powl(-0x8p-16448L, -2.0L) == INFINITY);
	CHECK(call_powl(0x8p-16448L, -1.0L) == INFINITY);

	/* x is not an integer. */
	CHECK(call_powl(-1.5L, 99999.0L) == -INFINITY);
	CHECK(call_powl(-1.5L, 100000.0L) == INFINITY);
	CHECK(IS_ZERO(call_powl(-1.5L, -99999.0L), 1));
	CHECK(IS_ZERO(call_powl(-1.5L, -100000.0L), 0));

	/* |y * log2(x)| is so large that powl() returns early. */
	CHECK(call_powl(-1.5L, 0x1p60L + 1.0L) == -INFINITY);
	CHECK(call_powl(-1.5L, 0x1p60L) == INFINITY);
	CHECK(IS_ZERO(call_powl(-1.5L, -0x1p60L - 1.0L), 1));
	CHECK(IS_ZERO(call_powl(-1.5L, -0x1p60L), 0));

	/* x and y are integers and |y| < 32768: powil(). */
	CHECK(call_powl(-10.0L, 9999.0L) == -INFINITY);
	CHECK(call_powl(-10.0L, 10000.0L) == INFINITY);
	CHECK(IS_ZERO(call_powl(-10.0L, -9999.0L), 1));
	CHECK(IS_ZERO(call_powl(-10.0L, -10000.0L), 0));

	/* Finite results. */
	CHECK(call_powl(-1.5L, 3.0L) == -3.375L);
	CHECK(call_powl(-1.5L, 2.0L) == 2.25L);
	CHECK(call_powl(-10.0L, 3.0L) == -1000.0L);
	CHECK(call_powl(-10.0L, 2.0L) == 100.0L);
	return 0;
}

#endif
