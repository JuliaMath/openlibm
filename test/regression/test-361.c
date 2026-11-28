/*
 * Regression test for issue #361: nextafter/nexttoward must return signed
 * infinity at the finite endpoints in every rounding mode, while raising
 * overflow and inexact (C Annex F.10.8.3-4).
 */
#include <float.h>
#include <openlibm_fenv.h>
#include <openlibm_math.h>

#include "regress-util.h"

#define CHECK_ENDPOINT(type, expr) do { \
	type result; \
	int flags; \
	CHECK(feclearexcept(FE_ALL_EXCEPT) == 0); \
	result = (expr); \
	flags = fetestexcept(FE_ALL_EXCEPT); \
	CHECK(isinf(result)); \
	CHECK(!!signbit(result) == (sign < 0)); \
	CHECK((flags & (FE_OVERFLOW | FE_INEXACT)) == \
	    (FE_OVERFLOW | FE_INEXACT)); \
	CHECK(get_round() == modes[m]); \
} while (0)

/* The ARM openlibm fenv rounding functions are currently stubs.  Use the
 * VFP rounding field directly so this test still exercises all four modes. */
#if defined(__arm__) && defined(__ARM_FP) && (__ARM_FP & 0x0c)
static int
get_round(void)
{
	unsigned int fpscr;
	__asm__ volatile("vmrs %0, fpscr" : "=r" (fpscr));
	return (fpscr >> 22) & 3;
}

static int
set_round(int mode)
{
	unsigned int fpscr;
	__asm__ volatile("vmrs %0, fpscr" : "=r" (fpscr));
	fpscr = (fpscr & ~(3u << 22)) | ((unsigned int)mode << 22);
	__asm__ volatile("vmsr fpscr, %0" : : "r" (fpscr) : "memory");
	return 0;
}
#define TEST_NEAREST 0
#define TEST_UPWARD 1
#define TEST_DOWNWARD 2
#define TEST_TOWARDZERO 3
#else
#define get_round fegetround
#define set_round fesetround
#define TEST_NEAREST FE_TONEAREST
#define TEST_UPWARD FE_UPWARD
#define TEST_DOWNWARD FE_DOWNWARD
#define TEST_TOWARDZERO FE_TOWARDZERO
#endif

int
main(void)
{
	const int modes[] = {
		TEST_NEAREST, TEST_UPWARD, TEST_DOWNWARD, TEST_TOWARDZERO
	};
	int saved_round = get_round();
	unsigned int m;
	int sign;

	for (m = 0; m < sizeof(modes) / sizeof(modes[0]); m++) {
		CHECK(set_round(modes[m]) == 0);
		for (sign = -1; sign <= 1; sign += 2) {
			CHECK_ENDPOINT(double, nextafter(sign * DBL_MAX,
			    sign * INFINITY));
			CHECK_ENDPOINT(float, nextafterf(sign * FLT_MAX,
			    sign * INFINITY));
#ifdef OLM_LONG_DOUBLE
/* Only these long double layouts are supported by the routines below. */
#if LDBL_MANT_DIG == 53 || LDBL_MANT_DIG == 64 || defined(__aarch64__)
			CHECK_ENDPOINT(float, nexttowardf(sign * FLT_MAX,
			    sign * (long double)INFINITY));
			CHECK_ENDPOINT(long double, nextafterl(sign * LDBL_MAX,
			    sign * (long double)INFINITY));
			CHECK_ENDPOINT(double, nexttoward(sign * DBL_MAX,
			    sign * (long double)INFINITY));
			CHECK_ENDPOINT(long double, nexttowardl(sign * LDBL_MAX,
			    sign * (long double)INFINITY));
#endif
#endif
		}
	}
	CHECK(set_round(saved_round) == 0);
	return 0;
}
