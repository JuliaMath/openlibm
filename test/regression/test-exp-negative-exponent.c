/*
 * Exercise negative reduced exponents in both scaling branches of exp/expf.
 * Also cover negative reduced exponents in expm1/expm1f.
 * Run with -fsanitize=undefined to detect left shifts of negative values.
 */
#include <openlibm_math.h>

#include "regress-util.h"

int
main(void)
{
	volatile double xd[] = {-1.0, -744.0};
	volatile float xf[] = {-1.0f, -103.0f};
	/* Round x87 results to the declared precision before comparison. */
	volatile double yd;
	volatile float yf;

	yd = exp(xd[0]);
	CHECK(yd > 0.367 && yd < 0.369);
	yf = expf(xf[0]);
	CHECK(yf > 0.367f && yf < 0.369f);
	yd = exp(xd[1]);
	CHECK(yd == 0x1p-1073);
	yf = expf(xf[1]);
	CHECK(yf == 0x1p-149f);
	yd = expm1(xd[0]);
	CHECK(yd > -0.633 && yd < -0.631);
	yf = expm1f(xf[0]);
	CHECK(yf > -0.633f && yf < -0.631f);
	return 0;
}
