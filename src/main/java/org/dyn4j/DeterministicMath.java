/*
 * Pure-Java port of FDLIBM 5.3 transcendental functions used by dyn4j
 * (sin, cos, atan2, acos, cbrt, log, pow) for cross-runtime bit-determinism
 * across JVM and TeaVM (JS/WASM).
 *
 * Original FDLIBM notice:
 * ====================================================
 * Copyright (C) 1993-2004 by Sun Microsystems, Inc. All rights reserved.
 *
 * Developed at SunSoft, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this
 * software is freely granted, provided that this notice
 * is preserved.
 * ====================================================
 */
package org.dyn4j;

/**
 * Pure-Java IEEE 754 FDLIBM 5.3 implementation of the transcendental math
 * functions used by dyn4j ({@link #sin}, {@link #cos}, {@link #atan2},
 * {@link #acos}, {@link #cbrt}, {@link #log}, {@link #pow}).
 * <p>
 * Unlike {@link Math} (which may use platform-specific intrinsics) and
 * {@link StrictMath} under TeaVM (which delegates to host JavaScript
 * {@code Math.*}), every method here executes exclusively in pure IEEE 754
 * {@code double} arithmetic and integer bit operations, producing bit-identical
 * results across JVMs, CPUs, OSes, and TeaVM JS/WASM targets.
 */
public final class DeterministicMath {

	private DeterministicMath() {}

	// -------------------------------------------------------------------------
	// IEEE 754 double word helpers
	// -------------------------------------------------------------------------

	private static int hi(double x) {
		return (int) (Double.doubleToRawLongBits(x) >>> 32);
	}

	private static int lo(double x) {
		return (int) Double.doubleToRawLongBits(x);
	}

	private static double fromWords(int hi, int lo) {
		return Double.longBitsToDouble((((long) hi) << 32) | (lo & 0xffffffffL));
	}

	private static double withHi(double x, int hi) {
		return fromWords(hi, lo(x));
	}

	private static double withLo(double x, int lo) {
		return fromWords(hi(x), lo);
	}

	private static double copysign(double mag, double sgn) {
		long m = Double.doubleToRawLongBits(mag) & 0x7fffffffffffffffL;
		long s = Double.doubleToRawLongBits(sgn) & 0x8000000000000000L;
		return Double.longBitsToDouble(m | s);
	}

	private static double scalbn(double x, int n) {
		final double two54 = 1.80143985094819840000e+16;  // 0x43500000, 0x00000000
		final double twom54 = 5.55111512312578270212e-17; // 0x3C900000, 0x00000000
		final double huge = 1.0e+300;
		final double tiny = 1.0e-300;

		int hx = hi(x);
		int lx = lo(x);
		int k = (hx & 0x7ff00000) >>> 20;
		if (k == 0) {
			if ((lx | (hx & 0x7fffffff)) == 0) return x;
			x *= two54;
			hx = hi(x);
			k = ((hx & 0x7ff00000) >>> 20) - 54;
			if (n < -50000) return tiny * x;
		}
		if (k == 0x7ff) return x + x;
		k = k + n;
		if (k > 0x7fe) return huge * copysign(huge, x);
		if (k > 0) {
			return withHi(x, (hx & 0x800fffff) | (k << 20));
		}
		if (k <= -54) {
			if (n > 50000) return huge * copysign(huge, x);
			return tiny * copysign(tiny, x);
		}
		k += 54;
		x = withHi(x, (hx & 0x800fffff) | (k << 20));
		return x * twom54;
	}

	private static double floor(double x) {
		return StrictMath.floor(x);
	}

	private static double abs(double x) {
		return Double.longBitsToDouble(Double.doubleToRawLongBits(x) & 0x7fffffffffffffffL);
	}

	private static double sqrt(double x) {
		return StrictMath.sqrt(x);
	}

	// -------------------------------------------------------------------------
	// cbrt (FDLIBM s_cbrt.c)
	// -------------------------------------------------------------------------

	private static final int CBRT_B1 = 715094163;  // B1 = (682-0.03306235651)*2**20
	private static final int CBRT_B2 = 696219795;  // B2 = (664-0.03306235651)*2**20
	private static final double CBRT_C =  5.42857142857142815906e-01; // 19/35
	private static final double CBRT_D = -7.05306122448979611050e-01; // -864/1225
	private static final double CBRT_E =  1.41428571428571436819e+00; // 99/70
	private static final double CBRT_F =  1.60714285714285720630e+00; // 45/28
	private static final double CBRT_G =  3.57142857142857150787e-01; // 5/14

	public static double cbrt(double x) {
		int hx = hi(x);
		int sign = hx & 0x80000000;
		hx ^= sign;
		if (hx >= 0x7ff00000) return x + x; // cbrt(NaN, INF) is itself
		if ((hx | lo(x)) == 0) return x;    // cbrt(0) is itself

		double xAbs = withHi(x, hx); // |x|
		double t;
		if (hx < 0x00100000) { // subnormal
			t = fromWords(0x43500000, 0); // 2^54
			t *= xAbs;
			t = fromWords((hi(t) / 3) + CBRT_B2, 0);
		} else {
			t = fromWords((hx / 3) + CBRT_B1, 0);
		}

		// new cbrt to 23 bits
		double r = t * t / xAbs;
		double s = CBRT_C + r * t;
		t *= CBRT_G + CBRT_F / (s + CBRT_E + CBRT_D / s);

		// chopped to 20 bits and make it larger than cbrt(x)
		t = fromWords(hi(t) + 0x00000001, 0);

		// one step newton iteration to 53 bits with error less than 0.667 ulps
		s = t * t;
		r = xAbs / s;
		double w = t + t;
		r = (r - t) / (w + r);
		t = t + t * r;

		// restore the sign bit
		return withHi(t, hi(t) | sign);
	}

	// -------------------------------------------------------------------------
	// log (FDLIBM e_log.c)
	// -------------------------------------------------------------------------

	private static final double LN2_HI = 6.93147180369123816490e-01; // 0x3fe62e42, 0xfee00000
	private static final double LN2_LO = 1.90821492927058770002e-10; // 0x3dea39ef, 0x35793c76
	private static final double TWO54  = 1.80143985094819840000e+16; // 0x43500000, 0x00000000
	private static final double LG1    = 6.666666666666735130e-01;
	private static final double LG2    = 3.999999999940941908e-01;
	private static final double LG3    = 2.857142874366239149e-01;
	private static final double LG4    = 2.222219843214978396e-01;
	private static final double LG5    = 1.818357216161805012e-01;
	private static final double LG6    = 1.531383769920937332e-01;
	private static final double LG7    = 1.479819860511658591e-01;

	public static double log(double x) {
		int hx = hi(x);
		int lx = lo(x);

		int k = 0;
		if (hx < 0x00100000) { // x < 2^-1022
			if (((hx & 0x7fffffff) | lx) == 0) {
				return -TWO54 / 0.0; // log(+-0) = -inf
			}
			if (hx < 0) {
				return (x - x) / 0.0; // log(-#) = NaN
			}
			k -= 54;
			x *= TWO54; // subnormal number, scale up x
			hx = hi(x);
		}
		if (hx >= 0x7ff00000) return x + x;
		k += (hx >> 20) - 1023;
		hx &= 0x000fffff;
		int i = (hx + 0x95f64) & 0x100000;
		x = withHi(x, hx | (i ^ 0x3ff00000)); // normalize x or x/2
		k += (i >> 20);
		double f = x - 1.0;
		if ((0x000fffff & (2 + hx)) < 3) { // |f| < 2^-20
			if (f == 0.0) {
				if (k == 0) return 0.0;
				double dk = (double) k;
				return dk * LN2_HI + dk * LN2_LO;
			}
			double R = f * f * (0.5 - 0.33333333333333333 * f);
			if (k == 0) return f - R;
			double dk = (double) k;
			return dk * LN2_HI - ((R - dk * LN2_LO) - f);
		}
		double s = f / (2.0 + f);
		double dk = (double) k;
		double z = s * s;
		i = hx - 0x6147a;
		double w = z * z;
		int j = 0x6b851 - hx;
		double t1 = w * (LG2 + w * (LG4 + w * LG6));
		double t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
		i |= j;
		double R = t2 + t1;
		if (i > 0) {
			double hfsq = 0.5 * f * f;
			if (k == 0) return f - (hfsq - s * (hfsq + R));
			return dk * LN2_HI - ((hfsq - (s * (hfsq + R) + dk * LN2_LO)) - f);
		} else {
			if (k == 0) return f - s * (f - R);
			return dk * LN2_HI - ((s * (f - R) - dk * LN2_LO) - f);
		}
	}

	// -------------------------------------------------------------------------
	// atan & atan2 (FDLIBM s_atan.c & e_atan2.c)
	// -------------------------------------------------------------------------

	private static final double[] ATAN_HI = {
		4.63647609000806093515e-01, // atan(0.5) hi
		7.85398163397448278999e-01, // atan(1.0) hi
		9.82793723247329054082e-01, // atan(1.5) hi
		1.57079632679489655800e+00, // atan(inf) hi
	};

	private static final double[] ATAN_LO = {
		2.26987774529616870924e-17, // atan(0.5) lo
		3.06161699786838301793e-17, // atan(1.0) lo
		1.39033110312309984516e-17, // atan(1.5) lo
		6.12323399573676603587e-17, // atan(inf) lo
	};

	private static final double[] AT = {
		 3.33333333333329318027e-01,
		-1.99999999998764832476e-01,
		 1.42857142725034663711e-01,
		-1.11111104054623557880e-01,
		 9.09088713343650656196e-02,
		-7.69187620504482999495e-02,
		 6.66107313738753120669e-02,
		-5.83357013379057348645e-02,
		 4.97687799461593236017e-02,
		-3.65315727442169155270e-02,
		 1.62858201153657823623e-02,
	};

	private static double atan(double x) {
		int hx = hi(x);
		int ix = hx & 0x7fffffff;
		if (ix >= 0x44100000) { // if |x| >= 2^66
			if (ix > 0x7ff00000 || (ix == 0x7ff00000 && lo(x) != 0)) {
				return x + x; // NaN
			}
			if (hx > 0) return ATAN_HI[3] + ATAN_LO[3];
			return -ATAN_HI[3] - ATAN_LO[3];
		}
		int id;
		if (ix < 0x3fdc0000) { // |x| < 0.4375
			if (ix < 0x3e200000) { // |x| < 2^-29
				if (1.0e300 + x > 1.0) return x;
			}
			id = -1;
		} else {
			x = abs(x);
			if (ix < 0x3ff30000) { // |x| < 1.1875
				if (ix < 0x3fe60000) { // 7/16 <= |x| < 11/16
					id = 0;
					x = (2.0 * x - 1.0) / (2.0 + x);
				} else { // 11/16 <= |x| < 19/16
					id = 1;
					x = (x - 1.0) / (x + 1.0);
				}
			} else {
				if (ix < 0x40038000) { // |x| < 2.4375
					id = 2;
					x = (x - 1.5) / (1.0 + 1.5 * x);
				} else { // 2.4375 <= |x| < 2^66
					id = 3;
					x = -1.0 / x;
				}
			}
		}
		double z = x * x;
		double w = z * z;
		double s1 = z * (AT[0] + w * (AT[2] + w * (AT[4] + w * (AT[6] + w * (AT[8] + w * AT[10])))));
		double s2 = w * (AT[1] + w * (AT[3] + w * (AT[5] + w * (AT[7] + w * AT[9]))));
		if (id < 0) return x - x * (s1 + s2);
		z = ATAN_HI[id] - ((x * (s1 + s2) - ATAN_LO[id]) - x);
		return (hx < 0) ? -z : z;
	}

	private static final double PI_O_4 = 7.8539816339744827900E-01;
	private static final double PI_O_2 = 1.5707963267948965580E+00;
	private static final double PI     = 3.1415926535897931160E+00;
	private static final double PI_LO  = 1.2246467991473531772E-16;
	private static final double TINY   = 1.0e-300;

	public static double atan2(double y, double x) {
		int hx = hi(x);
		int ix = hx & 0x7fffffff;
		int lx = lo(x);
		int hy = hi(y);
		int iy = hy & 0x7fffffff;
		int ly = lo(y);

		if (((ix | ((lx | -lx) >>> 31)) > 0x7ff00000) ||
		    ((iy | ((ly | -ly) >>> 31)) > 0x7ff00000)) {
			return x + y; // x or y is NaN
		}
		if (((hx - 0x3ff00000) | lx) == 0) return atan(y); // x = 1.0
		int m = ((hy >> 31) & 1) | ((hx >> 30) & 2); // 2*sign(x)+sign(y)

		// when y = 0
		if ((iy | ly) == 0) {
			switch (m) {
				case 0:
				case 1: return y;             // atan(+-0,+anything)=+-0
				case 2: return PI + TINY;     // atan(+0,-anything) = pi
				case 3: return -PI - TINY;    // atan(-0,-anything) =-pi
			}
		}
		// when x = 0
		if ((ix | lx) == 0) return (hy < 0) ? -PI_O_2 - TINY : PI_O_2 + TINY;

		// when x is INF
		if (ix == 0x7ff00000) {
			if (iy == 0x7ff00000) {
				switch (m) {
					case 0: return  PI_O_4 + TINY;       // atan(+INF,+INF)
					case 1: return -PI_O_4 - TINY;       // atan(-INF,+INF)
					case 2: return  3.0 * PI_O_4 + TINY; // atan(+INF,-INF)
					case 3: return -3.0 * PI_O_4 - TINY; // atan(-INF,-INF)
				}
			} else {
				switch (m) {
					case 0: return  0.0;        // atan(+...,+INF)
					case 1: return -0.0;        // atan(-...,+INF)
					case 2: return  PI + TINY;  // atan(+...,-INF)
					case 3: return -PI - TINY;  // atan(-...,-INF)
				}
			}
		}
		// when y is INF
		if (iy == 0x7ff00000) return (hy < 0) ? -PI_O_2 - TINY : PI_O_2 + TINY;

		// compute y/x
		int k = (iy - ix) >> 20;
		double z;
		if (k > 60) {
			z = PI_O_2 + 0.5 * PI_LO; // |y/x| > 2**60
		} else if (hx < 0 && k < -60) {
			z = 0.0; // |y|/x < -2**60
		} else {
			z = atan(abs(y / x));
		}
		switch (m) {
			case 0: return  z;                       // atan(+,+)
			case 1: return withHi(z, hi(z) ^ 0x80000000); // atan(-,+)
			case 2: return  PI - (z - PI_LO);        // atan(+,-)
			default: return (z - PI_LO) - PI;        // atan(-,-)
		}
	}

	// -------------------------------------------------------------------------
	// acos (FDLIBM e_acos.c)
	// -------------------------------------------------------------------------

	private static final double PIO2_HI = 1.57079632679489655800e+00; // 0x3FF921FB, 0x54442D18
	private static final double PIO2_LO = 6.12323399573676603587e-17; // 0x3C91A626, 0x33145C07
	private static final double PS0     =  1.66666666666666657415e-01;
	private static final double PS1     = -3.25565818622400915405e-01;
	private static final double PS2     =  2.01212532134862925881e-01;
	private static final double PS3     = -4.00555345006794114027e-02;
	private static final double PS4     =  7.91534994289814532176e-04;
	private static final double PS5     =  3.47933107596021167570e-05;
	private static final double QS1     = -2.40339491173441421878e+00;
	private static final double QS2     =  2.02094576023350569471e+00;
	private static final double QS3     = -6.88283971605453293030e-01;
	private static final double QS4     =  7.70381505559019352791e-02;

	public static double acos(double x) {
		int hx = hi(x);
		int ix = hx & 0x7fffffff;
		if (ix >= 0x3ff00000) { // |x| >= 1
			if (((ix - 0x3ff00000) | lo(x)) == 0) { // |x| == 1
				if (hx > 0) return 0.0;
				return PI + 2.0 * PIO2_LO;
			}
			return (x - x) / (x - x); // acos(|x|>1) is NaN
		}
		if (ix < 0x3fe00000) { // |x| < 0.5
			if (ix <= 0x3c600000) return PIO2_HI + PIO2_LO; // |x| < 2^-57
			double z = x * x;
			double p = z * (PS0 + z * (PS1 + z * (PS2 + z * (PS3 + z * (PS4 + z * PS5)))));
			double q = 1.0 + z * (QS1 + z * (QS2 + z * (QS3 + z * QS4)));
			double r = p / q;
			return PIO2_HI - (x - (PIO2_LO - x * r));
		} else if (hx < 0) { // x < -0.5
			double z = (1.0 + x) * 0.5;
			double p = z * (PS0 + z * (PS1 + z * (PS2 + z * (PS3 + z * (PS4 + z * PS5)))));
			double q = 1.0 + z * (QS1 + z * (QS2 + z * (QS3 + z * QS4)));
			double s = sqrt(z);
			double w = p / q * s - PIO2_LO;
			return PI - 2.0 * (s + w);
		} else { // x > 0.5
			double z = (1.0 - x) * 0.5;
			double s = sqrt(z);
			double df = withLo(s, 0);
			double c = (z - df * df) / (s + df);
			double p = z * (PS0 + z * (PS1 + z * (PS2 + z * (PS3 + z * (PS4 + z * PS5)))));
			double q = 1.0 + z * (QS1 + z * (QS2 + z * (QS3 + z * QS4)));
			double w = p / q * s + c;
			return 2.0 * (df + w);
		}
	}

	// -------------------------------------------------------------------------
	// pow (FDLIBM e_pow.c)
	// -------------------------------------------------------------------------

	private static final double[] POW_BP   = { 1.0, 1.5 };
	private static final double[] POW_DP_H = { 0.0, 5.84962487220764160156e-01 };
	private static final double[] POW_DP_L = { 0.0, 1.35003920212974897128e-08 };
	private static final double POW_L1     = 5.99999999999994648725e-01;
	private static final double POW_L2     = 4.28571428578550184252e-01;
	private static final double POW_L3     = 3.33333329818377432918e-01;
	private static final double POW_L4     = 2.72728123808534006489e-01;
	private static final double POW_L5     = 2.30660745775601754229e-01;
	private static final double POW_L6     = 2.06975017800338417784e-01;
	private static final double POW_P1     =  1.66666666666666019037e-01;
	private static final double POW_P2     = -2.77777777770155933842e-03;
	private static final double POW_P3     =  6.61375632143793436117e-05;
	private static final double POW_P4     = -1.65339022054652515390e-06;
	private static final double POW_P5     =  4.13813679705723846039e-08;
	private static final double POW_LG2    = 6.93147180559945286227e-01;
	private static final double POW_LG2_H  = 6.93147182464599609375e-01;
	private static final double POW_LG2_L  = -1.90465429995776804525e-09;
	private static final double POW_OVT    = 8.0085662595372944372e-0017;
	private static final double POW_CP     = 9.61796693925975554329e-01;
	private static final double POW_CP_H   = 9.61796700954437255859e-01;
	private static final double POW_CP_L   = -7.02846165095275826516e-09;
	private static final double POW_IVLN2   = 1.44269504088896338700e+00;
	private static final double POW_IVLN2_H = 1.44269502162933349609e+00;
	private static final double POW_IVLN2_L = 1.92596299112661746887e-08;

	public static double pow(double x, double y) {
		int hx = hi(x);
		int lx = lo(x);
		int hy = hi(y);
		int ly = lo(y);
		int ix = hx & 0x7fffffff;
		int iy = hy & 0x7fffffff;

		// y == zero: x**0 = 1
		if ((iy | ly) == 0) return 1.0;

		// +-NaN return x+y
		if (ix > 0x7ff00000 || ((ix == 0x7ff00000) && (lx != 0)) ||
		    iy > 0x7ff00000 || ((iy == 0x7ff00000) && (ly != 0))) {
			return x + y;
		}

		// determine if y is an odd int when x < 0
		// yisint = 0 ... y is not an integer
		// yisint = 1 ... y is an odd int
		// yisint = 2 ... y is an even int
		int yisint = 0;
		if (hx < 0) {
			if (iy >= 0x43400000) {
				yisint = 2; // even integer y
			} else if (iy >= 0x3ff00000) {
				int k = (iy >> 20) - 0x3ff; // exponent
				if (k > 20) {
					int j = ly >>> (52 - k);
					if ((j << (52 - k)) == ly) yisint = 2 - (j & 1);
				} else if (ly == 0) {
					int j = iy >>> (20 - k);
					if ((j << (20 - k)) == iy) yisint = 2 - (j & 1);
				}
			}
		}

		// special value of y
		if (ly == 0) {
			if (iy == 0x7ff00000) { // y is +-inf
				if (((ix - 0x3ff00000) | lx) == 0) {
					return y - y; // inf**+-1 is NaN
				} else if (ix >= 0x3ff00000) { // (|x|>1)**+-inf = inf,0
					return (hy >= 0) ? y : 0.0;
				} else { // (|x|<1)**-,+inf = inf,0
					return (hy < 0) ? -y : 0.0;
				}
			}
			if (iy == 0x3ff00000) { // y is +-1
				if (hy < 0) return 1.0 / x;
				return x;
			}
			if (hy == 0x40000000) return x * x; // y is 2
			if (hy == 0x3fe00000) { // y is 0.5
				if (hx >= 0) return sqrt(x);
			}
		}

		double ax = abs(x);
		// special value of x
		if (lx == 0) {
			if (ix == 0x7ff00000 || ix == 0 || ix == 0x3ff00000) {
				double z = ax;
				if (hy < 0) z = 1.0 / z; // z = (1/|x|)
				if (hx < 0) {
					if (((ix - 0x3ff00000) | yisint) == 0) {
						z = (z - z) / (z - z); // (-1)**non-int is NaN
					} else if (yisint == 1) {
						z = -z; // (x<0)**odd = -(|x|**odd)
					}
				}
				return z;
			}
		}

		int n = (hx >> 31) + 1;
		// (x<0)**(non-int) is NaN
		if ((n | yisint) == 0) return (x - x) / (x - x);

		double s = 1.0; // s (sign of result -ve**odd) = -1 else = 1
		if ((n | (yisint - 1)) == 0) s = -1.0; // (-ve)**(odd int)

		// |y| is huge
		if (iy > 0x41e00000) { // if |y| > 2**31
			if (iy > 0x43f00000) { // if |y| > 2**64, must o/uflow
				if (ix <= 0x3fefffff) return (hy < 0) ? 1.0e300 * 1.0e300 : 1.0e-300 * 1.0e-300;
				if (ix >= 0x3ff00000) return (hy > 0) ? 1.0e300 * 1.0e300 : 1.0e-300 * 1.0e-300;
			}
			// over/underflow if x is not close to one
			if (ix < 0x3fefffff) return (hy < 0) ? s * 1.0e300 * 1.0e300 : s * 1.0e-300 * 1.0e-300;
			if (ix > 0x3ff00000) return (hy > 0) ? s * 1.0e300 * 1.0e300 : s * 1.0e-300 * 1.0e-300;
			// now |1-x| is tiny <= 2**-20
			double t = x - 1.0;
			double w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25));
			double u = POW_IVLN2_H * t;
			double v = t * POW_IVLN2_L - w * POW_IVLN2;
			double t1 = withLo(u + v, 0);
			double t2 = v - (t1 - u);
			return powFinish(y, t1, t2, s);
		}

		// compute ss = s_h+s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5)
		n = 0;
		if (ix < 0x00100000) { // subnormal
			ax *= 9007199254740992.0; // 2**53
			n -= 53;
			ix = hi(ax);
		}
		n += ((ix) >> 20) - 0x3ff;
		int j = ix & 0x000fffff;
		// determine interval
		ix = j | 0x3ff00000; // normalize ix
		int k;
		if (j <= 0x3988E) {
			k = 0; // |x|<sqrt(3/2)
		} else if (j < 0xBB67A) {
			k = 1; // |x|<sqrt(3)
		} else {
			k = 0;
			n += 1;
			ix -= 0x00100000;
		}
		ax = withHi(ax, ix);

		// compute s = s_h+s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5)
		double u = ax - POW_BP[k];
		double v = 1.0 / (ax + POW_BP[k]);
		double ss = u * v;
		double s_h = withLo(ss, 0);
		// t_h=ax+bp[k] High
		double t_h = fromWords(((ix >> 1) | 0x20000000) + 0x00080000 + (k << 18), 0);
		double t_l = ax - (t_h - POW_BP[k]);
		double s_l = v * ((u - s_h * t_h) - s_h * t_l);

		// compute log(ax)
		double s2 = ss * ss;
		double r = s2 * s2 * (POW_L1 + s2 * (POW_L2 + s2 * (POW_L3 + s2 * (POW_L4 + s2 * (POW_L5 + s2 * POW_L6)))));
		r += s_l * (s_h + ss);
		s2 = s_h * s_h;
		t_h = withLo(3.0 + s2 + r, 0);
		t_l = r - ((t_h - 3.0) - s2);
		// u+v = s*(1+...)
		u = s_h * t_h;
		v = s_l * t_h + t_l * ss;
		// 2/(3log2)*(s+...)
		double p_h = withLo(u + v, 0);
		double p_l = v - (p_h - u);
		double z_h = POW_CP_H * p_h;
		double z_l = POW_CP_L * p_h + p_l * POW_CP + POW_DP_L[k];
		// log2(ax) = (s+..)*2/(3*log2) = n + dp_h + z_h + z_l
		double t = (double) n;
		double t1 = withLo(((z_h + z_l) + POW_DP_H[k]) + t, 0);
		double t2 = z_l - (((t1 - t) - POW_DP_H[k]) - z_h);

		return powFinish(y, t1, t2, s);
	}

	private static double powFinish(double y, double t1, double t2, double s) {
		// split up y into y1+y2 and compute (y1+y2)*(t1+t2)
		double y1 = withLo(y, 0);
		double p_l = (y - y1) * t1 + y * t2;
		double p_h = y1 * t1;
		double z = p_l + p_h;
		int j = hi(z);
		int i = lo(z);
		if (j >= 0x40900000) { // z >= 1024
			if (((j - 0x40900000) | i) != 0) {
				return s * 1.0e300 * 1.0e300; // overflow
			} else {
				if (p_l + POW_OVT > z - p_h) return s * 1.0e300 * 1.0e300; // overflow
			}
		} else if ((j & 0x7fffffff) >= 0x4090cc00) { // z <= -1075
			if (((j - 0xc090cc00) | i) != 0) {
				return s * 1.0e-300 * 1.0e-300; // underflow
			} else {
				if (p_l <= z - p_h) return s * 1.0e-300 * 1.0e-300; // underflow
			}
		}

		// compute 2**(p_h+p_l)
		i = j & 0x7fffffff;
		int k = (i >> 20) - 0x3ff;
		int n = 0;
		if (i > 0x3fe00000) { // if |z| > 0.5, set n = [z+0.5]
			n = j + (0x00100000 >> (k + 1));
			k = ((n & 0x7fffffff) >> 20) - 0x3ff; // new k for n
			double t = fromWords(n & ~(0x000fffff >> k), 0);
			n = ((n & 0x000fffff) | 0x00100000) >> (20 - k);
			if (j < 0) n = -n;
			p_h -= t;
		}
		double t = p_l + p_h;
		t = withLo(t, 0);
		double u = t * POW_LG2_H;
		double v = (p_l - (t - p_h)) * POW_LG2 + t * POW_LG2_L;
		z = u + v;
		double w = v - (z - u);
		t = z * z;
		t1 = z - t * (POW_P1 + t * (POW_P2 + t * (POW_P3 + t * (POW_P4 + t * POW_P5))));
		double r = (z * t1) / (t1 - 2.0) - (w + z * w);
		z = 1.0 - (r - z);
		j = hi(z);
		j += (n << 20);
		if ((j >> 20) <= 0) {
			z = scalbn(z, n); // subnormal output
		} else {
			z = withHi(z, hi(z) + (n << 20));
		}
		return s * z;
	}

	// -------------------------------------------------------------------------
	// sin & cos (FDLIBM s_sin.c, s_cos.c, k_sin.c, k_cos.c, e_rem_pio2.c, k_rem_pio2.c)
	// -------------------------------------------------------------------------

	private static final double S1 = -1.66666666666666324348e-01;
	private static final double S2 =  8.33333333332248946124e-03;
	private static final double S3 = -1.98412698298579493134e-04;
	private static final double S4 =  2.75573137070700676789e-06;
	private static final double S5 = -2.50507602534068634195e-08;
	private static final double S6 =  1.58969099521155010221e-10;

	private static final double C1 =  4.16666666666666019037e-02;
	private static final double C2 = -1.38888888888741095749e-03;
	private static final double C3 =  2.48015872894767294178e-05;
	private static final double C4 = -2.75573143513906633035e-07;
	private static final double C5 =  2.08757232129817482790e-09;
	private static final double C6 = -1.13596475577881948265e-11;

	private static double kernelSin(double x, double y, int iy) {
		int ix = hi(x) & 0x7fffffff;
		if (ix < 0x3e400000) { // |x| < 2**-27
			if ((int) x == 0) return x;
		}
		double z = x * x;
		double v = z * x;
		double r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)));
		if (iy == 0) {
			return x + v * (S1 + z * r);
		} else {
			return x - ((z * (0.5 * y - v * r) - y) - v * S1);
		}
	}

	private static double kernelCos(double x, double y) {
		int ix = hi(x) & 0x7fffffff;
		if (ix < 0x3e400000) { // |x| < 2**-27
			if ((int) x == 0) return 1.0;
		}
		double z = x * x;
		double r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))));
		if (ix < 0x3fd33333) { // if |x| < 0.3
			return 1.0 - (0.5 * z - (z * r - x * y));
		} else {
			double qx;
			if (ix > 0x3fe90000) { // x > 0.78125
				qx = 0.28125;
			} else {
				qx = fromWords(ix - 0x00200000, 0); // x/4
			}
			double hz = 0.5 * z - qx;
			double a = 1.0 - qx;
			return a - (hz - (z * r - x * y));
		}
	}

	// Table of constants for 2/pi, 396 Hex digits (476 decimal) of 2/pi
	private static final int[] TWO_OVER_PI = {
		0xA2F983, 0x6E4E44, 0x1529FC, 0x2757D1, 0xF534DD, 0xC0DB62,
		0x95993C, 0x439041, 0xFE5163, 0xABDEBB, 0xC561B7, 0x246E3A,
		0x424DD2, 0xE00649, 0x2EEA09, 0xD1921C, 0xFE1DEB, 0x1CB129,
		0xA73EE8, 0x8235F5, 0x2EBB44, 0x84E99C, 0x7026B4, 0x5F7E41,
		0x3991D6, 0x398353, 0x39F49C, 0x845F8B, 0xBDF928, 0x3B1FF8,
		0x97FFDE, 0x05980F, 0xEF2F11, 0x8B5A0A, 0x6D1F6D, 0x367ECF,
		0x27CB09, 0xB74F46, 0x3F669E, 0x5FEA2D, 0x7527BA, 0xC7EBE5,
		0xF17B3D, 0x0739F7, 0x8A5292, 0xEA6BFB, 0x5FB11F, 0x8D5D08,
		0x560330, 0x46FC7B, 0x6BABF0, 0xCFBC20, 0x9AF436, 0x1DA9E3,
		0x91615E, 0xE61B08, 0x659985, 0x5F14A0, 0x68408D, 0xFFD880,
		0x4D7327, 0x310606, 0x1556CA, 0x73A8C9, 0x60E27B, 0xC08C6B,
	};

	private static final int[] NPION2_HALVES = {
		0x3ff921fb, 0x54442d18, 0x3c91a626, 0x33145c07
	};

	private static final double INVPIO2  =  6.36619772367581382433e-01; // 53 bits of 2/pi
	private static final double PIO2_1   =  1.57079632673412561417e+00; // first 33 bit of pi/2
	private static final double PIO2_1T  =  6.07710050650619224932e-11; // pi/2 - pio2_1
	private static final double PIO2_2   =  6.07710050630396597660e-11; // second 33 bit of pi/2
	private static final double PIO2_2T  =  2.02226624879595063154e-21; // pi/2 - (pio2_1+pio2_2)
	private static final double PIO2_3   =  2.02226624871116645580e-21; // third 33 bit of pi/2
	private static final double PIO2_3T  =  8.47842766036889956997e-32; // pi/2 - (pio2_1+pio2_2+pio2_3)

	private static final double TWO24    =  1.67772160000000000000e+07; // 2^24
	private static final double TWON24   =  5.96046447753906250000e-08; // 2^-24

	private static final double[] PI_O_2_TAB = {
		1.57079625129699707031e+00,
		7.54978941586159635335e-08,
		5.39030252995776476554e-15,
		3.28200341580791294123e-22,
		1.27065575308067607349e-29,
		1.22933308981111328932e-36,
		2.73370053816464559624e-44,
		2.16741683877804819444e-51,
	};

	private static int remPio2(double x, double[] y) {
		int hx = hi(x);
		int ix = hx & 0x7fffffff;
		if (ix <= 0x3fe921fb) { // |x| ~<= pi/4, no need for reduction
			y[0] = x;
			y[1] = 0.0;
			return 0;
		}
		if (ix < 0x4002d97c) { // |x| < 3pi/4, special case with n = +-1
			if (hx > 0) {
				double z = x - PIO2_1;
				if (ix != 0x3ff921fb) { // 33+53 bit pi is good enough
					y[0] = z - PIO2_1T;
					y[1] = (z - y[0]) - PIO2_1T;
				} else { // near pi/2, use 33+33+53 bit pi
					z -= PIO2_2;
					y[0] = z - PIO2_2T;
					y[1] = (z - y[0]) - PIO2_2T;
				}
				return 1;
			} else { // negative x
				double z = x + PIO2_1;
				if (ix != 0x3ff921fb) {
					y[0] = z + PIO2_1T;
					y[1] = (z - y[0]) + PIO2_1T;
				} else {
					z += PIO2_2;
					y[0] = z + PIO2_2T;
					y[1] = (z - y[0]) + PIO2_2T;
				}
				return -1;
			}
		}
		if (ix <= 0x413921fb) { // |x| ~<= 2^19*(pi/2), medium size
			double t = abs(x);
			int n = (int) (t * INVPIO2 + 0.5);
			double fn = (double) n;
			double r = t - fn * PIO2_1;
			double w = fn * PIO2_1T;
			int j = ix >> 20;
			y[0] = r - w;
			int i = j - ((hi(y[0]) >> 20) & 0x7ff);
			if (i > 16) { // 2nd iteration needed, good to 118
				t = r;
				w = fn * PIO2_2;
				r = t - w;
				w = fn * PIO2_2T - ((t - r) - w);
				y[0] = r - w;
				i = j - ((hi(y[0]) >> 20) & 0x7ff);
				if (i > 49) { // 3rd iteration needed, 151 bits acc
					t = r;
					w = fn * PIO2_3;
					r = t - w;
					w = fn * PIO2_3T - ((t - r) - w);
					y[0] = r - w;
				}
			}
			y[1] = (r - y[0]) - w;
			if (hx < 0) {
				y[0] = -y[0];
				y[1] = -y[1];
				return -n;
			}
			return n;
		}
		// all other (large) arguments
		if (ix >= 0x7ff00000) { // x is inf or NaN
			y[0] = y[1] = x - x;
			return 0;
		}
		// set z = scalbn(|x|, ilogb(x)-23)
		int low = lo(x);
		int e0 = (ix >> 20) - 1046; // e0 = ilogb(z)-23
		double z = fromWords(ix - (e0 << 20), low);
		double[] tx = new double[3];
		for (int i = 0; i < 2; i++) {
			tx[i] = (double) ((int) z);
			z = (z - tx[i]) * TWO24;
		}
		tx[2] = z;
		int nx = 3;
		while (tx[nx - 1] == 0.0) nx--;
		int n = kernelRemPio2(tx, y, e0, nx);
		if (hx < 0) {
			y[0] = -y[0];
			y[1] = -y[1];
			return -n;
		}
		return n;
	}

	private static int kernelRemPio2(double[] x, double[] y, int e0, int nx) {
		final int prec = 2; // 53 bits (double precision)
		final int jk = 4;   // init_jk[2] = 4
		int jx = nx - 1;
		int jv = (e0 - 3) / 24;
		if (jv < 0) jv = 0;
		int q0 = e0 - 24 * (jv + 1);

		// set up f[0..jx+jk] where f[jx+jk] = ipio2[jv+jk]
		int j = jv - jx;
		int m = jx + jk;
		double[] f = new double[20];
		for (int i = 0; i <= m; i++, j++) {
			f[i] = (j < 0) ? 0.0 : (double) TWO_OVER_PI[j];
		}

		// compute q[0..jk]
		double[] q = new double[20];
		for (int i = 0; i <= jk; i++) {
			double fw = 0.0;
			for (j = 0; j <= jx; j++) {
				fw += x[j] * f[jx + i - j];
			}
			q[i] = fw;
		}

		int jz = jk;
		int[] iq = new int[20];
		double[] fq = new double[20];
		int n;

		// recompute loop
		while (true) {
			// distill q[] into iq[] reversingly
			double z = q[jz];
			int i = 0;
			for (j = jz; j > 0; j--, i++) {
				double fw = (double) ((int) (TWON24 * z));
				iq[i] = (int) (z - TWO24 * fw);
				z = q[j - 1] + fw;
			}

			// compute n
			z = scalbn(z, q0);
			z -= 8.0 * floor(z * 0.125); // trim off integer >= 8
			n = (int) z;
			z -= (double) n;
			int ih = 0;
			if (q0 > 0) {
				i = (iq[jz - 1] >> (24 - q0));
				n += i;
				iq[jz - 1] -= i << (24 - q0);
				ih = iq[jz - 1] >> (23 - q0);
			} else if (q0 == 0) {
				ih = iq[jz - 1] >> 23;
			} else if (z >= 0.5) {
				ih = 2;
			}

			if (ih > 0) { // q > 0.5
				n += 1;
				int carry = 0;
				for (i = 0; i < jz; i++) { // compute 1-q
					j = iq[i];
					if (carry == 0) {
						if (j != 0) {
							carry = 1;
							iq[i] = 0x1000000 - j;
						}
					} else {
						iq[i] = 0xffffff - j;
					}
				}
				if (q0 > 0) {
					switch (q0) {
						case 1: iq[jz - 1] &= 0x7fffff; break;
						case 2: iq[jz - 1] &= 0x3fffff; break;
					}
				}
				if (ih == 2) {
					z = 1.0 - z;
					if (carry != 0) z -= scalbn(1.0, q0);
				}
			}

			// check if recomputation is needed
			if (z == 0.0) {
				j = 0;
				for (i = jz - 1; i >= jk; i--) j |= iq[i];
				if (j == 0) { // need recomputation
					int k;
					for (k = 1; iq[jk - k] == 0; k++) { /* count */ }
					for (i = jz + 1; i <= jz + k; i++) {
						f[jx + i] = (double) TWO_OVER_PI[jv + i];
						double fw = 0.0;
						for (j = 0; j <= jx; j++) fw += x[j] * f[jx + i - j];
						q[i] = fw;
					}
					jz += k;
					continue;
				}
			}

			// chop off zero terms
			if (z == 0.0) {
				jz -= 1;
				q0 -= 24;
				while (iq[jz] == 0) {
					jz--;
					q0 -= 24;
				}
			} else {
				z = scalbn(z, -q0);
				if (z >= TWO24) {
					double fw = (double) ((int) (TWON24 * z));
					iq[jz] = (int) (z - TWO24 * fw);
					jz += 1;
					q0 += 24;
					iq[jz] = (int) fw;
				} else {
					iq[jz] = (int) z;
				}
			}

			// convert integer "bit" chunk to floating-point value
			double fw = scalbn(1.0, q0);
			for (i = jz; i >= 0; i--) {
				q[i] = fw * (double) iq[i];
				fw *= TWON24;
			}

			// compute PIo2[0,...,jp]*q[jz,...,0]
			int jp = 2; // PIo2_prec[2] = 2 -> actually FDLIBM uses jp = jk = 4? No, PIo2 array uses jp = prec = 2
			// Wait: in FDLIBM k_rem_pio2.c: jp = jk (= 4 for prec=2)
			jp = jk;
			for (i = jz; i >= 0; i--) {
				fw = 0.0;
				for (int k = 0; k <= jp && k <= jz - i; k++) {
					fw += PI_O_2_TAB[k] * q[i + k];
				}
				fq[jz - i] = fw;
			}

			// compress fq[] into y[] (prec == 2)
			fw = 0.0;
			for (i = jz; i >= 0; i--) fw += fq[i];
			y[0] = (ih == 0) ? fw : -fw;
			fw = fq[0] - fw;
			for (i = 1; i <= jz; i++) fw += fq[i];
			y[1] = (ih == 0) ? fw : -fw;
			return n & 7;
		}
	}

	public static double sin(double x) {
		int ix = hi(x) & 0x7fffffff;
		if (ix <= 0x3fe921fb) { // |x| ~< pi/4
			return kernelSin(x, 0.0, 0);
		}
		if (ix >= 0x7ff00000) { // sin(Inf or NaN) is NaN
			return x - x;
		}
		double[] y = new double[2];
		int n = remPio2(x, y);
		switch (n & 3) {
			case 0: return  kernelSin(y[0], y[1], 1);
			case 1: return  kernelCos(y[0], y[1]);
			case 2: return -kernelSin(y[0], y[1], 1);
			default: return -kernelCos(y[0], y[1]);
		}
	}

	public static double cos(double x) {
		int ix = hi(x) & 0x7fffffff;
		if (ix <= 0x3fe921fb) { // |x| ~< pi/4
			return kernelCos(x, 0.0);
		}
		if (ix >= 0x7ff00000) { // cos(Inf or NaN) is NaN
			return x - x;
		}
		double[] y = new double[2];
		int n = remPio2(x, y);
		switch (n & 3) {
			case 0: return  kernelCos(y[0], y[1]);
			case 1: return -kernelSin(y[0], y[1], 1);
			case 2: return -kernelCos(y[0], y[1]);
			default: return  kernelSin(y[0], y[1], 1);
		}
	}
}
