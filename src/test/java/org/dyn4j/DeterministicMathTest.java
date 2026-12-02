package org.dyn4j;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Random;

import org.junit.Test;

/**
 * Verifies that every transcendental function in {@link DeterministicMath}
 * matches JVM {@link StrictMath} bit-for-bit ({@link Double#doubleToRawLongBits})
 * across special values, boundary cases, subnormals, huge values, and thousands
 * of deterministic pseudo-random inputs.
 */
public class DeterministicMathTest {

	private static void assertBitExact(String op, double expected, double actual) {
		if (Double.isNaN(expected)) {
			assertTrue(op + ": expected NaN, got " + actual, Double.isNaN(actual));
			return;
		}
		long eBits = Double.doubleToRawLongBits(expected);
		long aBits = Double.doubleToRawLongBits(actual);
		if (eBits != aBits) {
			assertEquals(op + " expected=" + expected + " (" + Long.toHexString(eBits)
					+ ") actual=" + actual + " (" + Long.toHexString(aBits) + ")", eBits, aBits);
		}
	}

	private static double[] specialValues() {
		return new double[] {
			0.0, -0.0, 1.0, -1.0, 0.5, -0.5, 2.0, -2.0, 0.25, 0.75, 1.5, -1.5,
			StrictMath.PI, -StrictMath.PI, StrictMath.PI / 2.0, -StrictMath.PI / 2.0,
			StrictMath.PI / 4.0, -StrictMath.PI / 4.0, 3.0 * StrictMath.PI / 4.0,
			1e-300, -1e-300, Double.MIN_VALUE, -Double.MIN_VALUE, Double.MIN_NORMAL, -Double.MIN_NORMAL,
			Double.MAX_VALUE, -Double.MAX_VALUE, 1e6, -1e6, 1e15, -1e15, 1e100, -1e100,
			Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN
		};
	}

	@Test
	public void sinBitExact() {
		for (double x : specialValues()) {
			assertBitExact("sin(" + x + ")", StrictMath.sin(x), DeterministicMath.sin(x));
		}
		Random rng = new Random(0x12345678L);
		for (int i = 0; i < 5000; i++) {
			double x = (rng.nextDouble() - 0.5) * 40.0;
			assertBitExact("sin(" + x + ")", StrictMath.sin(x), DeterministicMath.sin(x));
		}
		// Large angles exercising Payne-Hanek range reduction
		for (int i = 0; i < 1000; i++) {
			double x = (rng.nextDouble() - 0.5) * StrictMath.pow(10.0, 1 + (i % 20));
			assertBitExact("sin(" + x + ")", StrictMath.sin(x), DeterministicMath.sin(x));
		}
		// Near multiples of pi/2
		for (int k = -50; k <= 50; k++) {
			double base = k * (StrictMath.PI / 2.0);
			assertBitExact("sin(" + base + ")", StrictMath.sin(base), DeterministicMath.sin(base));
			assertBitExact("sin(nextUp " + base + ")", StrictMath.sin(StrictMath.nextUp(base)), DeterministicMath.sin(StrictMath.nextUp(base)));
			assertBitExact("sin(nextDown " + base + ")", StrictMath.sin(StrictMath.nextDown(base)), DeterministicMath.sin(StrictMath.nextDown(base)));
		}
	}

	@Test
	public void cosBitExact() {
		for (double x : specialValues()) {
			assertBitExact("cos(" + x + ")", StrictMath.cos(x), DeterministicMath.cos(x));
		}
		Random rng = new Random(0x23456789L);
		for (int i = 0; i < 5000; i++) {
			double x = (rng.nextDouble() - 0.5) * 40.0;
			assertBitExact("cos(" + x + ")", StrictMath.cos(x), DeterministicMath.cos(x));
		}
		for (int i = 0; i < 1000; i++) {
			double x = (rng.nextDouble() - 0.5) * StrictMath.pow(10.0, 1 + (i % 20));
			assertBitExact("cos(" + x + ")", StrictMath.cos(x), DeterministicMath.cos(x));
		}
		for (int k = -50; k <= 50; k++) {
			double base = k * (StrictMath.PI / 2.0);
			assertBitExact("cos(" + base + ")", StrictMath.cos(base), DeterministicMath.cos(base));
			assertBitExact("cos(nextUp " + base + ")", StrictMath.cos(StrictMath.nextUp(base)), DeterministicMath.cos(StrictMath.nextUp(base)));
			assertBitExact("cos(nextDown " + base + ")", StrictMath.cos(StrictMath.nextDown(base)), DeterministicMath.cos(StrictMath.nextDown(base)));
		}
	}

	@Test
	public void atan2BitExact() {
		double[] specials = specialValues();
		for (double y : specials) {
			for (double x : specials) {
				assertBitExact("atan2(" + y + ", " + x + ")", StrictMath.atan2(y, x), DeterministicMath.atan2(y, x));
			}
		}
		Random rng = new Random(0x3456789AL);
		for (int i = 0; i < 5000; i++) {
			double y = (rng.nextDouble() - 0.5) * 100.0;
			double x = (rng.nextDouble() - 0.5) * 100.0;
			assertBitExact("atan2(" + y + ", " + x + ")", StrictMath.atan2(y, x), DeterministicMath.atan2(y, x));
		}
	}

	@Test
	public void acosBitExact() {
		for (double x : specialValues()) {
			assertBitExact("acos(" + x + ")", StrictMath.acos(x), DeterministicMath.acos(x));
		}
		Random rng = new Random(0x456789ABL);
		for (int i = 0; i < 5000; i++) {
			double x = rng.nextDouble() * 2.2 - 1.1;
			assertBitExact("acos(" + x + ")", StrictMath.acos(x), DeterministicMath.acos(x));
		}
		// Boundary values near -1, -0.5, 0, 0.5, 1
		double[] anchors = { -1.0, -0.5, 0.0, 0.5, 1.0 };
		for (double a : anchors) {
			assertBitExact("acos(nextUp " + a + ")", StrictMath.acos(StrictMath.nextUp(a)), DeterministicMath.acos(StrictMath.nextUp(a)));
			assertBitExact("acos(nextDown " + a + ")", StrictMath.acos(StrictMath.nextDown(a)), DeterministicMath.acos(StrictMath.nextDown(a)));
		}
	}

	@Test
	public void cbrtBitExact() {
		for (double x : specialValues()) {
			assertBitExact("cbrt(" + x + ")", StrictMath.cbrt(x), DeterministicMath.cbrt(x));
		}
		Random rng = new Random(0x56789ABCL);
		for (int i = 0; i < 5000; i++) {
			double x = (rng.nextDouble() - 0.5) * 1e6;
			assertBitExact("cbrt(" + x + ")", StrictMath.cbrt(x), DeterministicMath.cbrt(x));
		}
		for (int i = 0; i < 500; i++) {
			double x = Double.longBitsToDouble(rng.nextLong());
			assertBitExact("cbrt(bits " + x + ")", StrictMath.cbrt(x), DeterministicMath.cbrt(x));
		}
	}

	@Test
	public void logBitExact() {
		for (double x : specialValues()) {
			assertBitExact("log(" + x + ")", StrictMath.log(x), DeterministicMath.log(x));
		}
		Random rng = new Random(0x6789ABCDL);
		for (int i = 0; i < 5000; i++) {
			double x = rng.nextDouble() * 1e4;
			assertBitExact("log(" + x + ")", StrictMath.log(x), DeterministicMath.log(x));
		}
		// Values very close to 1.0 and powers of 2
		for (int e = -50; e <= 50; e++) {
			double p = StrictMath.scalb(1.0, e);
			assertBitExact("log(" + p + ")", StrictMath.log(p), DeterministicMath.log(p));
			assertBitExact("log(nextUp " + p + ")", StrictMath.log(StrictMath.nextUp(p)), DeterministicMath.log(StrictMath.nextUp(p)));
			assertBitExact("log(nextDown " + p + ")", StrictMath.log(StrictMath.nextDown(p)), DeterministicMath.log(StrictMath.nextDown(p)));
		}
	}

	@Test
	public void powBitExact() {
		double[] specials = {
			0.0, -0.0, 1.0, -1.0, 0.5, -0.5, 2.0, -2.0, 3.0, -3.0, 0.1, 10.0,
			1e-100, 1e100, Double.MIN_VALUE, Double.MAX_VALUE,
			Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN
		};
		for (double x : specials) {
			for (double y : specials) {
				assertBitExact("pow(" + x + ", " + y + ")", StrictMath.pow(x, y), DeterministicMath.pow(x, y));
			}
		}
		Random rng = new Random(0x789ABCDEL);
		for (int i = 0; i < 5000; i++) {
			double x = rng.nextDouble() * 50.0;
			double y = (rng.nextDouble() - 0.5) * 20.0;
			assertBitExact("pow(" + x + ", " + y + ")", StrictMath.pow(x, y), DeterministicMath.pow(x, y));
		}
		// Negative bases with integer exponents
		for (int e = -20; e <= 20; e++) {
			double x = -(rng.nextDouble() * 10.0 + 0.1);
			assertBitExact("pow(" + x + ", " + e + ")", StrictMath.pow(x, e), DeterministicMath.pow(x, e));
		}
	}
}
