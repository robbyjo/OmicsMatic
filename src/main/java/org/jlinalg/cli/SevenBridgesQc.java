/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.util.regex.Pattern;

/** R047 supplement, paragraph 2278. Evaluate the main-phase gates on unrounded fractions. */
final class SevenBridgesQc {
    record Result(String contamination, String coverage, String pairs, String length, String phase2, String identity) {}

    private static final BigDecimal CHECK_HAPS = new BigDecimal("0.01");
    private static final BigDecimal MAX_FREEMIX = new BigDecimal("0.05");
    private static final BigDecimal MAX_DOUBLE_ERROR = new BigDecimal("0.002");
    private static final BigDecimal MIN_COVERAGE = new BigDecimal("0.95");
    private static final BigDecimal MIN_PROPER_PAIRS = new BigDecimal("0.95");
    private static final BigDecimal MAX_NRD = new BigDecimal("0.02");
    private static final Pattern DECIMAL = Pattern.compile(
            "\\+?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?");
    private static final Pattern INTEGER = Pattern.compile("[0-9]{1,10}");
    private static final Pattern COUNTS = Pattern.compile("[0-9]+/[0-9]+");

    private SevenBridgesQc() {}

    static Result evaluate(String freemix, String doubleError, String coverage, String properPairs,
                           String minLength, String nrd) throws IOException {
        BigDecimal mix = fraction(freemix, "FREEMIX");
        String haps = doubleErrorCheck(doubleError);
        boolean covered = fraction(coverage, "autosomal coverage at 15X").compareTo(MIN_COVERAGE) >= 0;
        boolean paired = fraction(properPairs, "proper pairs").compareTo(MIN_PROPER_PAIRS) > 0;
        boolean longEnough = bases(minLength) > 100;

        // The main-phase rule includes exactly 1% in the interval requiring read_haps.
        String contamination;
        if (mix.compareTo(CHECK_HAPS) < 0) contamination = "PASS";
        else if (mix.compareTo(MAX_FREEMIX) >= 0) contamination = "FAIL";
        else contamination = haps;

        // A definite failure cannot be fixed by supplying the missing measurement or more coverage.
        String phase2;
        if (!paired || !longEnough || contamination.equals("FAIL")) phase2 = "FAIL";
        else if (contamination.equals("MISSING")) phase2 = "HOLD";
        else phase2 = covered ? "PROCEED" : "TOP_UP";

        String identity;
        if (!phase2.equals("PROCEED")) {
            if (!"-".equals(nrd)) throw new IOException("NRD requires phase 2 PROCEED. Supply '-' before phase 3.");
            identity = "NOT_REACHED";
        } else if ("-".equals(nrd)) identity = "MISSING";
        else identity = verdict(fraction(nrd, "NRD").compareTo(MAX_NRD) < 0);

        return new Result(contamination, verdict(covered), verdict(paired), verdict(longEnough), phase2, identity);
    }

    // The read_haps summary can round the displayed fraction. With counts, compare to 1/500 directly.
    private static String doubleErrorCheck(String text) throws IOException {
        if ("-".equals(text)) return "MISSING";
        if (text != null && text.indexOf('/') >= 0) {
            if (text.length() <= 128 && COUNTS.matcher(text).matches()) {
                int split = text.indexOf('/');
                BigInteger errors = new BigInteger(text.substring(0, split));
                BigInteger pairs = new BigInteger(text.substring(split + 1));
                if (pairs.signum() > 0 && errors.compareTo(pairs) <= 0)
                    return verdict(errors.multiply(BigInteger.valueOf(500)).compareTo(pairs) < 0);
            }
            throw new IOException("Invalid double error counts. Supply integer errors/pairs with 0 <= errors <= pairs, pairs > 0 and at most 128 characters.");
        }
        return verdict(fraction(text, "double error").compareTo(MAX_DOUBLE_ERROR) < 0);
    }

    /** Compare the unrounded discordant and informative counts without overflowing a long. */
    static String identity(long discordant, long informative) {
        if (informative == 0) return "MISSING";
        return verdict(BigDecimal.valueOf(discordant).compareTo(MAX_NRD.multiply(BigDecimal.valueOf(informative))) < 0);
    }

    private static String verdict(boolean passed) {
        return passed ? "PASS" : "FAIL";
    }

    private static BigDecimal fraction(String text, String name) throws IOException {
        if (text == null || text.length() > 128 || !DECIMAL.matcher(text).matches())
            throw new IOException("Invalid " + name + ". Supply a fraction in [0,1] with at most 128 characters and 3 exponent digits.");
        BigDecimal value = new BigDecimal(text);
        if (value.compareTo(BigDecimal.ONE) > 0)
            throw new IOException("Invalid " + name + ". Supply a fraction in [0,1].");
        return value;
    }

    private static int bases(String text) throws IOException {
        if (text != null && INTEGER.matcher(text).matches()) {
            long value = Long.parseLong(text);
            if (value > 0 && value <= Integer.MAX_VALUE) return (int) value;
        }
        throw new IOException("Invalid minimum read length. Supply a positive integer up to 2147483647 bp.");
    }
}
