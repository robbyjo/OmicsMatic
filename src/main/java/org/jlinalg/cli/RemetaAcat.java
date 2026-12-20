/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.List;

/** The REMETA 0.9.0 equal-weight ACAT rule, including its two numerical branches.
 * All internal probabilities are on the positive -log10(P) scale. */
final class RemetaAcat {
    private static final double LN10 = Math.log(10), LNPI = Math.log(Math.PI);
    private RemetaAcat() {}

    static double read(String raw, String info) throws IOException {
        double p = PhmTables.number(raw,"Pval");
        if (p < 0 || p > 1) throw new IOException("Pval outside [0,1]");
        if (p > Double.MIN_NORMAL) return p == 1 ? 0 : -Math.log10(p);
        // The upstream reader accepts probabilities printed below double precision.
        final BigDecimal exact;
        try { exact = new BigDecimal(raw); }
        catch (NumberFormatException ex) { throw new IOException("Invalid decimal Pval " + raw); }
        if (exact.signum() < 0) throw new IOException("Negative Pval");
        String value = null;
        for (String item : info.split(";")) {
            if (!item.startsWith("LOG10P=")) continue;
            if (value != null) throw new IOException("Duplicate LOG10P");
            value = item.substring(7);
        }
        if (value != null) {
            double tail = PhmTables.number(value,"LOG10P");
            if (tail < -Math.log10(Double.MIN_NORMAL) - 1e-5 || tail > Integer.MAX_VALUE - 1)
                throw new IOException("Inconsistent or unsupported LOG10P for a tail Pval");
            return tail;
        }
        if (exact.signum() == 0) throw new IOException("Pval=0 requires the original finite LOG10P in Info");
        int exponent = Math.subtractExact(exact.precision()-1,exact.scale());
        return -exponent - Math.log10(exact.scaleByPowerOfTen(-exponent).doubleValue());
    }

    static double combine(List<Double> logs) throws IOException {
        int n = logs.size();
        if (n == 0) throw new IOException("No probabilities for ACAT");
        if (n == 1) return logs.get(0);
        double logBig = Double.NEGATIVE_INFINITY, regular = 0;
        for (double x : logs) {
            if (x >= 15) {
                double term = x * LN10 - Math.log(n) - LNPI;
                logBig = Math.max(logBig,term) + Math.log1p(Math.exp(-Math.abs(logBig-term)));
            } else {
                double p = Math.min(0.999,Math.pow(10,-x));
                regular += Math.tan(Math.PI * (0.5-p)) / n;
            }
        }
        double logP;
        if (logBig == Double.NEGATIVE_INFINITY) {
            logP = regular >= 8886111 ? -Math.log(regular)-LNPI : Math.log(Math.atan2(1,regular)/Math.PI);
        } else {
            // Each regular term is bounded below by tan(pi * (0.5 - .999)).
            double total = logBig + Math.log1p(regular * Math.exp(-logBig));
            logP = total >= 16 ? -total-LNPI : Math.log(Math.atan2(1,Math.exp(total))/Math.PI);
        }
        if (!Double.isFinite(logP) || logP > 0) throw new IOException("ACAT exceeded numerical capacity");
        return -logP / LN10;
    }

    static String probability(double log) {
        if (log < 307) return Double.toString(Math.pow(10,-log));
        int exponent = (int)Math.ceil(log);
        return Math.pow(10,exponent-log) + "e-" + exponent;
    }
}
