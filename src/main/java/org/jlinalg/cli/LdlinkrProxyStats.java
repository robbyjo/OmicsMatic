/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigDecimal;
import java.math.RoundingMode;

/** Phased chromosome counts and LDproxy measures, including individually observed haplotypes. */
record LdlinkrProxyStats(long h00, long h01, long h10, long h11, double maf,
                         double signedDprime, double r2) {

    static LdlinkrProxyStats fromCounts(long h00, long h01, long h10, long h11) {
        double refQ = (double) h00 + h01, altQ = (double) h10 + h11;
        double refP = (double) h00 + h10, altP = (double) h01 + h11;
        double n = refQ + altQ;
        double maf = Math.min(refP, altP) / n;
        double delta = (double) h00 * h11 - (double) h01 * h10;
        double denominator = refP * altP * refQ * altQ;
        if (denominator == 0) return new LdlinkrProxyStats(h00, h01, h10, h11, maf, Double.NaN, Double.NaN);
        double maximum = delta < 0 ? Math.min(refP * refQ, altP * altQ) : Math.min(refP * altQ, refQ * altP);
        return new LdlinkrProxyStats(h00, h01, h10, h11, maf, delta / maximum, delta * delta / denominator);
    }

    String correlated(String q0, String q1, String p0, String p1) {
        if (!(r2 > 0.1)) return "NA";
        return signedDprime > 0 ? q0 + "=" + p0 + "," + q1 + "=" + p1
                : q0 + "=" + p1 + "," + q1 + "=" + p0;
    }

    long chromosomes() { return h00 + h01 + h10 + h11; }

    // Python round(binary_float, 4) uses round-to-nearest with ties to even.
    static BigDecimal displayed(double value) {
        return new BigDecimal(value).setScale(4, RoundingMode.HALF_EVEN);
    }
}
