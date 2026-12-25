/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.Locale;
import jdistlib.Normal;

/** One-sided MAGMA scores, multiplicity filters and scDRS gene weights. */
final class MagmaRankScores {
    private MagmaRankScores() {}

    static double probability(double value, boolean pvalue) {
        return pvalue ? value : Normal.cumulative(-value,0,1,true,false);
    }

    static String weight(double value, boolean pvalue, String weights) throws IOException {
        if (!Double.isFinite(value) || pvalue && (value < 0 || value > 1))
            throw new IOException("Invalid input gene statistic");
        if (weights.equals("uniform")) return "1";
        if (weights.equals("raw") && !pvalue) return Double.toString(value);
        if (!weights.equals("scdrs")) throw new IOException("Raw Z weights require a supplied Z score");
        double p = Math.max(1e-100,probability(value,pvalue));
        double z = Math.min(10,-Normal.quantile(p,0,1,true,false));
        if (!Double.isFinite(z))
            throw new IOException("Nonfinite scDRS weight after one-sided conversion. Check P=1 or a saturated lower tail");
        return compact(z);
    }

    // Python's .5g rounds the binary double to five significant digits, with half-even ties.
    private static String compact(double z) {
        if (z == 0) return Double.compare(z,0) < 0 ? "-0" : "0";
        BigDecimal b = new BigDecimal(z,new MathContext(5,RoundingMode.HALF_EVEN)).stripTrailingZeros();
        int exponent = b.precision() - b.scale() - 1;
        if (exponent >= -4 && exponent < 5) return b.toPlainString();
        return b.movePointLeft(exponent).stripTrailingZeros().toPlainString()
                + String.format(Locale.ROOT,"e%+03d",exponent);
    }

    static int count(double[] ascendingP, int min, int max, Double fdr, Double fwer) {
        int n = ascendingP.length;
        int selected = max;
        if (fdr != null || fwer != null) {
            selected = 0;
            for (int i = 0; i < n; i++) {
                double limit = fdr != null ? ((i+1.0)/n)*fdr : fwer/n;
                if (ascendingP[i] <= limit) selected = i+1;
            }
        }
        return Math.min(n,Math.min(max,Math.max(min,selected)));
    }
}
