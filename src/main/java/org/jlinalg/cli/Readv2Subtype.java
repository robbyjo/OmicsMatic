/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigDecimal;

/** Relationship calls and first-degree typing as implemented in READ2.py release 2.1.1. */
final class Readv2Subtype {
    private Readv2Subtype() {}

    record Call(String relationship, String zUp, String zDown, String subtype,
                double outside, double effective, double kinship, String interval) {}

    private static final double[] DEFAULT = {0.953125, 0.90625, 0.8125, 0.625};
    private static final double[] TWO_POW = {
        1.0 - 1.0 / Math.pow(2, 4.5), 1.0 - 1.0 / Math.pow(2, 3.5),
        1.0 - 1.0 / Math.pow(2, 2.5), 1.0 - 1.0 / Math.pow(2, 1.5)
    };

    static double[] plotThresholds(double norm, boolean twoPow) {
        double[] limits = twoPow ? TWO_POW : DEFAULT;
        return new double[] {norm * limits[1], norm * limits[2], norm * limits[3]};
    }

    /**
     * The source uses the proportion of covered 20 Mb windows outside the first-degree range.
     * The window producer supplies its raw P0 after dropping windows with no shared calls.
     */
    static Call classify(double normP0, double normSe, long overlap, double normValue,
                         double[] raw20MbP0, boolean twoPow) {
        double[] limits = twoPow ? TWO_POW : DEFAULT;
        int outside = 0;
        for (double raw : raw20MbP0) {
            double normalized = raw / normValue;
            if (normalized > limits[1] || normalized < limits[3]) {
                outside++;
            }
        }
        double proportion = (double) outside / raw20MbP0.length;
        return classifySummary(normP0, normSe, overlap * normValue, proportion, twoPow);
    }

    /** The same decision using the proportions and effective SNP counts in the published table. */
    static Call classifySummary(double normP0, double normSe, double effective,
                                double outside, boolean twoPow) {
        double[] limits = twoPow ? TWO_POW : DEFAULT;
        String relationship = "Unrelated";
        String zUp = "NA";
        String zDown = score(limits[1], normP0, normSe);
        if (normP0 <= limits[0] && normP0 >= limits[1]) {
            relationship = effective < 3000 ? "Unrelated/Consistent with Third Degree" : "Third Degree";
            zUp = score(limits[0], normP0, normSe);
        } else if (normP0 <= limits[1] && normP0 >= limits[2]) {
            relationship = "Second Degree";
            zUp = score(limits[1], normP0, normSe);
            zDown = score(limits[2], normP0, normSe);
        } else if (normP0 <= limits[2] && normP0 >= limits[3]) {
            relationship = "First Degree";
            zUp = score(limits[2], normP0, normSe);
            zDown = score(limits[3], normP0, normSe);
        } else if (normP0 <= limits[3]) {
            relationship = "IdenticalTwins/SameIndividual";
            zUp = score(limits[3], normP0, normSe);
            zDown = "NA";
        }
        String subtype = "N/A";
        if ("First Degree".equals(relationship) && effective >= 10000) {
            if (outside >= 0.60) {
                subtype = "NotApplicable";
            } else if (outside >= 0.35) {
                subtype = "Siblings";
            } else if (outside <= 0.30) {
                subtype = "Parent-offspring";
            }
        }
        // The release labels this column as kinship CI, but centers it on normalized P0.
        double margin = 1.96 * normSe;
        String interval = number(normP0 - margin) + "," + number(normP0 + margin);
        return new Call(relationship, zUp, zDown, subtype, outside, effective, 1 - normP0, interval);
    }

    private static String score(double threshold, double value, double se) {
        return number(Math.abs((threshold - value) / se));
    }

    /** NumPy float spelling in the serialized confidence interval and mixed numeric/NA columns. */
    private static String number(double value) {
        if (Double.isNaN(value)) return "nan";
        if (value == Double.POSITIVE_INFINITY) return "inf";
        if (value == Double.NEGATIVE_INFINITY) return "-inf";
        if (value == 0) return Double.toString(value);
        BigDecimal decimal = BigDecimal.valueOf(value).stripTrailingZeros();
        int exponent = decimal.precision() - 1 - decimal.scale();
        if (exponent < -4 || exponent >= 16) {
            String mantissa = decimal.movePointLeft(exponent).toPlainString();
            int magnitude = Math.abs(exponent);
            return mantissa + "e" + (exponent < 0 ? "-" : "+") + (magnitude < 10 ? "0" : "") + magnitude;
        }
        return decimal.toPlainString() + (decimal.scale() <= 0 ? ".0" : "");
    }
}
