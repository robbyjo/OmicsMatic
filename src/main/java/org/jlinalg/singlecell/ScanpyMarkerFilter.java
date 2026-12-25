/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import org.jlinalg.singlecell.ScanpyWilcoxon.Result;

/**
 * Selection after Wilcoxon ranking and multiple testing. The two rules use
 * different contrasts when the ranking has a named reference.
 */
public final class ScanpyMarkerFilter {
    public enum Rule { DETECTION, RAW_P, ADJUSTED_P }
    public record Decision(boolean selected, String reason, double log2FoldChange,
                           double inFraction, double outFraction, double p) {}

    private final Rule rule;
    private final boolean absolute;
    private final double minFold, minIn, maxOut, maxP;

    private ScanpyMarkerFilter(Rule rule, boolean absolute, double minFold,
                               double minIn, double maxOut, double maxP) {
        this.rule = java.util.Objects.requireNonNull(rule);
        if (!Double.isFinite(minFold) || minFold < 0)
            throw new IllegalArgumentException("Use a finite nonnegative --min-fold-change");
        this.absolute = absolute;
        this.minFold = minFold;
        this.minIn = minIn;
        this.maxOut = maxOut;
        this.maxP = maxP;
    }

    public static ScanpyMarkerFilter detection(double minIn, double maxOut, double minFold, boolean absolute) {
        return new ScanpyMarkerFilter(Rule.DETECTION, absolute, minFold,
                fraction(minIn, "--min-in-group-fraction"), fraction(maxOut, "--max-out-group-fraction"), Double.NaN);
    }

    public static ScanpyMarkerFilter cutoffs(double minFold, boolean adjusted, double maxP, boolean absolute) {
        return new ScanpyMarkerFilter(adjusted ? Rule.ADJUSTED_P : Rule.RAW_P, absolute,
                minFold, Double.NaN, Double.NaN, fraction(maxP, "--max-p"));
    }

    private static double fraction(double v, String key) {
        if (!(v >= 0 && v <= 1)) throw new IllegalArgumentException(key + " must lie in [0,1]");
        return v;
    }

    public Rule rule() { return rule; }

    /**
     * Pass a separately computed target-versus-rest log-mean contrast for
     * named-reference detection filtering. Otherwise pass null. Scanpy reuses
     * the stored float32 fold changes when it can use the original contrast.
     */
    public Decision evaluate(Result ranked, double adjustedP, Result recomputedRest) {
        boolean detection = rule == Rule.DETECTION;
        boolean recompute = detection && recomputedRest != null;
        Result r = recompute ? recomputedRest : ranked;
        double fc = recompute ? r.log2FoldChange() : (double) (float) r.log2FoldChange();
        if (!Double.isFinite(fc)) throw new IllegalArgumentException("Filtering needs finite log2 fold changes");
        double in = fraction(r.fraction(), "Target fraction");
        double out = fraction(r.referenceFraction(), "Comparator fraction");
        double p = detection ? Double.NaN : fraction(rule == Rule.RAW_P ? ranked.p() : adjustedP, "P value");
        var failures = new java.util.StringJoiner(",");
        if ((absolute ? Math.abs(fc) : fc) <= minFold) failures.add("fold_change");
        if (detection) {
            if (in <= minIn) failures.add("in_group_fraction");
            if (out >= maxOut) failures.add("out_group_fraction");
        } else if (p >= maxP) failures.add(rule == Rule.RAW_P ? "raw_p" : "adjusted_p");
        boolean keep = failures.length() == 0;
        return new Decision(keep, keep ? "pass" : failures.toString(), fc, in, out, p);
    }
}
