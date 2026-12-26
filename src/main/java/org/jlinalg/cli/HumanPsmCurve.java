/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Collections;
import java.util.Comparator;
import java.util.NavigableMap;
import java.util.TreeMap;

/** Target-decoy estimates for one population of scored, already classified PSMs. */
final class HumanPsmCurve {
    record Tier(long targets, long decoys, long cumulativeTargets, long cumulativeDecoys,
                double fdr, double q) {}

    private final NavigableMap<Double,long[]> counts;
    private final boolean plusOne, signed;
    private long targets, decoys;

    HumanPsmCurve(boolean descending, boolean plusOne) {
        this(descending,plusOne,false);
    }

    HumanPsmCurve(boolean descending, boolean plusOne, boolean signed) {
        this.signed = signed;
        // A lookup with either sign of zero should resolve to the same score tier.
        Comparator<Double> numeric = (a,b) -> a.doubleValue()==b.doubleValue() ? 0 : Double.compare(a,b);
        counts = new TreeMap<>(descending ? numeric.reversed() : numeric);
        this.plusOne = plusOne;
    }

    void add(double score, boolean decoy) {
        if (!Double.isFinite(score)) throw new IllegalArgumentException("Expected a finite score");
        if (!signed && score<0)
            throw new IllegalArgumentException("Expected a finite nonnegative PSM score");
        long[] bin = counts.computeIfAbsent(score==0 ? 0.0 : score, k -> new long[2]);
        if (decoy) {
            decoys = Math.incrementExact(decoys);
            bin[1]++;
        } else {
            targets = Math.incrementExact(targets);
            bin[0]++;
        }
    }

    /**
     * Return an immutable best-to-worst snapshot. At each threshold all ties enter together.
     * FDR is uncapped, assuming an equal target and decoy database size. A population with
     * either class absent has descriptive counts and ratios only, with q recorded as NaN.
     */
    NavigableMap<Double,Tier> finish() {
        var result = new TreeMap<Double,Tier>(counts.comparator());
        long t = targets, d = decoys;
        boolean estimable = t>0 && d>0;
        double minimum = Double.POSITIVE_INFINITY;
        // Start with every PSM admitted and remove a whole tier at each stricter threshold.
        for (var entry : counts.descendingMap().entrySet()) {
            long[] bin = entry.getValue();
            double fdr = t==0 ? Double.POSITIVE_INFINITY : (d + (plusOne ? 1.0 : 0.0))/t;
            minimum = Math.min(minimum,fdr);
            result.put(entry.getKey(),new Tier(bin[0],bin[1],t,d,fdr,estimable ? minimum : Double.NaN));
            t -= bin[0];
            d -= bin[1];
        }
        return Collections.unmodifiableNavigableMap(result);
    }
}
