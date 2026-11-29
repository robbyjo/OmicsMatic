/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;

/**
 * Numerical components of scDblFinder 1.23.4 and explicit paper score criteria.
 *
 * <p>In the threshold diagnostics, {@code real} means an observed cell rather
 * than an artificial doublet. It does not mean a known biological singlet.
 * These methods neither train a classifier nor choose a threshold. Supply the
 * complete declared population, sample sizes and cluster sizes; no population,
 * label, missing-value or sample-assignment repair is performed. A nonfinite
 * source result is refused, including an undefined diagnostic denominator.</p>
 *
 * <p>Source: unchanged upstream commit
 * {@code 4088b789d305eb2fd43b6f64e6d4b573834a95ea}, R/misc.R,
 * R/doubletThresholding.R and R/scDblFinder.R (GPL-3).</p>
 */
public final class ScDblFinderMath {
    private ScDblFinderMath() { }

    /** One unordered pair of explicitly ordered, zero-based cluster indices. */
    public record ExpectedPair(int first, int second, double expected) { }

    /** Original artificial-doublet false-negative diagnostic. */
    public static double falseNegativeRate(boolean[] real, double[] scores,
                                            double threshold, double expectedFN) {
        aligned(real, scores, threshold);
        finite(expectedFN, "expected false negatives");
        long artificial = 0, below = 0;
        for (int i = 0; i < real.length; i++) if (!real[i]) {
            artificial++;
            if (scores[i] < threshold) below++;
        }
        return finite(Math.max(0, below - expectedFN) / artificial,
                      "original false-negative diagnostic");
    }

    /** Original observed-cell fraction among all scores at or above threshold. */
    public static double falseDiscoveryRate(boolean[] real, double[] scores,
                                             double threshold) {
        aligned(real, scores, threshold);
        long above = 0, observedAbove = 0;
        for (int i = 0; i < real.length; i++) if (scores[i] >= threshold) {
            above++;
            if (real[i]) observedAbove++;
        }
        return above == 0 ? 0 : (double) observedAbove / above;
    }

    /** Original observed-cell fraction called above threshold; empty input is zero. */
    public static double falsePositiveRate(boolean[] real, double[] scores,
                                            double threshold) {
        aligned(real, scores, threshold);
        if (real.length == 0) return 0;
        long observed = 0, above = 0;
        for (int i = 0; i < real.length; i++) if (real[i]) {
            observed++;
            if (scores[i] >= threshold) above++;
        }
        return finite((double) above / observed, "original false-positive diagnostic");
    }

    /**
     * Original relative deviation with the source's +1 correction. A count
     * strictly inside an expected range has zero cost; endpoints also have
     * zero cost by their distance, without changing the source inequalities.
     */
    public static double expectedDeviation(boolean[] real, double[] scores,
                                             double[] expected, double threshold) {
        aligned(real, scores, threshold);
        Objects.requireNonNull(expected, "expected");
        if (expected.length == 0) throw new IllegalArgumentException("Expected count or range required");
        long above = 1;
        for (int i = 0; i < real.length; i++)
            if (real[i] && scores[i] >= threshold) above++;
        double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
        double distance = Double.POSITIVE_INFINITY;
        for (double e : expected) {
            nonnegative(e, "expected count");
            double corrected = finite(e + 1, "corrected expected count");
            low = Math.min(low, corrected);
            high = Math.max(high, corrected);
            distance = Math.min(distance, Math.abs(above - corrected) / corrected);
        }
        return expected.length > 1 && above > low && above < high ? 0
            : finite(distance, "original expected-count deviation");
    }

    /**
     * Original neighborhood candidates. Explicit candidates retain their order
     * and duplicates and are filtered at ceil(n/2). The original DEFAULT list
     * is not filtered at n/2: even very small n retains candidates through 25.
     * A later upstream neighbor search can therefore refuse a small input.
     */
    public static int[] neighborCounts(int cells, int[] requested) {
        if (cells < 0) throw new IllegalArgumentException("Nonnegative cell count required");
        if (requested != null) {
            for (int k : requested)
                if (k < 1) throw new IllegalArgumentException("Positive explicit neighbor counts required");
            int ceiling = cells / 2 + cells % 2;
            return Arrays.stream(requested).filter(k -> k <= ceiling).toArray();
        }
        int maximum = Math.max((int) Math.ceil(Math.sqrt(cells / 2.0)), 25);
        return Arrays.stream(new int[]{3, 10, 15, 20, 25, 50, maximum})
            .filter(k -> k <= maximum).distinct().toArray();
    }

    /**
     * Original cluster-pair expectations, preserving the single-cluster scalar
     * behavior even when onlyHeterotypic is true. Sizes must describe the full
     * population after the caller's declared cluster assignment, with unused
     * levels already omitted. No factor labels or ordering are inferred here.
     * A null rate uses ratePerThousand * N / 1000, without capping that rate.
     */
    public static List<ExpectedPair> expectedDoublets(long[] sizes, Double rate,
            double ratePerThousand, boolean onlyHeterotypic, int maximumPairs) {
        long total = clusterTotal(sizes);
        nonnegative(ratePerThousand, "rate per thousand cells");
        double dbr = rate == null ? ratePerThousand * total / 1000.0 : rate;
        nonnegative(dbr, "doublet rate");
        int n = sizes.length;
        long pairs = n == 1 ? 1 : (long) n * (onlyHeterotypic ? n - 1 : n + 1) / 2;
        if (maximumPairs < 1 || pairs > maximumPairs)
            throw new IllegalArgumentException("Complete cluster-pair capacity exceeded; no pair subset returned");
        var out = new ArrayList<ExpectedPair>((int) pairs);
        if (n == 1) {
            out.add(new ExpectedPair(0, 0, finite(total * dbr, "single-cluster expectation")));
        } else {
            for (int j = 0; j < n; j++) for (int i = 0; i <= j; i++) {
                if (onlyHeterotypic && i == j) continue;
                double value = ((double) sizes[i] / total) * ((double) sizes[j] / total) * dbr * total;
                // The original upper triangle is doubled; the all-pair path
                // sums both corresponding ordered entries.
                if (i != j) value = onlyHeterotypic ? 2 * value : value + value;
                out.add(new ExpectedPair(i, j, finite(value, "cluster-pair expectation")));
            }
        }
        return List.copyOf(out);
    }

    /** Source sum(diag(p outer p))/sum(p outer p), retaining its denominator. */
    public static double homotypicProportion(long[] sizes, long maximumProducts) {
        long total = clusterTotal(sizes);
        if (maximumProducts < 1 || (long) sizes.length * sizes.length > maximumProducts)
            throw new IllegalArgumentException("Complete homotypic-product capacity exceeded; no cluster subset used");
        double diagonal = 0, all = 0;
        for (int j = 0; j < sizes.length; j++) for (int i = 0; i < sizes.length; i++) {
            double value = ((double) sizes[i] / total) * ((double) sizes[j] / total);
            all += value;
            if (i == j) diagonal += value;
        }
        return finite(diagonal / all, "homotypic proportion");
    }

    /**
     * Original sample-size-weighted global rate. A supplied scalar is returned
     * as-is. A supplied vector must explicitly align with all sample sizes;
     * R's recycling of a misaligned vector is not a supported input contract.
     * A null vector computes each sample's own rate before weighting it.
     */
    public static double globalDoubletRate(long[] observedPerSample,
            double[] suppliedRates, double ratePerThousand) {
        Objects.requireNonNull(observedPerSample, "observedPerSample");
        nonnegative(ratePerThousand, "rate per thousand cells");
        if (suppliedRates != null) {
            for (double rate : suppliedRates) nonnegative(rate, "doublet rate");
            if (suppliedRates.length == 1) return suppliedRates[0];
            if (suppliedRates.length != observedPerSample.length)
                throw new IllegalArgumentException("Explicit rates must align with every declared sample");
        }
        long total = 0;
        double weighted = 0;
        for (int i = 0; i < observedPerSample.length; i++) {
            long n = observedPerSample[i];
            if (n < 0) throw new IllegalArgumentException("Nonnegative observed sample sizes required");
            total = Math.addExact(total, n);
            if (total > Integer.MAX_VALUE) throw new IllegalArgumentException("Qualified complete population exceeds R integer-length profile");
            double rate = suppliedRates == null ? ratePerThousand * n / 1000.0 : suppliedRates[i];
            weighted = finite(weighted + rate * n, "sample-weighted expected count");
        }
        return finite(weighted / total, "global doublet rate");
    }

    public enum ScoreCriterion { KEEP_BELOW, EXCLUDE_ABOVE }

    /**
     * Original classifier comparison after the caller has mapped each source
     * threshold to its row: score strictly greater than threshold. The source
     * diagnostic rates above deliberately use a different, inclusive boundary.
     * Computing this mask does not estimate or recalibrate any threshold.
     */
    public static boolean[] originalDoubletCalls(double[] scores, double[] thresholds) {
        Objects.requireNonNull(scores, "scores");
        Objects.requireNonNull(thresholds, "thresholds");
        if (scores.length != thresholds.length)
            throw new IllegalArgumentException("Explicit threshold for every complete source row required");
        boolean[] called = new boolean[scores.length];
        for (int i = 0; i < scores.length; i++) {
            finite(scores[i], "original doublet score");
            finite(thresholds[i], "original mapped threshold");
            called[i] = scores[i] > thresholds[i];
        }
        return called;
    }

    /**
     * Explicit reported-paper keep mask, with all original scores retained.
     * KEEP_BELOW uses score &lt; threshold; EXCLUDE_ABOVE retains score == threshold.
     * This criterion never replaces the upstream classifier's own labels.
     */
    public static boolean[] keptByDeclaredScore(double[] scores, double threshold,
                                                ScoreCriterion criterion) {
        Objects.requireNonNull(scores, "scores");
        Objects.requireNonNull(criterion, "criterion");
        finite(threshold, "declared score threshold");
        boolean[] kept = new boolean[scores.length];
        for (int i = 0; i < scores.length; i++) {
            finite(scores[i], "original doublet score");
            kept[i] = criterion == ScoreCriterion.KEEP_BELOW
                ? scores[i] < threshold : !(scores[i] > threshold);
        }
        return kept;
    }

    private static long clusterTotal(long[] sizes) {
        Objects.requireNonNull(sizes, "sizes");
        if (sizes.length == 0) throw new IllegalArgumentException("Complete nonempty cluster sizes required");
        long total = 0;
        for (long n : sizes) {
            if (n < 1) throw new IllegalArgumentException("Positive used cluster sizes required; omit unused levels explicitly");
            total = Math.addExact(total, n);
            if (total > Integer.MAX_VALUE) throw new IllegalArgumentException("Qualified complete population exceeds R integer-length profile");
        }
        return total;
    }

    private static void aligned(boolean[] real, double[] scores, double threshold) {
        Objects.requireNonNull(real, "real");
        Objects.requireNonNull(scores, "scores");
        if (real.length != scores.length) throw new IllegalArgumentException("Complete aligned origin and score vectors required");
        finite(threshold, "threshold");
        for (double score : scores) finite(score, "original score");
    }

    private static void nonnegative(double value, String name) {
        finite(value, name);
        if (value < 0) throw new IllegalArgumentException("Nonnegative " + name + " required");
    }

    private static double finite(double value, String name) {
        if (!Double.isFinite(value))
            throw new ArithmeticException("Nonfinite " + name + "; no complete numerical result");
        return value;
    }
}
