/* SPDX-License-Identifier: GPL-3.0-or-later
 * Scalar-prior calculations following coloc 6.0.3 (Chris Wallace).
 * See docs/literature/coloc-susie.md for the numerical conventions.
 */
package org.jlinalg.coloc;

import java.util.*;

/**
 * Compare complete, variant-only SuSiE credible-effect log Bayes factors.
 * Uses the coloc 6.0.3 log-difference for H3. For stable enumeration of
 * distinct configurations and variant-specific priors see {@link ColocSusie}.
 */
public final class ColocSusiePairs {
    private ColocSusiePairs() {}

    /** Effect IDs are zero-based. Arrays belong to the caller. */
    public record Comparison(int firstEffect, int secondEffect, double firstOverlap, double secondOverlap,
                             double[] hypotheses, double[] conditional) {}
    /** Each conditional distribution is in the shared variant order of trait one. */
    public record Result(List<String> variants, List<Comparison> pairs, int trimmed) {}

    private record Signal(int effect, double overlap, double[] values, double sum) {}

    /** Apply scalar priors to every retained combination of credible effects. */
    public static Result analyze(ColocSusieInput first, ColocSusieInput second, ColocOptions options) {
        return calculate(first, second, options, false);
    }

    /**
     * Scalar per-variant priors for mutually exclusive trait-one only,
     * trait-two only and shared association, as used by P219.
     * The coloc 6.0.3 scalar BF combination uses these priors unchanged.
     */
    public static Result analyzeExclusive(ColocSusieInput first, ColocSusieInput second, ColocOptions options) {
        return calculate(first, second, options, true);
    }

    private static Result calculate(ColocSusieInput first, ColocSusieInput second, ColocOptions options,
                                    boolean exclusive) {
        if (first == null || second == null || options == null)
            throw new IllegalArgumentException("Supply two fits and colocalization priors");
        if (options.rawTrait1PriorWeights() != null || options.rawTrait2PriorWeights() != null)
            throw new IllegalArgumentException("Use scalar priors for the coloc.susie batch model");
        if (exclusive) {
            if (options.trait1Prior() + options.trait2Prior() + options.sharedPrior() >= 1)
                throw new IllegalArgumentException("Exclusive priors must sum to less than one");
        } else if (options.trait1Prior() * first.variants() >= 1 || options.trait2Prior() * second.variants() >= 1
                || options.sharedPrior() > Math.min(options.trait1Prior(), options.trait2Prior()))
            throw new IllegalArgumentException("Require marginal prior times full SNP count below one "
                    + "and shared prior no greater than either marginal prior");
        Map<String,Integer> positions = new HashMap<>();
        for (int j = 0; j < second.variants(); j++) positions.put(second.variantNames().get(j), j);
        var names = new ArrayList<String>();
        int n = Math.min(first.variants(), second.variants());
        int[] a = new int[n], b = new int[n];
        for (int i = 0; i < first.variants(); i++) {
            String name = first.variantNames().get(i);
            Integer j = positions.get(name);
            if (j != null) {
                a[names.size()] = i;
                b[names.size()] = j;
                names.add(name);
            }
        }
        n = names.size();
        if (n < 2) throw new IllegalArgumentException("Fewer than two shared SNPs. Check coverage and IDs.");
        double cutoff = options.trimByPosterior() ? options.minimumPosteriorOverlap() : 0;
        var left = signals(first, a, n, cutoff);
        var right = signals(second, b, n, cutoff);
        long retained = (long)left.size() * right.size();
        long total = (long)first.signals() * second.signals();
        Runtime runtime = Runtime.getRuntime();
        long available = runtime.maxMemory() - (runtime.totalMemory() - runtime.freeMemory());
        if (total > Integer.MAX_VALUE || retained * (192L + 8L * n) > available)
            throw new IllegalArgumentException("Too many joint posterior values. Check region size and Java heap");
        var pairs = new ArrayList<Comparison>((int)retained);
        // expand.grid(i, j) varies the first effect fastest.
        for (Signal y : right) for (Signal x : left) pairs.add(combine(x, y, options));
        return new Result(List.copyOf(names), List.copyOf(pairs), (int)(total - retained));
    }

    private static List<Signal> signals(ColocSusieInput input, int[] index, int n, double cutoff) {
        double[] bf = input.rawLogBayesFactors();
        var kept = new ArrayList<Signal>();
        for (int k = 0; k < input.signals(); k++) {
            int start = k * input.variants();
            double max = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < input.variants(); j++) {
                double v = bf[start + j];
                if (!Double.isFinite(v)) throw new IllegalArgumentException("Use finite per-variant log Bayes factors");
                max = Math.max(max, v);
            }
            double[] common = new double[n];
            for (int j = 0; j < n; j++) common[j] = bf[start + index[j]];
            // Scalar priors cancel in the ratio. Keep the full row in the denominator,
            // including all SNPs outside this trait's credible set and the intersection.
            double overlap = 1;
            if (n < input.variants()) {
                double whole = expSum(bf, start, input.variants(), max);
                overlap = Math.min(1, expSum(common, 0, n, max) / whole);
            }
            if (overlap >= cutoff)
                kept.add(new Signal(input.rawEffectIndices()[k], overlap, common, logSum(common)));
        }
        return kept;
    }

    private static Comparison combine(Signal x, Signal y, ColocOptions options) {
        double[] conditional = new double[x.values.length];
        for (int j = 0; j < conditional.length; j++) conditional[j] = x.values[j] + y.values[j];
        double shared = logSum(conditional);
        double product = x.sum + y.sum;
        // Reproduce coloc's cancellation rule. For highly concentrated evidence
        // identical rounded sums imply zero H3, even for nonzero mathematical support.
        double upper = Math.max(product, shared);
        double distinct = upper + Math.log(Math.max(0, Math.exp(product - upper) - Math.exp(shared - upper)));
        double a = Math.log(options.trait1Prior()), b = Math.log(options.trait2Prior());
        double[] h = {0, a + x.sum, b + y.sum, a + b + distinct, Math.log(options.sharedPrior()) + shared};
        normalize(h, logSum(h));
        normalize(conditional, shared);
        return new Comparison(x.effect, y.effect, x.overlap, y.overlap, h, conditional);
    }

    private static double expSum(double[] values, int start, int count, double max) {
        double sum = 0, correction = 0;
        for (int i = start; i < start + count; i++) {
            double term = Math.exp(values[i] - max) - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        return sum;
    }

    private static double logSum(double[] values) {
        double max = Double.NEGATIVE_INFINITY;
        for (double v : values) max = Math.max(max, v);
        return max + Math.log(expSum(values, 0, values.length, max));
    }

    private static void normalize(double[] values, double logTotal) {
        double sum = 0;
        for (int j = 0; j < values.length; j++) {
            values[j] = Math.exp(values[j] - logTotal);
            sum += values[j];
        }
        if (!Double.isFinite(sum) || Math.abs(sum - 1) > 1e-8)
            throw new IllegalArgumentException("Undefined posterior. Check log Bayes factors and priors");
    }
}
