/* Copyright (C) 2026 JLinAlg contributors
 * Based on LDSC algorithms, Copyright (C) 2014-2015 Brendan Bulik-Sullivan
 * and Hilary Finucane. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.xwas;

import jdistlib.Normal;

/** Cell-type-specific LDSC on one prepared, SNP-aligned design in genome order. */
public final class LdscSegRegression {
    private LdscSegRegression() { }

    /** Signed coefficient statistic and unadjusted upper-tail probability. */
    public record Test(String name, double coefficient, double se, double z, double p) { }

    /** The regression diagnostics use retained SNP order and include all fitted columns. */
    public record Fit(Test test, int retained, int blocks, double cutoff, StratifiedLdsc.Result regression) { }

    private static void checkName(String name) {
        if (name == null || name.isBlank() || name.chars().anyMatch(Character::isISOControl))
            throw new IllegalArgumentException("Supply a nonblank annotation name without control characters");
    }

    /** Test for a positive conditional coefficient using its jackknife standard error. */
    public static Test test(String name, double coefficient, double se) {
        checkName(name);
        if (!Double.isFinite(coefficient) || !Double.isFinite(se) || se <= 0)
            throw new IllegalArgumentException("Require a finite coefficient and a positive finite standard error");
        double z = coefficient / se;
        if (!Double.isFinite(z))
            throw new IllegalArgumentException("Coefficient divided by standard error exceeds numeric capacity");
        double p = Normal.cumulative(z, 0, 1, false, false);
        if (!(p >= 0 && p <= 1))
            throw new ArithmeticException("Invalid upper-tail probability for " + name);
        return new Test(name, coefficient, se, z, p);
    }

    /**
     * Fit the target in column zero jointly with its controls and baseline annotations.
     * Supply reference counts in the same order. A null intercept estimates the intercept.
     * The LDSC cell_type_specific procedure sets the block count and default chi-square
     * cutoff before outlier removal, then uses fixed initial weights on the retained rows.
     * All supplied rows must be complete, including rows above the cutoff.
     */
    public static Fit fit(String name, double[] z, double[] n, double[] wld, double[][] scores,
                          double[] counts, int requestedBlocks, Double fixedIntercept, Double chisqMax) {
        checkName(name);
        if (z == null || n == null || wld == null || scores == null || counts == null
                || n.length != z.length || wld.length != z.length || scores.length != z.length)
            throw new IllegalArgumentException("Supply matching Z, N, weight LD and score rows plus annotation counts");
        int rows = z.length, k = counts.length, blocks = Math.min(rows, requestedBlocks);
        if (k < 2 || k > StratifiedLdsc.MAXIMUM_ANNOTATIONS || rows > LdscHeritability.MAXIMUM_ROWS
                || (long) rows * k > StratifiedLdsc.MAXIMUM_DESIGN_CELLS)
            throw new IllegalArgumentException("Require a target and baseline within partitioned LDSC design capacity");
        if (blocks < 2 || blocks > LdscHeritability.MAXIMUM_BLOCKS)
            throw new IllegalArgumentException("Require 2 to 10000 jackknife blocks before filtering");
        if (fixedIntercept != null && !Double.isFinite(fixedIntercept))
            throw new IllegalArgumentException("Specify a finite intercept or leave it free");
        if (chisqMax != null && (!Double.isFinite(chisqMax) || chisqMax <= 0))
            throw new IllegalArgumentException("Specify a positive finite chi-square cutoff");
        for (double count : counts)
            if (!Double.isFinite(count) || count <= 0)
                throw new IllegalArgumentException("Require positive finite reference annotation counts");

        double maxN = 0;
        for (int i = 0; i < rows; i++) {
            if (!Double.isFinite(n[i]) || n[i] <= 0 || !Double.isFinite(z[i] * z[i]) || !Double.isFinite(wld[i]))
                throw new IllegalArgumentException("Require positive finite N and finite Z squared and weight LD at row " + (i + 1));
            if (scores[i] == null || scores[i].length != k)
                throw new IllegalArgumentException("Require every annotation score at row " + (i + 1));
            for (double score : scores[i])
                if (!Double.isFinite(score))
                    throw new IllegalArgumentException("Nonfinite annotation score at row " + (i + 1));
            maxN = Math.max(maxN, n[i]);
        }
        double cutoff = chisqMax == null ? Math.max(80, 0.001 * maxN) : chisqMax;
        int retained = 0;
        for (double value : z)
            if (value * value < cutoff) retained++;
        int parameters = k + (fixedIntercept == null ? 1 : 0);
        if (retained < blocks || retained <= parameters)
            throw new IllegalArgumentException("Too few SNPs below the chi-square cutoff for the original blocks and joint model");
        long cells = (long) parameters * (parameters + 1) / 2 + parameters;
        long operations = ((long) retained + (long) blocks * parameters) * parameters * parameters;
        if (blocks * cells > StratifiedLdsc.MAXIMUM_BLOCK_CELLS || operations > StratifiedLdsc.MAXIMUM_GRAM_OPERATIONS)
            throw new IllegalArgumentException("Retained model exceeds partitioned LDSC block or operation capacity");

        double[] chi = new double[retained], sampleSize = new double[retained], weight = new double[retained];
        double[][] design = new double[retained][];
        for (int i = 0, j = 0; i < rows; i++) {
            double value = z[i] * z[i];
            if (value >= cutoff) continue;
            chi[j] = value;
            sampleSize[j] = n[i];
            weight[j] = wld[i];
            design[j] = scores[i]; // StratifiedLdsc takes a defensive copy before scaling.
            j++;
        }
        var regression = StratifiedLdsc.fit(chi, design, weight, sampleSize, counts, blocks, fixedIntercept);
        var target = test(name, regression.estimates()[0], Math.sqrt(regression.covariance()[0][0]));
        return new Fit(target, retained, blocks, cutoff, regression);
    }
}
