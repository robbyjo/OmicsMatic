/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import org.jlinalg.xwas.LdscLiability;

/**
 * Single-annotation multivariate LD score regression following GenomicSEM ldsc.R
 * (da95d43). Each pair supplies its own genome-ordered marker set. Block
 * ordinals align across regressions for joint sampling covariance estimation.
 */
public final class MultivariateLdsc {
    private MultivariateLdsc() {}

    /** Sign is +1 or -1 relative to a shared allele orientation, 0 for excluded rows. */
    public record Trait(String name, double[] z, double[] n, byte[] sign, LdscLiability scale) {}
    public record Block(int first, int last, int count, double delete, double deleteIntercept) {}
    public record Pair(int i, int j, int count, int flips, double meanN, double meanProduct,
                       double observed, double intercept, double interceptSe, Block[] blocks) {}
    /** Pairs in upper-row order, equivalently lower-column order. */
    public record Fit(List<Pair> pairs, double[][] s, double[][] v, double[][] intercept,
                      double[][] standardizedS, double[][] standardizedV, int commonSnps) {}

    public static int blockCount(int traits, int requested) {
        if (traits < 2 || traits > 64 || requested < 2 || requested > 10000)
            throw new IllegalArgumentException("Use 2 to 64 traits and 2 to 10000 blocks");
        return traits > 18 ? (traits + 1) * (traits + 2) / 2 + 1 : requested;
    }

    /**
     * @param ld raw L2 scores, including any scores below the weighting floor
     * @param weightLd LD scores for the overcounting correction
     * @param m reference number of variants across selected chromosomes
     * @param common restrict all regressions to the same markers after per-trait QC
     */
    public static Fit fit(double[] ld, double[] weightLd, long m, List<Trait> traits,
                          int requested, boolean common, boolean stand) {
        int p = traits.size(), b = blockCount(p, requested), q = p * (p + 1) / 2;
        if (m <= 0 || ld.length != weightLd.length) throw new IllegalArgumentException("Check M and LD panel lengths");
        boolean[] shared = new boolean[ld.length];
        Arrays.fill(shared, true);
        for (int k = 0; k < ld.length; k++) {
            finite(ld[k]);
            finite(weightLd[k]);
        }
        Set<String> names = new HashSet<>();
        for (Trait t : traits) {
            if (t.z.length != ld.length || t.n.length != ld.length || t.sign.length != ld.length
                    || t.scale == null || t.name == null || !names.add(t.name))
                throw new IllegalArgumentException("Require aligned trait data, unique names and trait scales");
            for (int k = 0; k < ld.length; k++) {
                if (t.sign[k] == 0) shared[k] = false;
                else if (Math.abs(t.sign[k]) != 1 || !Double.isFinite(t.z[k]) || !(t.n[k] > 0 && Double.isFinite(t.n[k])))
                    throw new IllegalArgumentException("Invalid orientation, Z or sample size for " + t.name);
            }
        }
        int overlap = 0;
        for (boolean x : shared) if (x) overlap++;
        var pairs = new ArrayList<Pair>(q);
        double[][] s = new double[p][p], intercept = new double[p][p], centered = new double[q][b];
        int[] indices = new int[ld.length];
        for (int i = 0; i < p; i++) for (int j = i; j < p; j++) {
            Trait x = traits.get(i), y = traits.get(j);
            Pair pair;
            try {
                pair = regress(i, j, x, y, ld, weightLd, m, common ? shared : null, indices, b);
            } catch (IllegalArgumentException ex) {
                throw new IllegalArgumentException(x.name + ":" + y.name + ". " + ex.getMessage(), ex);
            }
            double scale = x.scale.covarianceFactor(y.scale);
            s[i][j] = s[j][i] = finite(pair.observed * scale);
            intercept[i][j] = intercept[j][i] = pair.intercept;
            double[] column = centered[pairs.size()];
            for (int r = 0; r < b; r++) column[r] = pair.blocks[r].delete;
            center(column, scale);
            pairs.add(pair);
        }
        double[][] v = new double[q][q];
        for (int a = 0; a < q; a++) for (int c = 0; c <= a; c++)
            v[a][c] = v[c][a] = covariance(centered[a], centered[c]);
        double[][] corr = null, corrV = null;
        if (stand) {
            corr = new double[p][p];
            corrV = new double[q][q];
            double[] scale = new double[q];
            for (int i = 0; i < p; i++)
                if (s[i][i] <= 0) throw new IllegalArgumentException("Nonpositive heritability for " + traits.get(i).name
                        + ". Standardization is undefined. Use --stand false to inspect unstandardized estimates");
            for (int a = 0; a < q; a++) {
                Pair pair = pairs.get(a);
                int i = pair.i, j = pair.j;
                scale[a] = finite((1 / Math.sqrt(s[i][i])) / Math.sqrt(s[j][j]));
                corr[i][j] = corr[j][i] = finite(s[i][j] * scale[a]);
                for (int c = 0; c <= a; c++)
                    corrV[a][c] = corrV[c][a] = finite(v[a][c] * scale[a] * scale[c]);
            }
        }
        return new Fit(List.copyOf(pairs), s, v, intercept, corr, corrV, overlap);
    }

    private static double finite(double d) {
        if (!Double.isFinite(d)) throw new IllegalArgumentException("Nonfinite value. Check LD scores and summary scales");
        return d;
    }

    private static void center(double[] x, double scale) {
        double mean = Arrays.stream(x).average().orElseThrow();
        for (int r = 0; r < x.length; r++) x[r] = finite((x[r] - mean) * scale);
    }

    // Centered pseudovalues equal -(B-1) times the centered delete estimates.
    private static double covariance(double[] x, double[] y) {
        double sum = 0;
        for (int r = 0; r < x.length; r++) sum += x[r] * y[r];
        return finite(sum * ((x.length - 1.0) / x.length));
    }

    private static final class Moments {
        double chi, n, ldN;
        void add(Trait t, int k, double l) {
            chi += t.z[k] * t.z[k];
            n += t.n[k];
            ldN += t.n[k] * l;
        }
        double initial(int count, long m) {
            if (ldN == 0) throw new IllegalArgumentException("Zero sample-weighted LD sum");
            return Math.max(0, Math.min(1, finite(m * (chi - count) / ldN))) / m;
        }
    }

    private record Line(double slope, double intercept) {}
    private static final class Cross {
        double w, x, xx, y, xy;
        void add(double ld, double z, double weight) {
            w += weight;
            x += weight * ld;
            xx += weight * ld * ld;
            y += weight * z;
            xy += weight * ld * z;
        }
        void add(Cross other) {
            w += other.w;
            x += other.x;
            xx += other.xx;
            y += other.y;
            xy += other.xy;
        }
        Line solveWithout(Cross drop) {
            double a = xx - drop.xx, b = x - drop.x, d = w - drop.w;
            double u = xy - drop.xy, v = y - drop.y;
            double det = a * d - b * b;
            double norm = Math.max(a, d) + Math.abs(b);
            if (!(det > Math.ulp(1.0) * norm * norm && a > 0 && d > 0))
                throw new IllegalArgumentException("Singular LD regression. Check score variation in all retained blocks");
            return new Line(finite((u*d - v*b) / det), finite((v*a - u*b) / det));
        }
    }

    private static Pair regress(int i, int j, Trait x, Trait y, double[] ld, double[] weightLd,
                                long m, boolean[] shared, int[] indices, int b) {
        int count = 0, flips = 0;
        var left = new Moments();
        var right = new Moments();
        for (int k = 0; k < ld.length; k++) {
            if (x.sign[k] == 0 || y.sign[k] == 0 || (shared != null && !shared[k])) continue;
            indices[count++] = k;
            if (x.sign[k] != y.sign[k]) flips++;
            left.add(x, k, ld[k]);
            right.add(y, k, ld[k]);
        }
        if (count <= b)
            throw new IllegalArgumentException(count + " usable SNPs. Supply more SNPs than the " + b + " blocks");
        double hx = left.initial(count, m), hy = right.initial(count, m);
        double meanN = finite(Math.sqrt((left.n / count) * (right.n / count)));
        double multiplier = finite(m / meanN);
        Cross total = new Cross();
        Cross[] blocks = new Cross[b];
        int[] starts = new int[b + 1];
        double step = (count - 1.0) / b;
        double product = 0;
        for (int r = 0; r < b; r++) {
            // R floor(seq(1, n, length.out=B+1)), with the last SNP in block B.
            int end = r == b - 1 ? count : (int) Math.floor(1.0 + (r + 1) * step) - 1;
            if (end <= starts[r]) throw new IllegalArgumentException("Empty jackknife block");
            starts[r + 1] = end;
            Cross block = blocks[r] = new Cross();
            for (int h = starts[r]; h < end; h++) {
                int k = indices[h];
                double z = x.z[k] * y.z[k] * x.sign[k] * y.sign[k];
                double l = Math.max(1, ld[k]);
                // Common weight normalizers cancel in the full and delete fits.
                double w = 1 / (1 + hx * x.n[k] * l);
                if (i != j) w += 1 / (1 + hy * y.n[k] * l);
                block.add(ld[k], z, w * w / Math.max(1, weightLd[k]));
                product += z;
            }
            total.add(block);
        }
        Line full = total.solveWithout(new Cross());
        Block[] deletions = new Block[b];
        double[] intercepts = new double[b];
        for (int r = 0; r < b; r++) {
            Line line = total.solveWithout(blocks[r]);
            intercepts[r] = line.intercept;
            deletions[r] = new Block(indices[starts[r]], indices[starts[r+1]-1], starts[r+1]-starts[r],
                    finite(line.slope * multiplier), line.intercept);
        }
        center(intercepts, 1);
        return new Pair(i, j, count, flips, meanN, finite(product / count), finite(full.slope * multiplier),
                full.intercept, Math.sqrt(covariance(intercepts, intercepts)), deletions);
    }
}
