/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.jlinalg.genetics.GeneticPrincipalComponents.*;

/**
 * Randomized, mean-imputed PCA for an ordered biallelic marker stream.
 * The Krylov blocks and both thin singular decompositions follow the PLINK 2
 * single-thread algorithm. No sample relationship matrix is formed.
 */
public final class GeneticApproximatePca {
    private GeneticApproximatePca() { }

    /** Fill every fitted dosage in order on every pass. NaN means missing. */
    @FunctionalInterface
    public interface Dosages {
        void read(int marker, double[] destination) throws IOException;
    }

    /** The spectrum is that of the compressed problem. Residuals use the original data. */
    public record Result(Model model, double[] relativeResiduals, int sketchColumns, long work, long bytes) {
        public Result {
            relativeResiduals = relativeResiduals.clone();
        }
        @Override public double[] relativeResiduals() { return relativeResiduals.clone(); }
    }

    /**
     * Fit on precisely the supplied samples. Frequencies must use the counted allele.
     * The caller must provide an immutable, repeatable source. The work limit covers
     * sketch, compression and residual products. The eigen-work limit separately
     * bounds the two thin decompositions by (markers + samples) * sketchColumns^2.
     */
    public static Result fit(List<Marker> markers, List<SampleId> samples, double[] frequencies,
                             Dosages calls, int seed, Options options) throws IOException {
        int m = markers.size(), n = samples.size(), k = options.components();
        Limits cap = options.limits();
        if (options.missingness() != Missingness.MEAN_IMPUTE || seed < 1)
            throw new IllegalArgumentException("Randomized PCA requires mean imputation and a positive seed");
        if (k > n || k > 1000 || n < 2 || m < 1 || n > cap.maximumBasisSamples() || n > cap.maximumSamples()
                || m > cap.maximumVariants() || (long) n * m > cap.maximumInputCells())
            throw new IllegalArgumentException("Reduce randomized PCA samples, markers or components to fit the declared limits");
        int width = 2*k, q = (k+1)*width;
        if (m < q)
            throw new IllegalArgumentException("Randomized PCA requires at least " + q
                    + " markers for " + k + " components. Check the panel or reduce components");
        if ((long)m*q > 0x7effffffL || (long)n*q > 0x7effffffL)
            throw new IllegalArgumentException("Randomized PCA sketch exceeds the matrix indexing limit");
        long work = Math.multiplyExact((long)m*n, 3L*q);
        long svd = ((long)m+n)*q*q;
        // Tall input, SVD copies, left/right vectors, work arrays, weights and residuals.
        long bytes = 8L * (6L*(m+(long)n)*q + 5L*q*q + 4L*(m+(long)n)*k) + 256L*(m+(long)n);
        if (work > cap.maximumPairProducts() || svd > cap.maximumEigenWork())
            throw new IllegalArgumentException("Randomized PCA work limit exceeded. Reduce the panel or components, "
                    + "or review --maximum-quality-products for " + work + " matrix products and " + svd + " SVD work units");
        if (bytes > cap.maximumEstimatedBytes())
            throw new IllegalArgumentException("Randomized PCA storage limit exceeded. Review --maximum-retained-mib "
                    + "and the JVM heap or reduce the panel or components");
        Objects.requireNonNull(calls, "Fitted dosages");
        markers = List.copyOf(markers);
        samples = List.copyOf(samples);
        if (new HashSet<>(samples).size() != n || markers.stream().map(Marker::id).distinct().count() != m)
            throw new IllegalArgumentException("Randomized PCA requires unique marker IDs and sample pairs");
        if (frequencies.length != m) throw new IllegalArgumentException("Check the PCA frequency dimension");
        double[] p = frequencies.clone();
        for (double value : p) if (!(value > 0 && value < 1))
            throw new IllegalArgumentException("Use finite polymorphic counted-allele frequencies for all PCA markers");

        double[][] block = PlinkPcaStart.gaussian(n, width, seed);
        double[][] sketch = new double[m][q];
        double[] row = new double[n];
        int[] observed = new int[n];
        for (int step = 0; step <= k; step++) {
            int offset = width * step;
            double[][] next = step == k ? null : new double[n][width];
            for (int j = 0; j < m; j++) {
                standardized(calls, j, p[j], row, step == 0 ? observed : null);
                // Append X G to the sketch. Only this new block feeds the next iteration.
                for (int i = 0; i < n; i++) add(sketch[j], offset, row[i], block[i], 0, width);
                if (next != null)
                    for (int i = 0; i < n; i++) add(next[i], 0, row[i], sketch[j], offset, width);
            }
            if (step == 0) for (int count : observed) if (count == 0)
                throw new IllegalArgumentException("A fitted PCA sample has no observed calls");
            if (next != null) {
                for (double[] values : next) for (int j = 0; j < width; j++) values[j] *= 1.0 / m;
                block = next;
            }
        }
        double[][] left = decompose(sketch).getU().getData();
        double[][] compressed = new double[n][q];
        for (int j = 0; j < m; j++) {
            standardized(calls, j, p[j], row, null);
            for (int i = 0; i < n; i++) add(compressed[i], 0, row[i], left[j], 0, q);
        }
        var sv = decompose(compressed);
        double[] values = sv.getSingularValues();
        for (int i = 0; i < values.length; i++) {
            values[i] = values[i] * values[i] / m;
            if (!Double.isFinite(values[i])) throw new IllegalArgumentException("Nonfinite randomized PCA spectrum");
        }
        if (!(values[k-1] > values[0] * options.relativeRankTolerance()))
            throw new IllegalArgumentException("Requested randomized PCA rank unavailable. Check the panel or reduce components");
        if (k < values.length && values[k-1] - values[k] <= values[0] * options.relativeBoundaryTolerance())
            throw new IllegalArgumentException("Requested PCs split a tied compressed eigenspace. Review the component count");

        double[][] vectors = sv.getU().getSubMatrix(0, n-1, 0, k-1).getData();
        double ortho = 0;
        for (int c = 0; c < k; c++) {
            int pivot = 0;
            for (int i = 1; i < n; i++)
                if (Math.abs(vectors[i][c]) > Math.abs(vectors[pivot][c])) pivot = i;
            if (vectors[pivot][c] < 0) for (double[] v : vectors) v[c] = -v[c];
            for (int d = 0; d <= c; d++) {
                double dot = 0;
                for (double[] v : vectors) dot += v[c]*v[d];
                ortho = Math.max(ortho, Math.abs(dot - (c == d ? 1 : 0)));
            }
        }
        if (!(ortho <= 8192 * Math.ulp(1.0) * n))
            throw new IllegalArgumentException("Randomized PCA orthogonality check failed");

        // Reapply the complete standardized panel, independent of the compressed matrix.
        double[][] product = new double[n][k], weights = new double[m][k];
        for (int j = 0; j < m; j++) {
            standardized(calls, j, p[j], row, null);
            for (int i = 0; i < n; i++) add(weights[j], 0, row[i], vectors[i], 0, k);
            for (int i = 0; i < n; i++) add(product[i], 0, row[i], weights[j], 0, k);
            for (int c = 0; c < k; c++) {
                weights[j][c] /= m * values[c];
                if (!Double.isFinite(weights[j][c])) throw new IllegalArgumentException("Nonfinite projection coefficient");
            }
        }
        double maximum = 0;
        double[] relative = new double[k];
        for (int c = 0; c < k; c++) {
            double norm = 0, error = 0;
            for (int i = 0; i < n; i++) {
                double diff = product[i][c] / m - values[c] * vectors[i][c];
                maximum = Math.max(maximum, Math.abs(diff));
                error = Math.hypot(error, diff);
                norm = Math.hypot(norm, vectors[i][c]);
            }
            relative[c] = error / (values[c] * norm);
            if (!Double.isFinite(relative[c])) throw new IllegalArgumentException("Nonfinite randomized PCA residual");
        }
        return new Result(new Model(markers, samples, p, options, values, vectors, weights, null, maximum, ortho),
                relative, q, work, bytes);
    }

    private static void standardized(Dosages source, int j, double p, double[] row, int[] observed) throws IOException {
        Arrays.fill(row, Double.NEGATIVE_INFINITY);
        source.read(j, row);
        double mean = 2*p, scale = Math.sqrt(2*p*(1-p));
        int called = 0;
        for (int i = 0; i < row.length; i++) {
            double dosage = row[i];
            if (Double.isNaN(dosage)) {
                row[i] = 0;
            } else {
                if (!(dosage >= 0 && dosage <= 2))
                    throw new IllegalArgumentException("Missing or invalid dosage at marker " + (j+1) + ", sample " + (i+1));
                row[i] = (dosage - mean) / scale;
                if (observed != null) observed[i]++;
                called++;
            }
        }
        if (called == 0) throw new IllegalArgumentException("No observed fitted genotypes for marker " + (j+1));
    }

    private static void add(double[] out, int start, double scale, double[] src, int from, int count) {
        for (int c = 0; c < count; c++) out[start+c] += scale * src[from+c];
    }

    private static SingularValueDecomposition decompose(double[][] a) {
        for (double[] values : a) for (double value : values) if (!Double.isFinite(value))
            throw new IllegalArgumentException("Nonfinite PCA sketch. Review frequencies and component count");
        return new SingularValueDecomposition(new Array2DRowRealMatrix(a, false));
    }
}
