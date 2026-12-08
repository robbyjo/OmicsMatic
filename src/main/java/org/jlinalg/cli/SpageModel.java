/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** Principal-vector alignment and exact cosine-neighbor expression transfer. */
final class SpageModel {
    private SpageModel() {}
    static final int NEIGHBORS = 50;
    static final double MIN_COSINE = 0.3;
    record Fit(double[][] reference, double[][] spatial, double[] cosines, int retained,
               boolean ambiguousPcaBoundary, String referenceSolver, String spatialSolver) {}
    private record Basis(RealMatrix vectors, boolean ambiguous, String solver) {}

    static Fit fit(double[][] rna, double[][] spatial, int factors) throws IOException {
        return fit(rna, spatial, factors, false, new SpageRandomState(0));
    }

    static Fit fit(double[][] rna, double[][] spatial, int factors, boolean full, SpageRandomState random) throws IOException {
        int p = rna[0].length;
        if (factors < 1 || factors > Math.min(p, Math.min(rna.length, spatial.length)))
            throw new IOException("--n-pv must be between 1 and min(shared genes, reference cells, spatial cells) for every fit");
        Basis source = pca(rna, factors, full, random);
        Basis target = pca(spatial, factors, full, random);
        RealMatrix cross = source.vectors.transpose().multiply(target.vectors);
        var paired = new SingularValueDecomposition(cross);
        double[] cosines = paired.getSingularValues();
        int retained = 0;
        while (retained < cosines.length && cosines[retained] > MIN_COSINE) retained++;
        if (retained == 0) throw new IOException("No principal-vector cosine exceeds 0.3. Review the shared panel or --n-pv");
        // PCA loadings are already orthonormal. The retained source projector is
        // invariant to orthonormal basis changes in either selected PCA space.
        double[][] weights = source.vectors.multiply(paired.getU().getSubMatrix(0, factors-1, 0, retained-1)).getData();
        return new Fit(project(rna, weights), project(spatial, weights), cosines, retained,
                source.ambiguous || target.ambiguous, source.solver, target.solver);
    }

    private static Basis pca(double[][] data, int k, boolean full, SpageRandomState random) {
        // sklearn centers even a z-scored input; projections use the original z-scores.
        int n = data.length, p = data[0].length;
        double[] mean = new double[p];
        for (double[] row : data) for (int j = 0; j < p; j++) mean[j] += row[j];
        for (int j = 0; j < p; j++) mean[j] /= n;
        double[][] centered = new double[n][p];
        for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) centered[i][j] = data[i][j] - mean[j];
        var x = new Array2DRowRealMatrix(centered, false);
        boolean randomized = !full && SpageRandomizedPca.selected(n, p, k);
        RealMatrix basis;
        double[] d;
        if (randomized) {
            var fit = SpageRandomizedPca.fit(x, k, random);
            basis = fit.loadings(); d = fit.singularValues();
        } else {
            var svd = new SingularValueDecomposition(x);
            basis = svd.getV().getSubMatrix(0, p-1, 0, k-1); d = svd.getSingularValues();
        }
        double tolerance = Math.ulp(d[0]) * Math.max(n, p);
        boolean ambiguous = (k < d.length && d[k-1] - d[k] <= tolerance) || (k < p && d[k-1] <= tolerance);
        return new Basis(basis, ambiguous, randomized ? "randomized" : "full");
    }

    private static double[][] project(double[][] x, double[][] weights) {
        int k = weights[0].length;
        double[][] result = new double[x.length][k];
        for (int i = 0; i < x.length; i++) {
            double[] row = result[i];
            for (int j = 0; j < weights.length; j++)
                for (int c = 0; c < k; c++) row[c] += x[i][j] * weights[j][c];
            double norm = 0;
            for (double v : row) norm += v*v;
            norm = Math.sqrt(norm);
            if (norm >= 10*Math.ulp(1.0)) for (int c = 0; c < k; c++) row[c] /= norm;
        }
        return result;
    }

    record Transfer(double[] predictions, int eligible, boolean tiedBoundary, boolean undefinedWeights) {}
    private record Neighbor(int index, double distance) {}
    private static final Comparator<Neighbor> ORDER = Comparator.comparingDouble(Neighbor::distance)
            .thenComparingInt(Neighbor::index);

    static Transfer transfer(double[][] source, double[] query, double[][] expression, int[] targets) {
        // Keep one extra neighbor to detect nonunique membership at rank 50.
        var top = new PriorityQueue<Neighbor>(NEIGHBORS + 1, ORDER.reversed());
        for (int i = 0; i < source.length; i++) {
            double dot = 0;
            for (int j = 0; j < query.length; j++) dot += query[j] * source[i][j];
            double distance = Math.max(0, Math.min(2, 1-dot));
            if (top.size() < NEIGHBORS+1) top.add(new Neighbor(i, distance));
            else if (distance < top.element().distance) {top.remove(); top.add(new Neighbor(i, distance));}
        }
        var ordered = top.toArray(Neighbor[]::new);
        Arrays.sort(ordered, ORDER);
        boolean tied = ordered.length > NEIGHBORS && ordered[NEIGHBORS-1].distance < 1 &&
                ordered[NEIGHBORS-1].distance == ordered[NEIGHBORS].distance;
        double sum = 0;
        int count = 0;
        while (count < Math.min(NEIGHBORS, ordered.length) && ordered[count].distance < 1)
            sum += ordered[count++].distance;
        double[] result = new double[targets.length];
        for (int i = 0; i < count; i++) {
            double weight = (1 - ordered[i].distance/sum)/(count-1);
            for (int t = 0; t < targets.length; t++) result[t] += weight * expression[ordered[i].index][targets[t]];
        }
        return new Transfer(result, count, tied, count > 0 && (count == 1 || sum == 0));
    }
}
