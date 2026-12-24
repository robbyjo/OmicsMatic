/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.Map;
import static org.jlinalg.cli.RegenieRidge.*;

/** REGENIE 4.1.3 binary prediction with default shrinkage grids and complete samples. */
final class RegenieBtFit {
    private RegenieBtFit() {}
    static final int LOO_THRESHOLD = 5000;

    // Only the level-zero response is projected. Logistic models always see raw case labels.
    static void prepare(double[] y, List<double[]> basis, int folds, boolean loo,
                        Map<String,Object> manifest) throws IOException {
        int cases = 0;
        for (double value : y) {
            if (value == 1) cases++;
            else if (value != 0) throw new IOException("Invalid case coding. Verify --binary-coding");
        }
        int n = y.length;
        if (cases < 10 || cases == n)
            throw new IOException("Require at least 10 complete cases and one control. Verify coding and exclusions");
        if (!loo) {
            for (int f = 0; f < folds; f++) {
                int begin = boundary(n, folds, f), end = boundary(n, folds, f + 1);
                double p = 0;
                for (int i = begin; i < end; i++) p += y[i];
                p /= end - begin;
                if (p * (1 - p) < 1e-6)
                    throw new IOException("Insufficient case or control variation in fold " + (f + 1)
                            + ". Reduce --folds and check FAM order");
            }
        }
        RegenieQt.project(y, basis);
        RegenieQt.project(y, basis);
        int df = n - basis.size();
        double sd = Math.sqrt(RegenieQt.dot(y, y) / df);
        if (!(sd >= 1e-6) || !Double.isFinite(sd))
            throw new IOException("No stable residual variation in case status. Check covariates for separation");
        for (int i = 0; i < n; i++) y[i] /= sd;
        manifest.put("cases", cases);
        manifest.put("controls", n - cases);
        manifest.put("residual_df", df);
        manifest.put("phenotype_scale", sd);
        manifest.put("cross_validation", loo ? "leave-one-out" : "k-fold");
    }

    static Result combine(double[][] x, int[] chrom, double[] y, List<double[]> basis,
                          int folds, boolean loo) throws IOException {
        var baseline = new RegenieLogisticRidge(basis.toArray(double[][]::new), y, new double[y.length], 0, 0);
        double[] offset = baseline.nullOffset();
        int fits = loo ? 1 : folds;
        double[][][] weights = new double[fits][GRID_SIZE][];
        double[] loss = new double[GRID_SIZE], lambda = new double[GRID_SIZE];
        for (int g = 0; g < GRID_SIZE; g++)
            lambda[g] = penalty(x.length, g) * (3 / (Math.PI * Math.PI));
        for (int f = 0; f < fits; f++) {
            int begin = loo ? 0 : boundary(y.length, folds, f);
            int end = loo ? 0 : boundary(y.length, folds, f + 1);
            var model = new RegenieLogisticRidge(x, y, offset, begin, end);
            double[] beta = new double[x.length];
            for (int g = 0; g < GRID_SIZE; g++) {
                model.fit(beta, lambda[g]);
                loss[g] += model.predict(beta, lambda[g], null, chrom);
                if (!loo) weights[f][g] = beta.clone();
            }
        }
        int best = 0;
        for (int g = 0; g < GRID_SIZE; g++) {
            if (!Double.isFinite(loss[g])) throw new IOException("Nonfinite held-out logistic loss");
            if (loss[g] < loss[best]) best = g;
        }
        Candidate[] candidates = new Candidate[GRID_SIZE];
        for (int g = 0; g < GRID_SIZE; g++)
            candidates[g] = new Candidate(h2(g), lambda[g], loss[g] / y.length, g == best);

        double[][] contributions = new double[23][y.length];
        if (loo) {
            // The selected penalty is fitted again from zero before the influence correction.
            var selected = new RegenieLogisticRidge(x, y, offset, 0, 0);
            double[] beta = new double[x.length];
            selected.fit(beta, lambda[best]);
            selected.predict(beta, lambda[best], contributions, chrom);
        } else {
            for (int f = 0; f < folds; f++) {
                int begin = boundary(y.length, folds, f), end = boundary(y.length, folds, f + 1);
                for (int j = 0; j < x.length; j++) {
                    double[] target = contributions[chrom[j] - 1];
                    for (int i = begin; i < end; i++) target[i] += x[j][i] * weights[f][best][j];
                }
            }
        }
        return new Result(excludeChromosome(contributions), candidates);
    }
}
