/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import org.jlinalg.stats.StatsmodelsInference.Reference;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Unweighted float64 OLS with the default statsmodels pseudoinverse and nonrobust t inference. */
public final class StatsmodelsOls {
    private StatsmodelsOls() {}

    public record Coefficient(double estimate, double standardError, double statistic, double pValue,
                              double lower, double upper) {}
    public record Fit(Coefficient[] coefficients, int rank, int solveRank, int dfModel, int dfResidual,
                      double scale, double sumSquaredResiduals, double rSquared, boolean illConditioned) {}

    public static Fit fit(double[][] design, double[] response) {
        if (design == null || response == null || design.length != response.length || design.length == 0
                || design[0] == null || design[0].length == 0) {
            throw new IllegalArgumentException("Supply a nonempty design matrix and one response per row");
        }
        int n = response.length;
        int p = design[0].length;
        for (int i = 0; i < n; i++) {
            if (design[i] == null || design[i].length != p || !Double.isFinite(response[i])) {
                throw new IllegalArgumentException("Invalid design dimensions or nonfinite response at row " + (i + 1));
            }
            for (double v : design[i]) {
                if (!Double.isFinite(v)) throw new IllegalArgumentException("Nonfinite predictor at row " + (i + 1));
            }
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(design, false));
        var u = svd.getU().getData();
        var v = svd.getV().getData();
        double[] singular = svd.getSingularValues();
        // statsmodels takes the rank of diag(s), independently of the cutoff in pinv_extended.
        int solveRank = rank(singular, 1e-15);
        int fitRank = rank(singular, singular.length * Math.ulp(1.0));
        boolean constant = hasConstant(design, singular);
        double[] beta = new double[p];
        double[] varianceFactor = new double[p];
        for (int j = 0; j < p; j++) {
            double[] loadings = new double[solveRank];
            for (int k = 0; k < solveRank; k++) loadings[k] = v[j][k] / singular[k];
            for (int i = 0; i < n; i++) {
                double inverse = 0;
                for (int k = 0; k < solveRank; k++) inverse += loadings[k] * u[i][k];
                beta[j] += inverse * response[i];
                varianceFactor[j] += inverse * inverse;
            }
        }

        int dfResidual = n - fitRank;
        double ssr = 0;
        double tss = 0;
        double center = constant ? Arrays.stream(response).average().orElseThrow() : 0;
        for (int i = 0; i < n; i++) {
            double fitted = 0;
            for (int j = 0; j < p; j++) fitted += design[i][j] * beta[j];
            double residual = response[i] - fitted;
            ssr += residual * residual;
            double deviation = response[i] - center;
            tss += deviation * deviation;
        }
        double scale = ssr / dfResidual;
        double critical = StatsmodelsInference.critical95(Reference.STUDENT_T, dfResidual);
        var coefficients = new Coefficient[p];
        for (int j = 0; j < p; j++) {
            double se = Math.sqrt(varianceFactor[j] * scale);
            double t = beta[j] / se;
            double prob = StatsmodelsInference.probability(t, Reference.STUDENT_T, dfResidual);
            coefficients[j] = new Coefficient(beta[j], se, t, prob, beta[j] - critical * se, beta[j] + critical * se);
        }
        boolean ill = solveRank > 1 && singular[solveRank - 1] <= singular[0] * Math.sqrt(Math.ulp(1.0));
        return new Fit(coefficients, fitRank, solveRank, fitRank - (constant ? 1 : 0), dfResidual,
                scale, ssr, 1 - ssr / tss, ill);
    }

    private static int rank(double[] singular, double relativeCutoff) {
        int result = 0;
        while (result < singular.length && singular[result] > singular[0] * relativeCutoff) result++;
        return result;
    }

    private static boolean hasConstant(double[][] x, double[] originalSingular) {
        for (int j = 0; j < x[0].length; j++) {
            double value = x[0][j];
            if (value == 0) continue;
            boolean equal = true;
            for (int i = 1; i < x.length; i++) {
                if (x[i][j] != value) { equal = false; break; }
            }
            if (equal) return true;
        }
        // Indicator columns can span a constant even when none is constant on its own.
        int p = x[0].length;
        var augmented = new double[x.length][p + 1];
        for (int i = 0; i < x.length; i++) {
            augmented[i][0] = 1;
            System.arraycopy(x[i], 0, augmented[i], 1, p);
        }
        var withConstant = new SingularValueDecomposition(new Array2DRowRealMatrix(augmented, false));
        double eps = Math.ulp(1.0);
        return rank(originalSingular, Math.max(x.length, p) * eps)
                == rank(withConstant.getSingularValues(), Math.max(x.length, p + 1) * eps);
    }
}
