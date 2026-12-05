package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import org.apache.commons.math3.analysis.solvers.BrentSolver;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Single-kernel variance component scores for one phenotype, following SEAK 0.4.3. */
final class SeakNativeStatistics {
    record Result(double statistic, double[] eigenvalues, double pvalue, String method,
                  double beta, double variance, List<String> warnings) { }
    private record Tail(double p, String method) { }

    private SeakNativeStatistics() { }

    static Result test(double[] y, double[][] x, double[][] g1, double[][] g2, boolean binary, String method) {
        return fit(y, x, binary).test(g1, g2, method);
    }

    static NullModel fit(double[] y, double[][] x, boolean binary) {
        int n = y.length;
        if (n == 0) {
            throw new IllegalArgumentException("Supply at least one complete sample");
        }
        check(y);
        RealMatrix design = designMatrix(x, n);
        if (n <= design.getColumnDimension()) {
            throw new IllegalArgumentException("The null design needs more complete samples than covariate columns");
        }
        RealVector phenotype = new ArrayRealVector(y, false);
        if (binary) {
            double[] predicted = logistic(design, y);
            double[] weight = new double[n];
            for (int i = 0; i < n; i++) {
                weight[i] = Math.sqrt(predicted[i] * (1 - predicted[i]));
            }
            RealMatrix weightedDesign = weightRows(design, weight);
            return new NullModel(weightedDesign, pseudoInverse(weightedDesign), weight,
                    phenotype.subtract(new ArrayRealVector(predicted, false)), 1);
        }
        RealMatrix inverse = pseudoInverse(design);
        RealVector residual = phenotype.subtract(design.operate(inverse.operate(phenotype)));
        double scale = residual.dotProduct(residual) / (n - design.getColumnDimension());
        if (!(scale > 0 && Double.isFinite(scale))) {
            throw new IllegalArgumentException("The quantitative null has zero or nonfinite residual variance. Review phenotype and covariate columns.");
        }
        return new NullModel(design, inverse, null, residual, scale);
    }

    static final class NullModel {
        private final RealMatrix design;
        private final RealMatrix inverse;
        private final double[] binaryWeights;
        private final RealVector residual;
        private final double scale;

        private NullModel(RealMatrix design, RealMatrix inverse, double[] binaryWeights, RealVector residual, double scale) {
            this.design = design;
            this.inverse = inverse;
            this.binaryWeights = binaryWeights;
            this.residual = residual;
            this.scale = scale;
        }

        Result test(double[][] g1, double[][] g2, String method) {
            if (!(method.equals("auto") || method.equals("davies") || method.equals("saddle"))) {
                throw new IllegalArgumentException("Select auto, davies or saddle");
            }
            if (binaryWeights != null && g2 != null) {
                throw new IllegalArgumentException("SEAK 0.4.3 does not implement binary G2 conditioning. Use fixed covariates for the study design.");
            }
            int n = design.getRowDimension();
            RealMatrix tested = matrix(g1, n);
            RealMatrix projectedTest = project(binaryWeights == null ? tested : weightRows(tested, binaryWeights), design, inverse);
            RealMatrix gram;
            List<String> warnings = new ArrayList<>();
            double beta = Double.NaN, variance = Double.NaN;
            if (binaryWeights == null && tested.getColumnDimension() == 1 && g2 == null) {
                RealVector raw = tested.getColumnVector(0), adjusted = projectedTest.getColumnVector(0);
                double denom = raw.dotProduct(adjusted);
                beta = raw.dotProduct(residual) / denom;
                RealVector altResidual = residual.subtract(adjusted.mapMultiply(beta));
                variance = altResidual.dotProduct(altResidual) / (n - design.getColumnDimension() - 1) / denom;
                if (!Double.isFinite(beta) || !Double.isFinite(variance)) {
                    warnings.add("The original single-column coefficient or its variance is undefined. Inspect variation and residual degrees of freedom.");
                }
            }
            RealVector score = tested.preMultiply(residual);
            if (g2 == null) {
                boolean featureSpace = tested.getColumnDimension() < n || (binaryWeights != null && tested.getColumnDimension() == n);
                gram = featureSpace ? projectedTest.transpose().multiply(projectedTest)
                        : projectedTest.multiply(projectedTest.transpose());
            } else {
                RealMatrix conditioning = matrix(g2, n);
                RealMatrix projectedCondition = project(conditioning, design, inverse);
                RealMatrix cross = projectedTest.transpose().multiply(projectedCondition);
                RealMatrix conditionGram = projectedCondition.transpose().multiply(projectedCondition);
                var solver = new LUDecomposition(conditionGram, Double.MIN_VALUE).getSolver();
                RealMatrix inverse;
                if (solver.isNonSingular()) {
                    inverse = solver.getInverse();
                } else {
                    inverse = pseudoInverse(conditionGram);
                    warnings.add("Singular G2 covariance. SEAK uses the Moore–Penrose inverse. Review redundant conditioning columns and interpret the conditional score with care.");
                }
                RealMatrix predicted = cross.multiply(inverse);
                score = score.subtract(predicted.operate(conditioning.preMultiply(residual)));
                gram = projectedTest.transpose().multiply(projectedTest).subtract(predicted.multiply(cross.transpose()));
            }
            double statistic = score.dotProduct(score) / (2 * scale * scale);
            if (!Double.isFinite(statistic)) {
                throw new IllegalArgumentException("The score statistic is nonfinite. Check scaling, covariates and residual variance.");
            }
            gram = gram.scalarMultiply(0.5 / scale);
            for (int row = 0; row < gram.getRowDimension(); row++) {
                for (int column = 0; column <= row; column++) {
                    double value = gram.getEntry(row, column);
                    if (!Double.isFinite(value)) {
                        throw new IllegalArgumentException("Nonfinite score covariance. Inspect input magnitudes and conditioning.");
                    }
                    // scipy.linalg.eigh defaults to its lower triangle.
                    gram.setEntry(column, row, value);
                }
            }
            double[] eigen = new EigenDecomposition(gram).getRealEigenvalues();
            Arrays.sort(eigen);
            check(eigen);
            Tail tail = tail(statistic, eigen, method, warnings);
            return new Result(statistic, eigen, tail.p(), tail.method(), beta, variance, List.copyOf(warnings));
        }

    }

    private static void check(double[] values) {
        for (double value : values) {
            if (!Double.isFinite(value)) {
                throw new IllegalArgumentException("SEAK needs finite values in every retained input and covariance column.");
            }
        }
    }

    private static RealMatrix matrix(double[][] rows, int n) {
        if (rows == null || rows.length != n || rows[0] == null || rows[0].length == 0) {
            throw new IllegalArgumentException("Supply an aligned nonempty feature matrix");
        }
        int columns = rows[0].length;
        for (double[] row : rows) {
            if (row == null || row.length != columns) {
                throw new IllegalArgumentException("Ragged feature matrix");
            }
            check(row);
        }
        return new Array2DRowRealMatrix(rows, false);
    }

    private static RealMatrix designMatrix(double[][] x, int n) {
        if (x != null && x.length != n) {
            throw new IllegalArgumentException("Covariate and phenotype rows must agree");
        }
        if (x != null && x[0] == null) {
            throw new IllegalArgumentException("Ragged covariate matrix");
        }
        int columns = x == null ? 0 : x[0].length;
        if (columns > 0) {
            RealMatrix original = matrix(x, n);
            for (int j = 0; j < columns; j++) {
                boolean constant = x[0][j] != 0;
                for (int i = 1; constant && i < n; i++) {
                    constant = x[i][j] == x[0][j];
                }
                if (constant) {
                    return original;
                }
            }
        }
        double[][] result = new double[n][columns + 1];
        for (int i = 0; i < n; i++) {
            result[i][0] = 1;
            if (x != null) {
                if (x[i] == null || x[i].length != columns) {
                    throw new IllegalArgumentException("Ragged covariate matrix");
                }
                System.arraycopy(x[i], 0, result[i], 1, columns);
            }
        }
        return new Array2DRowRealMatrix(result, false);
    }

    /** NumPy pinv uses rcond=1e-15 relative to the largest singular value. */
    private static RealMatrix pseudoInverse(RealMatrix a) {
        var svd = new SingularValueDecomposition(a);
        double[] values = svd.getSingularValues();
        RealMatrix v = svd.getV().copy();
        for (int j = 0; j < values.length; j++) {
            double factor = values[j] > 1e-15 * values[0] ? 1 / values[j] : 0;
            for (int i = 0; i < v.getRowDimension(); i++) {
                v.multiplyEntry(i, j, factor);
            }
        }
        return v.multiply(svd.getUT());
    }

    private static RealMatrix weightRows(RealMatrix matrix, double[] factors) {
        double[][] a = matrix.getData();
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < a[i].length; j++) {
                a[i][j] *= factors[i];
            }
        }
        return new Array2DRowRealMatrix(a, false);
    }

    private static RealMatrix project(RealMatrix values, RealMatrix x, RealMatrix inverse) {
        return values.subtract(x.multiply(inverse.multiply(values)));
    }

    /** statsmodels Logit.fit default Newton steps from zero, normalized Hessian, 35 iterations. */
    private static double[] logistic(RealMatrix x, double[] y) {
        boolean one = false, zero = false;
        for (double outcome : y) {
            if (outcome == 0) {
                zero = true;
            } else if (outcome == 1) {
                one = true;
            } else {
                throw new IllegalArgumentException("Use binary outcomes coded 0 and 1");
            }
        }
        if (!(zero && one)) {
            throw new IllegalArgumentException("Binary outcomes must include both 0 and 1");
        }
        if (new SingularValueDecomposition(x).getRank() < x.getColumnDimension()) {
            throw new IllegalArgumentException("The binary null design is rank deficient. Remove redundant covariates.");
        }
        double[] coefficients = new double[x.getColumnDimension()];
        double[] predicted = new double[y.length];
        Arrays.fill(predicted, 0.5);
        for (int iteration = 0; iteration < 35; iteration++) {
            double[] residual = new double[y.length], weights = new double[y.length];
            for (int i = 0; i < y.length; i++) {
                residual[i] = y[i] - predicted[i];
                weights[i] = predicted[i] * (1 - predicted[i]);
            }
            RealMatrix hessian = x.transpose().multiply(weightRows(x, weights)).scalarMultiply(1.0 / y.length);
            for (int j = 0; j < coefficients.length; j++) {
                hessian.addToEntry(j, j, -1e-10);
            }
            RealVector gradient = new ArrayRealVector(x.preMultiply(residual),false).mapDivide(y.length);
            var solver = new LUDecomposition(hessian, Double.MIN_VALUE).getSolver();
            if (!solver.isNonSingular()) {
                throw new IllegalArgumentException("Singular binary null Hessian. Inspect separation and redundant covariates.");
            }
            double[] step = solver.solve(gradient).toArray();
            check(step);
            boolean converged = true;
            for (int j = 0; j < coefficients.length; j++) {
                coefficients[j] += step[j];
                converged &= Math.abs(step[j]) <= 1e-8;
            }
            double[] linear = x.operate(coefficients);
            boolean perfect = true;
            for (int i = 0; i < y.length; i++) {
                predicted[i] = 1 / (1 + Math.exp(-linear[i]));
                perfect &= Math.abs(predicted[i] - y[i]) <= 1e-8;
            }
            if (perfect) {
                throw new IllegalArgumentException("Perfect separation in the binary null. Check covariates and case/control representation.");
            }
            if (converged) {
                return predicted;
            }
        }
        throw new IllegalArgumentException("Binary null failed to converge in the original 35 Newton iterations. Review the design and examine the original runtime diagnostics.");
    }

    private static Tail tail(double q, double[] eigen, String method, List<String> warnings) {
        if (q == 0) {
            return new Tail(1, "zero-statistic");
        }
        if (eigen.length == 1) {
            double p = eigen[0] > 0 ? ChiSquare.cumulative(q / eigen[0], 1, false, false) : Double.NaN;
            if (!Double.isFinite(p)) {
                warnings.add("Singleton null variance is nonpositive or undefined. An informative adjusted score is required.");
            }
            return new Tail(p, "singleton-chi2");
        }
        if (method.equals("saddle")) {
            return new Tail(saddle(q, eigen, warnings), "saddle");
        }
        double probability;
        try {
            probability = SeakNativeDavies.survival(q, eigen);
        } catch (ArithmeticException error) {
            warnings.add(error.getMessage() + ". Evaluated the source saddle fallback.");
            return new Tail(saddle(q, eigen, warnings), "davies-to-saddle");
        }
        if (probability == 0) {
            warnings.add("Davies returned zero. SEAK retried with its saddle approximation.");
            try {
                return new Tail(saddle(q, eigen, warnings), "davies-to-saddle");
            } catch (IllegalArgumentException unbracketed) {
                if (method.equals("auto")) {
                    throw new IllegalArgumentException("DeepRVAT retried SEAK's negative sentinel but the saddle root remains unbracketed.", unbracketed);
                }
                warnings.add("SEAK reports its -1 sentinel when a zero Davies result cannot be bracketed by saddle.");
                return new Tail(-1, "davies-to-saddle");
            }
        }
        if (probability < 0 && method.equals("auto")) {
            warnings.add("Davies produced a negative probability. The DeepRVAT caller retries with saddle.");
            return new Tail(saddle(q, eigen, warnings), "auto-negative-to-saddle");
        }
        return new Tail(probability, "davies");
    }

    private static double saddle(double q, double[] eigen, List<String> warnings) {
        double maximum = eigen[eigen.length - 1];
        if (!(maximum > 0)) {
            throw new IllegalArgumentException("SEAK saddle requires a positive covariance eigenvalue. Inspect the tested and conditioning columns.");
        }
        double[] weights = Arrays.stream(eigen).map(value -> value / maximum).toArray();
        double x = q / maximum, sum = 0;
        double lower = Double.NEGATIVE_INFINITY;
        for (double w : weights) {
            sum += w;
            if (w < 0) {
                lower = Math.max(lower, 0.99999 / (2 * w));
            }
        }
        if (!Double.isFinite(lower)) {
            lower = x > sum ? -0.01 : -weights.length / (2 * x);
        }
        double root;
        try {
            root = new BrentSolver(4 * Math.ulp(1.0), 2e-12, 0).solve(1000, t -> {
                double first = -x;
                for (double w : weights) {
                    first += w / (1 - 2 * t * w);
                }
                return first;
            }, lower, 0.99999 / 2);
        } catch (IllegalArgumentException failure) {
            throw new IllegalArgumentException("SEAK's saddle root was outside the original bracket. Inspect the score and covariance spectrum.", failure);
        } catch (IllegalStateException failure) {
            warnings.add("The saddle root did not converge. Inspect the covariance spectrum.");
            return Double.NaN;
        }
        if (Math.abs(root) < 1e-4) {
            warnings.add("SEAK's standardized saddle root is within 1e-4 of zero. The original returns NaN.");
            return Double.NaN;
        }
        double cumulant = 0, second = 0;
        for (double w : weights) {
            double z = 1 - 2 * root * w;
            cumulant -= 0.5 * Math.log(z);
            second += 2 * Math.pow(w / z, 2);
        }
        double w = Math.copySign(Math.sqrt(2 * (root * x - cumulant)), root);
        double v = root * Math.sqrt(second);
        return Normal.cumulative(w + Math.log(v / w) / w, 0, 1, false, false);
    }
}
