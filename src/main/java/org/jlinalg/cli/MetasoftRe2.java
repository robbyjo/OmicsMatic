/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import jdistlib.ChiSquare;

/** Han–Eskin likelihood ratio, with the finite-sample calibration supplied separately by the user. */
final class MetasoftRe2 {
    static final String TABLE_SHA256 = "eba8c8f05bdccd63b5b5c118e373b8c5b4db2d2cfa549b8d7eeca01b6db1919c";
    private static final int MAX_STUDIES = 50;
    private static final int LAST_COLUMN = 330;
    private static final double RELATIVE_TOLERANCE = 1e-5;
    private static final int ITERATION_LIMIT = 10000;

    record Result(double meanComponent, double heterogeneityComponent, double pValue) {}

    /** Ratios between the observed calibration and the asymptotic tail on the original grid. */
    static final class Calibration {
        private final double[][] ratios = new double[MAX_STUDIES - 1][LAST_COLUMN + 1];

        private Calibration() {}

        static Calibration load(Path path) throws IOException {
            if (!FollowupSupport.hash(path).equals(TABLE_SHA256))
                throw new IOException("Expected the unmodified Han Lab 2.0.1 HanEskinPvalueTable.txt. Obtain it from the authors' distribution");
            Calibration table = new Calibration();
            double[] asymptotic = new double[LAST_COLUMN + 1];
            for (int j = 0; j <= LAST_COLUMN; j++) asymptotic[j] = tail(j / 10.0);
            try (var reader = FollowupSupport.textReader(path)) {
                reader.readLine();
                for (int n = 2; n <= MAX_STUDIES; n++) {
                    String[] columns = reader.readLine().strip().split("\\s+");
                    for (int j = 0; j <= LAST_COLUMN; j++)
                        table.ratios[n - 2][j] = Double.parseDouble(columns[j + 1]) / asymptotic[j];
                }
            }
            return table;
        }

        double factor(int studies, double statistic) {
            double bounded = Math.min(LAST_COLUMN, Math.max(0, statistic * 10));
            int lo = (int) Math.floor(bounded), hi = (int) Math.ceil(bounded);
            double[] row = ratios[studies - 2];
            return row[lo] + (row[hi] - row[lo]) * (bounded - lo);
        }
    }

    private MetasoftRe2() {}

    private static double tail(double statistic) {
        return 0.5 * (ChiSquare.cumulative(statistic, 1, false, false)
                    + ChiSquare.cumulative(statistic, 2, false, false));
    }

    static Result fit(double[] effects, double[] errors, int count, double fixedBeta, double dlTau,
                      Calibration table) {
        double[] variance = new double[errors.length];
        for (int i = 0; i < errors.length; i++) variance[i] = errors[i] * errors[i];

        double beta = fixedBeta, tau = dlTau;
        double previousCheck = Double.NEGATIVE_INFINITY;
        int iteration = 0;
        while (true) {
            if (++iteration > ITERATION_LIMIT)
                throw new ArithmeticException("RE2 iteration limit reached. Check effect units and standard errors");
            double weights = 0, weightedEffects = 0;
            for (int i = 0; i < effects.length; i++) {
                if (Double.isNaN(effects[i])) continue;
                double total = variance[i] + tau;
                weights += 1 / total;
                weightedEffects += effects[i] / total;
            }
            double nextBeta = weightedEffects / weights;
            double numerator = 0, denominator = 0;
            for (int i = 0; i < effects.length; i++) {
                if (Double.isNaN(effects[i])) continue;
                double total = variance[i] + tau;
                double residual = effects[i] - nextBeta;
                numerator += (residual * residual - variance[i]) / (total * total);
                denominator += 1 / (total * total);
            }
            double nextTau = Math.max(0, numerator / denominator);
            double check = 0;
            for (int i = 0; i < effects.length; i++) {
                if (Double.isNaN(effects[i])) continue;
                double total = variance[i] + nextTau;
                double residual = effects[i] - nextBeta;
                // The distributed program's rollback diagnostic uses a positive log-variance term.
                check += 0.5 * Math.log(2 * Math.PI * total) - residual * residual / (2 * total);
            }
            if (!Double.isFinite(check))
                throw new ArithmeticException("RE2 exceeds floating-point range. Check effect units and standard errors");
            if (check < previousCheck) break;
            boolean continueFit = changed(beta, nextBeta) || changed(tau, nextTau);
            beta = nextBeta;
            tau = nextTau;
            if (!continueFit) break;
            previousCheck = check;
        }

        double centered = 0, nullResidual = 0, alternativeResidual = 0, logVarianceRatio = 0;
        for (int i = 0; i < effects.length; i++) {
            if (Double.isNaN(effects[i])) continue;
            double v = variance[i], b = effects[i], total = v + tau;
            double devFixed = b - fixedBeta, devAlternative = b - beta;
            nullResidual += b * b / v;
            centered += devFixed * devFixed / v;
            alternativeResidual += devAlternative * devAlternative / total;
            logVarianceRatio += Math.log(v / total);
        }
        double mean = nullResidual - centered;
        double heterogeneity = Math.max(0, logVarianceRatio + centered - alternativeResidual);
        double statistic = mean + heterogeneity;
        if (!Double.isFinite(statistic))
            throw new ArithmeticException("Nonfinite RE2 statistic. Check effect units and standard errors");
        double p = Double.NaN;
        if (count > MAX_STUDIES) p = tail(Math.max(0, statistic));
        else if (table != null) p = tail(Math.max(0, statistic)) * table.factor(count, statistic);
        return new Result(mean, heterogeneity, p);
    }

    private static boolean changed(double previous, double current) {
        return previous != current && (previous == 0 || Math.abs((current - previous) / previous) > RELATIVE_TOLERANCE);
    }
}
