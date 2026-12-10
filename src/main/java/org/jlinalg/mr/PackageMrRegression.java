/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.mr;

import jdistlib.Normal;
import jdistlib.T;

import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.internal.MatrixOps;

import java.util.List;
import java.util.Set;

/** First-order univariable regression summaries for the MendelianRandomization R package. */
public final class PackageMrRegression {
    private PackageMrRegression() {}

    public record Term(
            double estimate, double standardError, double lower, double upper, double pValue) {}

    public record IvwResult(
            String model,
            Term effect,
            int variants,
            double rse,
            double q,
            double qP,
            double strength) {}

    public record Egger(
            Term effect,
            Term intercept,
            int variants,
            double rse,
            double q,
            double qP,
            double iSquared) {}

    public static IvwResult ivw(
            List<HarmonizedInstrument> input,
            double[][] ld,
            String model,
            String distribution,
            double alpha) {
        var data = MendelianRandomization.validated(input, 1, true);
        if (!Set.of("default", "fixed", "random").contains(model))
            throw new IllegalArgumentException("Use model default, fixed or random");
        if (!Set.of("normal", "t-dist").contains(distribution))
            throw new IllegalArgumentException("Use distribution normal or t-dist");
        MendelianRandomization.validateConfidence(1 - alpha);
        int n = data.size(), df = n - 1;
        if (data.stream().allMatch(v -> v.exposureEffect() == 0))
            throw new IllegalArgumentException(
                    "No nonzero exposure association identifies an IVW slope");
        String chosen = model.equals("default") ? (n < 4 ? "fixed" : "random") : model;
        boolean random = chosen.equals("random");
        double strength = strength(data, ld);
        double beta, se, rse, q, qp;
        if (n == 1) {
            var v = data.get(0);
            beta = v.outcomeEffect() / v.exposureEffect();
            se = Math.abs(v.outcomeStandardError() / v.exposureEffect());
            rse = ld == null ? 1 : Double.NaN;
            q = Double.NaN;
            qp = Double.NaN;
            if (ld != null && random) se = Double.NaN;
        } else {
            MrEstimate fit =
                    ld == null
                            ? MendelianRandomization.fitIvw(data, random, 1 - alpha)
                            : CorrelatedMendelianRandomization.fitIvw(
                                            data, ld, random, 1 - alpha, BackendPolicy.CPU)
                                    .estimate();
            beta = fit.estimate();
            se = fit.standardError();
            q = fit.cochranQ();
            qp = fit.heterogeneityPValue();
            rse = Math.sqrt(q / df);
            if (ld == null && data.stream().allMatch(v -> v.outcomeEffect() == 0)) se = Double.NaN;
            if (!Double.isFinite(q) || q < 0)
                throw new IllegalArgumentException(
                        "Nonfinite or negative IVW residual quadratic form; inspect instrument"
                            + " scaling and the signed LD matrix");
        }
        boolean student = distribution.equals("t-dist");
        double critical =
                student
                        ? (df > 0 ? T.quantile(alpha / 2, df, false, false) : Double.NaN)
                        : Normal.quantile(alpha / 2, 0, 1, false, false);
        double z = Math.abs(beta / se);
        double p =
                student && (n > 1 || ld != null)
                        ? (df > 0 ? 2 * T.cumulative(z, df, false, false) : Double.NaN)
                        : 2 * Normal.cumulative(z, 0, 1, false, false);
        return new IvwResult(
                chosen,
                new Term(beta, se, beta - critical * se, beta + critical * se, p),
                n,
                rse,
                q,
                qp,
                strength);
    }

    // The current R package reports mean squared exposure Z after whitening by signed LD.
    private static double strength(List<HarmonizedInstrument> data, double[][] ld) {
        int n = data.size();
        double[] z = new double[n];
        for (int i = 0; i < n; i++)
            z[i] = data.get(i).exposureEffect() / data.get(i).exposureStandardError();
        if (ld == null) {
            double sum = 0;
            for (double v : z) sum += v * v;
            return sum / n;
        }
        if (ld.length != n
                || java.util.Arrays.stream(ld).anyMatch(row -> row == null || row.length != n))
            throw new IllegalArgumentException("LD must be square in instrument order");
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(ld[i][i]) || Math.abs(ld[i][i] - 1) > 1e-10)
                throw new IllegalArgumentException("LD diagonal must equal one");
            for (int j = 0; j < i; j++)
                if (!Double.isFinite(ld[i][j])
                        || !Double.isFinite(ld[j][i])
                        || Math.abs(ld[i][j]) > 1
                        || Math.abs(ld[j][i]) > 1
                        || Math.abs(ld[i][j] - ld[j][i]) > 1e-12)
                    throw new IllegalArgumentException("LD must be finite, signed and symmetric");
        }
        try (var context = BackendContext.select(BackendPolicy.CPU)) {
            var engine = context.backend();
            var cholesky = engine.dpotrf(MatrixOps.rowMajor(ld, n), n);
            var solved = cholesky.solve(z);
            return engine.ddot(n, z, 0, 1, solved, 0, 1) / n;
        } catch (IllegalArgumentException | IllegalStateException ex) {
            throw new IllegalArgumentException(
                    "LD must be positive definite; check allele alignment and remove perfectly"
                        + " correlated instruments",
                    ex);
        }
    }

    public static Egger egger(List<HarmonizedInstrument> input, double[][] ld, double alpha) {
        var data = MendelianRandomization.validated(input, 3);
        MendelianRandomization.validateConfidence(1 - alpha);
        var fit =
                ld == null
                        ? MendelianRandomization.egger(data, 1 - alpha)
                        : CorrelatedMendelianRandomization.egger(
                                        data, ld, 1 - alpha, BackendPolicy.CPU)
                                .estimate();
        var slope = fit.slope();
        double rse = Math.sqrt(slope.cochranQ() / (data.size() - 2));
        if (!Double.isFinite(rse))
            throw new IllegalArgumentException(
                    "Undefined MR-Egger residual variance; inspect the instrument design and signed"
                        + " LD");
        boolean zeroOutcome = ld == null && data.stream().allMatch(v -> v.outcomeEffect() == 0);
        double critical = Normal.quantile(alpha / 2, 0, 1, false, false);
        var effect =
                eggerTerm(
                        slope.estimate(),
                        zeroOutcome ? Double.NaN : slope.standardError(),
                        critical);
        var intercept =
                eggerTerm(
                        fit.intercept(),
                        zeroOutcome ? Double.NaN : fit.interceptStandardError(),
                        critical);
        return new Egger(
                effect,
                intercept,
                data.size(),
                rse,
                slope.cochranQ(),
                slope.heterogeneityPValue(),
                ld == null ? iSquared(data) : Double.NaN);
    }

    private static Term eggerTerm(double beta, double se, double critical) {
        // mr_egger subtracts the lower normal CDF from one and can round very small P values to
        // zero.
        double p = 2 * (1 - Normal.cumulative(Math.abs(beta / se), 0, 1, true, false));
        return new Term(beta, se, beta - critical * se, beta + critical * se, p);
    }

    private static double iSquared(List<HarmonizedInstrument> data) {
        double weightSum = 0, weightedMean = 0;
        for (var v : data) {
            double w = square(v.outcomeStandardError() / v.exposureStandardError());
            double x = Math.abs(v.exposureEffect()) / v.outcomeStandardError();
            weightSum += w;
            weightedMean += (x - weightedMean) * (w / weightSum);
        }
        double q = 0;
        for (var v : data)
            q +=
                    square(
                            (Math.abs(v.exposureEffect()) - weightedMean * v.outcomeStandardError())
                                    / v.exposureStandardError());
        return q == 0 ? 0 : Math.max(0, 1 - (data.size() - 1) / q);
    }

    private static double square(double x) {
        return x * x;
    }
}
