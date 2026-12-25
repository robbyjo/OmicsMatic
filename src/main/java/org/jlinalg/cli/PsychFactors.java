/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class PsychFactors {
    private PsychFactors() {}

    static void run(String op, Path input, Path dir, Map<String, String> options,
                    Map<String, Object> meta, List<String> warnings) throws IOException {
        var data = RStatsFactor.read(input);
        var names = data.traits();
        int p = names.size();
        for (int i = 0; i < p; i++) if (data.values()[i][i] != 1) {
            warnings.add("Standardized covariance input to correlation. Check trait order and signs.");
            break;
        }
        RealMatrix r = RStatsFactor.correlation(data.values());
        RealMatrix inv;
        try {
            inv = new CholeskyDecomposition(r, 1e-12, 1e-12).getSolver().getInverse();
        } catch (NonPositiveDefiniteMatrixException e) {
            throw new IOException("Expected positive-definite input. Check redundant variables and rounding.");
        }
        meta.put("traits", p);
        RStatsFactor.adequacy(dir, names, r, inv, warnings);
        var image = inv.copy();
        var imCov = inv.copy();
        for (int i = 0; i < p; i++) for (int j = 0; j < p; j++) {
            double d = inv.getEntry(i, i) * inv.getEntry(j, j);
            image.multiplyEntry(i, j, 1 / Math.sqrt(d));
            imCov.multiplyEntry(i, j, 1 / d);
        }
        matrix(dir, "image.tsv", "trait", names, image.getData());
        matrix(dir, "image-covariance.tsv", "trait", names, imCov.getData());
        if (op.equals("kmo")) return;
        double cutoff = number(options.getOrDefault("cutoff", "0.30"), "--cutoff");
        if (cutoff < 0) throw new IOException("Use a nonnegative absolute loading cutoff");
        double[] roots = new EigenDecomposition(r).getRealEigenvalues();
        int count = (int) Arrays.stream(roots).filter(x -> x > 1).count();
        String choice = FollowupSupport.required(options, "factors");
        int k = choice.equals("kaiser") ? count : positive(choice, "--factors");
        if (k == 0) throw new VariantScoreAnalysis.Unavailable("No eigenvalues above one. Review the matrix");
        long df = RStatsFactor.df(p, k);
        if (k >= p || df < 0) throw new IOException("Unidentified factor count " + k + ". Review --factors");
        int n = options.containsKey("observations") ? positive(options.get("observations"), "--observations") : 0;
        double correction = n - 1 - (2.0 * p + 5) / 6 - 2.0 * k / 3;
        if (n > 0 && correction <= 0) throw new IOException("Too few observations for the ML test. Omit --observations");
        if (n == 0) warnings.add("No --observations supplied. Chi-square, P and BIC are unavailable."
                + " Only supply a justified common sample size.");
        else if (n <= p) warnings.add("WARNING. Observations do not exceed the trait count."
                + " Use these statistics only for numerical comparisons. Do not infer participant counts.");
        if (df == 0) warnings.add("Zero residual degrees of freedom. No fit test is available.");
        meta.put("factors", k);
        meta.put("cutoff", cutoff);
        meta.put("estimator", "ml");
        meta.put("rotation", k > 1 ? "oblimin" : "none");
        try (var t = output(dir, "eigenvalues.tsv", "rank", "eigenvalue", "selected", "above_one")) {
            for (int i = 0; i < p; i++) t.printRecord(i + 1, roots[i], i < k, roots[i] > 1);
        }
        var fit = FactorLikelihood.fit(r, inv, k, 0.005, 1.0);
        var rot = PsychOblimin.rotate(fit.pattern());
        RealMatrix pattern = rot.pattern(), structure = pattern.multiply(rot.phi());
        RealMatrix reproduced = structure.multiply(pattern.transpose());
        if (!(reproduced.subtract(fit.pattern().multiply(fit.pattern().transpose())).getNorm() < 1e-7 * p))
            throw new IOException("Unstable factor rotation. Check conditioning or choose fewer factors");
        matrix(dir, "phi.tsv", "factor", rot.labels(), rot.phi().getData());
        var coefficients = inv.multiply(structure);
        int bounds = 0;
        boolean large = false;
        double error = 0, observed = 0;
        try (var t = output(dir, "loadings.tsv", "trait", "factor", "loading", "structure", "strong", "weight");
             var c = output(dir, "traits.tsv", "trait", "communality", "uniqueness", "ml_psi");
             var v = output(dir, "variance.tsv", "factor", "sum_squares", "proportion", "cumulative", "oblique_ss");
             var res = output(dir, "residuals.tsv", "first", "second", "observed", "fitted", "residual")) {
            double sum = 0;
            for (int j = 0; j < k; j++) {
                var column = pattern.getColumnVector(j);
                double ss = column.dotProduct(column);
                sum += ss;
                v.printRecord(rot.labels().get(j), ss, ss / p, sum / p, column.dotProduct(structure.getColumnVector(j)));
            }
            for (int i = 0; i < p; i++) {
                double common = reproduced.getEntry(i, i);
                c.printRecord(names.get(i), common, 1 - common, fit.psi()[i]);
                if (fit.psi()[i] == 0.005 || fit.psi()[i] == 1) bounds++;
                for (int j = 0; j < k; j++) {
                    double x = pattern.getEntry(i, j);
                    large |= Math.abs(x) > 1;
                    t.printRecord(names.get(i), rot.labels().get(j), x, structure.getEntry(i, j),
                            Math.abs(x) >= cutoff, coefficients.getEntry(i, j));
                }
                for (int j = 0; j < i; j++) {
                    double original = r.getEntry(i, j), modeled = reproduced.getEntry(i, j);
                    double diff = original - modeled;
                    res.printRecord(names.get(i), names.get(j), original, modeled, diff);
                    error += diff * diff;
                    observed += original * original;
                }
            }
        }
        if (bounds > 0) warnings.add("WARNING. " + bounds + " uniqueness estimates reached a bound."
                + " Inspect ml_psi in traits.tsv. A boundary can indicate weak identification.");
        if (large) warnings.add("An oblique pattern loading exceeds one in magnitude. Check phi.tsv and structure loadings.");
        boolean test = n > 0 && df > 0;
        // fa.stats restores unit marginal variances before computing the discrepancy.
        // This differs from the bounded optimization target when a uniqueness is at its floor.
        var model = reproduced.add(reproduced.transpose()).scalarMultiply(0.5);
        for (int i = 0; i < p; i++) model.setEntry(i, i, 1);
        var cholesky = new CholeskyDecomposition(model, 1e-12, 1e-12);
        double objective = cholesky.getSolver().solve(r).getTrace() - p
                + logDet(cholesky.getL()) - logDet(new CholeskyDecomposition(r, 1e-12, 1e-12).getL());
        if (!(objective >= -1e-9)) throw new IOException("Unstable ML discrepancy. Check matrix conditioning");
        objective = Math.max(0, objective);
        double stat = correction * objective;
        try (var t = output(dir, "fit.tsv", "factors", "df", "objective", "RMSR", "fit.off", "df_RMSR",
                "chisq", "PVAL", "BIC", "iterations", "projected_score", "rotation_iterations", "rotation_norm", "optimizer_loss")) {
            t.printRecord(k, df, objective, Math.sqrt(2 * error / p / (p - 1)),
                    observed > 0 ? 1 - error / observed : "NA", df > 0 ? Math.sqrt(error / df) : "NA",
                    test ? stat : "NA", test ? jdistlib.ChiSquare.cumulative(stat, df, false, false) : "NA",
                    test ? stat - df * Math.log(n) : "NA", fit.iterations(), fit.score(), rot.iterations(), rot.norm(), fit.objective());
        }
    }

    private static double logDet(RealMatrix l) {
        double sum = 0;
        for (int i = 0; i < l.getRowDimension(); i++) sum += Math.log(l.getEntry(i, i));
        return 2 * sum;
    }

    static void matrix(Path dir, String file, String axis, List<String> names, double[][] values) throws IOException {
        String[] header = new String[names.size() + 1];
        header[0] = axis;
        for (int i = 0; i < names.size(); i++) header[i + 1] = names.get(i);
        try (var t = output(dir, file, header)) {
            for (int i = 0; i < names.size(); i++) {
                Object[] row = new Object[header.length];
                row[0] = names.get(i);
                for (int j = 0; j < names.size(); j++) row[j + 1] = values[i][j];
                t.printRecord(row);
            }
        }
    }
}
