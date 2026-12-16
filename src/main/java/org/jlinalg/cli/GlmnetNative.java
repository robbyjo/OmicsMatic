/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import org.jlinalg.penalized.ElasticNetOptions;
import org.jlinalg.penalized.PenalizedRegression;

/** Dense glmnet fits at supplied lambda values on fixed folds. */
final class GlmnetNative {
    private GlmnetNative() {}

    record Model(double intercept, double[] coefficients) {
        double predict(double[] x, boolean binomial) {
            double value = intercept;
            for (int j = 0; j < coefficients.length; j++) value += x[j] * coefficients[j];
            return binomial ? GlmnetBinomial.probability(value) : value;
        }
    }

    static void fit(GlmnetInput d, Path dir) throws IOException {
        if (d.lambdas().length == 0) throw new IOException("Native glmnet requires an explicit lambda grid");
        int n = d.y().length;
        int k = Arrays.stream(d.folds()).max().orElseThrow();
        boolean binary = d.family().equals("binomial");
        int[] sizes = new int[k];
        for (int fold : d.folds()) sizes[fold - 1]++;
        Model[] full = train(d, 0);
        double[][] heldout = new double[full.length][n];
        for (int fold = 1; fold <= k; fold++) {
            Model[] models = train(d, fold);
            for (int i = 0; i < n; i++) {
                if (d.folds()[i] != fold) continue;
                for (int l = 0; l < models.length; l++) {
                    double value = models[l].predict(d.x()[i], binary);
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite held-out prediction in fold " + fold);
                    heldout[l][i] = value;
                }
            }
        }
        double[] means = new double[full.length];
        double[] errors = new double[full.length];
        try (var path = VariantScoreAnalysis.output(dir, "path.tsv", "lambda", "cvm", "cvsd", "nzero");
             var coefficients = VariantScoreAnalysis.output(dir, "coefficients.tsv", "lambda", "term", "coefficient");
             var predictions = VariantScoreAnalysis.output(dir, "predictions.tsv", "sample_id", "fold", "lambda", "prediction")) {
            for (int l = 0; l < full.length; l++) {
                double lambda = d.lambdas()[l];
                Model model = full[l];
                double[] stats = cv(d.y(), heldout[l], d.folds(), sizes, binary);
                means[l] = stats[0];
                errors[l] = stats[1];
                long nonzero = Arrays.stream(model.coefficients()).filter(v -> v != 0).count();
                path.printRecord(lambda, means[l], errors[l], nonzero);
                coefficients.printRecord(lambda, "(Intercept)", model.intercept());
                for (int j = 0; j < d.featureNames().length; j++)
                    coefficients.printRecord(lambda, d.featureNames()[j], model.coefficients()[j]);
                for (int i = 0; i < n; i++)
                    predictions.printRecord(d.sampleIds()[i], d.folds()[i], lambda, heldout[l][i]);
            }
        }
        int minimum = 0;
        for (int l = 1; l < means.length; l++) if (means[l] < means[minimum]) minimum = l;
        int oneSe = 0;
        while (means[oneSe] > means[minimum] + errors[minimum]) oneSe++;
        try (var selected = VariantScoreAnalysis.output(dir, "selection.tsv", "rule", "lambda")) {
            selected.printRecord("lambda.min", d.lambdas()[minimum]);
            selected.printRecord("lambda.1se", d.lambdas()[oneSe]);
        }
    }

    static double[] cv(double[] y, double[] prediction, int[] fold, int[] sizes, boolean binary) throws IOException {
        // cv.glmnet.raw switches from fold means to individual losses if N / K < 3.
        boolean grouped = y.length / (double) sizes.length >= 3;
        double[] sums = new double[grouped ? sizes.length : y.length];
        double mean = 0;
        for (int i = 0; i < y.length; i++) {
            double loss;
            if (binary) {
                double p = Math.max(1e-5, Math.min(1 - 1e-5, prediction[i]));
                loss = -2 * (y[i] == 1 ? Math.log(p) : Math.log1p(-p));
            } else {
                double delta = prediction[i] - y[i];
                loss = delta * delta;
            }
            sums[grouped ? fold[i] - 1 : i] += loss;
            mean += loss / y.length;
        }
        double squared = 0;
        for (int g = 0; g < sums.length; g++) {
            int size = grouped ? sizes[g] : 1;
            double delta = sums[g] / size - mean;
            squared += size * delta * delta;
        }
        double error = Math.sqrt(squared / y.length / (sums.length - 1));
        if (!Double.isFinite(mean) || !Double.isFinite(error)) throw new IOException("Nonfinite cross-validation loss");
        return new double[]{mean, error};
    }

    static Model[] train(GlmnetInput d, int leaveOut) throws IOException {
        return train(d, leaveOut, null);
    }

    /** Gaussian penalty factors use the glmnet normalization (sum to the number of predictors). */
    static Model[] train(GlmnetInput d, int leaveOut, double[] factors) throws IOException {
        if (factors != null && !d.family().equals("gaussian"))
            throw new IOException("Feature penalties are only supported for Gaussian fits");
        int n = 0;
        for (int f : d.folds()) if (f != leaveOut) n++;
        int p = d.featureNames().length;
        double[][] x = new double[n][p];
        double[] y = new double[n], means = new double[p], scales = new double[p];
        int row = 0;
        for (int i = 0; i < d.y().length; i++) {
            if (d.folds()[i] == leaveOut) continue;
            x[row] = d.x()[i].clone();
            y[row] = d.y()[i];
            for (int j = 0; j < p; j++) means[j] += x[row][j] / n;
            row++;
        }
        int active = 0;
        for (int j = 0; j < p; j++) {
            boolean varies = false;
            double norm = 0;
            for (double[] obs : x) {
                varies |= obs[j] != x[0][j];
                norm = Math.hypot(norm, obs[j] - means[j]);
            }
            if (varies) active++;
            scales[j] = varies && d.standardize() ? norm / Math.sqrt(n) : 1;
            if (!d.intercept()) means[j] = 0;
            for (double[] obs : x) obs[j] = varies ? (obs[j] - means[j]) / scales[j] : 0;
        }
        String label = leaveOut == 0 ? "full fit" : "training data excluding fold " + leaveOut;
        if (active == 0) throw new IOException("All predictors are constant in " + label);
        Model[] path;
        try {
            path = d.family().equals("binomial") ? GlmnetBinomial.path(x, y, d.lambdas(), d.alpha(), d.intercept())
                    : gaussian(x, y, d.lambdas(), d.alpha(), d.intercept(), factors);
        } catch (IllegalArgumentException | IOException e) {
            throw new IOException(label + ": " + e.getMessage(), e);
        }
        for (int i = 0; i < path.length; i++) {
            double[] b = path[i].coefficients();
            double intercept = path[i].intercept();
            for (int j = 0; j < p; j++) {
                b[j] /= scales[j];
                intercept -= means[j] * b[j];
                if (!Double.isFinite(b[j])) throw new IOException("Nonfinite coefficient in " + label);
            }
            if (!Double.isFinite(intercept)) throw new IOException("Nonfinite intercept in " + label);
            path[i] = new Model(intercept, b);
        }
        return path;
    }

    private static Model[] gaussian(double[][] x, double[] y, double[] lambdas,
                                    double alpha, boolean intercept, double[] factors) throws IOException {
        // glmnet's Gaussian driver rescales *both* y and supplied lambda. Omitting
        // this changes the effective L2 penalty when the response SD differs from 1.
        double mean = intercept ? Arrays.stream(y).average().orElseThrow() : 0;
        double norm = 0;
        for (int i = 0; i < y.length; i++) {
            y[i] -= mean;
            norm = Math.hypot(norm, y[i]);
        }
        double sd = norm / Math.sqrt(y.length);
        if (!(sd > 0) || !Double.isFinite(sd)) throw new IOException("Gaussian response has invalid or zero scale");
        for (int i = 0; i < y.length; i++) y[i] /= sd;
        double[] penalties = Arrays.stream(lambdas).map(l -> l / sd).toArray();
        var builder = ElasticNetOptions.builder().alpha(alpha).fitIntercept(false).standardize(false)
                .relativeTolerance(1e-14).maximumIterations(100000).parallelism(1);
        if (factors != null) {
            double meanFactor = Arrays.stream(factors).average().orElseThrow();
            if (!Double.isFinite(meanFactor) || meanFactor <= 0) throw new IOException("Invalid mean penalty factor");
            builder.penaltyFactors(Arrays.stream(factors).map(v -> v / meanFactor).toArray());
        }
        var options = builder.build();
        var fits = PenalizedRegression.path(y, x, penalties, options);
        Model[] result = new Model[lambdas.length];
        for (int l = 0; l < lambdas.length; l++) {
            var fit = fits.fit(l);
            if (!fit.converged()) throw new IOException("Gaussian fit did not converge at lambda " + lambdas[l]);
            double[] beta = fit.coefficients();
            for (int j = 0; j < beta.length; j++) beta[j] *= sd;
            result[l] = new Model(mean, beta);
        }
        return result;
    }
}
