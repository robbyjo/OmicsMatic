/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class PrsMixFit {
    private PrsMixFit() {}
    record Result(double lambda, Map<String,Double> weights) {}

    static Result fit(PrsMixTables.Data data, Path dir) throws IOException {
        GlmnetInput train = data.training();
        boolean binary = train.family().equals("binomial");
        int n = train.y().length, p = train.featureNames().length, size = train.lambdas().length;
        int[] counts = new int[5];
        for (int f : train.folds()) counts[f-1]++;
        double[][] pred = new double[size][n];
        for (int fold = 1; fold <= 5; fold++) {
            var path = GlmnetNative.train(train,fold);
            for (int i = 0; i < n; i++) if (train.folds()[i] == fold) {
                for (int l = 0; l < size; l++) {
                    double v = path[l].predict(train.x()[i],binary);
                    if (!Double.isFinite(v)) throw new IOException("Invalid CV prediction, fold " + fold);
                    pred[l][i] = v;
                }
            }
        }
        double best = Double.POSITIVE_INFINITY;
        int index = 0;
        try (var w = output(dir,"cv.tsv","lambda","loss","se")) {
            for (int l = 0; l < size; l++) {
                var cv = GlmnetNative.cv(train.y(),pred[l],train.folds(),counts,binary);
                if (cv[0] < best) { best = cv[0]; index = l; }
                w.printRecord(train.lambdas()[l],cv[0],cv[1]);
            }
        }

        var model = GlmnetNative.train(train,0)[index];
        double intercept = model.intercept();
        double[] beta = new double[p];
        var weights = new LinkedHashMap<String,Double>();
        try (var w = output(dir,"weights.tsv","term","kind","mean","sd","standardized_beta","raw_beta")) {
            for (int j = 0; j < p; j++) {
                String name = train.featureNames()[j];
                boolean genetic = j < p - data.covariates();
                beta[j] = model.coefficients()[j] / data.sd()[j];
                intercept -= data.means()[j] * beta[j];
                if (!Double.isFinite(beta[j]) || !Double.isFinite(intercept))
                    throw new IOException("Invalid adjusted coefficient for " + name);
                if (genetic) weights.put(name,beta[j]);
                w.printRecord(name,genetic ? "score" : "covariate",data.means()[j],data.sd()[j],
                        model.coefficients()[j],beta[j]);
            }
        }

        int m = data.test().size();
        double[] truth = new double[m], mixed = new double[m], full = new double[m];
        try (var w = output(dir,"heldout.tsv","sample_id","response","combined_prs","linear_predictor","prediction")) {
            for (int i = 0; i < m; i++) {
                var row = data.test().get(i);
                truth[i] = row.y();
                for (int j = 0; j < weights.size(); j++) mixed[i] += row.x()[j] * beta[j];
                full[i] = intercept + mixed[i];
                for (int j = weights.size(); j < p; j++) full[i] += row.x()[j] * beta[j];
                if (!Double.isFinite(full[i])) throw new IOException("Invalid held-out linear predictor");
                w.printRecord(row.id(),truth[i],mixed[i],full[i],binary ? GlmnetBinomial.probability(full[i]) : full[i]);
            }
        }

        try (var w = output(dir,"fit.tsv","n_train","n_validation","family","alpha","lambda","cv_loss",
                "standardized_intercept","raw_intercept","metric","validation_prs","validation_full")) {
            w.printRecord(n,m,train.family(),train.alpha(),train.lambdas()[index],best,model.intercept(),intercept,
                    binary ? "auc" : "pearson_r2",binary ? auc(truth,mixed) : r2(truth,mixed),
                    binary ? auc(truth,full) : r2(truth,full));
        }
        return new Result(train.lambdas()[index],weights);
    }

    // Mann–Whitney comparisons on linear predictors avoid ties from logistic saturation.
    static double auc(double[] y, double[] value) {
        Integer[] order = new Integer[y.length];
        for (int i = 0; i < y.length; i++) order[i] = i;
        Arrays.sort(order,Comparator.comparingDouble(i -> value[i]));
        double wins = 0, controls = 0;
        for (int i = 0, next; i < order.length; i = next) {
            next = i;
            double cases = 0;
            while (next < order.length && value[order[next]] == value[order[i]]) cases += y[order[next++]];
            double tiedControls = next - i - cases;
            wins += cases * (controls + tiedControls / 2);
            controls += tiedControls;
        }
        return wins / (controls * (y.length - controls));
    }

    private static Object r2(double[] y, double[] v) throws IOException {
        double a = Arrays.stream(y).average().orElseThrow(), b = Arrays.stream(v).average().orElseThrow();
        double xy = 0, xx = 0, yy = 0;
        boolean varies = false;
        for (int i = 0; i < y.length; i++) {
            double x = y[i]-a, z = v[i]-b;
            varies |= v[i] != v[0];
            xy += x*z;
            xx += x*x;
            yy += z*z;
        }
        if (!varies) return "NA";
        double r = xy / Math.sqrt(xx) / Math.sqrt(yy);
        if (!Double.isFinite(r) || !Double.isFinite(xx) || !Double.isFinite(yy))
            throw new IOException("Check validation response and prediction scales");
        return Math.min(1,r*r);
    }
}
