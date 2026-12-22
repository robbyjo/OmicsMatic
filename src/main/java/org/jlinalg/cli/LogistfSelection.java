/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.ChiSquare;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.QRDecomposition;
import org.jlinalg.regression.FirthLogistic;

/** R040, Extended Data Fig. 1c. Each candidate is one precomputed interaction column. */
final class LogistfSelection {
    static final String HELP = """
            logistf select --input design.tsv[.gz] --out NEW --fixed G,E1,E2 --interactions GxE1,GxE2
              [--family firth|linear] [--response outcome] [--alpha 0.05]
              Supply complete numeric columns for one screened variant. Include all main effects and
              covariates in --fixed. The intercept is automatic. Supply precomputed interaction columns.
              Use firth (default) for binary 0/1 outcomes or linear for quantitative outcomes.
              Rank by backward elimination, then add in reverse order until the first likelihood-ratio
              P >= alpha. Read backward.tsv, selection.tsv and coefficients.tsv for the full path.
              These are selection statistics. Use independent data for confirmatory inference.
            """;
    private static final Set<String> OPTIONS = Set.of("input", "out", "family", "response",
            "fixed", "interactions", "alpha");
    private static final FirthLogistic.Options FIRTH = FirthLogistic.Options.defaults();

    private LogistfSelection() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        var options = FollowupSupport.options(args, OPTIONS);
        return VariantScoreAnalysis.execute("logistf", "select", options, out, err,
                (dir, manifest, warnings) -> select(options, dir, manifest));
    }

    private static List<String> names(Map<String, String> options, String key) {
        var terms = new LinkedHashSet<String>();
        for (String value : FollowupSupport.required(options, key).split(",", -1)) {
            String name = value.strip();
            if (name.isEmpty() || !terms.add(name)) {
                throw new IllegalArgumentException("Supply distinct nonempty column names for --" + key);
            }
        }
        return List.copyOf(terms);
    }

    private static void select(Map<String, String> options, Path dir, Map<String, Object> manifest)
            throws IOException {
        String family = options.getOrDefault("family", "firth");
        if (!family.equals("firth") && !family.equals("linear")) {
            throw new IllegalArgumentException("Use --family firth or linear");
        }
        boolean binary = family.equals("firth");
        double alpha = FollowupSupport.number(options, "alpha", 0.05);
        if (!(alpha > 0 && alpha < 1)) throw new IllegalArgumentException("Use 0 < --alpha < 1");
        List<String> fixed = names(options, "fixed");
        List<String> candidates = names(options, "interactions");
        if (!Collections.disjoint(fixed, candidates)) {
            throw new IllegalArgumentException("Keep --fixed and --interactions disjoint");
        }
        var fields = new LinkedHashMap<>(options);
        fields.put("predictors", String.join(",", fixed) + "," + String.join(",", candidates));
        var data = LogistfCli.read(fields, binary);
        if (data.y().length <= data.terms().size()) {
            throw new IllegalArgumentException("Supply more observations than full model coefficients");
        }
        int start = fixed.size() + 1;
        var active = new ArrayList<Integer>();
        for (int j = 0; j < data.terms().size(); j++) active.add(j);
        var order = new ArrayList<Integer>();
        try (var table = VariantScoreAnalysis.output(dir, "backward.tsv", "step", "term", "estimate",
                "std_error", "statistic", "p_value", "removed")) {
            while (active.size() > start) {
                Model model = fit(data, active, binary);
                double[] stats = new double[active.size()];
                int drop = start;
                for (int j = start; j < active.size(); j++) {
                    stats[j] = model.statistic(j, binary, data.y().length);
                    // Preserve ordering even if several tail probabilities round to zero.
                    if (stats[j] < stats[drop]) drop = j;
                }
                for (int j = start; j < active.size(); j++) {
                    table.printRecord(order.size() + 1, data.terms().get(active.get(j)), model.beta[j],
                            model.se[j], stats[j], tail(stats[j]), j == drop);
                }
                order.add(active.remove(drop));
            }
        }
        Collections.reverse(order);
        var selected = new ArrayList<String>();
        boolean stopped = false;
        try (var table = VariantScoreAnalysis.output(dir, "selection.tsv", "rank", "term",
                "likelihood_ratio", "p_value", "decision")) {
            for (int rank = 0; rank < order.size(); rank++) {
                int index = order.get(rank);
                String term = data.terms().get(index);
                if (stopped) {
                    table.printRecord(rank + 1, term, "NA", "NA", "not_tested");
                    continue;
                }
                active.add(index);
                int j = active.size() - 1;
                double lr;
                if (binary) {
                    var test = FirthLogistic.test(data.y(), design(data, active), data.offset(), j, 0, FIRTH);
                    if (!test.converged()) {
                        throw new IllegalArgumentException("Firth add-back failed for " + term + " ("
                                + test.status() + "). Check rank, scaling and both outcome classes");
                    }
                    lr = test.likelihoodRatio();
                } else {
                    lr = fit(data, active, false).statistic(j, false, data.y().length);
                }
                double p = tail(lr);
                stopped = p >= alpha;
                if (stopped) active.remove(j);
                else selected.add(term);
                table.printRecord(rank + 1, term, lr, p, stopped ? "stop" : "selected");
            }
        }
        Model finalModel = fit(data, active, binary);
        try (var table = VariantScoreAnalysis.output(dir, "coefficients.tsv", "term", "estimate", "std_error")) {
            for (int j = 0; j < active.size(); j++) {
                table.printRecord(data.terms().get(active.get(j)), finalModel.beta[j], finalModel.se[j]);
            }
        }
        manifest.put("family", family);
        manifest.put("observations", data.y().length);
        if (binary) manifest.put("cases", (long) Arrays.stream(data.y()).sum());
        manifest.put("fixed_terms", fixed);
        manifest.put("importance_order", order.stream().map(data.terms()::get).toList());
        manifest.put("selected_interactions", selected);
        manifest.put("alpha", alpha);
        manifest.put("backward_statistic", binary ? "Wald chi-square, ordinary Fisher covariance"
                : "Gaussian maximum likelihood ratio");
        manifest.put("forward_statistic", binary ? "Same-design penalized likelihood ratio"
                : "Gaussian maximum likelihood ratio");
        manifest.put("stop_reason", stopped ? "first_p_at_or_above_alpha" : "all_selected");
        manifest.put("inference", "One-df selection tests only. Validate the selected model independently.");
    }

    private static double tail(double statistic) {
        if (!(statistic >= 0 && Double.isFinite(statistic))) {
            throw new IllegalArgumentException("Invalid selection statistic. Check design scaling and fit");
        }
        double p = ChiSquare.cumulative(statistic, 1, false, false);
        if (!(p >= 0 && p <= 1)) throw new ArithmeticException("Invalid chi-square probability");
        return p;
    }

    private record Model(double[] beta, double[] se) {
        double statistic(int j, boolean binary, int n) {
            double t = beta[j] / se[j];
            // Dropping one OLS column increases RSS by t^2 times the unrestricted residual variance.
            return binary ? t * t : n * Math.log1p(t * t / (n - beta.length));
        }
    }

    private static double[][] design(LogistfCli.Design data, List<Integer> active) {
        double[][] x = new double[data.y().length][active.size()];
        for (int i = 0; i < x.length; i++) {
            for (int j = 0; j < active.size(); j++) x[i][j] = data.x()[i][active.get(j)];
        }
        return x;
    }

    private static Model fit(LogistfCli.Design data, List<Integer> active, boolean binary) {
        double[][] x = design(data, active);
        if (!binary) return linear(data.y(), x);
        var fit = FirthLogistic.fit(data.y(), x, data.offset(), FIRTH);
        if (!fit.converged()) {
            throw new IllegalArgumentException("Firth model failed (" + fit.reason() + "). Check design scaling");
        }
        int p = active.size();
        double[] covariance = fit.covariance();
        double[] se = new double[p];
        for (int j = 0; j < p; j++) se[j] = Math.sqrt(covariance[j * p + j]);
        return new Model(fit.coefficients(), se);
    }

    private static Model linear(double[] y, double[][] x) {
        int p = x[0].length;
        double[] scale = new double[p];
        for (double[] row : x) {
            for (int j = 0; j < p; j++) scale[j] = Math.hypot(scale[j], row[j]);
        }
        for (double s : scale) {
            if (!(s > 0 && Double.isFinite(s))) throw new IllegalArgumentException("Check zero or extreme columns");
        }
        for (double[] row : x) {
            for (int j = 0; j < p; j++) row[j] /= scale[j];
        }
        var matrix = new Array2DRowRealMatrix(x, false);
        var qr = new QRDecomposition(matrix, 1e-10);
        if (!qr.getSolver().isNonSingular()) {
            throw new IllegalArgumentException("Supply a full-rank design. Resolve collinear predictors");
        }
        var response = new ArrayRealVector(y, false);
        var estimate = qr.getSolver().solve(response);
        double residual = response.subtract(matrix.operate(estimate)).getNorm();
        if (!(residual > 1e-12 * response.getNorm() && Double.isFinite(residual))) {
            throw new IllegalArgumentException("Check response scale and exclude perfect fits");
        }
        double sigma = residual / Math.sqrt(y.length - p);
        var r = qr.getR();
        double[] beta = estimate.toArray();
        double[] se = new double[p];
        for (int j = 0; j < p; j++) {
            // Solve R'v = e_j. The norm of v gives the unscaled standard error.
            double[] v = new double[p];
            double norm = 0;
            for (int i = j; i < p; i++) {
                double value = i == j ? 1 : 0;
                for (int k = j; k < i; k++) value -= r.getEntry(k, i) * v[k];
                v[i] = value / r.getEntry(i, i);
                norm = Math.hypot(norm, v[i]);
            }
            beta[j] /= scale[j];
            se[j] = sigma * norm / scale[j];
            if (!Double.isFinite(beta[j]) || !Double.isFinite(se[j]) || se[j] <= 0) {
                throw new IllegalArgumentException("Rescale predictors or response to avoid numeric overflow");
            }
        }
        return new Model(beta, se);
    }
}
