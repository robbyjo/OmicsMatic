/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegratorFactory;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;
import org.jlinalg.plot.PheatmapPreparation;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-step latent Gaussian correlations. Cut points use all observations or the paired margins. */
final class PsychOrdinal {
    private PsychOrdinal() {}
    private static final int MISSING = Integer.MIN_VALUE;

    static void run(Path input, Path dir, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        double correct = number(opts.getOrDefault("correct", "0.5"), "--correct");
        if (correct < 0 || correct > 1) throw new IOException("Use --correct between 0 and 1");
        List<String> names;
        var rows = new ArrayList<int[]>();
        int min = Integer.MAX_VALUE, max = Integer.MIN_VALUE;
        int missing = 0;
        try (var table = open(input)) {
            names = opts.containsKey("columns") ? StudyStatsTable.names(opts.get("columns")) : table.getHeaderNames();
            if (names.size() < 2 || !table.getHeaderNames().containsAll(names) || names.contains("trait"))
                throw new IOException("Choose at least two existing variables. Reserve trait for the output axis");
            for (var record : table) {
                int[] row = new int[names.size()];
                for (int i = 0; i < row.length; i++) {
                    String raw = field(record, names.get(i));
                    if (raw.equals("NA")) {
                        row[i] = MISSING;
                        missing++;
                        continue;
                    }
                    double x = number(raw, names.get(i));
                    if (x <= Integer.MIN_VALUE || x > Integer.MAX_VALUE || x != (int) x)
                        throw new IOException("Expected ordinal integers or NA in " + names.get(i));
                    row[i] = (int) x;
                    min = Math.min(min, row[i]);
                    max = Math.max(max, row[i]);
                }
                rows.add(row);
            }
        }
        if (rows.isEmpty() || max <= min || (long) max - min >= 8)
            throw new IOException("Supply ordinal data spanning 2 to 8 consecutive integer levels");
        int p = names.size(), width = max - min + 1;
        double[][] counts = new double[p][width];
        for (int[] row : rows) for (int j = 0; j < p; j++)
            if (row[j] != MISSING) counts[j][row[j] - min]++;
        boolean local = false;
        for (int j = 0; j < p; j++) {
            if (Arrays.stream(counts[j]).filter(x -> x > 0).count() < 2)
                throw new IOException("Remove the constant or missing variable " + names.get(j));
            if (counts[j][width - 1] == 0) local = true;
        }
        if (local) warnings.add("Unequal category maxima. Estimated thresholds separately for each pair."
                + " Review corrected cells in pairs.tsv.");
        else if (opts.containsKey("correct")) warnings.add("Global thresholds ignore --correct in psych 2.3.3.");
        if (missing > 0) warnings.add("Pairwise deletion of NA values. Review pair counts before interpreting correlations.");
        meta.put("global_thresholds", !local);
        meta.put("missing", missing);
        meta.put("rows", rows.size());
        double[][] rho = new double[p][p];
        int fixed = 0;
        try (var pairs = output(dir, "pairs.tsv", "first", "second", "n", "corrected_cells", "raw_rho", "loss");
             var cuts = output(dir, "thresholds.tsv", "first", "second", "variable", "level", "threshold")) {
            for (int i = 0; i < p; i++) {
                rho[i][i] = 1;
                for (int j = 0; j < i; j++) {
                    double[][] tab = new double[width][width];
                    int n = 0;
                    for (int[] row : rows) if (row[i] != MISSING && row[j] != MISSING) {
                        tab[row[i] - min][row[j] - min]++;
                        n++;
                    }
                    String a = names.get(i), b = names.get(j);
                    var est = estimate(tab, counts[i], counts[j], local, correct, n, a, b, min, cuts);
                    rho[i][j] = rho[j][i] = est.rho;
                    fixed += est.corrected;
                    pairs.printRecord(a, b, n, est.corrected, est.rho, est.loss);
                    if (Math.abs(est.rho) > 0.999) warnings.add("Near-perfect correlation for " + a + " and " + b
                            + ". Inspect sparse cells and redundant variables.");
                }
            }
        }
        if (fixed > 0) warnings.add("Applied continuity correction to " + fixed + " empty cells. Review pairs.tsv.");
        var eigen = new EigenDecomposition(new Array2DRowRealMatrix(rho));
        double[] roots = eigen.getRealEigenvalues();
        if (roots[p - 1] < Math.ulp(1.0)) {
            warnings.add("WARNING. The raw matrix was not positive definite. Review raw-rho.tsv."
                    + " Clustering uses the smoothed correlation matrix.");
            PsychFactors.matrix(dir, "raw-rho.tsv", "trait", names, rho);
            for (int i = 0; i < p; i++) if (roots[i] < 1e-12) roots[i] = 1e-10;
            RealMatrix fixedMatrix = eigen.getV().multiply(new DiagonalMatrix(roots)).multiply(eigen.getVT());
            for (int i = 0; i < p; i++) for (int j = 0; j < i; j++)
                rho[i][j] = rho[j][i] = fixedMatrix.getEntry(i, j)
                        / Math.sqrt(fixedMatrix.getEntry(i, i) * fixedMatrix.getEntry(j, j));
        }
        PsychFactors.matrix(dir, "rho.tsv", "trait", names, rho);
        var tree = PheatmapPreparation.prepare(rho, "none", true, false, "euclidean", "euclidean",
                "complete", null, null, "#DDDDDD").rowTree();
        try (var t = output(dir, "tree.tsv", "merge", "left", "right", "height");
             var order = output(dir, "order.tsv", "position", "trait")) {
            for (int i = 0; i < p - 1; i++)
                t.printRecord(i + 1, tree.merge()[i][0], tree.merge()[i][1], tree.height()[i]);
            for (int i = 0; i < p; i++) order.printRecord(i + 1, names.get(tree.order()[i]));
        }
    }

    private record Estimate(double rho, double loss, int corrected) {}

    private static Estimate estimate(double[][] tab, double[] cx, double[] cy, boolean local, double correct,
                                     int n, String a, String b, int min, VariantScoreAnalysis.TableWriter out)
            throws IOException {
        int w = tab.length;
        double[] sx = new double[w], sy = new double[w];
        for (int i = 0; i < w; i++) for (int j = 0; j < w; j++) {
            sx[i] += tab[i][j];
            sy[j] += tab[i][j];
        }
        if (active(sx).length < 2 || active(sy).length < 2)
            throw new VariantScoreAnalysis.Unavailable("Insufficient paired variation for " + a + " and " + b);
        int[] x = active(local ? sx : cx), y = active(local ? sy : cy);
        var data = new double[x.length][y.length];
        int corrected = 0;
        for (int i = 0; i < x.length; i++) for (int j = 0; j < y.length; j++) {
            double z = tab[x[i]][y[j]];
            if (local && z == 0 && correct > 0) {
                z = correct;
                sx[x[i]] += correct;
                sy[y[j]] += correct;
                corrected++;
            }
            data[i][j] = z / n;
        }
        // psych uses the original pair count as denominator even after the zero-cell correction.
        double[] u = thresholds(x, local ? sx : cx, local ? n : Arrays.stream(cx).sum());
        double[] v = thresholds(y, local ? sy : cy, local ? n : Arrays.stream(cy).sum());
        for (int i = 1; i < x.length; i++) out.printRecord(a, b, a, x[i - 1] + min, u[i]);
        for (int j = 1; j < y.length; j++) out.printRecord(a, b, b, y[j - 1] + min, v[j]);
        var best = new BrentOptimizer(Math.sqrt(Math.ulp(1.0)), Math.pow(Math.ulp(1.0), 0.25) / 3)
                .optimize(new MaxEval(200), new SearchInterval(-1, 1, 2 - Math.sqrt(5)),
                        GoalType.MINIMIZE, new UnivariateObjectiveFunction(r -> loss(r, u, v, data)));
        if (!Double.isFinite(best.getValue())) throw new IOException("Undefined likelihood for " + a + " and " + b);
        return new Estimate(best.getPoint(), best.getValue(), corrected);
    }

    private static int[] active(double[] values) {
        return java.util.stream.IntStream.range(0, values.length).filter(i -> values[i] > 0).toArray();
    }

    private static double[] thresholds(int[] levels, double[] counts, double denominator) throws IOException {
        double[] cuts = new double[levels.length + 1];
        cuts[0] = Double.NEGATIVE_INFINITY;
        cuts[levels.length] = Double.POSITIVE_INFINITY;
        double sum = 0;
        for (int i = 1; i < levels.length; i++) {
            sum += counts[levels[i - 1]];
            if (!(sum < denominator)) throw new IOException("Invalid corrected thresholds. Check sparse levels or use --correct 0");
            cuts[i] = jdistlib.Normal.quantile(sum / denominator, 0, 1, true, false);
        }
        return cuts;
    }

    private static double loss(double r, double[] u, double[] v, double[][] data) {
        double[][] cumulative = new double[u.length][v.length];
        double result = 0;
        for (int i = 1; i < u.length; i++) for (int j = 1; j < v.length; j++) {
            double mass = data[i - 1][j - 1];
            cumulative[i][j] = cdf(u[i], v[j], r);
            if (mass == 0) continue;
            double prob = cumulative[i][j] - cumulative[i - 1][j] - cumulative[i][j - 1] + cumulative[i - 1][j - 1];
            if (!(prob > 0)) return Double.POSITIVE_INFINITY;
            result -= mass * Math.log(prob);
        }
        return result;
    }

    private static final org.apache.commons.math3.analysis.integration.gauss.GaussIntegrator RULE =
            new GaussIntegratorFactory().legendre(32, 0, 1);

    // Integrate the bivariate normal derivative from independence. The substitution
    // r = sin(theta) removes the square-root singularity at either end.
    private static double cdf(double x, double y, double rho) {
        double a = jdistlib.Normal.cumulative(x, 0, 1, true, false);
        double b = jdistlib.Normal.cumulative(y, 0, 1, true, false);
        if (!Double.isFinite(x) || !Double.isFinite(y) || rho == 0) return a * b;
        double arc = Math.asin(rho);
        double integral = RULE.integrate(t -> {
            double s = Math.sin(arc * t);
            double d = (x - y) * (x - y) / (1 - s) + (x + y) * (x + y) / (1 + s);
            return Math.exp(-0.25 * d);
        });
        return a * b + arc * integral / (2 * Math.PI);
    }
}
