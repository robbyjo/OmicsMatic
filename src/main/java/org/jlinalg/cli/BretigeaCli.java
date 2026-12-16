/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Relative marker scores following BRETIGEA 1.0.3 findCells and R015 preprocessing. */
final class BretigeaCli {
    private BretigeaCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    bretigea score --input expression.tsv --markers markers.tsv --out NEW_DIR
                        [--nmarker 50] [--method SVD|PCA] [--scale both|true|false] [--pcs pcs.tsv]
                    Supply prepared gene-by-sample values (gene then sample IDs), ranked markers
                    (markers, cell) and optionally sample-by-PC values (sample then PC names).
                    R015 used TPM, human markers and both SVD variants. Scores are relative,
                    not fractions. PC correlations are diagnostics. No adjustment is applied.
                    Missing files skip (3). Invalid data fail (2). See WARNINGS.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("score")) throw new IllegalArgumentException("Use bretigea score --help");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "markers", "pcs", "method", "scale", "nmarker", "out"));
            return VariantScoreAnalysis.execute("bretigea", "score", opts, out, err,
                    (dir, manifest, warnings) -> score(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bretigea score --help.");
            return 2;
        }
    }

    private static void score(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        String method = opts.getOrDefault("method", "SVD").toUpperCase(Locale.ROOT);
        String scale = opts.getOrDefault("scale", "both");
        if (!Set.of("SVD", "PCA").contains(method) || !Set.of("both", "true", "false").contains(scale))
            throw new IOException("Specify --method SVD or PCA and --scale both, true or false");
        int limit = FollowupSupport.integer(opts, "nmarker", 50, 2, Integer.MAX_VALUE);
        manifest.put("method", method);
        manifest.put("scale", scale);
        manifest.put("nmarker", limit);
        manifest.put("implementation", "native Java, BRETIGEA 1.0.3 findCells scores");
        var expression = input(opts, "input");
        var markers = input(opts, "markers");
        manifest.put("input_sha256", expression.sha256());
        manifest.put("markers_sha256", markers.sha256());
        var panel = new LinkedHashMap<String,List<String>>();
        var needed = new HashSet<String>();
        try (var table = open(markers.path(), "markers", "cell")) {
            for (var row : table) {
                String symbol = field(row, "markers");
                panel.computeIfAbsent(field(row, "cell"), k -> new ArrayList<>()).add(symbol);
                needed.add(symbol);
            }
        }
        if (panel.isEmpty()) throw new IOException("Supply ranked rows in --markers");
        var matrix = readMatrix(expression.path(), "gene", needed);
        var samples = matrix.columns();
        if (samples.size() < 2) throw new IOException("Supply at least two samples");
        var selected = new LinkedHashMap<String,List<double[]>>();
        try (var audit = output(dir, "selection.tsv", "cell", "rank", "markers", "decision")) {
            for (var group : panel.entrySet()) {
                String cell = group.getKey();
                var genes = new ArrayList<double[]>();
                int rank = 0;
                for (String symbol : group.getValue()) {
                    var values = matrix.rows().get(symbol);
                    String decision;
                    if (genes.size() == limit) decision = "past_limit";
                    else if (values == null) decision = "absent";
                    else if (Arrays.stream(values).noneMatch(x -> x > 0)) decision = "no_positive";
                    else {
                        decision = "selected";
                        genes.add(values);
                    }
                    audit.printRecord(cell, ++rank, symbol, decision);
                }
                if (genes.size() < 2)
                    throw new IOException(cell + " needs at least two matched markers with positive expression. Check the symbol mapping");
                if (genes.size() < limit)
                    warnings.add("WARNING. " + cell + " used " + genes.size() + " of " + limit +
                            " requested markers. Review selection.tsv and gene symbols before interpreting scores.");
                selected.put(cell, genes);
            }
        }
        var scores = new LinkedHashMap<String,double[]>();
        for (boolean center : new boolean[]{true, false}) {
            if (!scale.equals("both") && center != Boolean.parseBoolean(scale)) continue;
            for (var entry : selected.entrySet()) {
                String name = entry.getKey() + (center || !scale.equals("both") ? "" : "_unscaled");
                if (name.equals("sample") || scores.containsKey(name))
                    throw new IOException("Rename cell type to avoid duplicate output column " + name);
                scores.put(name, component(name, entry.getValue(), center, method.equals("PCA")));
            }
        }
        var headers = new ArrayList<>(scores.keySet());
        headers.add(0, "sample");
        try (var output = output(dir, "scores.tsv", headers.toArray(String[]::new))) {
            for (int i = 0; i < samples.size(); i++) {
                Object[] fields = new Object[headers.size()];
                fields[0] = samples.get(i);
                int j = 1;
                for (var values : scores.values()) fields[j++] = values[i];
                output.printRecord(fields);
            }
        }
        if (opts.containsKey("pcs")) {
            var pcs = input(opts, "pcs");
            manifest.put("pcs_sha256", pcs.sha256());
            correlations(dir, samples, scores, readMatrix(pcs.path(), "sample", null));
            pcs.check();
        }
        markers.check();
        expression.check();
        manifest.put("samples", samples.size());
        manifest.put("cell_types", panel.size());
        manifest.put("scores_are_fractions", false);
        manifest.put("adjustment_applied", false);
    }

    private record Matrix(List<String> columns, Map<String,double[]> rows) {}

    private static Matrix readMatrix(Path path, String key, Set<String> needed) throws IOException {
        var rows = new HashMap<String,double[]>();
        var seen = new HashSet<String>();
        try (var table = open(path, key)) {
            var header = table.getHeaderNames();
            if (!header.get(0).equals(key) || header.size() < 2 || header.stream().anyMatch(String::isBlank))
                throw new IOException("Start the table with " + key + " followed by named numeric columns");
            var columns = header.subList(1, header.size());
            for (var row : table) {
                String id = field(row, key);
                if (!seen.add(id)) throw new IOException("Resolve duplicate " + key + " ID " + id);
                double[] values = new double[columns.size()];
                for (int i = 0; i < values.length; i++)
                    values[i] = number(row.get(i + 1), columns.get(i));
                if (needed == null || needed.contains(id)) rows.put(id, values);
            }
            return new Matrix(columns, rows);
        }
    }

    private static double[] component(String name, List<double[]> genes, boolean center, boolean pca)
            throws IOException {
        // Normalize the whole block by one constant for numerical range. This
        // preserves the singular vectors. Restore the magnitude for prcomp$x.
        double max = 0;
        for (var gene : genes) for (double v : gene) max = Math.max(max, Math.abs(v));
        double[][] data = new double[genes.size()][];
        for (int i = 0; i < data.length; i++) {
            data[i] = genes.get(i).clone();
            for (int j = 0; j < data[i].length; j++) data[i][j] /= max;
            // prcomp centers by default even when findCells scale is false.
            if (center || pca) subtractMean(data[i]);
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(data, false));
        var d = svd.getSingularValues();
        if (d[0] - d[1] <= 1e-12 * d[0])
            throw new IOException(name + " has no unique leading component. Check marker variation");
        double[] scores = svd.getV().getColumn(0);
        double sum = 0;
        int count = 0;
        for (var gene : data) {
            double r = pearson(scores, gene);
            if (Double.isFinite(r)) {
                sum += r;
                count++;
            }
        }
        if (count == 0 || Math.abs(sum) <= 1e-12 * count)
            throw new IOException(name + " has undefined marker orientation. Check marker correlations");
        for (int j = 0; j < scores.length; j++) {
            if (sum < 0) scores[j] = -scores[j];
            if (pca) scores[j] *= d[0] * max;
            if (!Double.isFinite(scores[j])) throw new IOException("Rescale extreme expression values in " + name);
        }
        return scores;
    }

    private static void subtractMean(double[] x) {
        if (constant(x)) {
            Arrays.fill(x, 0);
            return;
        }
        double mean = Arrays.stream(x).average().orElseThrow();
        for (int i = 0; i < x.length; i++) x[i] -= mean;
    }

    private static boolean constant(double[] x) {
        for (double v : x) if (v != x[0]) return false;
        return true;
    }

    private static double pearson(double[] x, double[] y) {
        if (constant(x) || constant(y)) return Double.NaN;
        double mx = Arrays.stream(x).average().orElseThrow();
        double my = Arrays.stream(y).average().orElseThrow();
        double xx = 0, yy = 0, xy = 0;
        for (int i = 0; i < x.length; i++) {
            double a = x[i] - mx;
            double b = y[i] - my;
            xx += a * a;
            xy += a * b;
            yy += b * b;
        }
        return xy / (Math.sqrt(xx) * Math.sqrt(yy));
    }

    private static void correlations(Path dir, List<String> samples, Map<String,double[]> scores,
                                     Matrix pcs) throws IOException {
        if (!pcs.rows().keySet().equals(new HashSet<>(samples)))
            throw new IOException("Match --pcs sample IDs exactly to the expression samples");
        try (var result = output(dir, "correlations.tsv", "score", "pc", "pearson_r")) {
            for (int i = 0; i < pcs.columns().size(); i++) {
                String pc = pcs.columns().get(i);
                double[] values = new double[samples.size()];
                for (int j = 0; j < values.length; j++) values[j] = pcs.rows().get(samples.get(j))[i];
                for (var score : scores.entrySet()) {
                    double r = pearson(score.getValue(), values);
                    if (!Double.isFinite(r)) throw new IOException("Check variance and numeric range of PC " + pc);
                    result.printRecord(score.getKey(), pc, r);
                }
            }
        }
    }
}
