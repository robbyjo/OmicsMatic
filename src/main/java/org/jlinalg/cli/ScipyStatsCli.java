/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.Normal;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.ScipyCorrelation;
import org.jlinalg.stats.ScipyCorrelation.Column;
import org.jlinalg.stats.ScipyCorrelation.Diagnostic;
import org.jlinalg.stats.ScipyCorrelation.Method;
import org.jlinalg.stats.ScipyCorrelation.Missing;

final class ScipyStatsCli {
    private static final String HELP = """
            scipy-stats correlate --matrix samples.tsv[.gz] --method spearman|pearson --out NEW
              [--reference-version 1.10.1|1.10.0|1.8.0] [--alternative two-sided|less|greater]
              [--pairs pairs.tsv[.gz] | --groups groups.tsv[.gz]] [--nan-policy propagate|omit|raise]
            [--p009-confidence LEVEL] adds the P009 study notebook's two-sided Pearson interval.
            Header sample then named feature columns. One row per observation.
            Pairs header: feature_a, feature_b. Groups header: feature, group. Use tab delimiters.
            Default: test each distinct unordered feature pair. Explicit pairs retain supplied order.
            nan-policy applies to Spearman only. Output: correlations.tsv, warnings and manifest.
            """;
    private ScipyStatsCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP);
            out.println(ScipyStatsTest.HELP);
            return 0;
        }
        if (args[0].equals("test")) return ScipyStatsTest.run(args, out, err);
        if (!args[0].equals("correlate")) {
            err.println("FAIL2. Choose scipy-stats correlate or scipy-stats test.");
            return 2;
        }
        if (Arrays.stream(args).anyMatch(x -> x.equals("--help") || x.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("matrix", "method", "reference-version", "alternative", "nan-policy", "pairs", "groups", "p009-confidence", "out"));
            return VariantScoreAnalysis.execute("scipy-stats", "correlate", options, out, err,
                    (dir, manifest, warnings) -> correlate(options, dir, manifest, warnings));
        } catch (RuntimeException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scipy-stats correlate --help.");
            return 2;
        }
    }

    private record Matrix(List<String> features, Map<String,Integer> indices, Column[] columns, int samples) {}
    private record Settings(Method method, Missing missing, Alternative alternative, String version, Double criticalValue) {}

    private static void correlate(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        if (options.containsKey("pairs") && options.containsKey("groups")) throw new IllegalArgumentException("Choose one pair-selection file");
        Method method = switch (FollowupSupport.required(options, "method")) {
            case "spearman" -> Method.SPEARMAN;
            case "pearson" -> Method.PEARSON;
            default -> throw new IllegalArgumentException("Choose pearson or spearman");
        };
        if (method == Method.PEARSON && options.containsKey("nan-policy")) throw new IllegalArgumentException("The original pearsonr has no nan_policy option");
        Missing missing = switch (options.getOrDefault("nan-policy", "propagate")) {
            case "propagate" -> Missing.PROPAGATE;
            case "omit" -> Missing.OMIT;
            case "raise" -> Missing.RAISE;
            default -> throw new IllegalArgumentException("Choose propagate, omit or raise for nan-policy");
        };
        Alternative alternative = switch (options.getOrDefault("alternative", "two-sided")) {
            case "two-sided" -> Alternative.TWO_SIDED;
            case "less" -> Alternative.LESS;
            case "greater" -> Alternative.GREATER;
            default -> throw new IllegalArgumentException("Choose two-sided, less or greater");
        };
        String version = options.getOrDefault("reference-version", "1.10.1");
        Double critical = null;
        if (options.containsKey("p009-confidence")) {
            double level = Double.parseDouble(options.get("p009-confidence"));
            if (!(level > 0 && level < 1) || method != Method.PEARSON || alternative != Alternative.TWO_SIDED) {
                throw new IllegalArgumentException("The P009 interval requires two-sided Pearson correlation and 0 < confidence level < 1");
            }
            critical = Normal.quantile(1 - (1 - level) / 2, 0, 1, true, false);
            manifest.put("interval_method", "P009 study notebook Fisher interval");
            manifest.put("confidence_level", level);
        }
        var settings = new Settings(method, missing, alternative, version, critical);
        Path input = Path.of(FollowupSupport.required(options, "matrix"));
        Matrix matrix = matrix(input, method);
        var counts = new EnumMap<Diagnostic,Long>(Diagnostic.class);
        var examples = new EnumMap<Diagnostic,String>(Diagnostic.class);
        long pairs = 0;
        String[] header = critical == null ? new String[]{"feature_a","feature_b","n","statistic","pvalue"}
                : new String[]{"feature_a","feature_b","n","statistic","pvalue","ci_low","ci_high"};
        try (var writer = VariantScoreAnalysis.output(dir, "correlations.tsv", header)) {
            if (options.containsKey("pairs")) {
                Path pairFile = Path.of(options.get("pairs"));
                try (var reader = FollowupSupport.textReader(pairFile)) {
                    if (!"feature_a\tfeature_b".equals(reader.readLine())) throw new IOException("Expected tab-separated pair header feature_a and feature_b");
                    String line;
                    while ((line = reader.readLine()) != null) {
                        var fields = line.split("\\t", -1);
                        if (fields.length != 2) throw new IOException("Expected two feature IDs in each pair");
                        writePair(matrix, index(matrix,fields[0]), index(matrix,fields[1]), settings, writer, counts, examples);
                        pairs++;
                    }
                }
                manifest.put("pairs_sha256", FollowupSupport.hash(pairFile));
            } else {
                List<List<Integer>> groups;
                if (options.containsKey("groups")) {
                    Path groupFile = Path.of(options.get("groups"));
                    groups = groups(groupFile, matrix);
                    manifest.put("groups_sha256", FollowupSupport.hash(groupFile));
                } else {
                    var all = new ArrayList<Integer>();
                    for (int i = 0; i < matrix.columns.length; i++) all.add(i);
                    groups = List.of(all);
                }
                for (var group : groups) {
                    for (int a = 0; a < group.size(); a++) {
                        for (int b = a + 1; b < group.size(); b++) {
                            writePair(matrix, group.get(a), group.get(b), settings, writer, counts, examples);
                            pairs++;
                        }
                    }
                }
            }
        }
        if (pairs == 0) throw new IOException("No feature pairs selected. Supply two features in a group or an explicit pair");
        for (var entry : counts.entrySet()) {
            String advice = switch (entry.getKey()) {
                case CONSTANT -> "A constant input has undefined correlation.";
                case NEAR_CONSTANT -> "Nearly constant input can reduce Pearson precision.";
                case NONFINITE -> "Nonfinite input propagated to the result.";
                case TOO_FEW -> "Too few observations for an estimate or its p-value.";
                case OMITTED -> "The original masked Spearman calculation used paired finite observations. Check n.";
                default -> throw new IllegalStateException("Unexpected diagnostic");
            };
            warnings.add(advice + " Pairs affected: " + entry.getValue() + ". Example: " + examples.get(entry.getKey()));
        }
        if (method == Method.PEARSON && alternative != Alternative.TWO_SIDED && version.equals("1.10.0")) {
            warnings.add("SciPy 1.10.0 used the magnitude of r to select a one-sided Pearson tail. For signed one-sided inference select the corrected 1.10.1 profile and a new output directory.");
        }
        manifest.put("reference_version", version);
        manifest.put("method", options.get("method"));
        manifest.put("alternative", options.getOrDefault("alternative", "two-sided"));
        if (method == Method.SPEARMAN) manifest.put("nan_policy", options.getOrDefault("nan-policy", "propagate"));
        manifest.put("tested_pairs", pairs);
        manifest.put("samples", matrix.samples);
        manifest.put("features", matrix.features.size());
        manifest.put("matrix_sha256", FollowupSupport.hash(input));
    }

    private static int index(Matrix matrix, String name) throws IOException {
        Integer found = matrix.indices.get(name);
        if (found == null) throw new IOException("Unknown feature in pair selection: " + name);
        return found;
    }

    private static List<List<Integer>> groups(Path path, Matrix matrix) throws IOException {
        var selected = new LinkedHashMap<String,List<Integer>>();
        var seen = new HashSet<Integer>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!"feature\tgroup".equals(reader.readLine())) throw new IOException("Expected tab-separated group header feature and group");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.split("\\t", -1);
                if (fields.length != 2 || fields[1].isBlank()) throw new IOException("Each selected feature needs a group");
                int i = index(matrix, fields[0]);
                if (!seen.add(i)) throw new IOException("Duplicate grouped feature: " + fields[0]);
                selected.computeIfAbsent(fields[1], key -> new ArrayList<>()).add(i);
            }
        }
        return new ArrayList<>(selected.values());
    }

    private static void writePair(Matrix matrix, int a, int b, Settings s, VariantScoreAnalysis.TableWriter writer,
                                  Map<Diagnostic,Long> counts, Map<Diagnostic,String> examples) throws IOException {
        String left = matrix.features.get(a), right = matrix.features.get(b);
        ScipyCorrelation.Result r;
        try {
            r = ScipyCorrelation.test(matrix.columns[a], matrix.columns[b], s.alternative, s.missing, s.version);
        } catch (IllegalArgumentException ex) {
            throw new IOException(left + " / " + right + ": " + ex.getMessage(), ex);
        }
        if (s.criticalValue == null) {
            writer.printRecord(left, right, r.n(), r.statistic(), r.probability());
        } else {
            if (Math.abs(r.statistic()) == 1) {
                throw new IOException("The P009 interval helper is undefined at an exact correlation of ±1 for "
                        + left + " / " + right + ". Omit --p009-confidence for the coefficient and p-value alone");
            }
            double fisher = 0.5 * (Math.log1p(r.statistic()) - Math.log1p(-r.statistic()));
            double width = s.criticalValue / Math.sqrt(r.n() - 3);
            writer.printRecord(left, right, r.n(), r.statistic(), r.probability(),
                    Math.tanh(fisher - width), Math.tanh(fisher + width));
        }
        if (r.diagnostic() != Diagnostic.NONE) {
            counts.merge(r.diagnostic(), 1L, Long::sum);
            if (!examples.containsKey(r.diagnostic())) examples.put(r.diagnostic(), left + " / " + right);
        }
    }

    private static Matrix matrix(Path path, Method method) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty matrix file");
            String[] cells = header.split("\\t", -1);
            if (!cells[0].equals("sample") || cells.length < 2) throw new IOException("Expected header sample followed by feature IDs");
            List<String> features = Arrays.asList(cells).subList(1,cells.length);
            var indices = new HashMap<String,Integer>();
            for (int j = 0; j < features.size(); j++) {
                String name = features.get(j);
                if (name.isBlank() || indices.put(name,j) != null) throw new IOException("Duplicate or blank matrix feature ID: " + name);
            }
            var rows = new ArrayList<double[]>();
            var sampleIds = new HashSet<String>();
            String line;
            while ((line = reader.readLine()) != null) {
                var fields = line.split("\\t", -1);
                if (fields.length != cells.length) throw new IOException("Wrong field count on line " + (rows.size()+2));
                if (fields[0].isBlank() || !sampleIds.add(fields[0])) throw new IOException("Duplicate or blank sample identifier");
                double[] row = new double[features.size()];
                for (int j = 0; j < row.length; j++) {
                    String token = fields[j+1].trim();
                    try {
                        row[j] = switch (token.toLowerCase(java.util.Locale.ROOT)) {
                            case "", "na", "nan" -> Double.NaN;
                            case "+inf", "inf", "+infinity", "infinity" -> Double.POSITIVE_INFINITY;
                            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
                            default -> Double.parseDouble(token);
                        };
                    } catch (NumberFormatException ex) {
                        throw new IOException("Invalid value for " + features.get(j) + " in sample " + fields[0], ex);
                    }
                }
                rows.add(row);
            }
            Column[] columns = new Column[features.size()];
            for (int j = 0; j < columns.length; j++) {
                double[] data = new double[rows.size()];
                for (int i = 0; i < data.length; i++) data[i] = rows.get(i)[j];
                columns[j] = new Column(data, method);
            }
            return new Matrix(features, indices, columns, rows.size());
        }
    }
}
