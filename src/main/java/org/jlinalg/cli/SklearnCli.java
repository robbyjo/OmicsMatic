/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.stats.SklearnPca;

final class SklearnCli {
    private SklearnCli() {}

    private static final String HELP = """
            sklearn pca --matrix SAMPLES_BY_FEATURES.tsv[.gz] --out NEW_DIR
              [--reference-version 1.3.2|1.7.1] [--components INTEGER] [--variance FRACTION]
            Run native dense full-SVD PCA on finite values. The header starts with sample, followed by feature IDs.
            Centers each feature. Supply a prepared matrix if the study also requires feature scaling.
            The default 1.3.2 orients components by sample scores. Version 1.7.1 uses feature loadings.
            The optional fraction keeps components through the first cumulative ratio strictly above the target.
            The component cap is applied after variance selection. Outputs scores, loadings, means and variance tables.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("pls")) return SklearnPlsCli.run(args, out, err);
        if (args.length > 0 && args[0].equals("tsne")) return SklearnTsneCli.run(args, out, err);
        if (args.length == 0 || Arrays.stream(args).anyMatch(s -> s.equals("--help") || s.equals("-h"))) {
            out.print(HELP);
            if (args.length == 0 || !args[0].equals("pca")) {
                out.print(SklearnTsneCli.HELP);
                out.print(SklearnPlsCli.HELP);
            }
            return 0;
        }
        try {
            if (!args[0].equals("pca")) throw new IllegalArgumentException("Choose pca, pls or tsne");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("matrix", "out", "components", "variance", "reference-version"));
            return VariantScoreAnalysis.execute("sklearn", "pca", options, out, err,
                    (products, manifest, warnings) -> pca(options, products, manifest, warnings));
        } catch (RuntimeException e) {
            err.println("FAIL2. " + e.getMessage() + ". See sklearn pca --help.");
            return 2;
        }
    }

    private static void pca(Map<String,String> options, Path products, Map<String,Object> manifest,
                            List<String> warnings) throws IOException {
        String version = options.getOrDefault("reference-version", "1.3.2");
        var orientation = switch (version) {
            case "1.3.2" -> SklearnPca.Orientation.SAMPLE;
            case "1.7.1" -> SklearnPca.Orientation.FEATURE;
            default -> throw new IllegalArgumentException("Supported reference versions are 1.3.2 and 1.7.1");
        };
        Integer cap = options.containsKey("components") ? Integer.valueOf(options.get("components")) : null;
        Double target = options.containsKey("variance") ? Double.valueOf(options.get("variance")) : null;
        Path path = Path.of(FollowupSupport.required(options, "matrix"));
        Matrix matrix = read(path);
        var fit = SklearnPca.fit(matrix.values(), cap, target, orientation);
        String[] pcs = new String[fit.singularValues().length];
        for (int k = 0; k < pcs.length; k++) pcs[k] = "PC" + (k + 1);
        writeCoordinates(products, "scores.tsv", "sample", matrix.samples(), pcs, fit.scores());
        writeCoordinates(products, "loadings.tsv", "feature", matrix.features(), pcs, fit.loadings());
        try (var writer = VariantScoreAnalysis.output(products, "means.tsv", "feature", "mean")) {
            for (int k = 0; k < matrix.features().size(); k++) writer.printRecord(matrix.features().get(k), fit.means()[k]);
        }
        try (var writer = VariantScoreAnalysis.output(products, "variance.tsv", "component", "singular_value",
                "explained_variance", "explained_variance_ratio")) {
            for (int k = 0; k < pcs.length; k++) {
                writer.printRecord(pcs[k], fit.singularValues()[k], fit.explainedVariance()[k], fit.explainedVarianceRatio()[k]);
            }
        }
        if (matrix.samples().size() == 1) warnings.add("A single sample has no variance degrees of freedom. Explained variances and their ratios are undefined. Supply more observations for variance inference.");
        if (fit.zeroTotalVariance()) warnings.add("Total variance is numerically zero. Explained variance ratios are undefined. Check feature variability and scale.");
        if (fit.nonUniqueAxes()) warnings.add("Selected singular values include a repeated or numerically zero value. Individual axes can differ across SVD libraries. Compare the subspace for tied components.");
        if (fit.ambiguousSign()) warnings.add("Opposite-signed entries tie numerically for a component orientation. Its sign may differ across SVD libraries. Interpret scores together with their loadings.");
        manifest.put("reference_version", version);
        manifest.put("svd_solver", "full");
        manifest.put("samples", matrix.samples().size());
        manifest.put("features", matrix.features().size());
        manifest.put("retained_components", pcs.length);
        manifest.put("noise_variance", fit.noiseVariance());
        manifest.put("matrix_sha256", FollowupSupport.hash(path));
    }

    record Matrix(List<String> samples, List<String> features, double[][] values) {}

    static Matrix read(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("The matrix is empty");
            String[] fields = line.split("\\t", -1);
            if (fields.length < 2 || !fields[0].equals("sample")) throw new IOException("Expected header sample followed by feature IDs");
            var features = Arrays.asList(fields).subList(1, fields.length);
            if (features.stream().anyMatch(String::isBlank) || new HashSet<>(features).size() != features.size()) {
                throw new IOException("Supply distinct, nonblank feature IDs");
            }
            var seen = new HashSet<String>();
            var samples = new ArrayList<String>();
            var values = new ArrayList<double[]>();
            while ((line = reader.readLine()) != null) {
                var columns = line.split("\\t", -1);
                if (columns.length != fields.length) throw new IOException("Unexpected field count on line " + (samples.size() + 2));
                String sample = columns[0];
                if (sample.isBlank() || !seen.add(sample)) throw new IOException("Supply distinct, nonblank sample IDs");
                var row = new double[features.size()];
                for (int j = 0; j < row.length; j++) {
                    try {
                        row[j] = Double.parseDouble(columns[j + 1]);
                        if (!Double.isFinite(row[j])) throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Supply a finite numeric value for sample " + sample + ", feature " + features.get(j), e);
                    }
                }
                samples.add(sample);
                values.add(row);
            }
            return new Matrix(samples, features, values.toArray(double[][]::new));
        }
    }

    static void writeCoordinates(Path out, String name, String id, List<String> labels, String[] pcs,
                                         double[][] values) throws IOException {
        String[] header = new String[pcs.length + 1];
        header[0] = id;
        System.arraycopy(pcs, 0, header, 1, pcs.length);
        try (var writer = VariantScoreAnalysis.output(out, name, header)) {
            for (int i = 0; i < labels.size(); i++) {
                Object[] row = new Object[header.length];
                row[0] = labels.get(i);
                for (int k = 0; k < pcs.length; k++) row[k + 1] = values[i][k];
                writer.printRecord(row);
            }
        }
    }
}
