/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.*;
import org.jlinalg.mrpresso.MrPressoRandom;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Marker-wise mclust G=2 and empirical signal/noise summaries for P040. */
final class StudyMclust {
    private StudyMclust() {}
    private record Matrix(List<String> cells, List<String> markers, double[][] data) {}

    private static Matrix read(Path input) throws IOException {
        try (var table = open(input, "id")) {
            var headers = table.getHeaderNames();
            if (headers.size() < 2)
                throw new IOException("Supply at least one marker in addition to id");
            List<String> markers = headers.stream().filter(name -> !name.equals("id")).toList();
            int idColumn = headers.indexOf("id");
            for (String name : markers) if (name.isBlank() || name.chars().anyMatch(Character::isISOControl))
                throw new IOException("Use single-line marker names");
            var cells = new ArrayList<String>();
            var seen = new HashSet<String>();
            double[][] data = new double[markers.size()][1024];
            for (var row : table) {
                String id = field(row, "id");
                if (!seen.add(id) || id.chars().anyMatch(Character::isISOControl)) throw new IOException("Invalid or duplicate cell id at row " + row.getRecordNumber());
                int n = cells.size();
                if (n == data[0].length)
                    for (int j = 0; j < data.length; j++) data[j] = Arrays.copyOf(data[j], Math.multiplyExact(n, 2));
                cells.add(id);
                for (int j = 0; j < data.length; j++) data[j][n] = number(row.get(j < idColumn ? j : j+1), markers.get(j));
            }
            if (cells.size() < 3) throw new IOException("Supply at least three cells");
            for (int j = 0; j < data.length; j++) data[j] = Arrays.copyOf(data[j], cells.size());
            return new Matrix(cells, markers, data);
        }
    }

    static void run(Path input, Path dir, Map<String,String> options, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int seed = positive(options.getOrDefault("seed", "220224"), "seed");
        boolean emit = switch (options.getOrDefault("assignments", "true")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use true or false for --assignments");
        };
        var random = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        Matrix matrix = read(input);
        manifest.put("seed", seed);
        manifest.put("initialization_cells", Math.min(matrix.cells.size(), UnivariateMixture.SUBSET));
        manifest.put("cells", matrix.cells.size());
        manifest.put("marker_order", matrix.markers);
        manifest.put("assignments", emit);
        manifest.put("model", "Univariate Gaussian mixture, G=2, E and V, mclust 6.1.4 defaults");
        try (var summaries = output(dir, "results.tsv", "marker", "model", "bic", "signal", "noise",
                    "snr", "log2_snr", "log_likelihood", "class1_n", "class2_n", "class1_mean", "class2_mean",
                    "bic_E", "bic_V", "iterations", "assignment_sha256");
             var assignments = emit ? output(dir, "assignments.tsv", "cell", "marker", "component",
                    "posterior1", "posterior2") : null) {
            for (int j = 0; j < matrix.markers.size(); j++) {
                String marker = matrix.markers.get(j);
                double[] x = matrix.data[j];
                UnivariateMixture.Selection fits;
                try {
                    fits = UnivariateMixture.fit(x, random);
                } catch (IllegalArgumentException ex) {
                    throw new IOException(marker + ". " + ex.getMessage() + ". Inspect the marker values", ex);
                }
                if (fits.equal() == null || fits.variable() == null) {
                    String missing = fits.equal() == null ? "E" : "V";
                    warnings.add("WARNING. " + marker + " has a singular or nonfinite " + missing
                            + " fit. Review the values and the surviving model.");
                }
                var best = fits.best();
                double[][] z = best.posterior();
                var digest = MessageDigest.getInstance("SHA-256");
                int[] counts = new int[2];
                double[] sums = new double[2], compensation = new double[2];
                for (int i = 0; i < x.length; i++) {
                    int c = z[0][i] >= z[1][i] ? 0 : 1;
                    counts[c]++;
                    double value = x[i]-compensation[c];
                    double updated = sums[c]+value;
                    compensation[c] = (updated-sums[c])-value;
                    sums[c] = updated;
                    digest.update((byte)(c+1));
                    if (emit) assignments.printRecord(matrix.cells.get(i), marker, c+1, z[0][i], z[1][i]);
                }
                if (counts[0] == 0 || counts[1] == 0)
                    throw new IOException(marker + " has an empty assigned class. Check the distribution");
                double first = sums[0]/counts[0], second = sums[1]/counts[1];
                double high = Math.max(first, second), low = Math.min(first, second);
                double ratio = high/low;
                if (low <= 0 || ratio <= 0 || !Double.isFinite(ratio))
                    warnings.add("WARNING. " + marker + " has nonpositive noise or an invalid ratio. "
                            + "Check the two empirical means before using SNR or its logarithm.");
                summaries.printRecord(marker, best.model(), best.bic(), high, low, ratio, Math.log(ratio)/Math.log(2),
                        best.logLikelihood(), counts[0], counts[1], first, second,
                        fits.equal() == null ? "NA" : fits.equal().bic(),
                        fits.variable() == null ? "NA" : fits.variable().bic(), best.iterations(),
                        HexFormat.of().formatHex(digest.digest()));
            }
        }
    }
}
