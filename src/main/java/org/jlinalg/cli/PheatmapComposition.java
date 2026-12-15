/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class PheatmapComposition {
    static final String HELP = """
            pheatmap prepare-composition --matrix COUNTS.tsv[.gz] --out NEW [--xtabs-na-action pass|omit]
              Input a cross-tabulation of neighborhood (row) by cell type (column) for one group.
              Writes column proportions and the column-wise min-max scaled matrix used in P040.
              Constant or empty columns yield missing values with pass, or zeros with omit.
              Render matrix.tsv with --palette p040 --cluster-rows false --cluster-columns false.
            """;
    static final Set<String> OPTIONS = Set.of("matrix","out","xtabs-na-action");

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path file = Path.of(FollowupSupport.required(opts,"matrix"));
        String action = opts.getOrDefault("xtabs-na-action","pass");
        if (!Set.of("pass","omit").contains(action)) throw new IOException("--xtabs-na-action requires pass or omit");
        var frame = PheatmapMatrix.read(file);
        double[][] values = PheatmapNative.values(frame);
        int cols = frame.names().size();
        double[] totals = new double[cols], minima = new double[cols], maxima = new double[cols];
        Arrays.fill(minima, Double.POSITIVE_INFINITY);
        for (int i = 0; i < values.length; i++) {
            for (int j = 0; j < cols; j++) {
                double count = values[i][j];
                if (!Double.isFinite(count) || count < 0 || count != Math.rint(count))
                    throw new IOException("Expected a nonnegative integer count at " + frame.ids().get(i) + ", " + frame.names().get(j));
                totals[j] += count;
                if (totals[j] > 9007199254740991d) throw new IOException("Column total exceeds exact integer range in " + frame.names().get(j));
            }
        }
        for (double[] row : values) {
            for (int j = 0; j < cols; j++) {
                row[j] /= totals[j];
                minima[j] = Math.min(minima[j], row[j]);
                maxima[j] = Math.max(maxima[j], row[j]);
            }
        }
        var undefined = new ArrayList<String>();
        for (int j = 0; j < cols; j++) if (!(maxima[j] > minima[j])) undefined.add(frame.names().get(j));
        String[] header = PheatmapNative.header(frame.names());
        try (var proportions = VariantScoreAnalysis.output(dir,"proportions.tsv",header);
             var normalized = VariantScoreAnalysis.output(dir,"matrix.tsv",header)) {
            for (int i = 0; i < values.length; i++) {
                Object[] a = new Object[header.length], b = new Object[header.length];
                a[0] = b[0] = frame.ids().get(i);
                for (int j = 0; j < cols; j++) {
                    double proportion = values[i][j];
                    double scaled = (proportion - minima[j]) / (maxima[j] - minima[j]);
                    a[j+1] = PheatmapNative.number(proportion);
                    b[j+1] = PheatmapNative.number(Double.isNaN(scaled) && action.equals("omit") ? 0 : scaled);
                }
                proportions.printRecord(a);
                normalized.printRecord(b);
            }
        }
        if (!undefined.isEmpty()) warnings.add("Undefined min-max scaling in " + String.join(", ",undefined)
                + ". Output uses xtabs na." + action + ". Check the original R version or set --xtabs-na-action explicitly.");
        manifest.put("input_sha256",FollowupSupport.hash(file));
        manifest.put("xtabs_na_action",action);
        manifest.put("undefined_columns",undefined);
    }
    private PheatmapComposition() {}
}
