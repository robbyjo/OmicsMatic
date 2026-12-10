/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Published R Markdown scaling, outlier threshold and separately labeled fraction interpretations. */
final class MoscoverNativeEstimate {
    private MoscoverNativeEstimate() {}

    private record Score(String id, double raw) {}

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path input = Path.of(FollowupSupport.required(options, "scores"));
        List<Score> scores = readScores(input);
        long repeated = scores.size() - scores.stream().map(Score::id).distinct().count();
        if (repeated > 0) warnings.add(repeated + " repeated sample ID rows contributed separately to the cohort, following the original report.");
        manifest.put("repeated_id_rows", repeated);
        double[] raw = scores.stream().mapToDouble(Score::raw).toArray();
        double center = MoscoverNativeCli.median(raw);
        double[] scaled = scores.stream().mapToDouble(s -> s.raw() - center + 0.5).toArray();
        for (double value : scaled) {
            if (Double.isNaN(value)) throw new IOException("Cohort rescaling produced NA/NaN; the source quantile requires complete scaled scores");
        }
        double[] ordered = scaled.clone();
        Arrays.sort(ordered);
        double q1 = quantile(ordered, 0.25);
        double q3 = quantile(ordered, 0.75);
        double iqr = q3 - q1;
        double threshold = q1 - 1.5 * iqr;
        int called = 0;
        try (var writer = Files.newBufferedWriter(work.resolve("estimates.tsv"))) {
            writer.write("id\tchrY_norm\tchrY_norm_scaled\tmLOY_bin\tmLOY_CF_script\tmLOY_CF_equation\n");
            for (int i = 0; i < scores.size(); i++) {
                double x = scaled[i];
                boolean below = x < threshold;
                if (below) called++;
                // The final ifelse in the v1 notebook overwrites the previous two assignments.
                double literal = x >= 0.5 ? 0 : x;
                double equation = x <= 0 ? 1 : x >= 0.5 ? 0 : 1 - 2 * x;
                writer.write(String.join("\t", scores.get(i).id(), f(scores.get(i).raw()), f(x),
                        Double.isNaN(threshold) ? "NA" : below ? "1" : "0", f(literal), f(equation)));
                writer.newLine();
            }
        }
        Files.writeString(work.resolve("cohort.tsv"), "samples\tmedian_raw\tq1\tq3\tiqr\tthreshold\n"
                + String.join("\t", Integer.toString(scores.size()), f(center), f(q1), f(q3), f(iqr), f(threshold)) + "\n");
        warnings.add("mLOY_CF_script preserves the last assignment in release v1. mLOY_CF_equation implements the piecewise formula printed in the same notebook. The two definitions can differ below scaled coverage 0.5.");
        if (scores.isEmpty()) warnings.add("The cohort contains zero scored samples; the source summary statistics are unavailable.");
        manifest.put("cohort_size", scores.size());
        manifest.put("below_threshold", called);
    }

    private static String f(double value) {
        return MoscoverNativeCli.field(value);
    }

    private static double quantile(double[] x, double p) {
        if (x.length == 0) return Double.NaN;
        double position = 1 + (x.length - 1) * p;
        int left = (int) Math.floor(position) - 1;
        double fraction = position - (left + 1);
        if (fraction == 0 || x[left] == x[left+1]) return x[left];
        return (1 - fraction) * x[left] + fraction * x[left+1];
    }

    private static List<Score> readScores(Path path) throws IOException {
        var result = new ArrayList<Score>();
        try (var reader = FollowupSupport.textReader(path)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Missing id and chrY_norm header in " + path);
            List<String> header = Arrays.asList(first.replaceFirst("^\uFEFF", "").split("\t", -1));
            int id = header.indexOf("id");
            int value = header.indexOf("chrY_norm");
            if (id < 0 || value < 0 || new HashSet<>(header).size() != header.size()) {
                throw new IOException("Scores require unique column names including id and chrY_norm");
            }
            String line;
            int row = 1;
            while ((line = reader.readLine()) != null) {
                row++;
                if (line.isBlank()) continue;
                String[] cells = line.split("\t", -1);
                if (cells.length != header.size()) throw new IOException("Wrong number of score fields at row " + row);
                if (cells[id].isBlank()) throw new IOException("Missing sample id at row " + row);
                double raw = MoscoverNativeCli.number(cells[value], "chrY_norm at row " + row);
                if (Double.isNaN(raw)) throw new IOException("Missing chrY_norm at row " + row + "; the original cohort quantile requires complete scores");
                result.add(new Score(cells[id], raw));
            }
        }
        return result;
    }
}
