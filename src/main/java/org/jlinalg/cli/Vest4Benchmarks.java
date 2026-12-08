/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

final class Vest4Benchmarks {
    private Vest4Benchmarks() {}

    static final String HELP = """
            vest4 benchmark --input TSV --score COLUMN --label BINARY_COLUMN --out NEW
                [--unit COLUMN --group COLUMN --max-positives N --direction higher|lower]
            vest4 severity-odds --input TSV --out NEW  (columns: phenotype, model, a, b, c, d)
            vest4 evidence --input TSV --score RAW_SCORE_COLUMN --out NEW [--id COLUMN]
                Apply the Pejaver et al. 2022 missense calibration to one raw VEST4 score per row.
                Select the relevant transcript before binning. Rank scores and raw vectors are unsuitable.
            """;

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        try {
            Set<String> allowed = switch (operation) {
                case "benchmark" -> Set.of("input", "score", "label", "unit", "group", "max-positives", "direction", "out");
                case "severity-odds" -> Set.of("input", "out");
                case "evidence" -> Set.of("input", "score", "id", "out");
                default -> throw new IllegalArgumentException("Unknown VEST4 operation " + operation);
            };
            Map<String,String> options = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("VEST4", operation, options, out, err, (dir, manifest, warnings) -> {
                Path input = Path.of(FollowupSupport.required(options, "input"));
                switch (operation) {
                    case "benchmark" -> VariantScoreBenchmarks.benchmark(input, dir, options, warnings, true);
                    case "severity-odds" -> VariantScoreBenchmarks.odds(input, dir, warnings);
                    case "evidence" -> {
                        manifest.put("calibration_doi", "10.1016/j.ajhg.2022.10.013");
                        manifest.put("score_type", "raw VEST4 missense score");
                        evidence(input, dir, options, warnings);
                    }
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See vest4 --help.");
            return 2;
        }
    }

    // Pejaver et al. (2022), Table 2. Calibration is specific to the raw VEST4 score.
    static String category(double score) {
        if (score <= 0.302) return "BP4_moderate";
        if (score <= 0.449) return "BP4_supporting";
        if (score >= 0.965) return "PP3_strong";
        if (score >= 0.861) return "PP3_moderate";
        if (score >= 0.764) return "PP3_supporting";
        return "indeterminate";
    }

    private static void evidence(Path input, Path dir, Map<String,String> options, List<String> warnings)
            throws IOException {
        String column = FollowupSupport.required(options, "score");
        if (column.toLowerCase(Locale.ROOT).contains("rank")) {
            throw new IOException("Select a raw VEST4 score column for the Pejaver calibration");
        }
        String id = options.get("id");
        var fields = new LinkedHashSet<>(List.of(column));
        if (id != null) fields.add(id);
        long rows = 0, missing = 0;
        try (var source = IntogenTables.open(input, fields);
             var output = VariantScoreAnalysis.output(dir, "evidence.tsv", "row", "id", "score", "scheme", "category")) {
            for (var record : source) {
                VariantScoreBenchmarks.check(record);
                rows++;
                String raw = record.get(column);
                if (raw.indexOf(';') >= 0 || raw.indexOf(',') >= 0) {
                    throw new IOException("Select a single transcript score at row " + rows + " before applying the calibration");
                }
                double value = VariantScoreAnalysis.score(raw);
                if (value < 0 || value > 1) throw new IOException("VEST4 raw score outside [0,1] at row " + rows);
                boolean present = !Double.isNaN(value);
                if (!present) missing++;
                output.printRecord(record.getRecordNumber(), id == null ? "" : record.get(id), present ? raw.strip() : "",
                        "pejaver-2022", present ? category(value) : "missing_score");
            }
        }
        if (rows == 0) throw new IOException("No score observations");
        if (missing > 0) warnings.add(missing + " rows have no VEST4 score and carry no computational evidence.");
    }
}
