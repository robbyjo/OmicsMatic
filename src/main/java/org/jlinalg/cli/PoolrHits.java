/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Stream GWAS records through strict genome, suggestive and study-wide P cutoffs. */
final class PoolrHits {
    private PoolrHits() {}

    private record Rule(String flag, BigDecimal cutoff) {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings,
                    Map<String,Double> thresholds) throws Exception {
        String column = opts.getOrDefault("p", "p");
        List<Rule> rules = new ArrayList<>();
        rules.add(new Rule("genome_wide", cutoff(opts.getOrDefault("genome","5e-8"), "--genome")));
        rules.add(new Rule("suggestive", cutoff(opts.getOrDefault("suggestive","1e-6"), "--suggestive")));
        if (thresholds.isEmpty()) throw new IOException("Supply at least one study-wide threshold");
        for (var entry : thresholds.entrySet()) {
            String key = entry.getKey();
            Double value = entry.getValue();
            if (key == null || !key.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*"))
                throw new IOException("Use a simple study threshold name");
            if (value == null || !Double.isFinite(value) || value <= 0 || value > 1)
                throw new IOException("Check the study threshold for " + key + " in (0,1]");
            // Compare against the exact decimal displayed in hit-counts.tsv.
            rules.add(new Rule("study_" + key, BigDecimal.valueOf(value)));
        }

        Pin source = input(opts, "hits");
        manifest.put("hits_sha256", source.sha256());
        manifest.put("hits_p_column", column);
        long rows = 0, missing = 0;
        long[] significant = new long[rules.size()];
        // Keep the growing file private until the final record and input pin pass validation.
        Path pending = Files.createTempDirectory(dir, "poolr-hits-");
        try {
            try (var table = open(source.path(), column)) {
                var names = new ArrayList<>(table.getHeaderNames());
                int width = names.size();
                for (String name : names) {
                    if (name.isBlank() || name.codePoints().anyMatch(Character::isISOControl)
                            || "=+-@".indexOf(name.stripLeading().charAt(0)) >= 0)
                        throw new IOException("Use nonempty, single-line headers without formula prefixes in --hits");
                }
                for (Rule rule : rules) {
                    if (names.contains(rule.flag()))
                        throw new IOException("Rename the existing --hits column " + rule.flag());
                    names.add(rule.flag());
                }
                try (var out = output(pending, "hits.tsv", names.toArray(String[]::new))) {
                    Object[] fields = new Object[names.size()];
                    for (var row : table) {
                        String raw = field(row, column);
                        BigDecimal p = raw.equals("NA") ? null : probability(raw, column, row.getRecordNumber());
                        if (p == null) missing++;
                        for (int j = 0; j < width; j++) fields[j] = row.get(j);
                        for (int j = 0; j < rules.size(); j++) {
                            if (p == null) {
                                fields[width+j] = "NA";
                            } else {
                                int hit = p.compareTo(rules.get(j).cutoff()) < 0 ? 1 : 0;
                                fields[width+j] = hit;
                                significant[j] += hit;
                            }
                        }
                        out.printRecord(fields);
                        rows++;
                    }
                }
            }
            source.check();
            if (rows == 0) throw new IOException("Supply at least one data row in --hits");
            try (var counts = output(pending, "hit-counts.tsv", "flag", "threshold", "rows", "tested",
                    "missing", "significant")) {
                for (int j = 0; j < rules.size(); j++) {
                    Rule rule = rules.get(j);
                    counts.printRecord(rule.flag(), rule.cutoff(), rows, rows-missing, missing, significant[j]);
                }
            }
            for (String name : List.of("hits.tsv", "hit-counts.tsv"))
                Files.move(pending.resolve(name), dir.resolve(name));
        } finally {
            FollowupSupport.removeTree(pending);
        }
        manifest.put("hits_rows", rows);
        manifest.put("hits_missing", missing);
        manifest.put("hits_comparison", "strictly less than the threshold in hit-counts.tsv");
        if (missing > 0)
            warnings.add("Kept NA flags for " + missing + " of " + rows + " rows with missing P values. "
                    + "Only " + (rows-missing) + " rows were tested. Check --hits before interpreting counts.");
    }

    private static BigDecimal cutoff(String text, String option) throws IOException {
        BigDecimal value = probability(text, option, 0);
        if (value.signum() == 0) throw new IOException("Use a positive value for " + option);
        return value;
    }

    private static BigDecimal probability(String text, String name, long row) throws IOException {
        try {
            BigDecimal value = new BigDecimal(text);
            if (value.signum() >= 0 && value.compareTo(BigDecimal.ONE) <= 0) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a decimal probability in [0,1] for " + name
                + (row == 0 ? "" : " or NA at data row " + row));
    }
}
