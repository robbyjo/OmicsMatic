/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.IpaPathways.Row;

final class IpaCli {
    private IpaCli() {}
    private static final String HELP = """
            ipa --input PATHWAYS.tsv --out NEW [--alpha 0.05] [--z 2]
              Analyze supplied canonical pathway exports in Java. No service or upload.
              Columns: contrast, pathway, neglog10_bh, ratio, z_score, molecules.
              Optional count/total columns: down, unchanged, up, outside. Supply all four together.
              Use already adjusted -log10(BH) scores. Never substitute raw p-values.
              Summary uses strict BH < alpha and inclusive absolute Z >= z. Unknown Z remains unknown.
              Read WARNINGS.md, pathways.tsv, summary.tsv and comparison.tsv.
              SKIP3 missing input. FAIL2 invalid table or options. See docs/literature/ipa.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "alpha", "z", "out"));
            return VariantScoreAnalysis.execute("IPA", "pathways", opts, out, err,
                    (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ipa --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        double alpha = number(opts, "alpha", 0.05), z = number(opts, "z", 2);
        if (!(alpha > 0 && alpha <= 1 && z > 0 && Double.isFinite(z)))
            throw new IOException("Choose 0 < alpha <= 1 and a positive finite Z threshold");
        double cutoff = -Math.log10(alpha);
        var file = input(opts, "input");
        var groups = new LinkedHashMap<String,Map<String,Row>>();
        var pathways = new TreeMap<String,List<Row>>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
        try (var table = open(file.path(), format, "contrast", "pathway", "neglog10_bh", "ratio", "z_score", "molecules")) {
            long parts = IpaPathways.PARTS.stream().filter(table.getHeaderNames()::contains).count();
            if (parts != 0 && parts != 4) throw new IOException("Supply all four count columns or omit all four");
            for (var record : table) {
                var row = IpaPathways.parse(record, z);
                var group = groups.computeIfAbsent(row.contrast(), ignored -> new LinkedHashMap<>());
                if (group.putIfAbsent(row.pathway(), row) != null)
                    throw new IOException("Repeated pathway in " + row.contrast() + ". Split multiple analyses into separate contrasts");
                pathways.computeIfAbsent(row.pathway(), ignored -> new ArrayList<>()).add(row);
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one pathway");
        meta.put("input_sha256", file.sha256());
        meta.put("alpha", alpha);
        meta.put("z_threshold", z);
        meta.put("distinct_pathways", pathways.size());
        meta.put("contrasts", List.copyOf(groups.keySet()));
        warnings.add("EXPORTED RESULTS. Confirm that the score is -log10 of an already BH-adjusted value. "
                + "Rounded values may affect borderline calls. Original enrichment and activation were not recomputed.");
        try (var table = output(dir, "pathways.tsv", "contrast", "pathway", "rank", "neglog10_bh", "bh", "z_score",
                "significant", "activation", "overlap", "total", "ratio_match", "ratio", "counts_match", "audit");
             var summary = output(dir, "summary.tsv", "contrast", "rows", "significant", "significant_positive",
                     "significant_negative", "missing_z", "review", "underflow")) {
            for (var group : groups.values()) IpaPathways.summarize(group.values(), cutoff, table, summary, warnings);
        }
        try (var table = output(dir, "comparison.tsv", "pathway", "reported", "unreported", "significant",
                "significant_directional", "missing_z", "review", "both_directions")) {
            for (var entry : pathways.entrySet()) {
                var rows = entry.getValue();
                var selected = rows.stream().filter(r -> r.significant(cutoff)).toList();
                var calls = selected.stream().filter(Row::directional).toList();
                table.printRecord(entry.getKey(), rows.size(), groups.size() - rows.size(), selected.size(),
                        calls.size(), rows.stream().filter(Row::missing).count(), rows.stream().filter(Row::needsReview).count(),
                        calls.stream().map(Row::activation).distinct().count() == 2);
            }
        }
        file.check();
    }
}
