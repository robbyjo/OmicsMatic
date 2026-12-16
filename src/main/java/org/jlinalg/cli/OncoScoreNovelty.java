/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Apply the two strict literature-evidence thresholds reported for the P169 candidate genes. */
final class OncoScoreNovelty {
    private OncoScoreNovelty() {}

    static final String HELP = """
            oncoscore novelty --input GENES.tsv[.gz] --out NEW_DIRECTORY
            Input columns: gene, triples, OncoScore, OncoScoreCRC (tab-separated).
            A gene is flagged in each context when its score is below 21.09 and its number
            of MELODI literature triples is below 10. Exact equality does not pass.
            Blank, NA, N/A, . or 'not found' leaves that context unassessed. Use one row
            per unique gene. Outputs novelty.tsv and summary.tsv retain the denominators.
            """;
    private static final BigDecimal SCORE_LIMIT = new BigDecimal("21.09");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("input", "out"));
            return VariantScoreAnalysis.execute("OncoScore", "novelty", options, out, err,
                    (work, manifest, warnings) -> classify(options, work, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See oncoscore novelty --help.");
            return 2;
        }
    }

    private static boolean missing(String field) {
        return field.isBlank() || field.equals(".") || field.equalsIgnoreCase("NA")
                || field.equalsIgnoreCase("N/A") || field.equalsIgnoreCase("not found");
    }

    private static Long triples(String field, long line) throws IOException {
        if (missing(field)) return null;
        try {
            long value = Long.parseLong(field);
            if (value >= 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid nonnegative integer triple count at line " + line);
    }

    private static BigDecimal score(String field, String name, long line) throws IOException {
        if (missing(field)) return null;
        try {
            BigDecimal value = new BigDecimal(field);
            if (value.signum() >= 0 && value.compareTo(BigDecimal.valueOf(100)) <= 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid " + name + " at line " + line + ", expected a score from 0 to 100");
    }

    private static String flag(BigDecimal score, Long triples) {
        if (score == null || triples == null) return "NA";
        return score.compareTo(SCORE_LIMIT) < 0 && triples < 10 ? "1" : "0";
    }

    private static void classify(Map<String, String> opt, Path work, Map<String, Object> manifest,
                                 List<String> warnings) throws IOException {
        Path path = Path.of(FollowupSupport.required(opt, "input"));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing gene evidence table " + path);
        Set<String> genes = new HashSet<>();
        List<String> columns = List.of("OncoScore", "OncoScoreCRC");
        long[] assessed = new long[columns.size()];
        long[] flagged = new long[columns.size()];
        try (var reader = FollowupSupport.textReader(path);
             var writer = VariantScoreAnalysis.output(work, "novelty.tsv", "gene", "triples", "OncoScore", "OncoScoreCRC",
                     "potential_novel_cancer", "potential_novel_crc")) {
            String first = reader.readLine();
            var header = PascalNative.header(first, "gene", "triples", "OncoScore", "OncoScoreCRC");
            int width = first.split("\\t", -1).length;
            long line = 1;
            for (String row; (row = reader.readLine()) != null; ) {
                line++;
                String[] fields = row.split("\\t", -1);
                if (fields.length != width) throw new IOException("Incorrect tab count at line " + line);
                String gene = fields[header.get("gene")].strip();
                if (missing(gene) || !genes.add(gene)) throw new IOException("Missing or repeated gene at line " + line);
                String countsText = fields[header.get("triples")].strip();
                Long counts = triples(countsText, line);
                String[] flags = new String[columns.size()];
                for (int i = 0; i < columns.size(); i++) {
                    String name = columns.get(i);
                    flags[i] = flag(score(fields[header.get(name)].strip(), name, line), counts);
                    if (!flags[i].equals("NA")) assessed[i]++;
                    if (flags[i].equals("1")) flagged[i]++;
                }
                writer.printRecord(gene, countsText, fields[header.get("OncoScore")], fields[header.get("OncoScoreCRC")],
                                   flags[0], flags[1]);
            }
        }
        if (genes.isEmpty()) throw new IOException("Empty gene evidence table");
        try (var writer = VariantScoreAnalysis.output(work, "summary.tsv", "context", "genes", "assessed", "potential_novel", "unassessed")) {
            for (int i = 0; i < columns.size(); i++) {
                writer.printRecord(columns.get(i), genes.size(), assessed[i], flagged[i], genes.size() - assessed[i]);
            }
        }
        if (assessed[0] < genes.size() || assessed[1] < genes.size()) {
            warnings.add("Missing scores or literature triple counts leave the corresponding novelty flag unassessed.");
        }
        manifest.put("score_strictly_below", SCORE_LIMIT);
        manifest.put("triples_strictly_below", 10);
        manifest.put("study_doi", "10.1038/s41588-024-01900-w");
    }
}
