/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Interpret already-estimated population-specific and shared posterior probabilities. */
final class PescaSummary {
    private PescaSummary() {}

    static final String HELP = """
            pesca summarize --input POSTERIOR.tsv[.gz] --out NEW_DIRECTORY
                [--snp-column SNP] [--pop1-column pop1_only] [--pop2-column pop2_only]
                [--shared-column shared] [--flag-column COLUMN]
            Interpret a headered tab-separated table of estimated posteriors. 'shared_higher' is
            true only if shared exceeds each population-specific probability. The optional
            published flag accepts 0/1 or false/true. Empty, NA, N/A and . denote missing values.
            posterior.tsv preserves every input column and record in order. It appends the
            strict comparison, its tie/zero classification, the sum of the three reported
            probabilities, any excess above one, and agreement with the optional flag.
            summary.tsv counts rows and distinct SNP IDs. WARNINGS.md identifies missing
            fields, input precision or disagreement. Supply reported probabilities in [0,1].
            """;
    private static final String APPENDED = "shared_higher\tcomparison\tnon_null_sum\texcess_over_one\tflag_agreement";
    private static final Set<String> OPTIONS = Set.of("input", "out", "snp-column", "pop1-column",
            "pop2-column", "shared-column", "flag-column");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("PESCA", "summarize", options, out, err,
                    (work, manifest, warnings) -> summarize(options, work, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pesca summarize --help.");
            return 2;
        }
    }

    private static boolean missing(String text) {
        return text.isBlank() || text.equals(".") || text.equalsIgnoreCase("NA") || text.equalsIgnoreCase("N/A");
    }

    private static BigDecimal probability(String field, String column, long row) throws IOException {
        String text = field.strip();
        if (missing(text)) return null;
        try {
            BigDecimal p = new BigDecimal(text);
            if (p.signum() < 0 || p.compareTo(BigDecimal.ONE) > 0) throw new NumberFormatException();
            if (Math.abs((long) p.scale()) > 10_000) {
                throw new IOException("Unsupported decimal scale for " + column + " at input row " + row);
            }
            return p;
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a probability from 0 through 1 in " + column + " at input row " + row);
        }
    }

    private static Boolean flag(String field, long row) throws IOException {
        String text = field.strip();
        if (missing(text)) return null;
        if (text.equals("1") || text.equalsIgnoreCase("true")) return true;
        if (text.equals("0") || text.equalsIgnoreCase("false")) return false;
        throw new IOException("Expected 1, 0, true, false, or a missing published flag at input row " + row);
    }

    private record RowResult(String higher, String comparison, String sum, BigDecimal excess, String agreement) {}

    private static RowResult interpret(BigDecimal a, BigDecimal b, BigDecimal shared, boolean compare, Boolean reported) {
        String agreement = !compare ? "not_supplied" : reported == null ? "unreported" : "unassessable";
        if (a == null || b == null || shared == null) {
            return new RowResult("NA", "missing_probability", "NA", null, agreement);
        }
        BigDecimal sum = a.add(b).add(shared);
        int order = shared.compareTo(a.max(b));
        String classification;
        if (sum.signum() == 0) classification = "all_zero";
        else if (order == 0) classification = "tied_with_largest_specific";
        else if (order > 0) classification = "shared_higher";
        else classification = "specific_higher";
        if (compare && reported != null) agreement = reported == (order > 0) ? "match" : "mismatch";
        return new RowResult(order > 0 ? "1" : "0", classification, sum.stripTrailingZeros().toString(),
                sum.subtract(BigDecimal.ONE).max(BigDecimal.ZERO), agreement);
    }

    private static void increment(Map<String, Long> counts, String key) {
        counts.merge(key, 1L, Long::sum);
    }

    private static void summarize(Map<String, String> opt, Path work, Map<String, Object> manifest,
                                  List<String> warnings) throws IOException {
        Path input = Path.of(FollowupSupport.required(opt, "input"));
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Missing posterior table " + input);
        String snp = opt.getOrDefault("snp-column", "SNP");
        String a = opt.getOrDefault("pop1-column", "pop1_only");
        String b = opt.getOrDefault("pop2-column", "pop2_only");
        String shared = opt.getOrDefault("shared-column", "shared");
        String reported = opt.get("flag-column");
        List<String> mapped = reported == null ? List.of(snp, a, b, shared) : List.of(snp, a, b, shared, reported);
        if (new HashSet<>(mapped).size() != mapped.size()) throw new IOException("Each column role needs a distinct header");
        Map<String, Long> counts = new LinkedHashMap<>();
        for (String key : List.of("rows", "distinct_snps", "repeated_snp_rows", "missing_snp_rows", "shared_higher",
                "specific_higher", "tied_with_largest_specific", "all_zero", "missing_probability", "sum_over_one",
                "flag_match", "flag_mismatch", "flag_unreported", "flag_unassessable", "flag_not_supplied")) counts.put(key, 0L);
        Set<String> ids = new HashSet<>();
        BigDecimal maxExcess = BigDecimal.ZERO;
        try (var reader = FollowupSupport.textReader(input); var writer = Files.newBufferedWriter(work.resolve("posterior.tsv"))) {
            String first = reader.readLine();
            Map<String, Integer> header = PascalNative.header(first, mapped.toArray(String[]::new));
            for (String name : APPENDED.split("\t")) {
                if (header.containsKey(name)) throw new IOException("Input already contains reserved output column " + name);
            }
            writer.write(first + "\t" + APPENDED + "\n");
            long lineNumber = 1;
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                if (line.isEmpty()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != header.size()) throw new IOException("Column count differs from header at input row " + lineNumber);
                increment(counts, "rows");
                String id = fields[header.get(snp)].strip();
                if (missing(id)) increment(counts, "missing_snp_rows");
                else if (!ids.add(id)) increment(counts, "repeated_snp_rows");
                RowResult result = interpret(probability(fields[header.get(a)], a, lineNumber),
                        probability(fields[header.get(b)], b, lineNumber),
                        probability(fields[header.get(shared)], shared, lineNumber), reported != null,
                        reported == null ? null : flag(fields[header.get(reported)], lineNumber));
                increment(counts, result.comparison());
                increment(counts, "flag_" + result.agreement());
                if (result.excess() != null && result.excess().signum() > 0) {
                    increment(counts, "sum_over_one");
                    maxExcess = maxExcess.max(result.excess());
                }
                String excess = result.excess() == null ? "NA" : result.excess().stripTrailingZeros().toString();
                writer.write(line + "\t" + result.higher() + "\t" + result.comparison() + "\t"
                        + result.sum() + "\t" + excess + "\t" + result.agreement() + "\n");
            }
        }
        if (counts.get("rows") == 0) throw new IOException("No posterior data rows");
        counts.put("distinct_snps", (long) ids.size());
        try (var output = VariantScoreAnalysis.output(work, "summary.tsv", "metric", "value")) {
            for (var count : counts.entrySet()) output.printRecord(count.getKey(), count.getValue());
            output.printRecord("maximum_excess_over_one", maxExcess.stripTrailingZeros().toString());
        }
        if (counts.get("sum_over_one") > 0) warnings.add(counts.get("sum_over_one")
                + " rows have a reported non-null probability sum above one. Review source precision and inputs. The original values are preserved.");
        if (counts.get("missing_probability") > 0) warnings.add(counts.get("missing_probability")
                + " rows lack a probability. Supply the missing source values to assess these comparisons.");
        if (counts.get("missing_snp_rows") > 0) warnings.add(counts.get("missing_snp_rows")
                + " rows lack a SNP ID. Use the retained row order and source metadata to identify them.");
        if (counts.get("flag_mismatch") > 0) warnings.add(counts.get("flag_mismatch")
                + " published flags disagree with the strict shared-probability comparison. Check posterior.tsv for these rows.");
        manifest.put("posterior_columns", mapped);
        manifest.put("distinct_snp_ids", ids.size());
        manifest.put("source_rows", counts.get("rows"));
    }
}
