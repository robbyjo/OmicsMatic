/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.GraftMCli.TSV;
import static org.jlinalg.cli.GraftMCli.input;
import static org.jlinalg.cli.GraftMCli.name;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** P054 marker-specific library joins and RPKM before manual clade aggregation. */
final class GraftMAbundance {
    private GraftMAbundance() {}

    private static final Map<String,Integer> LENGTHS = Map.of(
            "bac_amoA", 744, "arch_amoA", 648, "pNXR", 3411, "cNXR", 4092);
    private static final Map<String,String> ROOTS = Map.of(
            "bac_amoA", "Root_bac", "arch_amoA", "Root_arc", "pNXR", "Root_pNXR", "cNXR", "Root_cNXR");

    // The paper's first lineage filter, before its later manual grouping and plot-specific exclusions.
    private static final List<String> PREFIXES = List.of(
            "Root; amoA;", "Root; Nitrosococcus", "Root; o_Nitrososphaerales",
            "Root; Root_narG; Thiocapsa", "Root; cNarG_Nxr; Nitrococcus_Nitrobacter_clade",
            "Root; cNarG_Nxr; Methylomirabilis_acidimicrobia", "Root; Nitrotoga",
            "Root; periplasmic_umbrella; Nitrohelix_Nitrospina_Nitrospiraceae_cluster",
            "Root; periplasmic_umbrella; Nitrospira_umbrella",
            "Root; periplasmic_umbrella; NS_4_NS_12", "Root; periplasmic_umbrella; UBA8639");

    private record Lineage(String label, long[] counts, boolean selected) {}
    private record Column(int first, int second) {
        long count(long[] counts) {
            return second < 0 ? counts[first] : Math.addExact(counts[first], counts[second]);
        }
    }

    private static long integer(String value) {
        if (!value.isEmpty() && value.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try {
                return Long.parseLong(value);
            } catch (NumberFormatException ignored) {
                // Handle out-of-range values in the same way as other invalid counts.
            }
        }
        throw new IllegalArgumentException("Expected a nonnegative integer count or depth. Check " + value);
    }

    private static Map<String,Long> depths(Pin file) throws IOException {
        var result = new LinkedHashMap<String,Long>();
        try (var table = AnalysisFileSupport.open(file.path(), TSV, "sample", "after_total_reads")) {
            for (var row : table) {
                String sample = name(AnalysisFileSupport.field(row, "sample"));
                long size = integer(AnalysisFileSupport.field(row, "after_total_reads"));
                if (result.putIfAbsent(sample, size) != null) throw new IOException("Duplicate depth for " + sample);
            }
        }
        file.check();
        if (result.isEmpty()) throw new IOException("Provide a depth roster");
        return result;
    }

    private static int collapse(Pin pairs, Map<String,Column> columns) throws IOException {
        var additions = new LinkedHashMap<String,Column>();
        var consumed = new HashSet<String>();
        try (var table = AnalysisFileSupport.open(pairs.path(), TSV, "first", "second", "sample")) {
            for (var row : table) {
                String a = name(AnalysisFileSupport.field(row, "first"));
                String b = name(AnalysisFileSupport.field(row, "second"));
                String label = name(AnalysisFileSupport.field(row, "sample"));
                if (!columns.containsKey(a) || !columns.containsKey(b))
                    throw new IOException("Both library columns are required for " + label);
                if (!consumed.add(a) || !consumed.add(b)) throw new IOException("Do not reuse library IDs in pairs");
                if (columns.containsKey(label) || additions.containsKey(label))
                    throw new IOException("A combined sample conflicts with another column " + label);
                additions.put(label, new Column(columns.get(a).first, columns.get(b).first));
            }
        }
        pairs.check();
        if (additions.isEmpty()) throw new IOException("Omit --pairs or supply at least one pair");
        consumed.forEach(columns::remove);
        columns.putAll(additions);
        return additions.size();
    }

    private static List<Lineage> counts(Pin file, String marker, Map<String,Column> columns) throws IOException {
        var seen = new HashSet<String>();
        var ids = new HashSet<String>();
        List<Lineage> rows = new ArrayList<>();
        try (var table = AnalysisFileSupport.open(file.path(), TSV, "ConsensusLineage")) {
            List<String> h = table.getHeaderNames();
            boolean direct = h.get(0).equals("#ID") && h.get(h.size() - 1).equals("ConsensusLineage");
            if (!direct && !h.get(0).equals("ConsensusLineage"))
                throw new IOException("Use a GraftM #ID table or a P054 table with ConsensusLineage first");
            int n = h.size() - (direct ? 2 : 1);
            if (n < 1) throw new IOException("No sample columns");
            for (int j = 0; j < n; j++) columns.put(name(h.get(j + 1)), new Column(j, -1));
            for (var row : table) {
                String label = name(AnalysisFileSupport.field(row, "ConsensusLineage"));
                if (direct && !ids.add(name(row.get(0)))) throw new IOException("Repeated #ID");
                if (label.equals("Root")) label = ROOTS.get(marker);
                else if (!label.startsWith("Root; ")) throw new IOException("Expected a rooted lineage for " + label);
                if (!seen.add(label)) throw new IOException("Duplicate lineage " + label);
                long[] values = new long[n];
                for (int j = 0; j < n; j++) values[j] = integer(row.get(j + 1));
                boolean selected = false;
                for (String prefix : PREFIXES) {
                    if (label.regionMatches(true, 0, prefix, 0, prefix.length())) selected = true;
                }
                rows.add(new Lineage(label, values, selected));
            }
        }
        file.check();
        if (rows.isEmpty()) throw new IOException("Supply at least one lineage");
        return rows;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String marker = FollowupSupport.required(opts, "marker");
        Integer length = LENGTHS.get(marker);
        if (length == null) throw new IOException("Use marker bac_amoA, arch_amoA, pNXR or cNXR");
        boolean fill = switch (opts.getOrDefault("absent", "error")) {
            case "error" -> false;
            case "zero" -> true;
            default -> throw new IOException("Use --absent error or --absent zero");
        };
        var depths = depths(input(opts, "depth", manifest));
        var columns = new LinkedHashMap<String,Column>();
        var lineages = counts(input(opts, "counts", manifest), marker, columns);
        int pairs = 0;
        if (opts.containsKey("pairs")) {
            if (!marker.equals("bac_amoA")) throw new IOException("Only bac_amoA uses paired libraries in P054");
            pairs = collapse(input(opts, "pairs", manifest), columns);
        }
        var all = new ArrayList<>(List.of("sample"));
        var selected = new ArrayList<>(List.of("sample"));
        for (Lineage l : lineages) {
            all.add(l.label);
            if (l.selected) selected.add(l.label);
        }
        int filtered = 0, missing = 0, extra = 0, zeroDepth = 0;
        try (var audit = VariantScoreAnalysis.output(dir, "samples.tsv", "sample", "after_total_reads", "matched", "retained");
             var unmatched = VariantScoreAnalysis.output(dir, "unmatched.tsv", "sample", "reason");
             var report = VariantScoreAnalysis.output(dir, "rpkm.tsv", all.toArray(String[]::new));
             var subset = VariantScoreAnalysis.output(dir, "selected.tsv", selected.toArray(String[]::new))) {
            for (String sample : columns.keySet()) {
                if (!depths.containsKey(sample)) {
                    unmatched.printRecord(sample, "no_depth");
                    extra++;
                }
            }
            for (var entry : depths.entrySet()) {
                String sample = entry.getKey();
                long depth = entry.getValue();
                Column match = columns.get(sample);
                boolean retain = depth >= 500000;
                audit.printRecord(sample, depth, match != null, retain);
                if (match == null) unmatched.printRecord(sample, retain ? "no_counts" : "no_counts_below_threshold");
                if (!retain) {
                    filtered++;
                    if (depth == 0) zeroDepth++;
                    continue;
                }
                if (match == null) {
                    if (!fill) throw new IOException("No counts for eligible sample " + sample
                            + ". Verify sample IDs and library pairs. Use --absent zero only for deliberate zero filling");
                    missing++;
                }
                // The deposited depth counts both read directions. The study counted forward reads only.
                double denominator = ((depth / 2.0) / 1_000_000) * (length / 1000.0);
                Object[] full = new Object[all.size()], chosen = new Object[selected.size()];
                full[0] = chosen[0] = sample;
                int i = 1, j = 1;
                for (Lineage l : lineages) {
                    double rpkm = (match == null ? 0L : match.count(l.counts)) / denominator;
                    full[i++] = rpkm;
                    if (l.selected) chosen[j++] = rpkm;
                }
                report.printRecord(full);
                subset.printRecord(chosen);
            }
        }
        int kept = depths.size() - filtered;
        if (kept == 0 || kept == missing)
            throw new IOException("No matched sample at or above 500000 reads. Check IDs, depth and library pairs");
        if (missing > 0) warnings.add("WARNING. Filled " + missing + " retained samples with zero because no count column matched. "
                + "These are not observed zeros. Inspect samples.tsv and unmatched.tsv.");
        if (extra > 0) warnings.add("WARNING. Excluded " + extra + " count columns without depth. Check unmatched.tsv.");
        if (filtered > 0) warnings.add("WARNING. Omitted " + filtered + " samples below 500000 reads, including "
                + zeroDepth + " with zero depth. Review samples.tsv.");
        if (selected.size() == 1) warnings.add("WARNING. No P054 target prefix matched. Check marker and taxonomy naming.");
        manifest.put("marker", marker);
        manifest.put("length_nt", length);
        manifest.put("minimum_total_reads", 500000);
        manifest.put("pairs", pairs);
        manifest.put("absent", fill ? "zero" : "error");
        manifest.put("retained", kept);
        manifest.put("zero_filled", missing);
        manifest.put("lineages", lineages.size());
        manifest.put("selected_lineages", selected.size() - 1);
    }
}
