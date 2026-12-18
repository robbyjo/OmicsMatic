/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Path;
import java.util.*;

/** FusionCatcher 0.99.7c evidence merge, ranking and optional junction consolidation. */
final class FusionCatcherMerge {
    private FusionCatcherMerge() {}

    // The route order breaks exact ties after the primary Bowtie records.
    static final List<String> METHODS = List.of("blat", "star", "bowtie2", "bwa", "spotlight");
    static final Set<String> THRESHOLDS = thresholds();

    private static Set<String> thresholds() {
        Set<String> keys = new LinkedHashSet<>();
        keys.add("anchor2");
        for (String method : METHODS) {
            keys.add("supporting-reads-" + method);
            keys.add("supporting-pairs-" + method);
        }
        return Collections.unmodifiableSet(keys);
    }

    record Result(List<String> header, List<String[]> rows, String audit, Map<String,Integer> metrics) {}

    private record Genes(String first, String second) {
        static Genes of(String a, String b) {
            return a.compareTo(b) <= 0 ? new Genes(a, b) : new Genes(b, a);
        }
    }
    private record Candidate(String pairs, String label) {}
    // Unlike the candidate lookup, the squish key is directional.
    private record Junction(String point1, String point2, String gene1, String gene2) {}

    private static final class Decision {
        final String source;
        final int row;
        String action;
        int rank, output;

        Decision(String source, int row) {
            this.source = source;
            this.row = row;
        }

        void write(StringBuilder text) {
            text.append(source).append('\t').append(row).append('\t').append(action).append('\t');
            if (rank > 0) text.append(rank);
            text.append('\t');
            if (output > 0) text.append(output);
            text.append('\n');
        }
    }

    private record Evidence(String[] fields, Decision decision, BigInteger pairs,
                            BigInteger reads, BigInteger anchor) {}

    private static final Comparator<Evidence> ORDER =
            Comparator.comparing(Evidence::pairs, Comparator.reverseOrder())
                    .thenComparing(e -> e.fields[0])
                    .thenComparing(e -> e.fields[1])
                    .thenComparing(Evidence::reads, Comparator.reverseOrder())
                    .thenComparing(Evidence::anchor, Comparator.reverseOrder())
                    .thenComparing(e -> e.fields[7]);

    private static final class Report {
        final List<Decision> decisions = new ArrayList<>();
        final List<Evidence> accepted = new ArrayList<>();
        final Map<String,Integer> metrics = new TreeMap<>();

        Decision next(String source) {
            int row = metrics.merge(source + "_rows", 1, Integer::sum);
            Decision decision = new Decision(source, row);
            decisions.add(decision);
            return decision;
        }

        void accept(Decision decision, String[] row) throws IOException {
            String where = location(decision.source, decision.row);
            check(row.length == 15, where + "expected 15 merged fields");
            for (int i : new int[]{0, 1, 7, 8, 9, 10, 11})
                check(!row[i].isBlank(), where + "missing merged field " + (i + 1));
            count(row[3], where + "common reads");
            accepted.add(new Evidence(row, decision, count(row[4], where + "spanning pairs"),
                    count(row[5], where + "unique reads"), count(row[6], where + "longest anchor")));
        }

        Result finish(List<String> header, boolean squish, List<String> warnings) {
            accepted.sort(ORDER);
            List<String[]> rows = new ArrayList<>();
            Map<Junction,Group> groups = new LinkedHashMap<>();
            int rank = 0;
            for (Evidence evidence : accepted) {
                Decision decision = evidence.decision;
                decision.rank = ++rank;
                String[] row = evidence.fields;
                if (squish) {
                    Junction key = new Junction(row[8], row[9], row[10], row[11]);
                    Group group = groups.get(key);
                    if (group != null) {
                        group.include(row);
                        decision.action = "COLLAPSED";
                        decision.output = group.index;
                        continue;
                    }
                    groups.put(key, new Group(rows.size() + 1, row));
                }
                rows.add(row);
                decision.action = "KEEP";
                decision.output = rows.size();
            }
            int unknownDistances = 0;
            for (Group group : groups.values()) {
                if (!group.finish()) unknownDistances++;
            }
            if (unknownDistances > 0) warnings.add("WARNING. " + unknownDistances
                    + " distance label combinations became empty labels under the 0.99.7c rules. "
                    + "Check the unsquished report before interpreting them.");

            StringBuilder audit = new StringBuilder("source\trow\tdecision\trank\toutput_row\n");
            for (Decision decision : decisions) decision.write(audit);
            metrics.put("input_rows", decisions.size());
            metrics.put("below_support", (int) decisions.stream().filter(d -> d.action.equals("BELOW_SUPPORT")).count());
            metrics.put("below_pairs", (int) decisions.stream().filter(d -> d.action.equals("BELOW_PAIRS")).count());
            metrics.put("collapsed", accepted.size() - rows.size());
            metrics.put("output_rows", rows.size());
            return new Result(List.copyOf(header), List.copyOf(rows), audit.toString(), metrics);
        }
    }

    private static final Map<Set<String>,String> DISTANCE = Map.of(
            Set.of("dist200kbp"), "100K<gap<200K",
            Set.of("dist200kbp", "dist100kbp"), "10K<gap<100K",
            Set.of("dist200kbp", "dist100kbp", "dist10kbp"), "1K<gap<10K",
            Set.of("dist200kbp", "dist100kbp", "dist10kbp", "dist1000bp"), "gap<1K");

    private static final class Group {
        final int index;
        final String[] representative;
        final SortedSet<String> methods = new TreeSet<>();
        final boolean fillExons;

        Group(int index, String[] row) {
            this.index = index;
            representative = row;
            methods.add(row[7]);
            fillExons = row[12].isEmpty();
        }

        void include(String[] row) {
            // Method strings are atomic, even if a string already contains semicolons.
            methods.add(row[7]);
            if (fillExons && !row[12].isEmpty()) {
                // Last qualifying donor wins. Never change the representative support.
                representative[12] = row[12];
                representative[13] = row[13];
            }
        }

        boolean finish() {
            representative[7] = String.join(";", methods);
            for (int side = 0; side < 2; side++) {
                String symbol = representative[side];
                if (symbol.toLowerCase(Locale.ROOT).contains("_locus"))
                    representative[side] = symbol.substring(0, symbol.indexOf('_')).toUpperCase(Locale.ROOT) + "@";
            }
            Set<String> distances = new HashSet<>();
            List<String> other = new ArrayList<>();
            for (String label : representative[2].split(",", -1)) {
                if (label.startsWith("dist")) distances.add(label);
                else if (!label.equals("short_distance")) other.add(label);
            }
            // The original leaves short_distance alone unless a dist* label exists.
            if (distances.isEmpty()) return true;
            String gap = DISTANCE.getOrDefault(distances, "");
            other.add(gap);
            representative[2] = String.join(",", other);
            return !gap.isEmpty();
        }
    }

    static Result squish(List<String> header, List<String[]> rows, List<String> warnings) throws IOException {
        check(header.size() == 15, "Expected 15 columns in the pre-merged header");
        Report report = new Report();
        for (String[] row : rows) report.accept(report.next("input"), row.clone());
        return report.finish(header, true, warnings);
    }

    static Result merge(Map<String,Path> files, Map<String,String> options, boolean squish,
                        List<String> warnings) throws IOException {
        check(files.containsKey("bowtie") && files.containsKey("candidates"),
                "Supply --bowtie and --candidates");
        Report report = new Report();
        var candidates = candidates(files.get("candidates"), warnings);
        var ambiguous = ambiguous(files.get("ambiguous"), candidates, warnings);
        List<String> header = bowtie(files.get("bowtie"), report, candidates, ambiguous);
        int anchor = threshold(options, "anchor2", 40);
        for (String method : METHODS) {
            String readsKey = "supporting-reads-" + method;
            String pairsKey = "supporting-pairs-" + method;
            int reads = threshold(options, readsKey, 2);
            int pairs = threshold(options, pairsKey, 2);
            if (files.containsKey(method)) {
                additional(files.get(method), method, report, candidates, ambiguous, reads, pairs, anchor);
            } else if (options.containsKey(readsKey) || options.containsKey(pairsKey)) {
                warnings.add("WARNING. No --" + method + " table was supplied. "
                        + "Supply the table to use its support thresholds.");
            }
        }
        return report.finish(header, squish, warnings);
    }

    private static int threshold(Map<String,String> options, String key, int fallback) {
        return FollowupSupport.integer(options, key, fallback, 0, Integer.MAX_VALUE);
    }

    private static Map<Genes,Candidate> candidates(Path path, List<String> warnings) throws IOException {
        Map<Genes,Candidate> result = new HashMap<>();
        int replaced = 0;
        try (var in = FollowupSupport.textReader(path)) {
            String header = in.readLine();
            check(header != null && header.split("\t", -1).length >= 7,
                    "Expected at least seven columns in the candidates header");
            int n = 0;
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                String where = location("candidates", ++n);
                check(row.length >= 7, where + "expected at least seven columns");
                if (!row[6].equalsIgnoreCase("further_analysis")) continue;
                Genes genes = genes(row[0], row[1], where);
                count(row[2], where + "paired reads");
                if (result.put(genes, new Candidate(row[2], row[5])) != null) replaced++;
            }
        }
        if (replaced > 0) warnings.add("WARNING. " + replaced + " eligible candidate rows replaced "
                + "earlier rows for the same unordered IDs. Check the order of --candidates.");
        return result;
    }

    private static Map<Genes,String> ambiguous(Path path, Map<Genes,Candidate> candidates,
                                               List<String> warnings) throws IOException {
        if (path == null) return Map.of();
        Map<Genes,String> result = new HashMap<>();
        int replaced = 0;
        try (var in = FollowupSupport.textReader(path)) {
            int n = 0;
            for (String line; (line = in.readLine()) != null;) {
                if (line.isEmpty()) continue;
                String[] row = line.split("\t", -1);
                String where = location("ambiguous", ++n);
                check(row.length >= 3, where + "expected two gene IDs and a count");
                Genes key = genes(row[0], row[1], where);
                if (!candidates.containsKey(key)) continue;
                count(row[2], where + "common mapping reads");
                if (result.put(key, row[2]) != null) replaced++;
            }
        }
        if (replaced > 0) warnings.add("WARNING. " + replaced + " repeated counts replaced earlier "
                + "counts for the same unordered candidate IDs. Check --ambiguous.");
        return result;
    }

    private static List<String> bowtie(Path path, Report report, Map<Genes,Candidate> candidates,
                                       Map<Genes,String> ambiguous) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String[] h = header(in, "bowtie");
            check(h.length == 13, "Expected 13 columns in the Bowtie header");
            for (String line; (line = in.readLine()) != null;) {
                if (line.isEmpty()) continue;
                Decision decision = report.next("bowtie");
                String[] row = line.split("\t", -1);
                String where = location(decision.source, decision.row);
                check(row.length == 13, where + "expected 13 fields");
                Genes genes = genes(row[2], row[3], where);
                Candidate candidate = lookup(candidates, genes, where);
                // Bowtie contributes its own pair count. Only the label comes from the candidate record.
                report.accept(decision, new String[]{row[0], row[1], candidate.label,
                        ambiguous.getOrDefault(genes, "0"), row[8], row[9], row[10], row[11],
                        row[6], row[7], row[2], row[3], row[4], row[5], row[12]});
            }
            return List.of(h[0], h[1], "Fusion_description", "Counts_of_common_mapping_reads",
                    h[8], h[9], h[10], h[11], h[6], h[7], h[2], h[3], h[4], h[5], h[12]);
        }
    }

    private static final List<String> REQUIRED = List.of(
            "gene-5end", "gene-5end_symbol", "chromosome_gene-5end", "strand_gene-5end",
            "end_chromosome_part-1-read-mapped-gene-5end", "gene-3end", "gene-3end_symbol",
            "chromosome_gene-3end", "strand_gene-3end", "start_chromosome_part-2-of-read-mapped-gene-3end",
            "counts", "longest_anchor", "fusion_sequence");

    private static void additional(Path path, String method, Report report, Map<Genes,Candidate> candidates,
                                   Map<Genes,String> ambiguous, int minReads, int minPairs, int minAnchor)
            throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String[] header = header(in, method);
            Map<String,Integer> columns = new HashMap<>();
            for (int i = 0; i < header.length; i++) {
                String key = header[i].toLowerCase(Locale.ROOT);
                check(columns.put(key, i) == null, "Duplicate column in --" + method + " header");
            }
            for (String key : REQUIRED)
                check(columns.containsKey(key), "Missing column " + key + " in --" + method);
            String tag = "BOWTIE+" + method.toUpperCase(Locale.ROOT);
            for (String line; (line = in.readLine()) != null;) {
                if (line.isEmpty()) continue;
                Decision decision = report.next(method);
                String where = location(method, decision.row);
                String[] row = line.split("\t", -1);
                check(row.length == header.length, where + "unexpected field count");
                String reads = row[columns.get("counts")];
                String anchor = row[columns.get("longest_anchor")];
                // Both thresholds must fail to reject a row, even if one is zero.
                boolean enoughReads = count(reads, where + "reads").compareTo(BigInteger.valueOf(minReads)) >= 0;
                boolean longAnchor = count(anchor, where + "anchor").compareTo(BigInteger.valueOf(minAnchor)) >= 0;
                if (!enoughReads && !longAnchor) {
                    decision.action = "BELOW_SUPPORT";
                    continue;
                }
                String first = row[columns.get("gene-5end")], second = row[columns.get("gene-3end")];
                Genes genes = genes(first, second, where);
                Candidate candidate = lookup(candidates, genes, where);
                if (new BigInteger(candidate.pairs).compareTo(BigInteger.valueOf(minPairs)) < 0) {
                    decision.action = "BELOW_PAIRS";
                    continue;
                }
                String p1 = point(row, columns, "gene-5end", "end_chromosome_part-1-read-mapped-gene-5end", where);
                String p2 = point(row, columns, "gene-3end", "start_chromosome_part-2-of-read-mapped-gene-3end", where);
                report.accept(decision, new String[]{row[columns.get("gene-5end_symbol")],
                        row[columns.get("gene-3end_symbol")], candidate.label, ambiguous.getOrDefault(genes, "0"),
                        candidate.pairs, reads, anchor, tag, p1, p2, first, second, "", "",
                        row[columns.get("fusion_sequence")]});
            }
        }
    }

    private static String point(String[] row, Map<String,Integer> columns, String side,
                                String position, String where) throws IOException {
        String chromosome = row[columns.get("chromosome_" + side)];
        String coordinate = row[columns.get(position)];
        String strand = row[columns.get("strand_" + side)];
        check(!chromosome.isBlank() && !coordinate.isBlank() && !strand.isBlank(),
                where + "incomplete point for " + side);
        return chromosome + ":" + coordinate + (strand.equals("1") ? ":+" : ":-");
    }

    private static String[] header(java.io.BufferedReader reader, String source) throws IOException {
        String line;
        do {
            line = reader.readLine();
            check(line != null, "Missing --" + source + " header");
        } while (line.isEmpty());
        return line.split("\t", -1);
    }

    private static String location(String source, int n) {
        return "--" + source + " data row " + n + ". ";
    }

    private static Candidate lookup(Map<Genes,Candidate> candidates, Genes key, String where) throws IOException {
        Candidate candidate = candidates.get(key);
        check(candidate != null, where + "supply a matching further_analysis pair in --candidates");
        return candidate;
    }

    private static Genes genes(String a, String b, String where) throws IOException {
        check(!a.isBlank() && !b.isBlank(), where + "missing gene ID");
        return Genes.of(a, b);
    }

    private static BigInteger count(String text, String field) throws IOException {
        check(!text.isEmpty() && text.chars().allMatch(c -> c >= '0' && c <= '9'),
                field + " must be a nonnegative integer");
        return new BigInteger(text);
    }

    private static void check(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }
}
