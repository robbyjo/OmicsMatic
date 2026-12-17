/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVPrinter;
import org.apache.commons.csv.CSVRecord;

/** Final table and compilation rules from JAFFA 1.09. All inputs are precomputed. */
final class JaffaReports {
    private JaffaReports() {}

    private static final List<String> RAW = List.of("sample", "transcript", "spanning_pairs", "spanning_reads",
            "chrom1", "base1", "strand1", "chrom2", "base2", "strand2", "gap", "inframe", "aligns",
            "rearrangement", "contig_break", "fusion_genes");
    private static final List<String> FINAL = List.of("sample", "fusion genes", "chrom1", "base1", "strand1",
            "chrom2", "base2", "strand2", "gap (kb)", "spanning pairs", "spanning reads", "inframe", "aligns",
            "rearrangement", "contig", "contig break", "classification", "known");
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setIgnoreEmptyLines(false).get();
    private static final List<String> ORDER = List.of("HighConfidence", "MediumConfidence", "LowConfidence",
            "PotentialRegularTranscript", "NoSupport");

    private record Row(long index, String sample, String contig, String genes, String chr1, long base1, String strand1,
                       String chr2, long base2, String strand2, String gapText, double gap, String inframe, boolean aligns,
                       String rearrangement, long split, long pairs, long reads, String reported, String known) {
        // Upstream concatenates chromosome and coordinate without an intervening separator.
        String key() { return chr1 + base1 + ":" + chr2 + base2; }
        boolean sameCoordinates(Row r) {
            return chr1.equals(r.chr1) && base1 == r.base1 && chr2.equals(r.chr2) && base2 == r.base2;
        }
    }

    private static final class Group {
        private static final Comparator<Row> REPRESENTATIVE = Comparator.comparing(Row::genes)
                .thenComparingLong(r -> -Math.max(0, r.pairs));
        final List<Long> members = new ArrayList<>();
        Row rep;
        long pairs, reads;
        boolean allDash = true, collision;
        String label, reason, known;
        int rank;

        void add(Row r) throws IOException {
            members.add(r.index);
            if (rep != null && !rep.sameCoordinates(r)) collision = true;
            if (rep == null || REPRESENTATIVE.compare(r, rep) < 0) rep = r;
            if (r.pairs >= 0) {
                allDash = false;
                pairs = sum(pairs, r.pairs);
            }
            reads = sum(reads, r.reads);
            sum(pairs, reads);
        }

        private static long sum(long a, long b) throws IOException {
            if (a > MAX_EXACT - b) throw new IOException("Support total exceeds the exact integer range");
            return a + b;
        }

        long support() { return reads + pairs; }
        String pairText() { return allDash ? "-" : Long.toString(pairs); }

        void decide(boolean audit, boolean keepRegular, Set<String> knownPairs) {
            known = audit ? rep.known : knownPairs.contains(pair(rep.genes)) ? "Yes" : "-";
            label = "-";
            if (rep.rearrangement.equals("NA")) reason = "unknown_rearrangement";
            else if (rep.gap <= 10) reason = "gap_at_most_10_kb";
            else {
                // The regular-transcript override has priority over every confidence label.
                if (rep.gap < 200 && support() > 0 && rep.rearrangement.equals("FALSE"))
                    label = "PotentialRegularTranscript";
                else if (rep.aligns && pairs > 0 && reads > 0) label = "HighConfidence";
                else if (rep.aligns && support() > 0) label = "MediumConfidence";
                else if (pairs > 0 && reads >= 2) label = "LowConfidence";
                else label = "NoSupport";
                reason = switch (label) {
                    case "NoSupport" -> "no_support";
                    case "PotentialRegularTranscript" -> keepRegular ? "retained" : "regular_excluded";
                    default -> "retained";
                };
            }
        }
    }

    static int process(Path file, Path knownFile, boolean audit, boolean keepRegular, Path out,
                       List<String> warnings) throws IOException {
        Set<String> known = new HashSet<>();
        if (knownFile != null) {
            read(knownFile, TSV, List.of("gene1", "gene2"), r -> {
                String genes = r.get(0) + ":" + r.get(1);
                checkGenes(genes);
                known.add(pair(genes));
            });
        } else if (!audit) {
            warnings.add("WARNING. No --known table supplied. All known flags are '-'. Supply gene1 and gene2 for matching.");
        }
        List<Group> groups = new ArrayList<>();
        Map<String,Map<String,Group>> samples = new LinkedHashMap<>();
        read(file, audit ? CSVFormat.DEFAULT : TSV, audit ? FINAL : RAW, record -> {
            Row row = parse(record, audit);
            if (audit) {
                Group g = new Group();
                g.add(row);
                groups.add(g);
            } else {
                samples.computeIfAbsent(row.sample, k -> new TreeMap<>())
                        .computeIfAbsent(row.key(), k -> new Group()).add(row);
            }
        });
        for (var sample : samples.values()) groups.addAll(sample.values());
        int changed = 0, shifted = 0, collisions = 0, inputs = 0, omitted = 0;
        List<Group> ranked = new ArrayList<>();
        for (Group g : groups) {
            inputs += g.members.size();
            g.decide(audit, keepRegular, known);
            if (g.collision) collisions++;
            if (audit && !g.label.equals(g.rep.reported)) changed++;
            if (g.reason.equals("retained")) ranked.add(g);
            else omitted++;
        }
        ranked.sort(Comparator.<Group>comparingInt(g -> ORDER.indexOf(g.label))
                .thenComparingLong(g -> -g.support()).thenComparingDouble(g -> g.rep.gap));
        for (int i = 0; i < ranked.size(); i++) {
            Group g = ranked.get(i);
            g.rank = i + 1;
            if (audit && g.rank != g.rep.index) shifted++;
        }
        if (collisions > 0)
            warnings.add("WARNING. Distinct coordinates merged by the original key in " + collisions
                    + " groups. Inspect key_collision and members.tsv before using the results.");
        if (audit && (changed + shifted + omitted > 0))
            warnings.add("WARNING. Audit found " + changed + " classification differences, " + shifted
                    + " retained rows at a different rank and " + omitted + " exclusions. Compare decisions.tsv"
                    + " with the original CSV and check the version and --keep-regular setting.");
        write(out, groups, ranked);
        Files.writeString(out.resolve("summary.tsv"), "input_rows\tgroups\tretained\texcluded\tkey_collisions"
                + "\tclassification_differences\trank_differences\n" + inputs + "\t" + groups.size() + "\t"
                + ranked.size() + "\t" + omitted + "\t" + collisions + "\t" + (audit ? changed : "NA")
                + "\t" + (audit ? shifted : "NA") + "\n");
        return ranked.size();
    }

    private static void write(Path out, List<Group> groups, List<Group> ranked) throws IOException {
        try (var csv = new CSVPrinter(Files.newBufferedWriter(out.resolve("jaffa_results.csv")), CSVFormat.DEFAULT);
             var temp = Files.newBufferedWriter(out.resolve("jaffa_results.temp"));
             var decisions = new CSVPrinter(Files.newBufferedWriter(out.resolve("decisions.tsv")), TSV);
             var members = new CSVPrinter(Files.newBufferedWriter(out.resolve("members.tsv")), TSV)) {
            csv.printRecord(FINAL);
            for (Group g : ranked) {
                Row r = g.rep;
                csv.printRecord(r.sample, r.genes, r.chr1, r.base1, r.strand1, r.chr2, r.base2, r.strand2,
                        r.gapText, g.pairText(), g.reads, r.inframe, r.aligns ? "TRUE" : "FALSE", r.rearrangement,
                        r.contig, r.split, g.label, g.known);
                temp.write(String.join("\t", r.sample, r.genes, r.contig, Long.toString(r.split)) + "\n");
            }
            decisions.printRecord("representative_row", "sample", "contig", "members", "key_collision",
                    "spanning_pairs", "spanning_reads", "reported", "classification", "known", "reason", "rank");
            members.printRecord("input_row", "representative_row");
            for (Group g : groups) {
                Row r = g.rep;
                decisions.printRecord(r.index, r.sample, r.contig, g.members.size(), g.collision, g.pairText(),
                        g.reads, r.reported, g.label, g.known, g.reason, g.rank == 0 ? "-" : g.rank);
                for (long index : g.members) members.printRecord(index, r.index);
            }
        }
    }

    @FunctionalInterface
    private interface Consumer { void accept(CSVRecord row) throws IOException; }

    private static void read(Path file, CSVFormat format, List<String> header, Consumer consume) throws IOException {
        var spec = format.builder().setHeader().setSkipHeaderRecord(true).setIgnoreEmptyLines(false).get();
        try (var reader = FollowupSupport.textReader(file); var parser = spec.parse(reader)) {
            if (!parser.getHeaderNames().equals(header))
                throw new IOException("Check the header in " + file.getFileName() + ". Expected " + header);
            for (var record : parser) {
                try {
                    if (!record.isConsistent()) throw new IOException("Wrong field count");
                    for (String value : record)
                        if (value.isEmpty() || !value.equals(value.strip()) ||
                                value.chars().anyMatch(c -> c < 32 || c > 126))
                            throw new IOException("Expected nonempty printable ASCII fields without outer spaces");
                    consume.accept(record);
                } catch (IOException ex) {
                    throw new IOException(file.getFileName() + " data row " + record.getRecordNumber()
                            + ". " + ex.getMessage(), ex);
                }
            }
        }
    }

    private static Row parse(CSVRecord r, boolean audit) throws IOException {
        String genes = r.get(audit ? "fusion genes" : "fusion_genes");
        checkGenes(genes);
        String pairs = r.get(audit ? "spanning pairs" : "spanning_pairs");
        String gap = r.get(audit ? "gap (kb)" : "gap");
        double kb = Double.POSITIVE_INFINITY;
        if (!gap.equals("Inf")) {
            if (!gap.matches("[0-9]+(?:\\.[0-9]+)?(?:[Ee][+-]?[0-9]+)?"))
                throw new IOException("Expected gap in kb or Inf");
            kb = AnalysisFileSupport.number(gap, "gap");
        }
        String reported = audit ? r.get("classification") : "-";
        if (audit && !ORDER.contains(reported)) throw new IOException("Unknown classification");
        return new Row(r.getRecordNumber(), r.get("sample"), r.get(audit ? "contig" : "transcript"), genes,
                r.get("chrom1"), integer(r, "base1"), choice(r, "strand1", "+", "-"),
                r.get("chrom2"), integer(r, "base2"), choice(r, "strand2", "+", "-"), gap, kb,
                choice(r, "inframe", "TRUE", "FALSE", "NA"), choice(r, "aligns", "TRUE", "FALSE").equals("TRUE"),
                choice(r, "rearrangement", "TRUE", "FALSE", "NA"), integer(r, audit ? "contig break" : "contig_break"),
                pairs.equals("-") ? -1 : integer(r, audit ? "spanning pairs" : "spanning_pairs"),
                integer(r, audit ? "spanning reads" : "spanning_reads"), reported,
                audit ? choice(r, "known", "Yes", "-") : "-");
    }

    private static void checkGenes(String s) throws IOException {
        if (!s.matches("[^: ]+:[^: ]+")) throw new IOException("Expected two gene labels separated by one colon");
    }

    private static String pair(String genes) {
        int i = genes.indexOf(':');
        String a = genes.substring(0, i), b = genes.substring(i + 1);
        return a.compareTo(b) < 0 ? genes : b + ":" + a;
    }

    private static String choice(CSVRecord r, String name, String... allowed) throws IOException {
        String value = r.get(name);
        if (List.of(allowed).contains(value)) return value;
        throw new IOException("Check " + name + ". Expected one of " + Arrays.toString(allowed));
    }

    private static final long MAX_EXACT = (1L << 53) - 1;

    private static long integer(CSVRecord r, String name) throws IOException {
        String value = r.get(name);
        if (value.matches("0|[1-9][0-9]{0,15}")) {
            long n = Long.parseLong(value);
            if (n <= MAX_EXACT) return n;
        }
        throw new IOException("Expected a nonnegative exact integer without leading zeroes for " + name);
    }
}
