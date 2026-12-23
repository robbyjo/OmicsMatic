/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Patient counts and a separate audit of published R006 frequencies. */
final class AmlRecurrence {
    private AmlRecurrence() {}
    private static final BigDecimal MIN = new BigDecimal("0.02");
    private static final String BOOK = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06";
    private static final String D = "discovery", C = "comparison";

    private record Patient(String id, String cohort, boolean frequencyOnly) {}
    private record Observation(String sample, String event, String gene) {}
    private static final class Gene {
        final boolean excluded, panel;
        final Set<Patient> carriers = new HashSet<>();
        Gene(boolean excluded, boolean panel) {
            this.excluded = excluded;
            this.panel = panel;
        }
    }

    static void verify(Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
            throw new IOException("Input changed during analysis");
    }

    private interface RowAction {
        void accept(String[] values) throws IOException;
    }

    private static void read(Path path, String header, RowAction accept) throws IOException {
        try (var in = Files.newBufferedReader(path)) {
            if (!header.equals(in.readLine())) throw new IOException("Expected TSV header " + header);
            int n = header.split("\t").length;
            long line = 1;
            for (String s; (s = in.readLine()) != null;) {
                line++;
                String[] values = s.split("\t", -1);
                if (values.length != n) throw new IOException("Check column count at line " + line);
                try {
                    accept.accept(values);
                } catch (IOException bad) {
                    throw new IOException("Line " + line + ". " + bad.getMessage());
                }
            }
        }
    }

    private static String id(String value) throws IOException {
        if (value.isEmpty() || value.equals("NA") || value.equals("-") || value.codePoints().anyMatch(
                c -> Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c)))
            throw new IOException("Use nonmissing IDs without whitespace");
        return value;
    }

    private static boolean flag(String value) throws IOException {
        if (value.equals("1")) return true;
        if (value.equals("0")) return false;
        throw new IOException("Use 0 or 1 for each flag");
    }

    static BigDecimal fraction(String value) throws IOException {
        if (value.length() <= 128 && value.matches("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?")) {
            try {
                BigDecimal v = new BigDecimal(value);
                if (v.scale() >= -128 && v.scale() <= 128 && v.compareTo(BigDecimal.ONE) <= 0) return v;
            } catch (NumberFormatException ignored) {
                // Avoid repeating submitted values in the diagnostic.
            }
        }
        throw new IOException("Supply a finite decimal fraction between 0 and 1");
    }

    private static Map<String,Patient> subjects(Path file) throws IOException {
        var patients = new HashMap<String,Patient>();
        var samples = new HashMap<String,Patient>();
        read(file, "sample\tpatient\tcohort\tfrequency_only", v -> {
            if (!v[2].equals(D) && !v[2].equals(C)) throw new IOException("Choose discovery or comparison");
            Patient patient = new Patient(id(v[1]), v[2], flag(v[3]));
            Patient prior = patients.putIfAbsent(patient.id, patient);
            if (prior != null && !patient.equals(prior))
                throw new IOException("Conflicting cohort or frequency_only for patient");
            if (samples.putIfAbsent(id(v[0]), patient) != null) throw new IOException("Repeated sample");
        });
        if (patients.values().stream().noneMatch(p -> p.cohort.equals(D)))
            throw new IOException("Supply a discovery cohort including assessed patients with no events");
        return samples;
    }

    interface Counts {
        // A negative count denotes an incompatible reported percentage.
        void accept(String gene, boolean discovery, int patients, int carriers, boolean selected);
    }

    static void count(Pin events, Path dir, Map<String,String> opts, Map<String,Object> meta,
                      List<String> warnings) throws IOException {
        count(events, dir, opts, meta, warnings, (gene, discovery, n, count, selected) -> {});
    }

    static void count(Pin events, Path dir, Map<String,String> opts, Map<String,Object> meta,
                      List<String> warnings, Counts counts) throws IOException {
        if (!opts.containsKey("subjects") || !opts.containsKey("genes"))
            throw new VariantScoreAnalysis.Unavailable("Supply --subjects and --genes with the reviewed event table");
        var roster = input(opts, "subjects");
        var review = input(opts, "genes");
        var samples = subjects(roster.path());
        var patients = new HashSet<>(samples.values());
        var genes = new LinkedHashMap<String,Gene>();
        read(review.path(), "gene\texclude\tpanel", v -> {
            if (genes.putIfAbsent(id(v[0]), new Gene(flag(v[1]), flag(v[2]))) != null)
                throw new IOException("Repeated gene in review");
        });
        if (genes.isEmpty()) throw new IOException("Supply the full list of assessed genes");
        var observations = new HashSet<Observation>();
        // Mutually exclusive disposition in review order. Repeated positive observations can share a patient.
        int[] audit = new int[4];
        read(events.path(), "sample\tevent\tgene\tvaf\tprotein_altering", v -> {
            Patient p = samples.get(id(v[0]));
            Gene g = genes.get(id(v[2]));
            if (p == null || g == null) throw new IOException("Unknown sample or gene. Check the two rosters");
            if (!observations.add(new Observation(v[0], id(v[1]), v[2])))
                throw new IOException("Duplicate sample, event and gene. Resolve transcript annotations first");
            BigDecimal vaf = fraction(v[3]);
            boolean altering = flag(v[4]);
            if (g.excluded) audit[0]++;
            else if (!altering) audit[1]++;
            else if (vaf.compareTo(MIN) < 0) audit[2]++;
            else {
                audit[3]++;
                g.carriers.add(p);
            }
        });
        try (var a = output(dir, "review.tsv", "observations", "excluded_gene", "not_altering",
                "below_vaf", "retained")) {
            a.printRecord(observations.size(), audit[0], audit[1], audit[2], audit[3]);
        }
        try (var result = output(dir, "genes.tsv", "gene", "cohort", "panel", "patients", "eligible",
                "carriers", "eligible_carriers", "frequency", "recurrence", "discovery_selected", "selected_ge4pct");
             var summary = output(dir, "summary.tsv", "cohort", "patients", "eligible", "included_genes",
                     "excluded_genes", "discovery_selected", "selected_recurrent", "selected_ge4pct",
                     "assessed_panel_genes", "patients_with_panel_hit", "patients_without_panel_hit")) {
            for (String cohort : List.of(D, C)) {
                int n = 0, eligible = 0, included = 0, selected = 0, both = 0, atLeastFour = 0, panel = 0;
                for (Patient p : patients) if (p.cohort.equals(cohort)) {
                    n++;
                    if (!p.frequencyOnly) eligible++;
                }
                if (n == 0) continue;
                if (eligible < 2) throw new IOException("At least two recurrence-eligible patients are required per cohort");
                var hits = new HashSet<Patient>();
                for (var entry : genes.entrySet()) {
                    Gene g = entry.getValue();
                    if (g.excluded) continue;
                    included++;
                    if (g.panel) panel++;
                    int count = 0, qualifying = 0, discovery = 0;
                    for (Patient p : g.carriers) {
                        if (p.cohort.equals(D) && !p.frequencyOnly) discovery++;
                        if (!p.cohort.equals(cohort)) continue;
                        if (g.panel) hits.add(p);
                        count++;
                        if (!p.frequencyOnly) qualifying++;
                    }
                    boolean keep = discovery >= 2;
                    boolean four = keep && count * 100L >= n * 4L;
                    if (keep) selected++;
                    if (keep && qualifying >= 2) both++;
                    if (four) atLeastFour++;
                    counts.accept(entry.getKey(), cohort.equals(D), n, count, keep);
                    result.printRecord(entry.getKey(), cohort, g.panel ? 1 : 0, n, eligible, count, qualifying,
                            (double) count / n, qualifying >= 2 ? "RECURRENT" : "BELOW_TWO",
                            keep ? 1 : 0, four ? 1 : 0);
                }
                if (included == 0) throw new IOException("No genes passed review. Check exclude flags");
                summary.printRecord(cohort, n, eligible, included, genes.size() - included, selected, both,
                        atLeastFour, panel, panel == 0 ? "NA" : hits.size(), panel == 0 ? "NA" : n - hits.size());
                if (cohort.equals(D) && selected == 0)
                    warnings.add("NO_RESULT. No discovery gene met the two-patient threshold. Check cohort and event coverage.");
            }
        }
        verify(roster);
        verify(review);
        verify(events);
        meta.put("subjects_sha256", roster.sha256());
        meta.put("genes_sha256", review.sha256());
        meta.put("samples", samples.size());
        meta.put("patients", patients.size());
        meta.put("minimum_vaf", "0.02");
        if (audit[3] == 0) warnings.add("No qualifying observations. Check review.tsv and completeness before interpreting zeros.");
        if (genes.values().stream().anyMatch(g -> g.excluded && g.panel))
            warnings.add("Excluded genes reduce panel coverage. Read assessed_panel_genes before interpreting panel totals.");
        warnings.add("Confirm complete assessment of every listed patient for every included gene. Absent events count"
                + " as zero. Use pretreatment observations only for R006. Keep relapse separate.");
        warnings.add("Frequency-only patients contribute to frequencies and panel totals, never to recurrence."
                + " Supply reviewed protein-altering and false-positive flags. Churchill execution is skipped.");
    }

    // The workbook displays percentages to two decimals, equivalent to four places on the fraction scale.
    private static int compatible(BigDecimal f, int n) {
        int places = 4;
        BigDecimal printed = f.setScale(places, RoundingMode.HALF_UP);
        int count = -1;
        for (int i = 0; i <= n; i++) {
            if (BigDecimal.valueOf(i).divide(BigDecimal.valueOf(n), places, RoundingMode.HALF_UP)
                    .compareTo(printed) == 0) {
                if (count != -1) return -1;
                count = i;
            }
        }
        return count;
    }

    static void published(Pin book, Path dir, Map<String,Object> meta, List<String> warnings) throws IOException {
        published(book, dir, meta, warnings, (gene, discovery, n, count, selected) -> {});
    }

    static void published(Pin book, Path dir, Map<String,Object> meta, List<String> warnings,
                          Counts counts) throws IOException {
        if (!BOOK.equals(book.sha256()))
            throw new IOException("Restore the original R006 Supplementary Tables 1–16 workbook. Check its SHA-256");
        var published = CnaBurdenWorkbook.read(book.path(), 1);
        var panel = new HashSet<String>();
        for (var row : CnaBurdenWorkbook.read(book.path(), 3)) panel.add(row.get(0));
        if (published.size() != 162 || panel.size() != 56) throw new IOException("Incomplete R006 workbook");
        int high = 0, zero = 0, one = 0, recurrent = 0, unresolved = 0, overlap = 0;
        try (var out = output(dir, "frequencies.tsv", "gene", "panel", "discovery_fraction",
                "discovery_compatible_count", "discovery_ge4pct", "comparison_fraction",
                "comparison_compatible_count", "comparison_status")) {
            for (var row : published) {
                String gene = id(row.get(0));
                BigDecimal d = fraction(row.get(1)), c = fraction(row.get(2));
                int a = compatible(d, 100), b = compatible(c, 323);
                if (a < 2) throw new IOException("Check reported discovery frequencies");
                if (a >= 4) high++;
                if (panel.contains(gene)) overlap++;
                String status;
                if (b < 0) {
                    status = "INCOMPATIBLE";
                    unresolved++;
                    warnings.add(gene + " has no compatible comparison count at the printed precision."
                            + " Confirm the unrounded frequency and denominator. No count was substituted.");
                } else if (b == 0) {
                    status = "ZERO";
                    zero++;
                } else if (b == 1) {
                    status = "ONE";
                    one++;
                } else {
                    status = "AT_LEAST_TWO";
                    recurrent++;
                }
                counts.accept(gene, true, 100, a, true);
                counts.accept(gene, false, 323, b, true);
                out.printRecord(gene, panel.contains(gene) ? 1 : 0, row.get(1), a, a >= 4 ? 1 : 0,
                        row.get(2), b < 0 ? "NA" : b, status);
            }
        }
        try (var out = output(dir, "summary.tsv", "published_genes", "discovery_ge4pct", "comparison_zero",
                "comparison_one", "comparison_at_least_two", "comparison_incompatible", "panel_genes", "overlap")) {
            out.printRecord(published.size(), high, zero, one, recurrent, unresolved, panel.size(), overlap);
        }
        verify(book);
        meta.put("source", "R006 Supplementary Tables 1 and 3");
        meta.put("discovery_n", 100);
        meta.put("comparison_n", 323);
        warnings.add("Counts are compatible with displayed percentages only. The article reports 43 comparator"
                + " recurrences. Check incompatible rows before comparing. No individual assignments, patient-level"
                + " panel totals or hypermutator exclusions can be verified from frequencies alone. Churchill execution is skipped.");
    }
}
