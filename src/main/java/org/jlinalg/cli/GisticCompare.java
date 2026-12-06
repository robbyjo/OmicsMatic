/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/** Compares reported intervals. Every same-direction intersection is emitted, including one-to-many matches. */
final class GisticCompare {
    private GisticCompare() {}

    private record Peak(String id, String direction, String chr, long start, long end,
                        String q, String residual) {
        long width() { return end - start + 1; }
    }

    /** Prefix maxima skip disjoint earlier intervals while retaining nested peaks. */
    private static final class IntervalList {
        final List<Peak> peaks = new ArrayList<>();
        long[] maxEnd;

        void prepare() {
            peaks.sort(Comparator.comparingLong(Peak::start).thenComparingLong(Peak::end).thenComparing(Peak::id));
            maxEnd = new long[peaks.size()];
            long max = 0;
            for (int i = 0; i < peaks.size(); i++) {
                max = Math.max(max, peaks.get(i).end);
                maxEnd[i] = max;
            }
        }

        List<Peak> overlaps(Peak query) {
            int lo = 0, hi = peaks.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (maxEnd[mid] < query.start) lo = mid + 1;
                else hi = mid;
            }
            List<Peak> hits = new ArrayList<>();
            for (int i = lo; i < peaks.size() && peaks.get(i).start <= query.end; i++) {
                Peak p = peaks.get(i);
                if (p.end >= query.start) hits.add(p);
            }
            return hits;
        }
    }

    private record Group(String chr, String direction) {}

    private static final class Report {
        final Map<String,Peak> peaks = new LinkedHashMap<>();
        final Map<String,Set<String>> wideGenes = new HashMap<>();
        final Map<Group, IntervalList> groups = new HashMap<>();

        Report(Path dir, String scope) throws IOException {
            Path genes = dir.resolve("gene-peaks.tsv"), lesionFile = dir.resolve("lesions.tsv");
            boolean wideOnly = !Files.isRegularFile(lesionFile);
            if (wideOnly && !Files.isRegularFile(genes))
                throw new IOException("Supply a report containing lesions.tsv or gene-peaks.tsv: " + dir);
            if (wideOnly && !scope.equals("wide"))
                throw new IOException("Gene-only reports contain wide bounds. Use --scope wide or supply lesions.tsv.");
            Path input = wideOnly ? genes : lesionFile;
            try (var table = new GisticTable(input, "peak_id", "direction", "chromosome", scope + "_start",
                    scope + "_end", "q_value", "residual_q_value")) {
                while (table.next()) {
                    String id = table.get("peak_id"), direction = table.get("direction");
                    String chr = GisticTable.chromosome(table.get("chromosome").strip());
                    if (id.isBlank() || chr.isBlank() || !(direction.equals("AMP") || direction.equals("DEL")))
                        throw new IOException("Missing peak identity, chromosome or AMP/DEL direction in " + input);
                    long start = positive(table.get(scope + "_start"), input), end = positive(table.get(scope + "_end"), input);
                    if (end < start) throw new IOException("Reversed " + scope + " interval for " + id + " in " + input);
                    String q = table.get("q_value"), residual = table.get("residual_q_value");
                    probability(q, input);
                    probability(residual, input);
                    var peak = new Peak(id, direction, chr, start, end, q, residual);
                    if (peaks.putIfAbsent(id, peak) != null) throw new IOException("Duplicate peak " + id + " in " + input);
                    groups.computeIfAbsent(new Group(chr, direction), k -> new IntervalList()).peaks.add(peak);
                }
            }
            groups.values().forEach(IntervalList::prepare);
            Path tokens = dir.resolve("peak-genes.tsv");
            if (Files.isRegularFile(genes) != Files.isRegularFile(tokens))
                throw new IOException("Both gene-peaks.tsv and peak-genes.tsv are needed for wide-peak gene membership in " + dir);
            if (Files.isRegularFile(genes)) readGenes(genes, tokens);
        }

        private void readGenes(Path genes, Path tokens) throws IOException {
            try (var t = new GisticTable(genes, "peak_id")) {
                while (t.next()) {
                    String id = t.get("peak_id");
                    if (!peaks.containsKey(id) || wideGenes.putIfAbsent(id, new TreeSet<>()) != null)
                        throw new IOException("Unknown or duplicate gene peak " + id + " in " + genes);
                }
            }
            try (var t = new GisticTable(tokens, "peak_id", "gene_token", "relation")) {
                while (t.next()) {
                    String id = t.get("peak_id"), relation = t.get("relation"), token = t.get("gene_token");
                    Set<String> labels = wideGenes.get(id);
                    if (labels == null || token.isBlank()) throw new IOException("Unknown gene peak or blank gene in " + tokens);
                    if (relation.equals("in_peak")) labels.add(token);
                    else if (!relation.equals("nearest")) throw new IOException("Unknown gene relation '" + relation + "' in " + tokens);
                }
            }
        }

        List<Peak> overlaps(Peak p, String direction) {
            IntervalList group = groups.get(new Group(p.chr, direction));
            return group == null ? List.of() : group.overlaps(p);
        }

        String reason(Peak p) {
            String other = p.direction.equals("AMP") ? "DEL" : "AMP";
            if (!overlaps(p, other).isEmpty()) return "opposite_direction_overlap_only";
            if (groups.containsKey(new Group(p.chr, p.direction))) return "no_interval_overlap";
            if (groups.containsKey(new Group(p.chr, other))) return "direction_absent_on_chromosome";
            return "chromosome_absent";
        }
    }

    static void write(Path reference, Path observed, String scope, Path out) throws IOException {
        if (!Set.of("wide", "peak", "region").contains(scope))
            throw new IOException("Use --scope wide, peak or region.");
        checkBuild(reference, observed, out);
        Report first = new Report(reference, scope), second = new Report(observed, scope);
        Map<String, Long> counts = new LinkedHashMap<>();
        try (var overlaps = new GisticResults.Output(out, "overlaps.tsv", counts,
                     "reference_peak\tobserved_peak\tdirection\tchromosome\treference_start\treference_end\tobserved_start"
                     + "\tobserved_end\tintersection_bp\tunion_bp\treference_fraction\tobserved_fraction\tjaccard"
                     + "\treference_q\tobserved_q\tq_difference\treference_residual_q\tobserved_residual_q\tresidual_q_difference"
                     + "\treference_wide_gene_count\tobserved_wide_gene_count\tshared_wide_gene_count");
             var unpaired = new GisticResults.Output(out, "unmatched.tsv", counts,
                     "side\tpeak_id\tdirection\tchromosome\tstart\tend\treason");
             var sharedGenes = new GisticResults.Output(out, "shared-genes.tsv", counts, "reference_peak\tobserved_peak\tgene_token")) {
            Set<String> matched = new HashSet<>();
            for (Peak a : first.peaks.values()) {
                List<Peak> hits = second.overlaps(a, a.direction);
                if (hits.isEmpty()) unpaired(unpaired, "reference", a, second);
                for (Peak b : hits) {
                    pair(overlaps, sharedGenes, a, b, first.wideGenes.get(a.id), second.wideGenes.get(b.id));
                    matched.add(b.id);
                }
            }
            for (Peak b : second.peaks.values())
                if (!matched.contains(b.id)) unpaired(unpaired, "observed", b, first);
        }
    }

    private static void checkBuild(Path reference, Path observed, Path out) throws IOException {
        String ref = build(reference), obs = build(observed);
        if (!ref.isEmpty() && !obs.isEmpty()) {
            if (!ref.equals(obs)) throw new IOException("Genome-build labels differ ('" + ref + "' and '" + obs
                    + "'). Compare results on the same assembly.");
            return;
        }
        String missing = ref.isEmpty() && obs.isEmpty() ? "both reports" : ref.isEmpty() ? "the reference report" : "the observed report";
        Files.writeString(out.resolve("comparison-warning.txt"), "Genome build is unspecified for " + missing
                + ". Coordinate overlap assumes the same assembly. Verify both original runs and supply matching genome-build.txt files.\n",
                StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
    }

    private static String build(Path dir) throws IOException {
        Path path = dir.resolve("genome-build.txt");
        if (!Files.exists(path)) return "";
        List<String> lines = Files.readAllLines(path, StandardCharsets.UTF_8);
        if (lines.size() != 1 || lines.get(0).isBlank()) throw new IOException("Expected one nonempty genome build in " + path);
        return lines.get(0).strip();
    }

    private static long positive(String text, Path input) throws IOException {
        try {
            long value = Long.parseLong(text);
            if (value > 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid 1-based interval position '" + text + "' in " + input);
    }

    private static void probability(String text, Path input) throws IOException {
        try {
            BigDecimal value = new BigDecimal(text);
            if (value.signum() >= 0 && value.compareTo(BigDecimal.ONE) <= 0) return;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid reported q-value '" + text + "' in " + input);
    }

    private static void pair(GisticResults.Output overlaps, GisticResults.Output geneTable, Peak a, Peak b,
                             Set<String> ag, Set<String> bg) throws IOException {
        long intersection = Math.min(a.end, b.end) - Math.max(a.start, b.start) + 1;
        long union = Math.max(a.end, b.end) - Math.min(a.start, b.start) + 1;
        String shared = "";
        if (ag != null && bg != null) {
            long n = 0;
            for (String token : ag) {
                if (bg.contains(token)) {
                    geneTable.row(a.id, b.id, token);
                    n++;
                }
            }
            shared = Long.toString(n);
        }
        overlaps.row(a.id, b.id, a.direction, a.chr, Long.toString(a.start), Long.toString(a.end),
                Long.toString(b.start), Long.toString(b.end), Long.toString(intersection), Long.toString(union),
                Double.toString((double)intersection / a.width()), Double.toString((double)intersection / b.width()),
                Double.toString((double)intersection / union), a.q, b.q, difference(a.q, b.q),
                a.residual, b.residual, difference(a.residual, b.residual),
                ag == null ? "" : Integer.toString(ag.size()), bg == null ? "" : Integer.toString(bg.size()), shared);
    }

    private static String difference(String reference, String observed) {
        return new BigDecimal(observed).subtract(new BigDecimal(reference)).stripTrailingZeros().toString();
    }

    private static void unpaired(GisticResults.Output out, String side, Peak p, Report other) throws IOException {
        out.row(side, p.id, p.direction, p.chr, Long.toString(p.start), Long.toString(p.end), other.reason(p));
    }
}
