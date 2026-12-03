/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Cell-level QC followed by ArchR 1.0.3 filterDoublets, on unfiltered scored Arrow metadata. */
final class ArchrFilter {
    private ArchrFilter() {}
    record Cell(String id, String sample, long fragments, double tss, double enrichment, double score) {}
    record Result(List<String> retained, int missingMetrics, int negativeEnrichment) {}

    enum Profile {
        PAPER, NOTEBOOK, INTESTINAL, DOUBLETS;
        static Profile parse(String name) {
            return switch (name) {
                case "reproductive-paper" -> PAPER;
                case "reproductive-notebook" -> NOTEBOOK;
                case "intestinal" -> INTESTINAL;
                case "doublets-only" -> DOUBLETS;
                default -> throw new IllegalArgumentException("Unknown ArchR QC profile: "+name);
            };
        }
        boolean accepts(Cell c) {
            return switch (this) {
                case PAPER -> c.fragments >= 3500 && c.tss >= 10;
                case NOTEBOOK -> Math.log10(c.fragments) >= 3.25 && c.tss >= 8;
                case INTESTINAL -> c.fragments >= 5000 && c.tss >= 6;
                case DOUBLETS -> true;
            };
        }
    }

    static Result run(Path input, Profile profile, Path output) throws IOException {
        List<Cell> cells = read(input);
        Map<String,List<Cell>> groups = new LinkedHashMap<>();
        for (Cell c : cells) {
            List<Cell> group = groups.computeIfAbsent(c.sample, key -> new ArrayList<>());
            if (profile.accepts(c)) group.add(c);
        }
        Set<String> doublets = new HashSet<>();
        try (var summary = Files.newBufferedWriter(output.resolve("samples.tsv"))) {
            summary.write("Sample\tqc_pass\teligible\tdoublets_removed\tretained\n");
            for (var entry : groups.entrySet()) {
                List<Cell> group = entry.getValue();
                List<Cell> eligible = group.stream().filter(c -> c.enrichment >= 1 && !Double.isNaN(c.score))
                        .sorted(Comparator.comparingDouble(Cell::enrichment).reversed()).toList();
                int n = group.size();
                double quota = (profile == Profile.INTESTINAL ? 2.0 : 1.0) * n * (n / 100000.0);
                int remove = (int)Math.min(quota, eligible.size());
                for (Cell c : eligible.subList(0, remove)) doublets.add(c.id);
                summary.write(entry.getKey()+"\t"+n+"\t"+eligible.size()+"\t"+remove+"\t"+(n-remove)+"\n");
            }
        }
        List<String> retained = new ArrayList<>();
        int missing = 0, negative = 0;
        try (var decisions = Files.newBufferedWriter(output.resolve("decisions.tsv"))) {
            decisions.write("cell\tSample\tdecision\n");
            for (Cell c : cells) {
                boolean passed = profile.accepts(c);
                String reason = !passed ? "failed-qc" : doublets.contains(c.id) ? "removed-doublet" : "retained";
                if (passed) {
                    if (Double.isNaN(c.enrichment) || Double.isNaN(c.score)) missing++;
                    if (c.enrichment < 0) negative++;
                }
                if (reason.equals("retained")) retained.add(c.id);
                decisions.write(c.id+"\t"+c.sample+"\t"+reason+"\n");
            }
        }
        Files.write(output.resolve("retained.txt"),retained);
        return new Result(List.copyOf(retained),missing,negative);
    }

    private static List<Cell> read(Path input) throws IOException {
        var cells = new ArrayList<Cell>();
        var ids = new HashSet<String>();
        try (var reader = Files.newBufferedReader(input)) {
            var header = reader.readLine();
            if (header == null) throw new IOException("Empty cell metadata");
            List<String> fields = Arrays.asList(header.split("\t",-1));
            List<String> schema = List.of("cell","Sample","nFrags","TSSEnrichment","DoubletEnrichment","DoubletScore");
            if (new HashSet<>(fields).size()!=fields.size() || !fields.containsAll(schema))
                throw new IOException("Expected unique columns including "+schema);
            int[] idx = schema.stream().mapToInt(fields::indexOf).toArray();
            for (String line; (line=reader.readLine())!=null;) {
                String[] row = line.split("\t",-1);
                if (row.length != fields.size()) throw new IOException("Wrong field count at data row "+(cells.size()+1));
                String id = row[idx[0]], sample = row[idx[1]];
                if (id.isBlank() || sample.isBlank() || !ids.add(id)) throw new IOException("Blank sample or blank/duplicate cell ID: "+id);
                long fragments = Long.parseLong(row[idx[2]]);
                double tss = Double.parseDouble(row[idx[3]]);
                if (fragments < 0 || !Double.isFinite(tss) || tss < 0) throw new IOException("Invalid QC values for "+id);
                cells.add(new Cell(id,sample,fragments,tss,metric(row[idx[4]]),metric(row[idx[5]])));
            }
        }
        if (cells.isEmpty()) throw new IOException("No cells in input");
        return cells;
    }
    private static double metric(String value) {
        return switch (value) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }
}
