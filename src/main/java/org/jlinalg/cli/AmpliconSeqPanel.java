/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

/** CRUK-CI ampliconseq 1.0 grouping of closed intervals in reference sequence order. */
final class AmpliconSeqPanel {
    private AmpliconSeqPanel() {}

    private record Contig(int order, long length) {}
    private record Interval(String id, String chromosome, int start, int end, int targetStart, int targetEnd) {}
    private record InputCoordinates(String chromosome, String start, String end) {}

    private static final List<String> COLUMNS = List.of(
        "ID", "Chromosome", "AmpliconStart", "AmpliconEnd", "TargetStart", "TargetEnd");
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setRecordSeparator('\n').get();

    private static Map<String,Contig> contigs(Path file) throws IOException {
        Map<String,Contig> contigs = new HashMap<>();
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] fields = line.split("\\t", -1);
                if (fields.length < 2 || fields[0].isBlank())
                    throw new IllegalArgumentException("Expected a contig and length in " + file);
                Contig contig = new Contig(contigs.size(), Long.parseLong(fields[1]));
                if (contig.length() < 0 || contigs.putIfAbsent(fields[0], contig) != null)
                    throw new IllegalArgumentException("Invalid or duplicate reference contig " + fields[0]);
            }
        }
        return contigs;
    }

    private static List<Interval> readPanel(Path file, Map<String,Contig> contigs) throws IOException {
        char delimiter = file.toString().toLowerCase(Locale.ROOT).endsWith(".csv") ? ',' : '\t';
        var format = CSVFormat.DEFAULT.builder().setDelimiter(delimiter).setHeader().setSkipHeaderRecord(true)
            .setIgnoreSurroundingSpaces(true).setTrim(true).get();
        Set<String> ids = new HashSet<>();
        Set<InputCoordinates> positions = new HashSet<>();
        List<Interval> intervals = new ArrayList<>();
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            reader.mark(1);
            if (reader.read() != '\ufeff') reader.reset();
            try (var table = format.parse(reader)) {
                if (!table.getHeaderNames().containsAll(COLUMNS))
                    throw new IllegalArgumentException("The panel requires these columns " + COLUMNS);
                for (var row : table) {
                    String id = row.get("ID");
                    String chromosome = row.get("Chromosome");
                    String start = row.get("AmpliconStart");
                    String end = row.get("AmpliconEnd");
                    if (id.isBlank() || id.equals("NA") || !ids.add(id))
                        throw new IllegalArgumentException("Missing or duplicate amplicon ID " + id);
                    if (!positions.add(new InputCoordinates(chromosome, start, end)))
                        throw new IllegalArgumentException("Duplicate amplicon coordinates for " + id);
                    Contig contig = contigs.get(chromosome);
                    if (contig == null || chromosome.equals("NA"))
                        throw new IllegalArgumentException("Panel contig missing from reference index for " + id);
                    Interval iv = new Interval(id, chromosome, Integer.parseInt(start), Integer.parseInt(end),
                        Integer.parseInt(row.get("TargetStart")), Integer.parseInt(row.get("TargetEnd")));
                    if (iv.start() < 1 || iv.end() > contig.length() || iv.start() > iv.targetStart()
                        || iv.targetStart() > iv.targetEnd() || iv.targetEnd() > iv.end())
                        throw new IllegalArgumentException("Invalid target or amplicon coordinates for " + id);
                    intervals.add(iv);
                }
            }
        }
        if (intervals.isEmpty()) throw new IllegalArgumentException("Expected at least one amplicon");
        intervals.sort(Comparator.<Interval>comparingInt(iv -> contigs.get(iv.chromosome()).order())
            .thenComparingInt(Interval::start).thenComparingInt(Interval::end));
        return intervals;
    }

    static Map<String,Object> group(Path panel, Path reference, Path dest) throws IOException {
        List<Interval> rows = readPanel(panel, contigs(reference));
        int groups = maximumOverlap(rows);
        List<List<Interval>> members = new ArrayList<>();
        for (int g = 0; g < groups; g++) members.add(new ArrayList<>());
        try (var table = Files.newBufferedWriter(dest.resolve("amplicon_groups.tsv"))) {
            List<String> header = new ArrayList<>(COLUMNS);
            header.add("Group");
            writeRow(table, header.toArray());
            for (int i = 0; i < rows.size(); i++) {
                Interval iv = rows.get(i);
                int index = i % groups;
                members.get(index).add(iv);
                writeRow(table, iv.id(), iv.chromosome(), iv.start(), iv.end(), iv.targetStart(), iv.targetEnd(), index + 1);
            }
        }
        for (int g = 0; g < groups; g++) {
            try (var amps = Files.newBufferedWriter(dest.resolve("amplicons." + (g+1) + ".bed"));
                 var targets = Files.newBufferedWriter(dest.resolve("targets." + (g+1) + ".bed"))) {
                for (Interval iv : members.get(g)) {
                    writeRow(amps, iv.chromosome(), iv.start()-1, iv.end(), iv.id());
                    writeRow(targets, iv.chromosome(), iv.targetStart()-1, iv.targetEnd(), iv.id());
                }
            }
        }
        return Map.of("amplicons", rows.size(), "maximum_overlaps_including_self", groups, "groups", groups);
    }

    private static void writeRow(BufferedWriter writer, Object... values) throws IOException {
        writer.write(TSV.format(values));
        writer.write('\n');
    }

    private static int maximumOverlap(List<Interval> rows) {
        int maximum = 1;
        for (int first = 0; first < rows.size();) {
            int end = first + 1;
            while (end < rows.size() && rows.get(first).chromosome().equals(rows.get(end).chromosome())) end++;
            int[] starts = new int[end - first];
            int[] ends = new int[end - first];
            for (int i = first; i < end; i++) {
                starts[i - first] = rows.get(i).start();
                ends[i - first] = rows.get(i).end();
            }
            Arrays.sort(ends);
            for (int i = first; i < end; i++) {
                Interval iv = rows.get(i);
                int hits = countAtMost(starts, iv.end()) - countAtMost(ends, iv.start() - 1);
                maximum = Math.max(maximum, hits);
            }
            first = end;
        }
        // A row that overlaps a later row overlaps all intervening starts. Their index distance
        // is smaller than the maximum self-inclusive hit count, so the first cyclic assignment passes.
        return maximum;
    }

    private static int countAtMost(int[] sorted, int value) {
        int lo = 0;
        int hi = sorted.length;
        while (lo < hi) {
            int mid = lo + (hi - lo) / 2;
            if (sorted[mid] <= value) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }
}
