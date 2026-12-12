/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;

/** Indexes normalized HPRep sample data once and loads one chromosome at a time. */
final class HpRepInputs {
    private HpRepInputs() {}
    private static final Pattern WHITE = Pattern.compile("\\s+");
    private static final List<String> NORMALIZED = List.of("Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count");
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
    record Sample(String name, Path counts, Path anchors) {}
    private record Anchor(int start, int end) {}

    static List<Sample> samples(Path manifest) throws IOException {
        Path parent = manifest.toAbsolutePath().getParent();
        var result = new ArrayList<Sample>();
        var names = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(manifest); var rows = TSV.parse(reader)) {
            if (!rows.getHeaderNames().equals(List.of("sample","normalized","anchors")))
                throw new IOException("Sample manifest requires sample, normalized and anchors, in that order");
            for (var row : rows) {
                if (row.size() != 3 || row.toList().stream().anyMatch(String::isBlank))
                    throw new IOException("Incomplete manifest row " + row.getRecordNumber());
                String name = row.get(0);
                if (!names.add(name)) throw new IOException("Repeated sample name " + name);
                result.add(new Sample(name,parent.resolve(row.get(1)).normalize(),parent.resolve(row.get(2)).normalize()));
            }
        }
        if (result.size() < 2) throw new IOException("Supply at least two samples");
        return result;
    }

    static int[][] anchors(List<Sample> samples, Map<String,Integer> chromosomes) throws IOException {
        var union = new ArrayList<TreeSet<Anchor>>();
        var order = Comparator.comparingInt(Anchor::start).thenComparingInt(Anchor::end);
        for (int i=0; i<chromosomes.size(); i++) union.add(new TreeSet<>(order));
        List<String> schema = null;
        for (var sample : samples) {
            try (var reader = FollowupSupport.textReader(sample.anchors)) {
                String header = reader.readLine();
                List<String> columns = header == null ? List.of() : List.of(WHITE.split(header.strip()));
                if (!(columns.equals(List.of("chr","start")) || columns.equals(List.of("chr","start","end"))))
                    throw new IOException("Expected chr start or chr start end in " + sample.anchors);
                if (schema != null && !schema.equals(columns))
                    throw new IOException("Supply the same HPRep anchor columns for every sample");
                schema = columns;
                for (String line; (line=reader.readLine())!=null;) {
                    if (line.isBlank()) continue;
                    String[] fields = WHITE.split(line.strip());
                    if (fields.length != columns.size()) throw new IOException("Malformed anchor in " + sample.anchors);
                    Integer chromosome = chromosomes.get(fields[0]);
                    if (chromosome == null) continue;
                    int start = coordinate(fields[1],sample.anchors);
                    int end = fields.length == 3 ? coordinate(fields[2],sample.anchors) : start;
                    union.get(chromosome).add(new Anchor(start,end));
                }
            }
        }
        return union.stream().map(rows -> rows.stream().mapToInt(Anchor::start).toArray()).toArray(int[][]::new);
    }

    private static int coordinate(String text, Path file) throws IOException {
        try {
            int value = Integer.parseInt(text);
            if (value >= 0) return value;
        } catch (NumberFormatException ignored) { /* Report the source filename with the value. */ }
        throw new IOException("Invalid bin coordinate " + text + " in " + file);
    }

    /** Store fixed-width triplets per chromosome, keeping the input row order for repeated calls. */
    static void partition(Sample sample, Path directory, Map<String,Integer> chromosomes) throws IOException {
        Files.createDirectory(directory);
        var streams = new DataOutputStream[chromosomes.size()];
        try (var reader = FollowupSupport.textReader(sample.counts)) {
            String header = reader.readLine();
            if (header == null || !Arrays.asList(WHITE.split(header.strip())).equals(NORMALIZED))
                throw new IOException("Expected HPRep normalized columns " + NORMALIZED + " in " + sample.counts);
            for (String line; (line=reader.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] fields = WHITE.split(line.strip());
                if (fields.length != NORMALIZED.size()) throw new IOException("Malformed normalized row in " + sample.counts);
                Integer chr = chromosomes.get(fields[0]);
                if (chr == null) continue;
                int first = coordinate(fields[1],sample.counts), second = coordinate(fields[2],sample.counts);
                double value;
                try { value = Double.parseDouble(fields[5]); }
                catch (NumberFormatException ex) { throw new IOException("Invalid Normalized_count in " + sample.counts,ex); }
                if (!Double.isFinite(value) || value < 0)
                    throw new IOException("Supply finite nonnegative normalized contacts in " + sample.counts);
                if (streams[chr] == null) streams[chr] = out(directory.resolve(chr.toString()));
                streams[chr].writeInt(first);
                streams[chr].writeInt(second);
                streams[chr].writeDouble(value);
            }
        } finally {
            IOException last = null;
            for (var stream : streams) if (stream != null) {
                try { stream.close(); } catch (IOException ex) { last = ex; }
            }
            if (last != null) throw last;
        }
    }

    static DataInputStream in(Path path) throws IOException {
        return new DataInputStream(new BufferedInputStream(Files.newInputStream(path),65536));
    }
    static DataOutputStream out(Path path) throws IOException {
        return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path),65536));
    }
    record Matrix(double[][] values, long repeatedAssignments) {}

    static Matrix matrix(Path partition, int[] anchors, int resolution, int halfWidth) throws IOException {
        int width = Math.multiplyExact(2,halfWidth);
        var counts = new double[anchors.length][width];
        if (anchors.length == 0 || !Files.exists(partition)) return new Matrix(counts,0);
        int entries = Math.multiplyExact(anchors.length,width);
        var seen = new BitSet(entries);
        var forward = new BitSet(entries);
        long repeated = 0;
        long bytes = Files.size(partition);
        if (bytes % 16 != 0) throw new IOException("Incomplete temporary chromosome record");
        try (var reader = in(partition)) {
            for (long offset=0; offset<bytes; offset+=16) {
                int a = reader.readInt(), b = reader.readInt();
                double x = reader.readDouble();
                int distance = b-a;
                if (distance == 0 || distance % resolution != 0 || Math.abs(distance/resolution)>halfWidth) continue;
                int delta = distance/resolution;
                repeated += place(counts,anchors,a,column(delta,halfWidth),x,true,seen,forward);
                repeated += place(counts,anchors,b,column(-delta,halfWidth),x,false,seen,forward);
            }
        }
        return new Matrix(counts,repeated);
    }

    private static int column(int delta, int halfWidth) { return halfWidth + delta - (delta>0 ? 1 : 0); }

    private static int place(double[][] counts, int[] anchors, int anchor, int column, double value,
                             boolean fromFirst, BitSet seen, BitSet forward) {
        int row = Arrays.binarySearch(anchors,anchor);
        if (row < 0) return 0;
        while (row>0 && anchors[row-1]==anchor) row--;
        int repeated = 0;
        for (; row<anchors.length && anchors[row]==anchor; row++) {
            int address = row*counts[row].length + column;
            if (seen.get(address)) repeated++;
            if (!seen.get(address) || (fromFirst && !forward.get(address))) counts[row][column] = value;
            seen.set(address);
            if (fromFirst) forward.set(address);
        }
        return repeated;
    }
}
