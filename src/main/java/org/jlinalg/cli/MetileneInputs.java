/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Streaming union of sorted, non-overlapping per-sample bedGraphs. */
final class MetileneInputs {
    private MetileneInputs() {}
    private record Sample(String id, String group, Path path) {}
    private record Interval(String chromosome, long start, long end, String value) {}

    static void prepare(Map<String,String> options, Path work, Map<String,Object> manifest,
                        List<String> warnings) throws IOException {
        Path source = Path.of(FollowupSupport.required(options, "samples")).toAbsolutePath();
        String groupA = options.getOrDefault("group-a", "g1"), groupB = options.getOrDefault("group-b", "g2");
        if (groupA.equals(groupB) || !groupA.matches("[^\\s]+") || !groupB.matches("[^\\s]+"))
            throw new IllegalArgumentException("Provide two distinct group labels without whitespace");
        String scale = FollowupSupport.required(options, "scale");
        if (!Set.of("fraction", "percent", "counts").contains(scale))
            throw new IllegalArgumentException("--scale must be fraction, percent or counts");
        List<Sample> samples = samples(source, groupA, groupB);
        List<Cursor> tracks = new ArrayList<>();
        try (var matrix = Files.newBufferedWriter(work.resolve("matrix.tsv"));
             var design = VariantScoreAnalysis.output(work, "samples.tsv", "column", "sample", "group", "bedgraph_sha256")) {
            matrix.write("chrom\tpos");
            for (Sample sample : samples) {
                Cursor cursor = new Cursor(sample, scale);
                tracks.add(cursor);
                cursor.advance();
                matrix.write("\t" + sample.group());
                design.printRecord(tracks.size() + 2, sample.id(), sample.group(), FollowupSupport.hash(sample.path()));
            }
            matrix.write('\n');
            long rows = 0, missing = 0;
            for (;;) {
                String chrom = null;
                for (Cursor cursor : tracks)
                    if (cursor.next != null && (chrom == null || chrom.compareTo(cursor.next.chromosome()) > 0))
                        chrom = cursor.next.chromosome();
                if (chrom == null) break;
                long pos = Long.MAX_VALUE;
                for (Cursor c : tracks) if (c.nextOn(chrom)) pos = Math.min(pos, c.next.start());
                while (pos != Long.MAX_VALUE) {
                    long boundary = Long.MAX_VALUE;
                    boolean covered = false;
                    for (Cursor c : tracks) {
                        if (c.active != null && c.active.end() == pos) c.active = null;
                        if (c.nextOn(chrom) && c.next.start() == pos) {
                            c.active = c.next;
                            c.advance();
                        }
                        if (c.active != null) {
                            covered = true;
                            boundary = Math.min(boundary, c.active.end());
                        }
                        if (c.nextOn(chrom)) boundary = Math.min(boundary, c.next.start());
                    }
                    if (covered) {
                        matrix.write(chrom + "\t" + boundary);
                        for (Cursor c : tracks) {
                            String value = c.active == null ? "NA" : c.active.value();
                            matrix.write("\t" + value);
                            if (value.equals("NA")) missing++;
                        }
                        matrix.write('\n');
                        rows++;
                    }
                    pos = boundary;
                }
            }
            manifest.put("sample_manifest_sha256", FollowupSupport.hash(source));
            manifest.put("scale", scale);
            manifest.put("samples", samples.size());
            manifest.put("matrix_rows", rows);
            manifest.put("missing_cells", missing);
            if (rows == 0) warnings.add("No covered intervals. Check the selected tracks and coordinate system.");
            if (tracks.stream().anyMatch(c -> c.wide))
                warnings.add("Some bedGraph intervals span several bases. Matrix positions are union segment ends. Supply single-CpG intervals for site-level analyses.");
            if (tracks.stream().anyMatch(c -> c.zeroDepth))
                warnings.add("Zero-depth counts were recorded as NA. Inspect coverage before including these sites.");
        } finally {
            for (Cursor cursor : tracks) cursor.close();
        }
    }

    private static List<Sample> samples(Path manifest, String groupA, String groupB) throws IOException {
        List<Sample> a = new ArrayList<>(), b = new ArrayList<>();
        Set<String> ids = new HashSet<>();
        try (var reader = FollowupSupport.textReader(manifest)) {
            String header = reader.readLine();
            if (!"sample\tgroup\tbedgraph".equals(header))
                throw new IOException("Sample manifest header must be sample, group, bedgraph (tab-separated)");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length != 3 || f[0].isBlank() || f[2].isBlank() || !ids.add(f[0]))
                    throw new IOException("Expected one distinct sample, group and bedGraph path per manifest row: " + line);
                Sample entry = new Sample(f[0], f[1], manifest.getParent().resolve(f[2]).normalize());
                if (f[1].equals(groupA)) a.add(entry);
                else if (f[1].equals(groupB)) b.add(entry);
                else throw new IOException("Unknown group " + f[1] + "; set --group-a and --group-b to match the manifest");
            }
        }
        if (a.isEmpty() || b.isEmpty()) throw new IOException("At least one sample is needed in each group");
        a.addAll(b);
        return a;
    }

    private static final class Cursor implements Closeable {
        final Sample sample;
        final String scale;
        final BufferedReader reader;
        long lineNumber;
        boolean wide, zeroDepth;
        Interval next, active, previous;
        Cursor(Sample sample, String scale) throws IOException {
            this.sample = sample;
            this.scale = scale;
            reader = FollowupSupport.textReader(sample.path());
        }
        boolean nextOn(String chromosome) { return next != null && chromosome.equals(next.chromosome()); }
        @Override public void close() throws IOException { reader.close(); }
        void advance() throws IOException {
            String line;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                try {
                    String[] f = line.split("\t", -1);
                    if (f.length != (scale.equals("counts") ? 6 : 4))
                        throw new IllegalArgumentException("supply four fraction/percent columns or six MethylDackel count columns");
                    long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
                    if (f[0].isBlank() || start < 0 || end <= start || end == Long.MAX_VALUE)
                        throw new IllegalArgumentException("expected a nonempty chromosome and zero-based half-open interval");
                    if (f[0].contains("end"))
                        throw new IllegalArgumentException("the original Perl wrapper rewrites 'end' in chromosome names; assign a consistent unambiguous alias in all tracks before preparation");
                    if (previous != null) {
                        int chromosomeOrder = f[0].compareTo(previous.chromosome());
                        if (chromosomeOrder < 0 || (chromosomeOrder == 0 && start < previous.end()))
                            throw new IllegalArgumentException("sort by chromosome lexicographically then start and resolve within-sample overlaps");
                    }
                    String value = value(f);
                    wide |= end - start > 1;
                    next = new Interval(f[0], start, end, value);
                    previous = next;
                    return;
                } catch (IllegalArgumentException | ArithmeticException e) {
                    throw new IOException(sample.path() + " line " + lineNumber + ": " + e.getMessage(), e);
                }
            }
            next = null;
        }
        String value(String[] f) {
            if (scale.equals("counts")) {
                long methylated = Long.parseLong(f[4]), unmethylated = Long.parseLong(f[5]);
                if (methylated < 0 || unmethylated < 0) throw new IllegalArgumentException("negative methylation counts");
                long depth = Math.addExact(methylated, unmethylated);
                if (depth == 0) { zeroDepth = true; return "NA"; }
                return Double.toString((double)methylated / depth);
            }
            if (f[3].equals("NA") || f[3].equals(".")) return "NA";
            BigDecimal n = new BigDecimal(f[3]);
            boolean percent = scale.equals("percent");
            if (n.signum() < 0 || n.compareTo(BigDecimal.valueOf(percent ? 100 : 1)) > 0)
                throw new IllegalArgumentException("value outside the declared " + scale + " scale");
            return percent ? n.movePointLeft(2).stripTrailingZeros().toString() : f[3];
        }
    }
}
