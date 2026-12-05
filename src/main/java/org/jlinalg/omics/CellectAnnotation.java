/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** CELLECT v.1.3.0 specificity and expressed-gene control annotations on a single autosomal BIM axis. */
public final class CellectAnnotation {
    private CellectAnnotation() {}

    public record Summary(long variants, int annotations, int specificityGenes, int matchedGenes,
                          long overlaps, List<String> warnings) {}
    private record Specificity(List<String> labels, Map<String, double[]> values) {}
    private record Change(String gene, int delta) {}
    private record Segment(long start, long end, int binLevel, String genes, double[] scores, boolean control) {}
    private static final Pattern WHITESPACE = Pattern.compile("\\s+");
    private static final Pattern UNSAFE_LABEL = Pattern.compile("[\\s/]|__", Pattern.UNICODE_CHARACTER_CLASS);

    public static Summary run(Path specificity, Path coordinates, Path chromosomeSizes, Path bim,
                              int chromosome, int windowKb, Path results) throws IOException {
        if (chromosome < 1 || chromosome > 22 || windowKb < 0)
            throw new IOException("Select one autosome (1-22) and a nonnegative --window-kb.");
        List<String> warnings = new ArrayList<>();
        long size = readSize(chromosomeSizes, chromosome);
        Specificity es = readSpecificity(specificity, warnings);
        Set<String> matched = new HashSet<>();
        List<Segment> segments = partition(coordinates, chromosome, size, 1000L * windowKb, es, matched, warnings);
        if (matched.isEmpty()) warnings.add("No specificity gene ID matches coordinates on this chromosome. Check the gene IDs and reference assembly.");

        Files.createDirectories(results);
        long variants = 0, overlaps = 0, nonzeroRows = 0;
        try (BufferedReader input = reader(bim);
             BufferedWriter annotations = output(results.resolve("annotation.tsv.gz"));
             BufferedWriter control = output(results.resolve("control.tsv.gz"));
             BufferedWriter axes = output(results.resolve("variants.tsv.gz"))) {
            annotations.write(String.join("\t", es.labels()) + "\n");
            control.write("all_genes_in_dataset\n");
            axes.write("CHR\tSNP\tCM\tBP\tGENES\n");
            double[] zero = new double[es.labels().size()];
            String line;
            while ((line = input.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = WHITESPACE.split(line.strip());
                if (f.length != 6 || !String.valueOf(chromosome).equals(f[0]))
                    throw new IOException("Supply a six-column PLINK BIM containing just chromosome " + chromosome + " (row " + (variants + 1) + ").");
                long bp = integer(f[3], "BIM base position at row " + (variants + 1));
                if (bp < 1 || bp > size)
                    throw new IOException("BIM position outside chromosome " + chromosome + " at row " + (variants + 1) + ". Check genome build and chromosome sizes.");
                finite(f[2], "BIM genetic distance at row " + (variants + 1));
                Segment s = at(segments, bp);
                if (s != null) overlaps++;
                double[] row = s == null ? zero : s.scores();
                boolean nonzero = false;
                for (int j = 0; j < row.length; j++) {
                    if (j > 0) annotations.write('\t');
                    annotations.write(Double.toString(row[j]));
                    nonzero |= row[j] != 0;
                }
                annotations.write('\n');
                if (nonzero) nonzeroRows++;
                control.write(s != null && s.control() ? "1.0\n" : "0.0\n");
                axes.write(f[0] + "\t" + f[1] + "\t" + f[2] + "\t" + bp + "\t" + (s == null ? "" : s.genes()) + "\n");
                variants++;
            }
        }
        if (variants == 0) throw new IOException("The BIM has no variants. Supply the chromosome-specific PLINK BIM.");
        if (nonzeroRows == 0) warnings.add("All SNP specificity scores are zero. Check gene IDs, chromosome, genome build and window before LDSC.");
        return new Summary(variants, es.labels().size(), es.values().size(), matched.size(), overlaps, List.copyOf(warnings));
    }

    /** BEDTools expands a point SNP in both directions. At touching segments it enumerates
     * bins from finest to coarsest, then in coordinate/file order. CELLECT keeps the first hit by BP. */
    private static Segment at(List<Segment> intervals, long bp) {
        int lo = 0, hi = intervals.size();
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (intervals.get(mid).start() <= bp) lo = mid + 1;
            else hi = mid;
        }
        if (lo == 0) return null;
        Segment current = intervals.get(lo - 1);
        if (bp > current.end()) return null;
        if (current.start() == bp && lo > 1) {
            Segment left = intervals.get(lo - 2);
            if (left.end() == bp && left.binLevel() <= current.binLevel()) return left;
        }
        return current;
    }

    private static List<Segment> partition(Path path, int chromosome, long size, long window, Specificity es,
                                            Set<String> matched, List<String> warnings) throws IOException {
        TreeMap<Long, List<Change>> events = new TreeMap<>();
        int dropped = 0;
        try (BufferedReader input = reader(path)) {
            String line;
            while ((line = input.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = WHITESPACE.split(line.strip());
                if (f.length < 4 || f.length > 6)
                    throw new IOException("Use headerless CELLECT gene coordinates GENE CHR START END [STRAND [NAME]].");
                if (!String.valueOf(chromosome).equals(f[1])) continue;
                if (isMissing(f[0]) || isMissing(f[2]) || isMissing(f[3])) { dropped++; continue; }
                if (f[0].indexOf(';') >= 0) throw new IOException("A gene ID contains the BEDOPS list delimiter ';'. Supply stable gene IDs.");
                long start = integer(f[2], "gene coordinate START"), end = integer(f[3], "gene coordinate END");
                if (start < 0 || end < start)
                    throw new IOException("Invalid gene coordinates on chromosome " + chromosome + " for " + f[0] + ". Check the coordinate file and chromosome sizes.");
                start = Math.max(0, start - window);
                end = Math.min(size, end + window);
                if (start >= end) throw new IOException("Empty or inverted gene interval after chromosome clipping for " + f[0] + ". Check the reference and --window-kb.");
                events.computeIfAbsent(start, k -> new ArrayList<>()).add(new Change(f[0], 1));
                events.computeIfAbsent(end, k -> new ArrayList<>()).add(new Change(f[0], -1));
                if (es.values().containsKey(f[0])) matched.add(f[0]);
            }
        }
        if (events.isEmpty()) throw new IOException("No usable gene coordinates on chromosome " + chromosome + ". Check Ensembl chromosome labels and the assembly.");
        if (dropped > 0) warnings.add("Dropped " + dropped + " incomplete gene-coordinate rows on chromosome " + chromosome + " as in CELLECT. Check the reference.");
        TreeMap<String, Integer> active = new TreeMap<>();
        List<Segment> result = new ArrayList<>();
        long previous = 0;
        for (var boundary : events.entrySet()) {
            long pos = boundary.getKey();
            if (pos > previous && !active.isEmpty()) {
                double[] values = new double[es.labels().size()];
                Arrays.fill(values, Double.NEGATIVE_INFINITY);
                boolean control = false;
                for (String gene : active.keySet()) {
                    double[] geneValues = es.values().get(gene);
                    control |= geneValues != null;
                    for (int j = 0; j < values.length; j++)
                        values[j] = Math.max(values[j], geneValues == null ? 0 : geneValues[j]);
                }
                int shift = 14; // BEDTools BinTree: 16 kb bins, then fan-out eight.
                while ((previous >>> shift) != ((pos - 1) >>> shift)) shift += 3;
                result.add(new Segment(previous, pos, shift, String.join(";", active.keySet()), values, control));
            }
            for (Change change : boundary.getValue()) {
                int n = active.getOrDefault(change.gene(), 0) + change.delta();
                if (n == 0) active.remove(change.gene());
                else active.put(change.gene(), n);
            }
            previous = pos;
        }
        return result;
    }

    private static Specificity readSpecificity(Path path, List<String> warnings) throws IOException {
        try (BufferedReader in = reader(path); CSVParser csv = CSVFormat.DEFAULT.parse(in)) {
            Iterator<CSVRecord> it = csv.iterator();
            if (!it.hasNext()) throw new IOException("Supply a CELLECT CSV with a gene header and at least one specificity column.");
            List<String> hdr = it.next().toList();
            int id = hdr.indexOf("gene");
            if (id < 0 || hdr.size() < 2 || new HashSet<>(hdr).size() != hdr.size())
                throw new IOException("Supply distinct specificity column names and one 'gene' column.");
            List<String> labels = new ArrayList<>(hdr); labels.remove(id);
            for (String label : labels)
                if (label.isEmpty() || UNSAFE_LABEL.matcher(label).find())
                    throw new IOException("Invalid CELLECT annotation name '" + label + "'. Use nonempty labels without whitespace, slash or double underscore.");
            labels.sort(Comparator.naturalOrder());
            int[] indexes = labels.stream().mapToInt(hdr::indexOf).toArray();
            Map<String, double[]> values = new HashMap<>();
            int duplicates = 0;
            while (it.hasNext()) {
                CSVRecord r = it.next();
                if (r.size() != hdr.size()) throw new IOException("Specificity CSV row " + r.getRecordNumber() + " has the wrong number of fields.");
                String gene = r.get(id);
                if (isMissing(gene) || gene.indexOf(';') >= 0)
                    throw new IOException("Missing or ambiguous gene ID in specificity row " + r.getRecordNumber() + ".");
                double[] v = new double[indexes.length];
                for (int j = 0; j < v.length; j++) v[j] = finite(r.get(indexes[j]), "specificity for " + gene + "/" + labels.get(j));
                if (values.put(gene, v) != null) duplicates++; // pandas Series.to_dict keeps the last value.
            }
            if (values.isEmpty()) throw new IOException("The specificity matrix is empty. Supply one row per gene.");
            if (duplicates > 0) warnings.add("CELLECT kept the last specificity row for " + duplicates + " repeated gene entries. Check gene-ID mapping.");
            return new Specificity(List.copyOf(labels), values);
        }
    }

    private static long readSize(Path path, int chromosome) throws IOException {
        long found = -1;
        try (BufferedReader in = reader(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = WHITESPACE.split(line.strip());
                if (f.length != 2) throw new IOException("Use headerless chromosome sizes: CHR LENGTH.");
                if (!f[0].equals(String.valueOf(chromosome))) continue;
                if (found >= 0) throw new IOException("Duplicate requested chromosome in sizes file.");
                found = integer(f[1], "chromosome size");
            }
        }
        if (found <= 0 || found > Integer.MAX_VALUE)
            throw new IOException("Supply a valid human autosome length for chromosome " + chromosome + ".");
        return found;
    }

    private static boolean isMissing(String value) {
        return value.isEmpty() || value.equals(".") || value.equals("NA") || value.equals("NaN");
    }

    private static long integer(String s, String field) throws IOException {
        try { return Long.parseLong(s); }
        catch (NumberFormatException e) { throw new IOException("Invalid integer " + field + ": " + s, e); }
    }

    private static double finite(String s, String field) throws IOException {
        try {
            double x = Double.parseDouble(s);
            if (Double.isFinite(x)) return x;
        } catch (NumberFormatException ignored) { /* Supply the field below. */ }
        throw new IOException("Supply a finite number for " + field + ": " + s);
    }

    private static BufferedReader reader(Path path) throws IOException {
        BufferedInputStream in = new BufferedInputStream(Files.newInputStream(path));
        try {
            in.mark(2);
            boolean gzip = in.read() == 0x1f && in.read() == 0x8b;
            in.reset();
            return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(in) : in, StandardCharsets.UTF_8));
        } catch (IOException e) { in.close(); throw e; }
    }

    private static BufferedWriter output(Path path) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(path,
                StandardOpenOption.CREATE_NEW)), StandardCharsets.UTF_8));
    }
}
