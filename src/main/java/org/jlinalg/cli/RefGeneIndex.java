/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.IntervalTree;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** Indexed human genePredExt coordinates. Convert half-open starts exactly once. */
final class RefGeneIndex {
    enum Region {
        exonic(1), splicing(1), ncRNA_exonic(2), ncRNA_splicing(3), ncRNA_intronic(4),
        UTR5(5), UTR3(5), intronic(6), upstream(7), downstream(7), intergenic(8);

        final int priority;
        Region(int priority) { this.priority = priority; }
    }

    record Transcript(String name, String chrom, String gene, boolean forward, int start, int end,
                      int cdsStart, int cdsEnd, int[] left, int[] right, int line) {
        boolean coding() { return cdsStart <= cdsEnd; }

        EnumSet<Region> regions(int a, int b, int splice) {
            if (b < start || a > end)
                return EnumSet.of((b < start) == forward ? Region.upstream : Region.downstream);
            var hits = EnumSet.noneOf(Region.class);
            for (int i = 0; i < left.length && left[i] <= b; i++) {
                int lo = Math.max(a, left[i]), hi = Math.min(b, right[i]);
                if (lo <= hi) {
                    if (coding()) {
                        if (lo <= cdsEnd && hi >= cdsStart) hits.add(Region.exonic);
                        if (lo < cdsStart) hits.add(forward ? Region.UTR5 : Region.UTR3);
                        if (hi > cdsEnd) hits.add(forward ? Region.UTR3 : Region.UTR5);
                    } else hits.add(Region.ncRNA_exonic);
                }
                if (i + 1 < left.length) {
                    // Clip to the intron. Adjacent exons have no intronic bases.
                    int first = Math.max(a, right[i] + 1), last = Math.min(b, left[i + 1] - 1);
                    if (first <= last) {
                        boolean junction = first - right[i] <= splice || left[i + 1] - last <= splice;
                        if (coding()) hits.add(junction ? Region.splicing : Region.intronic);
                        else hits.add(junction ? Region.ncRNA_splicing : Region.ncRNA_intronic);
                    }
                }
            }
            return hits;
        }
    }

    record Flank(String genes, String distance) {
        static final Flank NONE = new Flank(".", ".");
        static Flank from(Map.Entry<Integer,Set<String>> entry, int base) {
            if (entry == null) return NONE;
            return new Flank(String.join(";", entry.getValue()), Integer.toString(Math.abs(entry.getKey() - base)));
        }
    }

    static final class Chromosome {
        private final IntervalTree<List<Transcript>> tree = new IntervalTree<>();
        private final TreeMap<Integer,Set<String>> starts = new TreeMap<>(), ends = new TreeMap<>();

        void add(Transcript t) {
            var node = tree.find(t.start(), t.end());
            if (node == null) {
                var values = new ArrayList<Transcript>();
                values.add(t);
                tree.put(t.start(), t.end(), values);
            } else node.getValue().add(t);
            starts.computeIfAbsent(t.start(), k -> new TreeSet<>()).add(t.gene());
            ends.computeIfAbsent(t.end(), k -> new TreeSet<>()).add(t.gene());
        }

        List<Transcript> nearby(int a, int b, int near) {
            int from = Math.max(1, a - near), to = (int)Math.min(Integer.MAX_VALUE, (long)b + near);
            var nodes = tree.overlappers(from, to);
            var matches = new ArrayList<Transcript>();
            while (nodes.hasNext()) matches.addAll(nodes.next().getValue());
            matches.sort(Comparator.comparingInt(Transcript::line));
            return matches;
        }

        Flank left(int a) { return Flank.from(ends.lowerEntry(a), a); }
        Flank right(int b) { return Flank.from(starts.higherEntry(b), b); }
    }

    final Map<String,Chromosome> chromosomes = new TreeMap<>();
    private RefGeneIndex() {}

    static String chrom(String s) {
        if (s.equals("M") || s.equals("chrM")) return "MT";
        return GwasCatalogTables.chrom(s);
    }

    static RefGeneIndex read(Path path, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var db = new RefGeneIndex();
        var codingGenes = new HashSet<String>();
        var rows = new ArrayList<Transcript>();
        int number = 0, alternate = 0, suppressed = 0;
        try (var reader = FollowupSupport.textReader(path)) {
            for (String line; (line = reader.readLine()) != null; ) {
                number++;
                String[] f = line.split("\t", -1);
                if (f.length != 16) throw new IOException("Expected 16 UCSC refGene fields at line " + number);
                String chromosome = chrom(f[2]);
                if (chromosome == null && f[2].startsWith("chr") && f[2].contains("_")) {
                    alternate++;
                    continue;
                }
                if (chromosome == null) throw new IOException("Unknown human chromosome at refGene line " + number);
                try {
                    Transcript t = parse(f, chromosome, number);
                    if (t.coding()) codingGenes.add(t.gene());
                    rows.add(t);
                } catch (IllegalArgumentException ex) {
                    throw new IOException("Invalid refGene line " + number + ". " + ex.getMessage(), ex);
                }
            }
        }
        for (Transcript t : rows) {
            if (!t.coding() && codingGenes.contains(t.gene())) {
                suppressed++;
                continue;
            }
            db.chromosomes.computeIfAbsent(t.chrom(), k -> new Chromosome()).add(t);
        }
        if (db.chromosomes.isEmpty()) throw new IOException("Supply human refGene transcript rows");
        manifest.put("reference_rows", number);
        manifest.put("alternate_contigs_skipped", alternate);
        manifest.put("noncoding_isoforms_suppressed", suppressed);
        manifest.put("indexed_transcripts", rows.size() - suppressed);
        if (alternate > 0 || suppressed > 0)
            warnings.add("Excluded " + alternate + " alternative-contig rows and " + suppressed
                    + " noncoding rows for genes with coding transcripts. Review reference coverage.");
        return db;
    }

    private static Transcript parse(String[] f, String chromosome, int line) {
        if (f[1].isBlank() || f[12].isBlank() || f[12].equals(".") || f[12].contains(";")
                || !f[12].equals(f[12].strip()) || !(f[3].equals("+") || f[3].equals("-")))
            throw new IllegalArgumentException("Check transcript, gene and strand");
        int a = Integer.parseInt(f[4]), b = Integer.parseInt(f[5]);
        int c = Integer.parseInt(f[6]), d = Integer.parseInt(f[7]);
        int n = Integer.parseInt(f[8]);
        if (a < 0 || a >= b || c < a || c > d || d > b || c == Integer.MAX_VALUE || n <= 0)
            throw new IllegalArgumentException("Check transcript bounds and CDS");
        String[] starts = block(f[9], n), ends = block(f[10], n);
        int[] left = new int[n], right = new int[n];
        int previousEnd = a;
        for (int i = 0; i < n; i++) {
            int x = Integer.parseInt(starts[i]), y = Integer.parseInt(ends[i]);
            if (x < previousEnd || x >= y || y > b || (i == 0 && x != a) || (i == n - 1 && y != b))
                throw new IllegalArgumentException("Check exon order, lengths and bounds");
            left[i] = x + 1;
            right[i] = previousEnd = y;
        }
        return new Transcript(f[1], chromosome, f[12], f[3].equals("+"), a + 1, b, c + 1, d, left, right, line);
    }

    private static String[] block(String value, int count) {
        String list = value.endsWith(",") ? value.substring(0, value.length() - 1) : value;
        String[] items = list.split(",", -1);
        if (items.length != count) throw new IllegalArgumentException("Wrong number of exon coordinates");
        return items;
    }
}
