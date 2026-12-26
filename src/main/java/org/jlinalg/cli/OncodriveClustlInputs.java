/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.IntervalTree;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** OncodriveCLUSTL 1.1.3 concatenation for IntOGen v2023. Input coordinates are one-based and closed. */
final class OncodriveClustlInputs {
    private OncodriveClustlInputs() {}

    record Exon(int start, int end, int offset) {
        int length() { return end - start + 1; }
    }

    record Hit(int offset, String sample, char ref) {}

    record Gene(String symbol, String id, String chromosome, String strand, List<Exon> exons, List<Hit> hits) {
        int length() {
            var last = exons.get(exons.size() - 1);
            return last.offset + last.length();
        }

        int[] exonStarts() { return exons.stream().mapToInt(Exon::offset).toArray(); }

        Exon exon(int offset) {
            if (offset < 0 || offset >= length()) throw new IndexOutOfBoundsException(offset);
            int low = 0, high = exons.size();
            while (high - low > 1) {
                int mid = (low + high) >>> 1;
                if (exons.get(mid).offset <= offset) low = mid;
                else high = mid;
            }
            return exons.get(low);
        }

        int genomic(int offset) {
            var e = exon(offset);
            return e.start + (offset - e.offset);
        }
    }

    private record Target(Exon exon, List<Hit> hits) {}

    static List<Gene> read(Path mutations, Path regions) throws IOException {
        var warnings = new ArrayList<String>();
        var genes = read(mutations, regions, warnings);
        warnings.forEach(warning -> System.err.println("WARNING: " + warning));
        return genes;
    }

    static List<Gene> read(Path mutations, Path regions, List<String> warnings) throws IOException {
        try {
            var genes = regions(regions, warnings);
            var trees = index(genes, warnings);
            variants(mutations, trees, warnings);
            return genes.stream().map(g -> new Gene(g.symbol, g.id, g.chromosome, g.strand,
                    List.copyOf(g.exons), List.copyOf(g.hits))).toList();
        } catch (UncheckedIOException e) {
            throw e.getCause();
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid OncodriveCLUSTL table. Check the column names and delimiters.", e);
        }
    }

    private static List<Gene> regions(Path file, List<String> warnings) throws IOException {
        var ids = new HashMap<String,Gene>();
        var symbols = new HashMap<String,String>();
        int singleton = 0, mitochondrial = 0;
        try (var rows = IntogenTables.open(file, List.of("CHROMOSOME", "START", "END", "ELEMENT", "SYMBOL"))) {
            boolean stranded = rows.getHeaderNames().contains("STRAND");
            for (var row : rows) {
                String chromosome = field(row, "CHROMOSOME");
                int start = coordinate(row, "START"), end = coordinate(row, "END");
                if (end < start) throw invalid(row, "END must be at least START");
                if (start == end) { singleton++; continue; }
                if (chromosome.equals("MT")) { mitochondrial++; continue; }
                String id = field(row, "ELEMENT"), symbol = field(row, "SYMBOL");
                if (id.contains("//") || symbol.contains("//"))
                    throw invalid(row, "Remove the reserved delimiter '//' from ELEMENT and SYMBOL");
                String strand = stranded ? field(row, "STRAND") : "+";
                if (!strand.equals("+") && !strand.equals("-")) throw invalid(row, "Expected + or - in STRAND");
                var gene = ids.computeIfAbsent(id, k -> new Gene(symbol, id, chromosome, strand,
                        new ArrayList<>(), new ArrayList<>()));
                if (!gene.symbol.equals(symbol) || !gene.chromosome.equals(chromosome) || !gene.strand.equals(strand))
                    throw invalid(row, "Conflicting SYMBOL, CHROMOSOME or STRAND for element " + id);
                String prior = symbols.putIfAbsent(symbol, id);
                if (prior != null && !prior.equals(id))
                    throw invalid(row, "Supply a unique ELEMENT for symbol " + symbol);
                gene.exons.add(new Exon(start, end, 0));
            }
        }
        if (singleton > 0) warnings.add("Skipped " + singleton + " single-base intervals with START equal to END.");
        if (mitochondrial > 0) warnings.add("Skipped " + mitochondrial + " MT intervals.");
        if (ids.isEmpty()) throw new IOException("No eligible regions. Supply non-MT intervals with END greater than START.");
        // The source assigns a common simulation seed to each consecutive set of 100 eligible keys.
        return ids.values().stream().sorted(Comparator.comparing(g -> g.symbol + "//" + g.id)).toList();
    }

    private static Map<String,IntervalTree<List<Target>>> index(List<Gene> genes, List<String> warnings)
            throws IOException {
        var trees = new HashMap<String,IntervalTree<List<Target>>>();
        int repeated = 0;
        for (var gene : genes) {
            var tree = trees.computeIfAbsent(gene.chromosome, ignored -> new IntervalTree<>());
            // Both strands concatenate in genomic order. Matching intervals in distinct genes survive.
            var sorted = gene.exons.stream().distinct().sorted(Comparator.comparingInt(Exon::start)).toList();
            repeated += gene.exons.size() - sorted.size();
            gene.exons.clear();
            int offset = 0, previousEnd = 0;
            for (var interval : sorted) {
                if (interval.start <= previousEnd)
                    throw new IOException("Overlapping regions for " + gene.id + ". Supply disjoint coding intervals.");
                var exon = new Exon(interval.start, interval.end, offset);
                gene.exons.add(exon);
                var target = new Target(exon, gene.hits);
                var node = tree.find(exon.start, exon.end);
                if (node == null) tree.put(exon.start, exon.end, new ArrayList<>(List.of(target)));
                else node.getValue().add(target);
                offset += exon.length();
                previousEnd = exon.end;
            }
        }
        if (repeated > 0) warnings.add("Collapsed " + repeated + " duplicate coding intervals within elements.");
        return trees;
    }

    private static void variants(Path file, Map<String,IntervalTree<List<Target>>> trees, List<String> warnings)
            throws IOException {
        long skipped = 0, outside = 0, total = 0;
        try (var rows = IntogenTables.open(file, List.of("CHROMOSOME", "POSITION", "REF", "ALT", "SAMPLE"))) {
            for (var row : rows) {
                total++;
                var tree = trees.get(field(row, "CHROMOSOME"));
                int position = coordinate(row, "POSITION");
                String ref = field(row, "REF"), alt = field(row, "ALT"), sample = field(row, "SAMPLE");
                if (ref.length() != 1 || alt.length() != 1 || ref.equals(alt) || ref.equals("-") || alt.equals("-")) {
                    skipped++;
                    continue;
                }
                if (!"ACGT".contains(ref) || !"ACGT".contains(alt))
                    throw invalid(row, "Supply uppercase ACGT substitutions in REF and ALT");
                var matches = tree == null ? null : tree.overlappers(position, position);
                if (matches == null || !matches.hasNext()) { outside++; continue; }
                while (matches.hasNext()) {
                    for (var target : matches.next().getValue()) {
                        var exon = target.exon;
                        int offset = exon.offset + (position - exon.start);
                        target.hits.add(new Hit(offset, sample, ref.charAt(0)));
                    }
                }
            }
        }
        if (total == 0) throw new IOException("Empty mutations table. Supply variant rows with SAMPLE identifiers.");
        if (skipped > 0) warnings.add("Skipped " + skipped + " mutation rows without a single-base substitution.");
        if (outside > 0) warnings.add("Unmapped substitutions: " + outside
                + ". Check exact chromosome names, assembly and one-based positions.");
    }

    private static String field(CSVRecord row, String key) throws IOException {
        if (!row.isConsistent()) throw invalid(row, "Row width differs from the header");
        String value = row.get(key);
        if (value.isBlank() || !value.equals(value.strip())) throw invalid(row, "Missing or padded " + key);
        for (int i = 0; i < value.length(); i++) {
            char c = value.charAt(i);
            if (Character.isISOControl(c) || c == '\uFFFD') throw invalid(row, "Invalid character in " + key);
        }
        return value;
    }

    private static int coordinate(CSVRecord row, String key) throws IOException {
        try {
            int value = Integer.parseInt(field(row, key));
            if (value > 0 && value < Integer.MAX_VALUE) return value;
        } catch (NumberFormatException ignored) {
            // Invalid and out-of-range positions share a diagnostic.
        }
        throw invalid(row, "Expected a positive one-based " + key);
    }

    private static IOException invalid(CSVRecord row, String reason) {
        return new IOException("OncodriveCLUSTL data row " + row.getRecordNumber() + ". " + reason);
    }
}
