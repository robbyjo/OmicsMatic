/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.splicing;

import java.io.BufferedReader;
import java.io.IOException;
import java.util.*;
import java.util.regex.Pattern;

/** Exon-only GTF model. All coordinates remain one-based and inclusive. */
final class SuppaEventAnnotation {
    record Exon(int start, int end) implements Comparable<Exon> {
        public int compareTo(Exon other) {
            int left = Integer.compare(start, other.start);
            return left == 0 ? Integer.compare(end, other.end) : left;
        }
    }

    static final class Transcript {
        final String id;
        final SortedSet<Exon> exons = new TreeSet<>();
        int start = Integer.MAX_VALUE, end = Integer.MIN_VALUE;
        Transcript(String id) { this.id = id; }
        void add(Exon exon) {
            exons.add(exon);
            start = Math.min(start, exon.start);
            end = Math.max(end, exon.end);
        }
    }

    static final class Gene {
        final String id;
        final Map<String, Transcript> transcripts = new LinkedHashMap<>();
        Gene(String id) { this.id = id; }
        List<Transcript> ordered() {
            return transcripts.values().stream().sorted(Comparator.comparingInt((Transcript tx) -> tx.start)
                    .thenComparingInt(tx -> tx.end)).toList();
        }
        int start() { return transcripts.values().stream().mapToInt(tx -> tx.start).min().orElseThrow(); }
        int end() { return transcripts.values().stream().mapToInt(tx -> tx.end).max().orElseThrow(); }
    }

    record Axis(String chr, String strand) {}
    final Map<Axis, Map<String, Gene>> genes = new LinkedHashMap<>();
    int exonRows, skippedRows;
    private static final Pattern IDS = Pattern.compile("(?:^|;)\\s*(gene_id|transcript_id)\\s+\"([^\"]+)\"");

    static SuppaEventAnnotation read(BufferedReader reader) throws IOException {
        var data = new SuppaEventAnnotation();
        long lineNumber = 0;
        for (String line; (line = reader.readLine()) != null;) {
            lineNumber++;
            if (line.isBlank() || line.startsWith("#")) continue;
            String[] fields = line.split("\t", 9);
            if (fields.length != 9) { data.skippedRows++; continue; }
            if (!fields[2].equals("exon")) continue;
            String gene = null, transcript = null;
            var matches = IDS.matcher(fields[8]);
            while (matches.find()) {
                if (matches.group(1).equals("gene_id")) gene = matches.group(2);
                else transcript = matches.group(2);
            }
            if (gene == null || transcript == null) { data.skippedRows++; continue; }
            int start, end;
            try { start = Integer.parseInt(fields[3]); end = Integer.parseInt(fields[4]); }
            catch (NumberFormatException e) { throw new IOException("Invalid GTF coordinates on line " + lineNumber); }
            if (start < 1 || end < start) throw new IOException("Invalid exon interval on line " + lineNumber);
            if (!fields[6].equals("+") && !fields[6].equals("-"))
                throw new IOException("GTF exon requires a known + or - strand on line " + lineNumber);
            var group = data.genes.computeIfAbsent(new Axis(fields[0], fields[6]), axis -> new LinkedHashMap<>());
            group.computeIfAbsent(gene, Gene::new).transcripts.computeIfAbsent(transcript, Transcript::new)
                    .add(new Exon(start, end));
            data.exonRows++;
        }
        if (data.exonRows == 0) throw new IOException("No exons with both gene_id and transcript_id in the GTF.");
        return data;
    }

    void splitLoci() {
        for (var group : genes.values()) {
            // Disconnected transcript spans of the same gene get separate locus identifiers.
            for (Gene gene : new ArrayList<>(group.values())) {
                var loci = new ArrayList<Gene>();
                int stop = -1;
                for (Transcript tx : gene.ordered()) {
                    if (tx.start > stop) loci.add(new Gene(gene.id + "_locus" + (loci.size() + 1)));
                    loci.get(loci.size() - 1).transcripts.put(tx.id, tx);
                    stop = Math.max(stop, tx.end);
                }
                if (loci.size() > 1) {
                    group.remove(gene.id);
                    for (Gene locus : loci) group.put(locus.id, locus);
                }
            }
        }
    }

    void pool() {
        splitLoci();
        for (var group : genes.values()) {
            // Merge overlapping spans only on this chromosome and strand, in genomic order.
            var ordered = group.values().stream().sorted(Comparator.comparingInt(Gene::start)
                    .thenComparingInt(Gene::end)).toList();
            Gene current = null;
            for (Gene next : ordered) {
                if (current != null && next.start() <= current.end()) {
                    Gene merged = new Gene(current.id + "_and_" + next.id);
                    merged.transcripts.putAll(current.transcripts);
                    merged.transcripts.putAll(next.transcripts);
                    group.remove(current.id);
                    group.remove(next.id);
                    group.put(merged.id, merged);
                    current = merged;
                } else current = next;
            }
        }
    }
}
