/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** One-based SIRI introns, in first transcript then ascending genomic order. */
final class SiriAnnotation {
    private SiriAnnotation() {}

    record Intron(String chromosome, int start, int end, String keyStrand, String genes, String strands,
                  boolean annotated, String type) {
        String id() { return chromosome + "_" + start + "_" + end + "_" + keyStrand; }
    }

    private record Gene(String chromosome, String strand, String name) {}
    private record Scope(String chromosome, String strand) {}
    private record Span(int start, int end) {}
    private record Key(Scope scope, int start, int end) {}
    private static final Comparator<Span> ORDER = Comparator.comparingInt(Span::start).thenComparingInt(Span::end);
    private static final Pattern GENE = attribute("gene_id");
    private static final Pattern TRANSCRIPT = attribute("transcript_id");

    private static Pattern attribute(String name) {
        return Pattern.compile("(?:^|;)\\s*" + name + "\\s+\"([^\"]+)\"\\s*(?=;|$)");
    }

    private static String identifier(Pattern pattern, String attributes, String label, long line) throws IOException {
        var match = pattern.matcher(attributes);
        if (!match.find()) return null;
        String id = match.group(1);
        if (id.indexOf(',') >= 0 || id.chars().anyMatch(Character::isWhitespace) || match.find())
            throw new IOException("Invalid or ambiguous " + label + " at GTF line " + line);
        return id;
    }

    private static final class Transcript {
        final Gene gene;
        final List<Span> exons = new ArrayList<>();
        Transcript(Gene gene) { this.gene = gene; }
    }

    /** A covering exon must be on the same chromosome, gene and actual strand, even in unstranded mode. */
    private static final class GeneExons {
        final List<Span> exons = new ArrayList<>();
        int[] maxEnd;

        boolean covers(int start, int end) {
            if (maxEnd == null) {
                exons.sort(ORDER);
                maxEnd = new int[exons.size()];
                int high = 0;
                for (int i = 0; i < maxEnd.length; i++)
                    maxEnd[i] = high = Math.max(high, exons.get(i).end);
            }
            int lo = 0, hi = exons.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (exons.get(mid).start <= start) lo = mid + 1;
                else hi = mid;
            }
            return lo > 0 && maxEnd[lo-1] >= end;
        }
    }

    private static final class Event {
        final Key key;
        String genes, strands;
        boolean annotated, exonOverlap, intronOverlap;

        Event(Key key) { this.key = key; }

        void add(Gene gene, boolean retained) {
            annotated |= retained;
            if (genes == null) {
                genes = gene.name;
                strands = gene.strand;
            } else if (!genes.equals(gene.name) && !Arrays.asList(genes.split(",")).contains(gene.name)) {
                // parse_bam keeps one strand for each distinct gene, in order of first encounter.
                genes += "," + gene.name;
                strands += "," + gene.strand;
            }
        }

        Intron finish() {
            String type = exonOverlap ? (intronOverlap ? "EI" : "E") : (intronOverlap ? "I" : "U");
            return new Intron(key.scope.chromosome, key.start, key.end, key.scope.strand, genes, strands, annotated, type);
        }
    }

    /** Overlap can involve different genes. Equal introns have already been coalesced. */
    private static final class LocusIndex {
        final List<Span> exons = new ArrayList<>();
        final List<Event> events = new ArrayList<>();

        void classify() {
            if (events.isEmpty()) return;
            // SIRI ignores strictly enclosing exons. Every other overlap has an endpoint inside the intron.
            int[] ends = new int[2 * exons.size()];
            int n = 0;
            for (Span exon : exons) {
                ends[n++] = exon.start;
                ends[n++] = exon.end;
            }
            Arrays.sort(ends);
            events.sort(Comparator.comparingInt(e -> e.key.start));
            int high = 0;
            for (int i = 0; i < events.size(); i++) {
                Event event = events.get(i);
                int start = event.key.start, end = event.key.end;
                int pos = Arrays.binarySearch(ends, start);
                event.exonOverlap = pos >= 0 || (-pos-1 < ends.length && ends[-pos-1] <= end);
                event.intronOverlap = high >= start || (i+1 < events.size() && events.get(i+1).key.start <= end);
                high = Math.max(high, end);
            }
        }
    }

    static List<Intron> read(Path gtf, boolean unstranded) throws IOException {
        var transcripts = new LinkedHashMap<String,Transcript>();
        var genes = new HashMap<Gene,GeneExons>();
        try (var input = FollowupSupport.textReader(gtf)) {
            long row = 0;
            for (String line; (line=input.readLine()) != null;) {
                row++;
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (f.length != 9) throw new IOException("Expected nine GTF fields at line " + row);
                boolean exon = f[2].equals("exon");
                // The original extraction starts at the first exon. Subsequent transcript records can
                // establish order before their exon rows. Other features never contribute boundaries.
                if (!exon && genes.isEmpty()) continue;
                String tx = identifier(TRANSCRIPT, f[8], "transcript_id", row);
                if (!exon && tx == null) continue;
                String name = identifier(GENE, f[8], "gene_id", row);
                if (tx == null || name == null || f[0].isBlank() || !(f[6].equals("+") || f[6].equals("-")))
                    throw new IOException("Require GTF contig, strand (+ or -), quoted gene_id and transcript_id at line " + row);
                var gene = new Gene(f[0], f[6], name);
                var transcript = transcripts.computeIfAbsent(tx, k -> new Transcript(gene));
                if (!gene.equals(transcript.gene))
                    throw new IOException("Conflicting gene, contig or strand for " + tx + " at GTF line " + row);
                if (!exon) continue;
                int start, end;
                try {
                    start = Integer.parseInt(f[3]);
                    end = Integer.parseInt(f[4]);
                    if (start < 1 || end < start) throw new NumberFormatException();
                } catch (NumberFormatException bad) {
                    throw new IOException("Invalid one-based GTF exon coordinates at line " + row);
                }
                var span = new Span(start,end);
                transcript.exons.add(span);
                genes.computeIfAbsent(gene, k -> new GeneExons()).exons.add(span);
            }
        }
        if (genes.isEmpty()) throw new IOException("No exon records in SIRI annotation");
        var scopes = new HashMap<Scope,LocusIndex>();
        var events = new LinkedHashMap<Key,Event>();
        for (var entry : transcripts.entrySet()) {
            Transcript transcript = entry.getValue();
            Gene gene = transcript.gene;
            List<Span> exons = transcript.exons;
            if (exons.isEmpty()) continue;
            var scope = new Scope(gene.chromosome, unstranded ? "unstrand" : gene.strand);
            var index = scopes.computeIfAbsent(scope, k -> new LocusIndex());
            index.exons.addAll(exons);
            exons.sort(ORDER);
            for (int i = 1; i < exons.size(); i++) {
                int left = exons.get(i-1).end, right = exons.get(i).start;
                if (right <= left)
                    throw new IOException("Overlapping or duplicate exons within GTF transcript " + entry.getKey());
                if (right == left + 1) continue; // count2fi omits zero-length introns.
                var key = new Key(scope, left+1, right-1);
                Event event = events.computeIfAbsent(key, k -> {
                    var next = new Event(k);
                    index.events.add(next);
                    return next;
                });
                event.add(gene, genes.get(gene).covers(key.start, key.end));
            }
        }
        for (LocusIndex index : scopes.values()) index.classify();
        return events.values().stream().map(Event::finish).toList();
    }
}
