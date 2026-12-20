/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.TreeMap;

/** Independent single-contig implementation of read_haps 763b74e with its default CIGAR limit. */
final class ReadHapsPairs {
    /** Positions are zero-based, including when comparing marker and read start coordinates. */
    record Marker(int pos, String id, char ref, char alt) {}
    record Settings(int qual, int mapq, int window) {}
    /** The source prints the unexpired tail but excludes it from its global summary. */
    record Pair(String first, String second, int parity, int nonparity, int error, boolean included) {}

    @FunctionalInterface
    interface Sink {
        void accept(Pair pair) throws IOException;
    }

    private static final int MAX_PENDING = 10_000;
    private static final int MAX_CALLS = 500;
    private final List<Marker> markers;
    private final Settings settings;
    private final Sink sink;
    private final LinkedHashMap<String, SAMRecord> pending = new LinkedHashMap<>();
    // Origins expire in order of first observation, not in genomic order. Within an origin,
    // second markers are reported in VCF order. Both orders affect the summary's float sum.
    private final LinkedHashMap<Integer, TreeMap<Integer, Counts>> origins = new LinkedHashMap<>();
    private final int[] index = new int[MAX_CALLS];
    private final byte[] allele = new byte[MAX_CALLS];

    private ReadHapsPairs(List<Marker> sorted, Settings settings, Sink sink) {
        this.markers = List.copyOf(sorted);
        this.settings = settings;
        this.sink = sink;
    }

    static void scan(SamReader bam, String contig, List<Marker> sorted, Settings settings, Sink sink)
            throws IOException {
        if (settings.window() < 0 || settings.qual() < 0 || settings.mapq() < 0)
            throw new IOException("Use nonnegative read_haps window and quality thresholds.");
        var engine = new ReadHapsPairs(sorted, settings, sink);
        int previous = 0;
        for (Marker marker : engine.markers) {
            if (marker.pos() < previous) throw new IOException("Supply markers in nondecreasing coordinate order.");
            previous = marker.pos();
        }
        // SeqAn's HtsFile builds a 1-based sam_itr_querys region, so include base one.
        int length = bam.getFileHeader().getSequence(contig).getSequenceLength();
        try (var reads = bam.queryOverlapping(contig, 1, length)) {
            int previousStart = 0;
            while (reads.hasNext()) {
                SAMRecord read = reads.next();
                int start = read.getAlignmentStart();
                if (start < 1 || start < previousStart || !contig.equals(read.getReferenceName()))
                    throw new IOException("Coordinate-sort and reindex the BAM before read_haps analysis.");
                previousStart = start;
                engine.visit(read, start - 1);
            }
        } catch (RuntimeException e) {
            // Avoid including raw reads, read names and alignment tags in diagnostics.
            throw new IOException("Check the BAM records, coordinate order and matching BAM index for read_haps.");
        }
        engine.emitBefore(Long.MAX_VALUE, false);
    }

    private void visit(SAMRecord read, int start) throws IOException {
        String name = read.getReadName();
        if (name == null || name.isBlank() || name.equals("*"))
            throw new IOException("Supply a BAM with read names for read_haps mate matching.");
        int cutoff = start - settings.window();
        // A secondary alignment cannot open a match, but consumes an existing mate by name.
        SAMRecord earlier = pending.remove(name);
        if (earlier == null) {
            if (!read.isSecondaryAlignment()) pending.put(name, read);
        } else if (earlier.getAlignmentStart() - 1 >= cutoff
                && earlier.getReadNegativeStrandFlag() != read.getReadNegativeStrandFlag()
                && eligible(earlier) && eligible(read)) {
            observe(earlier, read);
        }

        // Eviction follows matching. Every record, even a rejected one, advances the window.
        var oldest = pending.values().iterator();
        while (oldest.hasNext()) {
            SAMRecord held = oldest.next();
            if (pending.size() <= MAX_PENDING && held.getAlignmentStart() - 1 >= cutoff) break;
            oldest.remove();
        }
        emitBefore(cutoff, true);
    }

    private boolean eligible(SAMRecord read) {
        return !read.isSecondaryAlignment() && !read.getReadUnmappedFlag()
                && !read.getReadFailsVendorQualityCheckFlag() && !read.getDuplicateReadFlag()
                && read.getReadPairedFlag() && read.getProperPairFlag()
                && read.getMappingQuality() >= settings.mapq() && read.getCigarLength() <= 1;
    }

    private void observe(SAMRecord earlier, SAMRecord later) throws IOException {
        int calls = collect(earlier, 0);
        calls = collect(later, calls);
        for (int i = 0; i < calls; i++) {
            TreeMap<Integer, Counts> row = null;
            for (int j = i + 1; j < calls; j++) {
                // Do not sort or deduplicate overlapping calls. Only increasing index
                // combinations in the concatenated read order enter the source counts.
                if (index[i] >= index[j]) continue;
                if (row == null) row = origins.computeIfAbsent(index[i], ignored -> new TreeMap<>());
                row.computeIfAbsent(index[j], ignored -> new Counts()).observe(allele[i], allele[j]);
            }
        }
    }

    private int collect(SAMRecord read, int calls) throws IOException {
        if (calls == MAX_CALLS) return calls;
        int start = read.getAlignmentStart() - 1;
        int block = start / 100;
        // read_haps only starts a search if the current or next two 100-base bins
        // contain a marker. A marker before the read in its own bin counts for this test.
        int low = 0, high = markers.size();
        while (low < high) {
            int middle = (low + high) >>> 1;
            if (markers.get(middle).pos() / 100 < block) low = middle + 1;
            else high = middle;
        }
        if (low == markers.size() || markers.get(low).pos() / 100 > block + 2) return calls;
        while (low < markers.size() && markers.get(low).pos() < start) low++;
        long end = (long) start + read.getReadLength();
        if (low == markers.size() || markers.get(low).pos() >= end) return calls;
        byte[] bases = read.getReadBases();
        byte[] qualities = read.getBaseQualities();
        if (qualities.length != bases.length)
            throw new IOException("Supply full base qualities on read_haps reads overlapping selected markers.");
        for (int i = low; i < markers.size() && calls < MAX_CALLS; i++) {
            Marker marker = markers.get(i);
            if (marker.pos() >= end) break;
            int offset = marker.pos() - start;
            if (qualities[offset] < 0 || qualities[offset] > 93)
                throw new IOException("Use Phred base qualities in the range 0 to 93 at selected markers.");
            if (qualities[offset] < settings.qual()) continue;
            index[calls] = i;
            // BAM stores bases in alignment orientation already, including reverse-strand reads.
            allele[calls] = (byte) (bases[offset] == marker.ref() ? 1 : bases[offset] == marker.alt() ? 2 : 0);
            calls++;
        }
        return calls;
    }

    private void emitBefore(long cutoff, boolean included) throws IOException {
        var rows = origins.entrySet().iterator();
        while (rows.hasNext()) {
            var row = rows.next();
            Marker first = markers.get(row.getKey());
            if (first.pos() >= cutoff) break;
            for (var entry : row.getValue().entrySet()) {
                Counts counts = entry.getValue();
                sink.accept(new Pair(first.id(), markers.get(entry.getKey()).id(), counts.parity,
                        counts.nonparity, counts.error, included));
            }
            rows.remove();
        }
    }

    private static final class Counts {
        int parity, nonparity, error;

        void observe(byte a, byte b) throws IOException {
            if ((long) parity + nonparity + error >= Integer.MAX_VALUE)
                throw new IOException("Marker pair exceeds the read_haps signed observation limit.");
            if (a == 0 || b == 0) error++;
            else if (a == b) parity++;
            else nonparity++;
        }
    }
}
