/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.SAMRecord;
import java.io.IOException;
import java.util.*;

/** mosdepth's per-contig difference array and proper-pair overlap correction. */
final class MosdepthCoverage {
    private static final int SHIFT = 15;
    private static final int PAGE = 1 << SHIFT;
    private static final int MASK = PAGE - 1;
    private final int length;
    private final int[][] pages;
    private final int[] baseline;
    private final Map<String, Read> pending = new HashMap<>();

    private record Read(int end, boolean singleOp, List<Block> blocks) {}
    private record Block(int start, int end) {}

    MosdepthCoverage(int length) {
        this.length = length;
        pages = new int[(length >>> SHIFT) + 1][];
        baseline = new int[pages.length];
    }

    private void change(int position, int value) throws IOException {
        if (position < 0 || position > length) throw new IOException("Alignment extends beyond its @SQ contig.");
        int page = position >>> SHIFT;
        if (pages[page] == null) pages[page] = new int[PAGE];
        pages[page][position & MASK] = Math.addExact(pages[page][position & MASK], value);
    }

    void add(SAMRecord record, boolean fast) throws IOException {
        int start = record.getAlignmentStart() - 1;
        if (start < 0 || start >= length) throw new IOException("Record has no valid position on its queried contig.");
        // htslib bam_endpos uses a one-base span for an alignment without reference-consuming operators.
        int end = Math.max(start + 1, record.getAlignmentEnd());
        if (end > length) throw new IOException("Alignment end falls beyond its @SQ contig.");
        if (fast) {
            change(start, 1);
            change(end, -1);
            return;
        }
        var cigar = record.getCigar();
        boolean single = cigar.numCigarElements() == 1;
        int flags = record.getFlags();
        boolean paired = (flags & 2) != 0 && (flags & 2048) == 0;
        var blocks = new ArrayList<Block>();
        int pos = start, blockStart = -1, blockEnd = -1;
        for (CigarElement element : cigar.getCigarElements()) {
            var operator = element.getOperator();
            if (!operator.consumesReferenceBases()) continue;
            int next = Math.addExact(pos, element.getLength());
            if (operator.consumesReadBases()) {
                if (blockEnd != pos) {
                    if (blockStart >= 0) blocks.add(new Block(blockStart, blockEnd));
                    blockStart = pos;
                }
                blockEnd = next;
            }
            pos = next;
        }
        if (blockStart >= 0) blocks.add(new Block(blockStart, blockEnd));
        for (Block block : blocks) {
            change(block.start, 1);
            change(block.end, -1);
        }
        if (!paired) return;
        String name = record.getReadName();
        int matePosition = record.getMateAlignmentStart() - 1;
        if (Objects.equals(record.getReferenceIndex(),record.getMateReferenceIndex()) && end > matePosition
                && (start < matePosition || start == matePosition && !pending.containsKey(name))) {
            pending.put(name, new Read(end, single, blocks));
        } else {
            Read first = pending.remove(name);
            if (first == null) return;
            if (single && first.singleOp) {
                // Both releases use the first mate's end, even when the second alignment is contained.
                change(start, -1);
                change(first.end, 1);
                return;
            }
            int i = 0, j = 0;
            while (i < first.blocks.size() && j < blocks.size()) {
                Block a = first.blocks.get(i), b = blocks.get(j);
                int left = Math.max(a.start, b.start), right = Math.min(a.end, b.end);
                if (right > left) { change(left, -1); change(right, 1); }
                if (a.end <= b.end) i++;
                if (b.end <= a.end) j++;
            }
        }
    }

    void finish() throws IOException {
        pending.clear();
        int depth = 0;
        for (int p = 0; p < pages.length; p++) {
            baseline[p] = depth;
            int[] values = pages[p];
            if (values == null) continue;
            int end = (int)Math.min(PAGE, (long)length + 1 - ((long)p << SHIFT));
            for (int i = 0; i < end; i++) {
                depth = Math.addExact(depth, values[i]);
                if (depth < 0) throw new IOException("The overlap correction produced a negative depth. Check mate geometry and CIGAR.");
                values[i] = depth;
            }
        }
        if (depth != 0) throw new IOException("Unbalanced coverage differences at the chromosome boundary.");
    }

    @FunctionalInterface interface RunConsumer { void accept(int start, int end, int depth) throws IOException; }

    /** Compact adjacent equal values, including uncovered stretches and long empty pages. */
    void runs(int start, int end, RunConsumer output) throws IOException {
        if (start == end) return;
        int last = -1, from = start, pos = start;
        while (pos < end) {
            int p = pos >>> SHIFT;
            int stop = (int)Math.min(end, ((long)p + 1) << SHIFT);
            int[] values = pages[p];
            if (values == null) {
                if (baseline[p] != last) {
                    if (last >= 0) output.accept(from, pos, last);
                    from = pos; last = baseline[p];
                }
                pos = stop;
            } else {
                for (; pos < stop; pos++) {
                    int value = values[pos & MASK];
                    if (value == last) continue;
                    if (last >= 0) output.accept(from, pos, last);
                    from = pos; last = value;
                }
            }
        }
        output.accept(from, end, last);
    }

    /** The native Nim CountStat has 65,536 bins. Its even-width median is the lower middle value. */
    static final class RegionStats {
        private final int[] histogram;
        private final int[] thresholds;
        private final long[] counts;
        private int highest;
        private double mean;
        private int width;
        RegionStats(boolean median, int[] thresholds) {
            histogram = median ? new int[65536] : null;
            this.thresholds = thresholds.clone();
            counts = new long[thresholds.length];
        }
        double evaluate(MosdepthCoverage coverage, int start, int end, boolean contigHadRecords) throws IOException {
            if (histogram != null) Arrays.fill(histogram, 0, highest + 1, 0);
            Arrays.fill(counts, 0);
            highest = 0; mean = 0; width = end - start;
            // Upstream emits zero for all thresholds on a contig absent from an indexed query,
            // including threshold zero. Contigs with records that failed filtering follow the regular path.
            if (width == 0 || !contigHadRecords) return 0;
            coverage.runs(start, end, this::accumulate);
            if (histogram == null) return mean;
            int rank = width / 2 + (width & 1);
            long bases = 0;
            for (int depth = 0; depth <= highest; depth++) {
                bases += histogram[depth];
                if (bases >= rank) return depth;
            }
            throw new IOException("Incomplete depth histogram.");
        }
        private void accumulate(int start, int end, int depth) {
            int n = end - start;
            for (int i = 0; i < thresholds.length && depth >= thresholds[i]; i++) counts[i] += n;
            if (histogram != null) {
                int bin = Math.min(depth, histogram.length - 1);
                histogram[bin] += n;
                highest = Math.max(highest, bin);
            } else if (depth != 0) {
                double contribution = (double)depth / width;
                // The original sums separately divided values in coordinate order. This matters at rounding ties.
                for (int i = 0; i < n; i++) mean += contribution;
            }
        }
        long count(int thresholdIndex) { return counts[thresholdIndex]; }
    }
}
