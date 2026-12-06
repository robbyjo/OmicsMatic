/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.io.Writer;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Intervene 0.6.5 genomic_upset with default BEDTools intersect -u/-v, for ordered BED inputs. */
public final class InterveneIntersections {
    private InterveneIntersections() { }
    public static final int MAX_SETS = 20;

    /** Original saved BED text plus a half-open interval for overlap searches. */
    public record BedRow(GenomicIntervals.Interval interval, String text) {
        public static BedRow of(String chrom, long start, long end, String bedText) {
            if (start < 0 || end < start || (start == end && end == Long.MAX_VALUE))
                throw new IllegalArgumentException("Require nonnegative, ordered BED coordinates within signed 64-bit working range");
            // BEDTools 2.29.2 expands zero-length records for intersection and rejects an
            // expanded negative start during database indexing. Intervene compares every input as a database.
            if (start == 0 && end == 0)
                throw new IllegalArgumentException("BEDTools cannot index a zero-length BED record at coordinate zero");
            long left = start == end ? start - 1 : start;
            long right = start == end ? end + 1 : end;
            return new BedRow(new GenomicIntervals.Interval(chrom, left, right, ".", "."), bedText);
        }
    }

    /** The mask's first included set supplies complete output rows, preserving duplicates and input order. */
    public static final class Result {
        private final List<List<BedRow>> inputs;
        private final long[] counts;
        private final int[] first;
        private final int[][] next;
        private Result(List<List<BedRow>> inputs, long[] counts, int[] first, int[][] next) {
            this.inputs = inputs;
            this.counts = counts;
            this.first = first;
            this.next = next;
        }
        public long[] counts() { return counts.clone(); }
        public void writeBed(int mask, Writer writer) throws IOException {
            if (mask <= 0 || mask >= counts.length) throw new IllegalArgumentException("Invalid membership mask");
            int owner = inputs.size() - Integer.SIZE + Integer.numberOfLeadingZeros(mask);
            for (int row = first[mask]; row >= 0; row = next[owner][row]) {
                writer.write(inputs.get(owner).get(row).text());
                writer.write('\n');
            }
        }
    }

    /** Evaluate each source record against the other sets once, then route it to its one eligible mask. */
    public static Result compute(List<List<BedRow>> sets) {
        int n = sets.size();
        if (n < 2 || n > MAX_SETS) throw new IllegalArgumentException("Complete intersections require 2.." + MAX_SETS + " ordered sets");
        List<List<BedRow>> inputs = sets.stream().map(List::copyOf).toList();
        var indexes = new ArrayList<GenomicIntervals.Index>(n);
        for (var input : inputs)
            indexes.add(new GenomicIntervals.Index(input.stream().map(BedRow::interval).toList()));

        long[] counts = new long[1 << n];
        int[] first = new int[counts.length], last = new int[counts.length];
        Arrays.fill(first, -1);
        int[][] next = new int[n][];
        for (int owner = 0; owner < n; owner++) {
            var rows = inputs.get(owner);
            next[owner] = new int[rows.size()];
            Arrays.fill(next[owner], -1);
            for (int row = 0; row < rows.size(); row++) {
                var interval = rows.get(row).interval();
                int mask = 1 << (n - owner - 1);
                for (int other = 0; other < n; other++) {
                    if (other == owner || !indexes.get(other).overlapsAny(interval)) continue;
                    if (other < owner) { mask = 0; break; }
                    mask |= 1 << (n - other - 1);
                }
                if (mask == 0) continue;
                if (first[mask] < 0) first[mask] = row;
                else next[owner][last[mask]] = row;
                last[mask] = row;
                counts[mask]++;
            }
        }
        return new Result(inputs, counts, first, next);
    }
}
