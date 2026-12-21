/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;

/** Closed intervals on a single chromosome. Duplicate input rows are distinct calls. */
public final class CnvGeneCounts {
    public record Span(int start, int end) {
        public Span {
            if (start <= 0 || end < start || end == Integer.MAX_VALUE)
                throw new IllegalArgumentException("Use ordered positive coordinates with room for end + 1");
        }
    }

    private record Entry(Span span, int row) {}
    private final Entry[] sorted;
    private final int[] maxEnd;

    /** Index calls once per chromosome, allowing independent queries for overlapping genes. */
    public CnvGeneCounts(List<Span> calls) {
        sorted = new Entry[calls.size()];
        int i = 0;
        for (Span span : calls) {
            sorted[i] = new Entry(span, i);
            i++;
        }
        Arrays.sort(sorted, Comparator.comparingInt(e -> e.span.start));
        maxEnd = new int[sorted.length];
        if (sorted.length > 0) build(0, sorted.length);
    }

    private int build(int left, int right) {
        int mid = (left + right) >>> 1;
        int high = sorted[mid].span.end;
        if (left < mid) high = Math.max(high, build(left, mid));
        if (mid + 1 < right) high = Math.max(high, build(mid + 1, right));
        return maxEnd[mid] = high;
    }

    /** Return zero-based indexes in input order, including single-base intersections. */
    public List<Integer> overlapping(Span region) {
        var hits = new ArrayList<Integer>();
        collect(0, sorted.length, region, hits);
        hits.sort(null);
        return hits;
    }

    private void collect(int left, int right, Span region, List<Integer> hits) {
        if (left >= right || sorted[left].span.start > region.end) return;
        int mid = (left + right) >>> 1;
        if (maxEnd[mid] < region.start) return;
        Entry e = sorted[mid];
        collect(left, mid, region, hits);
        if (e.span.start > region.end) return;
        if (e.span.end >= region.start) hits.add(e.row);
        collect(mid + 1, right, region, hits);
    }

    /** PLINK 1.07 --cnv-freq-method2 0.5 within one selected region and type set.
     * Compare whole calls. Collapse repeated spans only for computing pairwise overlap.
     */
    public static int[] frequencies(List<Span> calls) {
        Map<Span, Integer> copies = new HashMap<>();
        for (Span s : calls) copies.merge(s, 1, Integer::sum);
        var counts = new HashMap<>(copies);
        var unique = new ArrayList<>(copies.keySet());
        unique.sort(Comparator.comparingInt(Span::start));
        for (int i = 0; i < unique.size(); i++) {
            Span a = unique.get(i);
            for (int j = i + 1; j < unique.size(); j++) {
                Span b = unique.get(j);
                if (b.start > a.end) break;
                int intersection = Math.min(a.end, b.end) - b.start + 1;
                int union = Math.max(a.end, b.end) - a.start + 1;
                if ((double) intersection / union + 1e-6 > 0.5) {
                    counts.merge(a, copies.get(b), Integer::sum);
                    counts.merge(b, copies.get(a), Integer::sum);
                }
            }
        }
        return calls.stream().mapToInt(counts::get).toArray();
    }
}
