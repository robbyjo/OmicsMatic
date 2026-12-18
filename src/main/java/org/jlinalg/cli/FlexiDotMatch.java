/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/** Strict, nucleotide mode 1. Coordinates are 1-based and inclusive on the original strands. */
final class FlexiDotMatch {
    private FlexiDotMatch() {}

    record Segment(int x1, int y1, int x2, int y2, boolean reverse) {
        int length() { return x2 - x1 + 1; }
    }
    record Result(List<Segment> segments, int forward, int reverse) {}

    static String reverseComplement(String s) {
        char[] rc = new char[s.length()];
        for (int i = 0; i < rc.length; ++i) {
            int n = "ACGTRYSWKMBDHVN".indexOf(s.charAt(i));
            if (n < 0) throw new IllegalArgumentException("Expected uppercase IUPAC DNA");
            rc[rc.length - 1 - i] = "TGCAYRSWMKVHDBN".charAt(n);
        }
        return new String(rc);
    }

    /** The CLI has already uppercased and checked both strings. */
    static Result compare(String x, String y, int k) {
        if (k < 1) throw new IllegalArgumentException("Word size must be positive");
        if (k > Math.min(x.length(), y.length())) return new Result(List.of(),0,0);
        if ((long)x.length() + y.length() > Integer.MAX_VALUE)
            throw new IllegalArgumentException("Use locus FASTAs instead of chromosome-scale inputs");
        var lines = new ArrayList<Segment>();
        int forward = scan(x, y, k, false, lines);
        int reverse = scan(x, reverseComplement(y), k, true, lines);
        lines.sort(Comparator.comparing(Segment::reverse).thenComparingInt(Segment::x1)
                .thenComparingInt(Segment::y1).thenComparingInt(Segment::x2));
        return new Result(Collections.unmodifiableList(lines), forward, reverse);
    }

    // The polynomial selects a bucket only. Confirm literal equality even when hashes agree.
    private static final class Words {
        private final String sequence;
        private final int k;
        private final long high;
        private long hash;
        private int ns;
        int pos = -1;
        Words(String sequence, int k) {
            this.k = k;
            this.sequence = sequence;
            long power = 1;
            for (int i = 0; i < k - 1; ++i) {
                char c = sequence.charAt(i);
                hash = hash * 131 + c;
                if (c == 'N') ++ns;
                power *= 131;
            }
            high = power;
        }
        boolean advance() {
            while (++pos <= sequence.length() - k) {
                if (pos > 0) {
                    char drop = sequence.charAt(pos - 1);
                    hash -= high * drop;
                    if (drop == 'N') --ns;
                }
                char c = sequence.charAt(pos + k - 1);
                hash = hash * 131 + c;
                if (c == 'N') ++ns;
                if (100L * ns <= 49L * k) return true;
            }
            return false;
        }
        int bucket(int size) { return (Long.hashCode(hash) & 0x7fffffff) % size; }
    }

    private static int scan(String x, String y, int k, boolean reverse, List<Segment> lines) {
        int nx = x.length() - k + 1, ny = y.length() - k + 1;
        int[] head = new int[ny], next = new int[ny];
        long[] hashes = new long[ny];
        Words b = new Words(y,k);
        while (b.advance()) {
            int index = b.bucket(ny);
            hashes[b.pos] = b.hash;
            next[b.pos] = head[index];
            head[index] = b.pos + 1;
        }
        // Visit starts in increasing X. On a diagonal only the last interval is open.
        // Consecutive covered bases form a line even when their seeds only touch.
        int[] start = new int[nx + ny - 1], end = new int[start.length];
        int longest = 0;
        Words a = new Words(x,k);
        while (a.advance()) {
            for (int hit = head[a.bucket(ny)]; hit != 0; hit = next[hit - 1]) {
                int j = hit - 1;
                if (a.hash != hashes[j]) continue;
                int d = a.pos + (ny - 1) - j;
                int covered = Math.max(0,end[d] - a.pos);
                if (!x.regionMatches(a.pos + covered, y, j + covered, k - covered)) continue;
                if (end[d] < a.pos || end[d] == 0) {
                    if (end[d] > 0)
                        emit(lines, start[d], end[d], a.pos - j, y.length(), reverse);
                    start[d] = a.pos;
                }
                end[d] = a.pos + k;
                longest = Math.max(longest,end[d] - start[d]);
            }
        }
        for (int d = 0; d < end.length; ++d)
            if (end[d] > 0) emit(lines, start[d], end[d], d - (ny - 1), y.length(), reverse);
        return longest;
    }

    private static void emit(List<Segment> lines, int start, int end, int diag, int n, boolean reverse) {
        int first = start - diag, last = end - diag;
        lines.add(new Segment(start + 1, reverse ? n - first : first + 1,
                end, reverse ? n - last + 1 : last, reverse));
    }
}
