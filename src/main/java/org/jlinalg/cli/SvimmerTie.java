/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/**
 * The v0.1 site selector takes the first pair with maximal frequency in
 * set(zip(starts, ends)). For a tie, this depends on Python set iteration.
 * Reproduce the integer-pair layout of 64-bit CPython 3.12.3, without
 * treating that release's order as a language guarantee.
 * See Objects/tupleobject.c and Objects/setobject.c in python/cpython v3.12.3.
 */
final class SvimmerTie {
    private SvimmerTie() {}

    private static final long FIRST = 0x9e3779b185ebca87L;
    private static final long SECOND = 0xc2b2ae3d27d4eb4fL;
    private static final long INITIAL = 0x27d4eb2f165667c5L;

    // Positive Java int coordinates have their own value as the Python integer hash.
    private static long pair(int start, int end) {
        long a = Long.rotateLeft(INITIAL + SECOND * start, 31) * FIRST;
        long b = Long.rotateLeft(a + SECOND * end, 31) * FIRST;
        long value = b + (2L ^ INITIAL ^ 3527539L);
        return value == -1L ? 1546275796L : value;
    }

    /** First matching member, complemented when two or more coordinate pairs tie. */
    static int representative(int[] starts, int[] ends) {
        if (starts.length == 0 || starts.length != ends.length)
            throw new IllegalArgumentException("Supply equal nonempty coordinate lists.");
        if (starts.length == 1) return 0;
        int[] freq = new int[starts.length];
        int[] slots = new int[8]; // store the first index plus one, leaving zero for empty
        int unique = 0;
        for (int i = 0; i < starts.length; i++) {
            int at = slot(slots, starts, ends, i);
            if (slots[at] != 0) {
                freq[slots[at] - 1]++;
                continue;
            }
            slots[at] = i + 1;
            freq[i] = 1;
            if (++unique * 5L >= (slots.length - 1) * 3L) {
                int limit = Math.multiplyExact(unique, unique > 50000 ? 2 : 4);
                int[] larger = new int[Math.multiplyExact(Integer.highestOneBit(limit), 2)];
                for (int entry : slots)
                    if (entry != 0) larger[slot(larger, starts, ends, entry - 1)] = entry;
                slots = larger;
            }
        }
        int best = -1;
        boolean tied = false;
        for (int entry : slots) {
            if (entry == 0) continue;
            int candidate = entry - 1;
            if (best < 0 || freq[candidate] > freq[best]) {
                best = candidate;
                tied = false;
            } else if (freq[candidate] == freq[best]) {
                tied = true;
            }
        }
        return tied ? ~best : best;
    }

    private static int slot(int[] slots, int[] starts, int[] ends, int incoming) {
        int mask = slots.length - 1;
        long remaining = pair(starts[incoming], ends[incoming]);
        int base = (int) remaining & mask;
        while (true) {
            int last = base + 9 <= mask ? base + 9 : base;
            for (int at = base; at <= last; at++) {
                int previous = slots[at] - 1;
                if (previous < 0 || (starts[incoming] == starts[previous] && ends[incoming] == ends[previous]))
                    return at;
            }
            remaining >>>= 5;
            base = (base * 5 + 1 + (int) remaining) & mask;
        }
    }
}
