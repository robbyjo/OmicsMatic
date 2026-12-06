/* SPDX-License-Identifier: GPL-3.0-or-later
 * Hash and encoding adapted from Heng Li's Yak. See META-INF/licenses/yak.txt. */
package org.jlinalg.cli;

/** The original short-k canonical encoding and long-k two-plane hash. */
final class YakKmers {
    private YakKmers() {}
    interface Hit { void accept(int end, long hash); }

    static long mix(long key, long mask) {
        key = (~key + (key << 21)) & mask;
        key ^= key >>> 24;
        key = (key * 265) & mask;
        key ^= key >>> 14;
        key = (key * 21) & mask;
        key ^= key >>> 28;
        return (key + (key << 31)) & mask;
    }

    private static int base(char c) {
        return switch (c) {
            case 'a', 'A', 0 -> 0;
            case 'c', 'C', 1 -> 1;
            case 'g', 'G', 2 -> 2;
            case 't', 'T', 3 -> 3;
            default -> -1;
        };
    }

    static void scan(String sequence, int k, Hit hit) {
        if (k < 1 || k > 63) throw new IllegalArgumentException("Yak k must be 1 to 63");
        boolean shortK = k < 32;
        int shift = shortK ? 2 * (k - 1) : k - 1;
        long mask = (1L << (shortK ? 2 * k : k)) - 1;
        long forward = 0, reverse = 0, forwardHigh = 0, reverseHigh = 0;
        int valid = 0;
        for (int i = 0; i < sequence.length(); i++) {
            int c = base(sequence.charAt(i));
            if (c < 0) {
                valid = 0;
                forward = reverse = forwardHigh = reverseHigh = 0;
                continue;
            }
            valid++;
            if (shortK) {
                forward = ((forward << 2) | c) & mask;
                reverse = (reverse >>> 2) | ((long)(3 - c) << shift);
                if (valid >= k) hit.accept(i, mix(Math.min(forward, reverse), mask));
            } else {
                forward = ((forward << 1) | (c & 1)) & mask;
                forwardHigh = ((forwardHigh << 1) | (c >>> 1)) & mask;
                reverse = (reverse >>> 1) | ((long)(1 - (c & 1)) << shift);
                reverseHigh = (reverseHigh >>> 1) | ((long)(1 - (c >>> 1)) << shift);
                if (valid >= k) {
                    boolean useForward = forwardHigh < reverseHigh;
                    hit.accept(i, mix(useForward ? forward : reverse, -1L)
                            + mix(useForward ? forwardHigh : reverseHigh, -1L));
                }
            }
        }
    }
}
