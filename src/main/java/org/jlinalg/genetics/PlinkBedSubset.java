/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;

/** Sample projection and inclusive interval filtering for variant-major PLINK 1 binary data. */
public final class PlinkBedSubset {
    private PlinkBedSubset() {}

    /** Reorders no samples. Each retained slot is a two-bit call in original FAM order. */
    public static final class Projection {
        private final int samples;
        private final int[] indices;
        private final int[] offsets;

        /** Source indices are zero based and strictly increasing. */
        public Projection(int samples, int[] indices) {
            if (samples < 1 || indices == null || indices.length == 0 || indices.length > samples)
                throw new IllegalArgumentException("Choose at least one panel sample");
            this.samples = samples;
            this.indices = indices.clone();
            offsets = new int[indices.length];
            int previous = -1;
            for (int i = 0; i < indices.length; i++) {
                int index = this.indices[i];
                if (index >= samples || index <= previous)
                    throw new IllegalArgumentException("Use unique indices in source FAM order");
                previous = index;
                offsets[i] = (index & 3) * 2;
                this.indices[i] = index >>> 2;
            }
        }

        public int size() { return indices.length; }

        /** Pack a fresh row with unused bits zero. Code 01 is preserved as missing. */
        public byte[] apply(byte[] source) {
            if (source.length != ((samples + 3) >>> 2))
                throw new IllegalArgumentException("Wrong input BED row length");
            if ((samples & 3) != 0 && ((source[source.length - 1] & 255) >>> (2 * (samples & 3))) != 0)
                throw new IllegalArgumentException("Nonzero unused BED bits");
            if (size() == samples) return source.clone();
            byte[] packed = new byte[(size() + 3) >>> 2];
            for (int i = 0; i < size(); i++) {
                int code = (source[indices[i]] >>> offsets[i]) & 3;
                packed[i >>> 2] |= (byte)(code << ((i & 3) * 2));
            }
            return packed;
        }
    }

    /** A closed interval on a human autosome in the caller's declared assembly. */
    public record Range(int chromosome, long start, long end) {
        public Range {
            if (chromosome < 1 || chromosome > 22 || start < 1 || end < start)
                throw new IllegalArgumentException("Use chromosome 1 through 22 and 1 <= start <= end");
        }
    }

    /** Merge overlapping intervals independently on each chromosome before lookups. */
    public static final class Intervals {
        private final Map<Integer,NavigableMap<Long,Long>> byChromosome = new HashMap<>();

        public Intervals(Collection<Range> ranges) {
            var sorted = new ArrayList<>(ranges);
            sorted.sort(Comparator.comparingInt(Range::chromosome).thenComparingLong(Range::start));
            for (var range : sorted) {
                var index = byChromosome.computeIfAbsent(range.chromosome(), k -> new TreeMap<>());
                var last = index.lastEntry();
                if (last == null || last.getValue() < range.start()) index.put(range.start(),range.end());
                else if (last.getValue() < range.end()) index.put(last.getKey(), range.end());
            }
        }

        public boolean contains(int chromosome, long position) {
            var index = byChromosome.get(chromosome);
            if (index == null) return false;
            var segment = index.floorEntry(position);
            return segment != null && position <= segment.getValue();
        }
    }
}
