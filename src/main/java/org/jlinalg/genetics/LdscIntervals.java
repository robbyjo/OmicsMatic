/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;

/** Immutable union of zero-based, half-open intervals on a single chromosome. */
public final class LdscIntervals {
    public record Region(int start, int end) {
        public Region {
            if (start < 0 || end <= start)
                throw new IllegalArgumentException("BED requires 0 <= start < end");
        }

        /** Expand a one-based closed feature by flank bases, clipping its left end to base one. */
        public static Region window(int first, int last, int flank) {
            if (first < 1 || last < first || flank < 0 || last > Integer.MAX_VALUE - flank)
                throw new IllegalArgumentException("Require 1 <= START <= END and nonnegative flank within 32-bit coordinates");
            return new Region(Math.max(0, first - 1 - flank), last + flank);
        }
    }

    /** ONE_BASE is the LDSC convention. P023_POINT also counts a SNP at the BED start. */
    public enum Convention { ONE_BASE, P023_POINT }

    private final List<Region> union;

    public LdscIntervals(Collection<Region> intervals) {
        var sorted = new ArrayList<>(intervals);
        sorted.sort(Comparator.comparingInt(Region::start));
        var merged = new ArrayList<Region>();
        for (Region next : sorted) {
            int i = merged.size() - 1;
            if (i < 0 || next.start > merged.get(i).end) {
                merged.add(next);
            } else if (next.end > merged.get(i).end) {
                merged.set(i, new Region(merged.get(i).start, next.end));
            }
        }
        union = List.copyOf(merged);
    }

    public List<Region> regions() { return union; }

    public boolean contains(int bp, Convention convention) {
        if (bp < 1) throw new IllegalArgumentException("BIM BP must be positive");
        int point = switch (convention) {
            case ONE_BASE -> bp - 1;
            case P023_POINT -> bp;
        };
        // First interval ending at or beyond the one-based BP. For the standard
        // point, end >= BP is equivalent to end > BP - 1.
        int lo = 0, hi = union.size();
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (union.get(mid).end < bp) lo = mid + 1;
            else hi = mid;
        }
        return lo < union.size() && union.get(lo).start <= point;
    }
}
