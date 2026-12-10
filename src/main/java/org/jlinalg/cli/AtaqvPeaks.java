/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Search and count the alignment spans used by the 1.0.0 peak classifier. */
final class AtaqvPeaks {
    record Entry(AtaqvBed.Region region, int index) {}

    private static final class Chromosome {
        final List<Entry> sorted = new ArrayList<>();
        long minStart;
        long maxEnd;
    }

    final List<Entry> ordered = new ArrayList<>();
    final long territory;
    private final Map<String, Chromosome> chromosomes = new TreeMap<>(AtaqvPeaks::natural);

    AtaqvPeaks(Path input, Set<String> autosomes, AtaqvBed.Exclusions exclusions) throws IOException {
        long bases = 0;
        int index = 0;
        if (input != null) {
            for (AtaqvBed.Region region : AtaqvBed.read(input)) {
                if (!autosomes.contains(region.chrom()) || exclusions.overlaps(region.chrom(), region.start(), region.end())) continue;
                var entry = new Entry(region, index++);
                bases = Math.addExact(bases, region.end() - region.start());
                var chrom = chromosomes.computeIfAbsent(region.chrom(), k -> new Chromosome());
                chrom.sorted.add(entry);
                // The original uses zero as its "not initialized" sentinel.
                if (chrom.minStart == 0 || region.start() < chrom.minStart) chrom.minStart = region.start();
                chrom.maxEnd = Math.max(chrom.maxEnd, region.end());
            }
        }
        for (Chromosome chrom : chromosomes.values()) {
            chrom.sorted.sort(Comparator.comparingLong((Entry e) -> e.region().start())
                    .thenComparingLong(e -> e.region().end())
                    .thenComparing(e -> e.region().name(), AtaqvPeaks::natural));
            ordered.addAll(chrom.sorted);
        }
        territory = bases;
    }

    /** Upstream sorts embedded digit runs numerically, including chromosome and peak names. */
    static int natural(String first, String second) {
        int x = 0, y = 0;
        while (x < first.length() && y < second.length()) {
            boolean dx = digit(first.charAt(x));
            boolean dy = digit(second.charAt(y));
            int a = x + 1, b = y + 1;
            while (a < first.length() && digit(first.charAt(a)) == dx) a++;
            while (b < second.length() && digit(second.charAt(b)) == dy) b++;
            String left = first.substring(x, a);
            String right = second.substring(y, b);
            int cmp;
            if (dx && dy) {
                int i = 0, j = 0;
                while (i < left.length() - 1 && left.charAt(i) == '0') i++;
                while (j < right.length() - 1 && right.charAt(j) == '0') j++;
                cmp = Integer.compare(left.length() - i, right.length() - j);
                if (cmp == 0) cmp = left.substring(i).compareTo(right.substring(j));
            } else {
                cmp = left.compareTo(right);
            }
            if (cmp != 0) return cmp;
            x = a;
            y = b;
        }
        return first.compareTo(second);
    }

    private static boolean digit(char c) {
        return c >= '0' && c <= '9';
    }

    /** Release bounds include abutting candidates; an abutment stops the overlap walk. */
    int count(String reference, long start, long end, long[] hits, boolean hqaa) {
        Chromosome chrom = chromosomes.get(reference);
        if (chrom == null || end < chrom.minStart || start > chrom.maxEnd) return 0;
        List<Entry> rows = chrom.sorted;
        int lo = 0, hi = rows.size();
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (rows.get(mid).region().end() < start) lo = mid + 1;
            else hi = mid;
        }
        int found = 0;
        for (int i = lo; i < rows.size(); i++) {
            Entry entry = rows.get(i);
            var r = entry.region();
            if (r.start() >= end || r.end() <= start) break;
            found++;
            if (hqaa) hits[entry.index()]++;
        }
        return found;
    }
}
