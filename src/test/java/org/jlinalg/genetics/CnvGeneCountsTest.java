/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import org.jlinalg.genetics.CnvGeneCounts.Span;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class CnvGeneCountsTest {
    @Test void queriesAndLocalFrequenciesMatchExhaustiveCounting() {
        Random random = new Random(114);
        var calls = new ArrayList<Span>();
        for (int i = 0; i < 500; i++) {
            int start = random.nextInt(5000) + 1;
            Span s = new Span(start, start + random.nextInt(200));
            calls.add(s);
            if (i % 4 == 0) calls.add(s);
        }
        var index = new CnvGeneCounts(calls);
        for (int i = 0; i < 500; i++) {
            int start = 1 + random.nextInt(5200);
            var region = new Span(start, start + random.nextInt(150));
            var expected = new ArrayList<Integer>();
            for (int j = 0; j < calls.size(); j++) {
                Span s = calls.get(j);
                if (s.start() <= region.end() && s.end() >= region.start()) expected.add(j);
            }
            assertEquals(expected, index.overlapping(region));
            var hits = expected.stream().map(calls::get).toList();
            int[] counts = CnvGeneCounts.frequencies(hits);
            for (int j = 0; j < hits.size(); j++) {
                Span a = hits.get(j);
                int n = 0;
                for (Span b : hits) {
                    int shared = Math.min(a.end(), b.end()) - Math.max(a.start(), b.start()) + 1;
                    int bases = a.end() - a.start() + b.end() - b.start() + 2 - shared;
                    if (2 * shared >= bases) n++;
                }
                assertEquals(n, counts[j]);
            }
        }
    }

    @Test void disjointAndSingleBaseRangesAtLargePositions() {
        var s = new Span(Integer.MAX_VALUE - 1, Integer.MAX_VALUE - 1);
        var a = new Span(1, 1);
        var calls = List.of(s, a, s, new Span(1, s.end()));
        assertEquals(List.of(0, 2, 3), new CnvGeneCounts(calls).overlapping(s));
        assertArrayEquals(new int[]{2, 1, 2, 1}, CnvGeneCounts.frequencies(calls));
        assertEquals(List.of(), new CnvGeneCounts(List.of()).overlapping(a));
    }

    @Test void rejectReversedRangesAndEndpointOverflow() {
        assertThrows(IllegalArgumentException.class, () -> new Span(2, 1));
        assertThrows(IllegalArgumentException.class, () -> new Span(0, 2));
        assertThrows(IllegalArgumentException.class, () -> new Span(1, Integer.MAX_VALUE));
    }
}
