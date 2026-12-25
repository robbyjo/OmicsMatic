/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import org.jlinalg.genetics.LdscIntervals.Region;
import org.junit.jupiter.api.Test;
import static org.jlinalg.genetics.LdscIntervals.Convention.*;
import static org.junit.jupiter.api.Assertions.*;

class LdscIntervalsTest {
    @Test void comparesToUnmergedMembership() {
        var random = new Random(74407);
        for (int trial = 0; trial < 64; trial++) {
            var intervals = new ArrayList<Region>();
            for (int i = 0; i < trial; i++) {
                int start = random.nextInt(512);
                intervals.add(new Region(start, start + 1 + random.nextInt(24)));
            }
            var index = new LdscIntervals(intervals);
            for (int i = 1; i < index.regions().size(); i++)
                assertTrue(index.regions().get(i - 1).end() < index.regions().get(i).start());
            for (int bp = 1; bp <= 540; bp++) {
                final int p = bp;
                assertEquals(intervals.stream().anyMatch(r -> r.start() < p && p <= r.end()), index.contains(p, ONE_BASE));
                assertEquals(intervals.stream().anyMatch(r -> r.start() <= p && p <= r.end()), index.contains(p, P023_POINT));
            }
        }
    }

    @Test void clipsAtOneAndProtectsBounds() {
        assertEquals(new Region(0, 23), Region.window(1, 3, 20));
        assertEquals(new Region(8, 9), Region.window(9, 9, 0));
        var index = new LdscIntervals(List.of(Region.window(Integer.MAX_VALUE, Integer.MAX_VALUE, 0)));
        assertTrue(index.contains(Integer.MAX_VALUE, ONE_BASE));
        assertFalse(index.contains(Integer.MAX_VALUE - 1, ONE_BASE));
        assertThrows(IllegalArgumentException.class, () -> Region.window(4, Integer.MAX_VALUE, 1));
        assertThrows(IllegalArgumentException.class, () -> Region.window(0, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> Region.window(2, 1, 0));
        assertThrows(IllegalArgumentException.class, () -> Region.window(2, 2, -1));
        assertThrows(IllegalArgumentException.class, () -> new Region(3, 3));
        assertThrows(IllegalArgumentException.class, () -> index.contains(0, P023_POINT));
    }
}
