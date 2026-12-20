/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class RtgMergeSitesTest {
    @Test void accountsForRepeatsAndSharedStartsSeparately() throws IOException {
        var tally = new RtgMergeSites.Tally();
        var out = new StringWriter();
        tally.add(out, "chr1", 1, 1, 0, 1);
        tally.add(out, "chr1", 2, 0, 1, 1);
        tally.add(out, "chr1", 3, 1, 1, 1);
        tally.add(out, "chr2", 1, 1, 1, 2);
        tally.add(out, "chr2", 2, 3, 0, 1);
        assertEquals(new RtgMergeSites.Summary(5, 2, 2, 3, 6, 3, 6), tally.summary());
        assertEquals("chr1\t3\t1\t1\t1\t1\nchr2\t1\t1\t1\t2\t0\nchr2\t2\t3\t0\t1\t2\n", out.toString());
    }

    @Test void detectsRecordLossAndUnexpectedStarts() {
        var tally = new RtgMergeSites.Tally();
        var out = new StringWriter();
        assertThrows(IOException.class, () -> tally.add(out, "chr1", 1, 1, 0, 0));
        assertThrows(IOException.class, () -> tally.add(out, "chr1", 1, 0, 0, 1));
        assertThrows(IOException.class, () -> tally.add(out, "chr1", 1, 1, 1, 3));
        assertTrue(out.toString().isEmpty());
    }
}
