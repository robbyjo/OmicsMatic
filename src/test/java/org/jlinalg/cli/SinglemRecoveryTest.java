/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SinglemRecoveryTest {
    private static final String HEADER = "sample\tdomain\tnum_binned\tnum_not_found\tpercent_binned\n";
    private static final String DOMAIN = "X\td__Bacteria\t2\t1\t66.7\n";
    @TempDir Path dir;

    private long run(String rows) throws IOException {
        return SinglemRecovery.calculate(Files.writeString(dir.resolve("input.tsv"), HEADER + rows),
                dir, new ArrayList<>());
    }

    @ParameterizedTest
    @ValueSource(strings = {"", DOMAIN, "X\td__Other\t1\t2\t33.3\n", "X\td__Archaea\t1\t2\t33.4\n",
            "X\td__Archaea\t-1\t2\t0.0\n", "X\td__Archaea\t1.0\t2\t33.3\n", "X\td__Archaea\t0\t0\tnan\n",
            "average\td__Bacteria\t1.0\t1.0\t120.0\nX\td__Archaea\t0\t0\t0.0\n"})
    void rejectsBrokenAppraisals(String row) {
        assertThrows(IOException.class, () -> run(DOMAIN + row));
    }

    @Test void interleavedRowsAndZeroCoverage() throws IOException {
        assertEquals(2, run(DOMAIN + "Y\td__Archaea\t3\t0\t100.0\nZ\td__Bacteria\t0\t0\t0.0\n"
                + "X\td__Archaea\t0\t1\t0.0\nZ\td__Archaea\t0\t0\t0.0\nY\td__Bacteria\t0\t0\t0.0\n"));
        var summary = Files.readString(dir.resolve("summary.tsv"));
        assertTrue(summary.contains("mean_percent\t75.0\nmedian_percent\t75.0\nsd_percent\t35.355339"));
        assertEquals("X\t2\t2\t4\t50.0", Files.readAllLines(dir.resolve("recovery.tsv")).get(1));
    }
}
