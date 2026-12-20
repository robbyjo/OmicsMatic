/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;

class AbiSdsDeltaTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private List<String[]> compare(String... lines) throws IOException {
        StringBuilder wells = new StringBuilder("row_id\tplate\tposition\tflag\tsample_id\tdetector\ttask\tct\tomit\tqc_flags\n");
        int row = 0;
        for (String line : lines) {
            String[] a = line.split(" ");
            wells.append(++row).append("\t").append(a[0]).append("\tA").append(row).append("\t")
                    .append(a.length > 4 ? a[4] : "Passed").append("\t").append(a[1]).append("\t").append(a[2])
                    .append(a[2].startsWith("C") ? "\tEndogenous Control\t" : "\tTarget\t").append(a[3])
                    .append(a.length > 5 ? "\tTRUE\t\n" : "\tFALSE\t\n");
        }
        Path file = Files.writeString(dir.resolve("wells.tsv"), wells);
        Path out = dir.resolve("delta.tsv");
        AbiSdsDelta.summarize(file, out, warnings);
        return Files.readAllLines(out).stream().skip(1).map(s -> s.split("\t")).toList();
    }

    @Test void meansAndErrorsRespectOmitAndPreserveFlaggedMeasurements() throws IOException {
        var rows = compare("P S T 18 Flagged", "P S C 8", "P S T 22", "P S C 10", "P S T 40 Passed omit",
                "P S T Undetermined", "P S U 15", "P S V Undetermined");
        assertEquals(4, rows.size());
        assertArrayEquals(new String[]{"P","S","T","Target","2","1","1","1","20.0","C","11.0",
                Double.toString(Math.sqrt(5)), "OK"}, rows.get(0));
        assertEquals("CONTROL", rows.get(1)[12]);
        assertEquals("6.0", rows.get(2)[10]);
        assertEquals("NO_SE", rows.get(2)[12]);
        assertEquals("NA", rows.get(2)[11]);
        assertEquals("NA", rows.get(3)[10]);
        assertEquals("NO_CT", rows.get(3)[12]);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("flagged numeric")));
    }

    @Test void isolatesPlatesAndSamplesAndDoesNotChooseAmongMeasuredControls() throws IOException {
        var rows = compare("P S C 10", "P S C2 11", "P S T 15", "P B T 16", "Q S T 17",
                "Q S C 20", "Q S C2 Undetermined", "Q B C 15 Passed omit", "Q B T 16");
        assertEquals("MULTIPLE_CONTROLS", rows.get(2)[12]);
        assertEquals("NO_CONTROL", rows.get(3)[12]);
        assertEquals("-3.0", rows.get(4)[10]);
        assertEquals("NO_SE", rows.get(4)[12]);
        assertEquals("EMPTY_CONTROL", rows.get(6)[12]);
        assertEquals("NO_CONTROL", rows.get(8)[12]);
    }

    @Test void rejectsNonfiniteStatistics() {
        assertThrows(IOException.class, () -> compare("P S C 1", "P S C 1e308"));
    }
}
