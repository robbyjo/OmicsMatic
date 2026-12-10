/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PeakachuPoolTest {
    @TempDir Path root;

    private int run(String rows, String out) throws Exception {
        Path input = root.resolve(out + ".bedpe");
        Files.writeString(input, rows);
        return PeakachuPool.run(new String[]{"--scores", input.toString(), "--resolution", "10",
                "--threshold", ".9", "--out", root.resolve(out).toString()}, System.out, System.err);
    }

    @Test void thresholdsBeforeDeduplicationAndRanksBySignalThenPosition() throws Exception {
        String rows = """
                chr1 0 10 chr1 100 110 0.99 1
                chr1 10 20 chr1 110 120 0.95 2
                chr1 10 20 chr1 110 120 0.90 6
                chr1 10 20 chr1 110 120 0.80 100
                chr1 200 210 chr1 300 310 0.90 6
                chr1 210 220 chr1 310 320 0.99 3
                """;
        assertEquals(0, run(rows, "pooled"));
        assertEquals(List.of("chr1\t200\t210\tchr1\t300\t310\t0.9\t6.0",
                "chr1\t10\t20\tchr1\t110\t120\t0.9\t6.0"), Files.readAllLines(root.resolve("pooled/loops.bedpe")));
        assertTrue(Files.readString(root.resolve("pooled/WARNINGS.md")).contains("last passing score"));
    }

    @Test void retainsUpstreamEmptyOutputForSingleFirstPassCluster() throws Exception {
        assertEquals(0, run("chr1 0 10 chr1 100 110 1.0 3\nchr1 10 20 chr1 110 120 1.0 2\n", "single"));
        assertEquals(0, Files.size(root.resolve("single/loops.bedpe")));
        assertTrue(Files.readString(root.resolve("single/WARNINGS.md")).contains("No loops remained"));
    }

    @Test void rejectsInvalidProbabilities() throws Exception {
        assertEquals(2, run("chr1 0 10 chr1 100 110 NaN 2\n", "invalid"));
        assertTrue(Files.readString(root.resolve("invalid/WARNINGS.md")).contains("Invalid probability"));
    }
}
