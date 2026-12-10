/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LtpiRankCliTest {
    @TempDir Path dir;

    @Test void reproducesSourceExampleAndIgnoresMissingValuesInThePermutation() throws IOException {
        double[] source = {2, 1, 1, Double.NaN, 4, 3};
        double[] expected = {0, -1.1797611176118603, -.497200570681554, Double.NaN,
                1.1797611176118603, .497200570681554};
        assertArrayEquals(expected, LtpiRankCli.transform(source, .375, true), 1e-14);
        double[] average = LtpiRankCli.transform(source, .375, false);
        assertEquals(average[1], average[2]);
        assertTrue(average[1] > expected[1] && average[1] < expected[2]);
        assertTrue(Double.isNaN(average[3]));
        assertArrayEquals(expected, LtpiRankCli.transform(source, .375, true), 1e-14);
    }

    @Test void treatsInfinitiesAsOrderedValuesAndSignedZeroAsATie() throws IOException {
        double[] input = {Double.NEGATIVE_INFINITY, -0.0, 0.0, Double.POSITIVE_INFINITY};
        double[] expected = {-1.0491313979639711, 0, 0, 1.0491313979639711};
        assertArrayEquals(expected, LtpiRankCli.transform(input, .375, false), 1e-14);
        assertThrows(IOException.class, () -> LtpiRankCli.transform(input, 2.5, true));
        assertTrue(Double.isNaN(LtpiRankCli.transform(new double[]{Double.NaN}, .375, true)[0]));
    }

    private int run(Path file, String output) {
        return LtpiCli.run(new String[]{"rank-int", "--input", file.toString(), "--column", "trait",
                "--out", dir.resolve(output).toString()}, System.out, System.err);
    }

    @Test void reportsUnavailableInputAndInvalidKeysWithoutPartialScores() throws IOException {
        Path file = dir.resolve("x.tsv");
        assertEquals(3, run(file, "missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(file, "IID\ttrait\nx\tNA\nx\t3\n");
        assertEquals(2, run(file, "duplicate"));
        assertFalse(Files.exists(dir.resolve("duplicate/scores.tsv")));
        Files.writeString(file, "IID\ttrait\nx\tNA\ny\t0\n");
        assertEquals(0, run(file, "complete"));
        assertEquals("x\tNaN\tNaN", Files.readAllLines(dir.resolve("complete/scores.tsv")).get(1));
    }
}
