/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class AmuletCliTest {
    @TempDir Path dir;
    private static final String HEADER = "library\tcell_id\tbarcode";
    private static final String MATRIX = "library\tregion_id\tcell_id\n";
    private static final String CELLS = "A\tc1\tAA\nA\tc2\tCC\nA\tc3\tGG\n";

    private int run(String... args) {
        try (var out = new PrintStream(new ByteArrayOutputStream())) {
            return AmuletCli.run(args, out, out);
        }
    }

    private int counts(String rows) throws Exception {
        Path file = Files.writeString(dir.resolve("input.tsv"), HEADER + "\tregions\n" + rows);
        return run("counts", "--counts", file.toString(), "--out", dir.resolve("out").toString());
    }

    private int score(String rows, String qrep) throws Exception {
        Path cells = Files.writeString(dir.resolve("cells.tsv"), HEADER + "\n" + CELLS);
        Path matrix = Files.writeString(dir.resolve("matrix.tsv"), MATRIX + rows);
        return run("score", "--cells", cells.toString(), "--matrix", matrix.toString(),
                "--qrep", qrep, "--out", dir.resolve("out").toString());
    }

    private List<String> calls() throws Exception {
        return Files.readAllLines(dir.resolve("out/multiplets.tsv"));
    }

    @Test void strictUpperTailAndWithinLibraryBh() throws Exception {
        assertEquals(0, counts("A\tc1\tAA\t0\nB\tc1\tAA\t2\nA\tc2\tCC\t2\nB\tc2\tCC\t2\n"));
        var table = calls();
        double p0 = 1 - Math.exp(-1), p2 = 1 - 2.5 * Math.exp(-1);
        assertEquals(p0, Double.parseDouble(table.get(1).split("\t")[4]), 1e-14);
        assertEquals(p2, Double.parseDouble(table.get(2).split("\t")[4]), 1e-14);
        assertEquals(2 * p2, Double.parseDouble(table.get(2).split("\t")[5]), 1e-14);
        double tied = 1 - 5 * Math.exp(-2);
        for (int row : List.of(3, 4)) {
            assertEquals(tied, Double.parseDouble(table.get(row).split("\t")[5]), 1e-14);
        }
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("union regions"));
    }

    @Test void equalityDoesNotCall() throws Exception {
        String rows = "A\tc1\tAA\t0\nA\tc2\tCC\t2\n";
        assertEquals(0, counts(rows));
        String q = calls().get(2).split("\t")[5];
        for (String cutoff : List.of(q, Double.toString(Math.nextUp(Double.parseDouble(q))))) {
            Path result = dir.resolve("at" + cutoff);
            assertEquals(0, run("counts", "--counts", dir.resolve("input.tsv").toString(),
                    "--q", cutoff, "--out", result.toString()));
            assertEquals(!q.equals(cutoff), Files.readAllLines(result.resolve("multiplets.tsv")).get(2).endsWith("\ttrue"));
        }
    }

    @Test void inferAndRemoveRecurrentRegionsFirst() throws Exception {
        String shared = "A\tr1\tc1\nA\tr1\tc2\nA\tr1\tc3\n";
        assertEquals(0, score(shared + "A\tr2\tc3\nA\tr3\tc2\n", ".3"));
        assertTrue(Files.readAllLines(dir.resolve("out/regions.tsv")).get(1).endsWith("\ttrue"));
        assertTrue(calls().get(1).startsWith("A\tc1\tAA\t0\t"));
        assertTrue(calls().get(2).startsWith("A\tc2\tCC\t1\t"));
        assertTrue(calls().get(3).startsWith("A\tc3\tGG\t1\t"));
    }

    @Test void duplicateCellRegionFailsEvenIfRepeat() throws Exception {
        assertEquals(2, score("A\tx\tc1\nA\ty\tc3\nA\tx\tc1\n", "1"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("Duplicate region"));
        assertFalse(Files.exists(dir.resolve("out/regions.tsv")));
    }

    @Test void missingCellMappingFails() throws Exception {
        assertEquals(2, score("B\tr\tc1\n", "0"));
        assertFalse(Files.exists(dir.resolve("out/multiplets.tsv")));
    }

    @Test void noRetainedSignalStopsAllLibraries() throws Exception {
        assertEquals(2, counts("A\tc1\tAA\t5\nB\tc1\tAA\t0\n"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("No positive overlaps in B"));
        assertFalse(Files.exists(dir.resolve("out/multiplets.tsv")));
    }

    @Test void allRegionsRemovedFails() throws Exception {
        assertEquals(2, score("A\tx\tc1\nA\ty\tc3\n", "1"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("FAIL2"));
    }

    @Test void duplicateBarcodeFails() throws Exception {
        assertEquals(2, counts("A\tc1\tAA\t1\nA\tc2\tAA\t8\n"));
    }

    @Test void fractionalCountsFail() throws Exception {
        assertEquals(2, counts("A\tc1\tAA\t1.5\n"));
    }

    @Test void missingFileSkips() throws Exception {
        assertEquals(3, run("counts", "--counts", dir.resolve("unknown").toString(),
                "--out", dir.resolve("out").toString()));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("out/multiplets.tsv")));
    }

    @Test void badFlagsFail() throws Exception {
        assertEquals(2, run("counts", "--qrep", "0"));
        assertEquals(2, score("A\tr\tc1\n", "NaN"));
    }
}
