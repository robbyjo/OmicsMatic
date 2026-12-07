/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FineStructureCalibrationTest {
    @TempDir Path dir;

    private void painting(String name,String sums,String squares) throws Exception {
        String header="Recipient num.regions A B\n";
        Files.writeString(dir.resolve(name+".regionchunkcounts.out"),header+sums);
        Files.writeString(dir.resolve(name+".regionsquaredchunkcounts.out"),header+squares);
    }

    private int run(String names,String output) throws Exception {
        Path list=Files.writeString(dir.resolve("paintings"),names);
        return FineStructureCli.run(new String[]{"calibration-factor","--paintings",list.toString(),
            "--out",dir.resolve(output).toString()},System.out,System.err);
    }

    @Test void rectangularAndSquareUseTheirOwnVarianceRatios() throws Exception {
        painting("one","A 3 3 3\n","A 3 5 5\n");
        assertEquals(0,run("one\n","rect"));
        assertEquals("4.0\t2\tfalse",Files.readAllLines(dir.resolve("rect/results.tsv")).get(1));
        painting("two","B 3 6 6\n","B 3 12 12\n");
        assertEquals(0,run("two\none\n","square"));
        var row=Files.readAllLines(dir.resolve("square/results.tsv")).get(1).split("\t");
        assertEquals(5.0/3,Double.parseDouble(row[0]),1e-12);
        assertEquals(List.of("4","true"),List.of(row[1],row[2]));
    }

    @Test void poolingAddsRegionalMomentsBeforeEstimatingVariance() throws Exception {
        painting("first","X 2 1 3\n","X 2 1 5\n");
        painting("last","X 1 2 0\n","X 1 4 0\n");
        assertEquals(0,run("first\nlast\n","pooled"));
        assertEquals("4.0\t2\tfalse",Files.readAllLines(dir.resolve("pooled/results.tsv")).get(1));
    }

    @Test void unusableOrMissingRegionsGiveActionableDiagnostics() throws Exception {
        painting("one","X 1 2 3\n","X 1 4 9\n");
        assertEquals(2,run("one\n","empty"));
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("sufficient independent regions"));
        assertFalse(Files.exists(dir.resolve("empty/results.tsv")));
        assertEquals(3,run("absent\n","skipped"));
        painting("broken","X 2 2 3\n","X 3 4 9\n");
        assertEquals(2,run("broken\n","failed"));
        assertEquals(2,run("one\none\n","duplicate"));
    }
}
