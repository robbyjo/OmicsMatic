/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DupRadarExpressionBinsTest {
    @TempDir Path root;
    static final String HEADER = "ID\tRPK\tdupRate\tdupsPerId\tallCounts\n";

    int run(Path input, String output, String... extra) {
        var args = new java.util.ArrayList<>(List.of("expression-bins", "--rates", input.toString(),
                "--out", root.resolve(output).toString()));
        args.addAll(List.of(extra));
        return DupRadarCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void tiesAndReadWeightedCumulativeFraction() throws Exception {
        Path file = root.resolve("rates.tsv");
        Files.writeString(file, HEADER + "A\t2\t0.5\t4\t8\nB\t0\tNaN\t0\t0\nC\t1\t0.25\t1\t4\n"
                + "D\t1\t0\t0\t2\nE\t4\t1\t12\t12\n");
        assertEquals(0, run(file,"analysis","--upper","0.5,1","--width","0.5"));
        var bins = Files.readAllLines(root.resolve("analysis/bins.tsv"));
        assertEquals("0.0\t0.5\t0.0\t1.0\t1\t0.0\t0\t0\tNaN", bins.get(1));
        assertEquals("0.5\t1.0\t1.0\t4.0\t3\t1.3\t5\t14\t" + (5.0 / 14), bins.get(2));
        var rows = Files.readAllLines(root.resolve("analysis/members.tsv"));
        assertEquals(List.of("0.5\t2\tB\t0.0\tNaN","1.0\t1\tA\t2.0\t0.5",
                "1.0\t3\tC\t1.0\t0.25","1.0\t4\tD\t1.0\t0"),rows.subList(1,rows.size()));
        assertTrue(Files.readString(root.resolve("analysis/WARNINGS.md")).contains("zero total reads"));
    }

    @Test void fractionalCountsAndRRowNames() throws Exception {
        Path file = root.resolve("rates.tsv");
        Files.writeString(file, "\t" + HEADER + "1\tA\t1\t0.5\t0.25\t0.5\n2\tB\t2\t0.5\t0.5\t1\n3\tC\t3\t0\t0\t1\n");
        assertEquals(0, run(file,"fractional","--upper","1","--width","1"));
        var row = Files.readAllLines(root.resolve("fractional/bins.tsv")).get(1);
        assertTrue(row.endsWith("\t0.75\t1.5\t0.5"),row);
    }

    @Test void repeatedCutoffs() throws Exception {
        Path file = root.resolve("rates.tsv");
        Files.writeString(file, HEADER + "A\t1\t0\t0\t1\nB\t1\t1\t1\t1\n");
        assertEquals(0, run(file,"constant"));
        assertEquals(21,Files.readAllLines(root.resolve("constant/bins.tsv")).size());
        assertEquals(1,Files.readAllLines(root.resolve("constant/members.tsv")).size());
        assertTrue(Files.readString(root.resolve("constant/WARNINGS.md")).contains("20 expression bins were empty"));
    }

    @Test void missingAndMalformedInputs() throws Exception {
        Path file = root.resolve("rates.tsv");
        assertEquals(3, run(file,"missing"));
        Files.writeString(file, HEADER + "a\t1\t0.2\t1\t5\nb\tNA\t0\t0\t2\n");
        assertEquals(2, run(file,"invalid"));
        assertTrue(Files.readString(root.resolve("invalid/WARNINGS.md")).contains("data row 2"));
        assertFalse(Files.exists(root.resolve("invalid/bins.tsv")));
        assertEquals(2, run(file,"bad-prob","--upper","0.02","--width","0.05"));
    }
}
