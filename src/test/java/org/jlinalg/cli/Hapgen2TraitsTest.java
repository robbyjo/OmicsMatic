/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Hapgen2TraitsTest {
    @TempDir Path directory;

    private Path scoreList() throws Exception {
        String head = "#FID IID ALLELE_CT NAMED_ALLELE_DOSAGE_SUM DUMMY SCORE1_AVG\n";
        Files.writeString(directory.resolve("a.sscore"), head + "0 A 4 0 92 0\n0 B 4 1 93 0.015\n1 A 4 2 94 0.020\n");
        Files.writeString(directory.resolve("b.sscore"), head + "0 A 4 0 99 0\n0 B 4 0 98 -0.005\n1 A 4 0 97 0\n");
        return Files.writeString(directory.resolve("list"), "a.sscore\nb.sscore\n");
    }

    private int run(String output, Path list, String h2, String... extra) {
        var args = new ArrayList<>(List.of("traits", "--out", directory.resolve(output).toString(),
                "--scores", list.toString(), "--h2", h2, "--valid-n", "1", "--test-n", "1"));
        args.addAll(List.of(extra));
        try (var stream = new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return Hapgen2Traits.run(args.toArray(String[]::new), stream, stream);
        }
    }

    private double field(String output, int row, int col) throws Exception {
        String line = Files.readAllLines(directory.resolve(output + "/traits.tsv")).get(row);
        return Double.parseDouble(line.split("\t")[col]);
    }

    @Test void sumsAndScalesChromosomesAndUsesSampleVarianceForSuppliedDraws() throws Exception {
        Path list = scoreList();
        Path draws = Files.writeString(directory.resolve("draws"), "FID IID Z\n0 A 1\n0 B -1\n1 A 0\n");
        assertEquals(0, run("fixed", list, "0.5", "--normal-draws", draws.toString(), "--trait-name", "X"));
        for (int i = 0; i < 3; i++) assertEquals(i, field("fixed", i+1, 3), 1e-14);
        assertEquals(1, field("fixed", 1, 5), 1e-14);
        assertEquals(0, field("fixed", 2, 5), 1e-14);
        assertEquals(2, field("fixed", 3, 5), 1e-14);
        for (String name : List.of("valid", "test", "train")) {
            var rows = Files.readAllLines(directory.resolve("fixed/" + name + ".tsv"));
            assertEquals("FID\tIID\tX", rows.get(0));
            assertEquals(2, rows.size());
        }
    }

    @Test void reproducesRNormalsAndContinuesFromSavedState() throws Exception {
        Path list = scoreList();
        assertEquals(0, run("one", list, "0.5", "--seed", "1", "--score-column", "SCORE1_AVG"));
        assertEquals(-0.6264538107423324, field("one", 1, 4), 1e-13);
        Path state = directory.resolve("one/rng-state.tsv");
        assertEquals(626, Files.readAllLines(state).size());
        assertEquals(0, run("two", list, "0.5", "--rng-state", state.toString()));
        assertEquals(1.5952808021377916, field("two", 1, 4), 1e-13);
        assertEquals(0, run("nonoise", list, "1", "--rng-state", state.toString()));
        assertEquals(0, field("nonoise", 2, 4), 0);
        assertEquals(Files.readAllLines(state), Files.readAllLines(directory.resolve("nonoise/rng-state.tsv")));
    }

    @Test void diagnosesSampleMismatchAndMissingInputs() throws Exception {
        Path list = scoreList();
        Path second = directory.resolve("b.sscore");
        Files.writeString(second, Files.readString(second).replace("0 B 4", "0 C 4"));
        assertEquals(2, run("misaligned", list, "0.5", "--seed", "12"));
        assertFalse(Files.exists(directory.resolve("misaligned/traits.tsv")));
        assertTrue(Files.readString(directory.resolve("misaligned/WARNINGS.md")).contains("sample order"));
        Files.delete(second);
        assertEquals(3, run("missing", list, "0.5", "--seed", "12"));
        assertFalse(Files.exists(directory.resolve("missing/train.tsv")));
    }
}
