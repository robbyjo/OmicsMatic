/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OncoScoreNoveltyTest {
    @TempDir Path dir;
    private static final String HEADER = "gene\ttriples\tOncoScore\tOncoScoreCRC";

    private int classify(Path in, Path out) {
        return OncoScoreNovelty.run(new String[]{"novelty", "--input", in.toString(), "--out", out.toString()},
                System.out, System.err);
    }

    @Test void strictThresholdsAndMissingContextsRetainTheirOwnDenominators() throws Exception {
        Path in = dir.resolve("scores.tsv");
        Files.write(in, List.of(HEADER, "A\t9\t21.08999999999999999\t21.090000",
                "B\t10\t0\t0", "C\tnot found\tNA\tNA", "D\t0\tNA\t0"));
        Path out = dir.resolve("summary");
        assertEquals(0, classify(in, out));
        assertEquals(List.of("gene\ttriples\tOncoScore\tOncoScoreCRC\tpotential_novel_cancer\tpotential_novel_crc",
                "A\t9\t21.08999999999999999\t21.090000\t1\t0", "B\t10\t0\t0\t0\t0",
                "C\tnot found\tNA\tNA\tNA\tNA", "D\t0\tNA\t0\tNA\t1"),
                Files.readAllLines(out.resolve("novelty.tsv")));
        assertEquals(List.of("context\tgenes\tassessed\tpotential_novel\tunassessed",
                "OncoScore\t4\t2\t1\t2", "OncoScoreCRC\t4\t3\t1\t1"), Files.readAllLines(out.resolve("summary.tsv")));
    }

    @Test void invalidCountsScoresAndRepeatedIdentifiersFail() throws Exception {
        List<List<String>> cases = List.of(List.of("A\t-1\t0\t0"), List.of("A\t1.5\t0\t0"),
                List.of("A\t1\t101\t0"), List.of("A\t1\t0\tNaN"), List.of("A\t1\t0\t0", "A\t2\t1\t1"));
        for (int i = 0; i < cases.size(); i++) {
            Path in = dir.resolve("bad" + i + ".tsv");
            Files.writeString(in, HEADER + "\n" + String.join("\n", cases.get(i)) + "\n");
            assertEquals(2, classify(in, dir.resolve("failure" + i)));
        }
    }
}
