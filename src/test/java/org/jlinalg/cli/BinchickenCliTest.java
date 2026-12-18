/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BinchickenCliTest {
    @TempDir Path dir;
    private static final String PROFILE = "gene\tsample\tsequence\tnum_hits\tcoverage\ttaxonomy\tfound_in\n";
    private static final String CLUSTER = "samples\tlength\ttotal_targets\ttotal_size\trecover_samples\tcoassembly";

    private static String row(String gene, String sample, String key, double coverage) {
        return gene + "\t" + sample + "\t" + key + "\t1\t" + coverage + "\tRoot\t\n";
    }

    private void inputs(String samples, String rows) throws IOException {
        Files.writeString(dir.resolve("sizes.csv"), samples);
        Files.writeString(dir.resolve("profiles.tsv"), PROFILE + rows);
    }

    private String run(int expected, String name, String... options) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("neighbors", "--input", dir.resolve("profiles.tsv").toString(),
                "--samples", dir.resolve("sizes.csv").toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var errors = new ByteArrayOutputStream();
        try (var stdout = new PrintStream(new ByteArrayOutputStream(), true, UTF_8);
             var stderr = new PrintStream(errors, true, UTF_8)) {
            int code = BinchickenCli.run(args.toArray(String[]::new), stdout, stderr);
            assertEquals(expected, code, errors.toString(UTF_8));
        }
        String message = errors.toString(UTF_8);
        if (expected == 0) {
            for (String file : List.of("elusive_clusters.tsv", "summary.tsv", "ties.tsv", "WARNINGS.md"))
                assertTrue(Files.isRegularFile(out.resolve(file)), file);
        } else {
            assertTrue(message.contains(expected == 3 ? "WARNING" : "ERROR"), message);
            assertFalse(Files.exists(out), "Skipped or failed analysis published a result directory");
        }
        return message;
    }

    private void clusters(String name, String... rows) throws IOException {
        var expected = new ArrayList<>(List.of(CLUSTER));
        expected.addAll(List.of(rows));
        assertEquals(expected, Files.readAllLines(dir.resolve(name).resolve("elusive_clusters.tsv")));
    }

    @Test void strictThresholdUsesMaximaPerSampleAndCountsDistinctPairsOfKeys() throws IOException {
        // Two different genes share a feature label. Repeated rows do not add coverage or votes.
        inputs("B,200\nA,100\n",
                row("g1", "A", "feature1", 2) + row("g1", "A", "feature1", 8)
                + row("g1", "A", "feature1", 7) + row("g1", "B", "feature1", 3)
                + row("g2", "A", "feature1", 4.25) + row("g2", "B", "feature1", 6)
                + row("g1", "A", "feature2", 4) + row("g1", "A", "feature2", 4)
                + row("g1", "B", "feature2", 6) + row("g1", "B", "feature3", 100));
        run(0, "default");
        clusters("default", "A\t1\t2\t100\tA,B\tcoassembly_0", "B\t1\t2\t200\tA,B\tcoassembly_1");
        run(0, "lower", "--min-sequence-coverage", "9");
        clusters("lower", "A\t1\t3\t100\tA,B\tcoassembly_0", "B\t1\t3\t200\tA,B\tcoassembly_1");
        run(0, "higher", "--min-sequence-coverage", "11");
        clusters("higher");
    }

    @Test void aThirdSampleCanQualifyBothSidesOfAnOtherwiseWeakPair() throws IOException {
        inputs("C,10\nB,10\nA,10\n",
                row("g1", "B", "feature1", 2) + row("g1", "C", "feature1", 9)
                + row("g1", "A", "feature1", 2));
        run(0, "bridge");
        clusters("bridge", "A\t1\t1\t10\tA,B,C\tcoassembly_0", "B\t1\t1\t10\tA,B,C\tcoassembly_1",
                "C\t1\t1\t10\tA,B,C\tcoassembly_2");
    }

    @Test void rawIntersectionBeatsNormalizedSimilarityAndHighCoverage() throws IOException {
        // A shares two keys with Z and one with B. Z has many additional keys shared only with D.
        var rows = new StringBuilder();
        for (String feature : List.of("f1", "f2"))
            rows.append(row("g", "A", feature, 6)).append(row("g", "Z", feature, 6));
        rows.append(row("g", "B", "f1", 500));
        for (int i = 3; i <= 8; i++)
            rows.append(row("g", "Z", "f" + i, 7)).append(row("g", "D", "f" + i, 7));
        inputs("A,123\nB,100\nD,555\nZ,700\n", rows.toString());
        Path focus = Files.writeString(dir.resolve("focus.txt"), "A\n");
        run(0, "restricted", "--max-recovery-samples", "2", "--coassembly-samples-list", focus.toString());
        clusters("restricted", "A\t1\t2\t123\tA,Z\tcoassembly_0");
        run(0, "all", "--coassembly-samples-list", focus.toString());
        clusters("all", "A\t1\t2\t123\tA,B,Z\tcoassembly_0");
    }

    @Test void exactNamesTakePrecedenceOverSuffixRemoval() throws IOException {
        inputs("P,20\nP.1,30\nQ,15\nR,10\n",
                row("g1", "P.1", "f1", 9) + row("g1", "Q_R1", "f1", 2)
                + row("g1", "P_1", "f2", 6) + row("g1", "R.R1", "f2", 5));
        run(0, "suffix");
        clusters("suffix", "R\t1\t1\t10\tP,R\tcoassembly_0", "Q\t1\t1\t15\tP.1,Q\tcoassembly_1",
                "P\t1\t1\t20\tP,R\tcoassembly_2", "P.1\t1\t1\t30\tP.1,Q\tcoassembly_3");
    }

    @Test void selfIsGuaranteedAndCutoffTiesAreVisibleAndDeterministic() throws IOException {
        inputs("Z,15\nB,10\nA,10\n", row("g", "Z", "f", 6) + row("g", "B", "f", 6)
                + row("g", "A", "f", 6));
        String message = run(0, "tie", "--max-recovery-samples", "2");
        assertTrue(message.contains("WARNING"), message);
        assertTrue(Files.readAllLines(dir.resolve("tie/ties.tsv")).size() > 1);
        clusters("tie", "A\t1\t1\t10\tA,B\tcoassembly_0", "B\t1\t1\t10\tA,B\tcoassembly_1",
                "Z\t1\t1\t15\tA,Z\tcoassembly_2");
        run(0, "self", "--max-recovery-samples", "1");
        clusters("self", "A\t1\t1\t10\tA\tcoassembly_0", "B\t1\t1\t10\tB\tcoassembly_1",
                "Z\t1\t1\t15\tZ\tcoassembly_2");
    }

    @Test void defaultLimitIncludesTheFocalSampleAndAwardsNineOtherSlots() throws IOException {
        var sizes = new StringBuilder("Z,100\n");
        var rows = new StringBuilder();
        for (int i = 0; i < 10; i++) {
            sizes.append("S").append(i).append(",10\n");
            for (int j = 0; j <= i; j++) {
                String key = "f" + i + "_" + j;
                rows.append(row("g", "Z", key, 7)).append(row("g", "S" + i, key, 6));
            }
        }
        inputs(sizes.toString(), rows.toString());
        Path focus = Files.writeString(dir.resolve("focus.txt"), "Z\n");
        run(0, "cap", "--coassembly-samples-list", focus.toString());
        clusters("cap", "Z\t1\t55\t100\tS1,S2,S3,S4,S5,S6,S7,S8,S9,Z\tcoassembly_0");
    }

    @Test void missingProfilesWarnAndDoNotMakeFalseSingletons() throws IOException {
        inputs("A,10\nB,20\nC,30\n", row("g", "A", "f", 6) + row("g", "B", "f", 6));
        String warning = run(0, "partial");
        assertTrue(warning.contains("WARNING"), warning);
        clusters("partial", "A\t1\t1\t10\tA,B\tcoassembly_0", "B\t1\t1\t20\tA,B\tcoassembly_1");
        inputs("A,10\nB,20\n", "");
        assertTrue(run(0, "empty").contains("WARNING"));
        clusters("empty");
    }

    @Test void malformedTablesAndInvalidOptionsFailAtomically() throws IOException {
        inputs("A,100\nB,101\n", row("g1", "A", "f", 6) + row("g1", "B", "f", 6));
        run(2, "zero", "--max-recovery-samples", "0");
        run(2, "unknown", "--unrecognized", "1");
        Files.writeString(dir.resolve("profiles.tsv"), PROFILE + "g1\tA\tf\t1\tinvalid\tRoot\t\n");
        run(2, "badCoverage");
        inputs("A,100\nA,200\n", row("g1", "A", "f", 5));
        run(2, "duplicateSample");
        inputs("A,not-a-size\n", row("g1", "A", "f", 5));
        run(2, "badSize");
    }

    @Test void missingInputSkipsAnalysisWithoutPublishingResults() throws IOException {
        Files.writeString(dir.resolve("sizes.csv"), "A,100\n");
        run(3, "missing");
    }
}
