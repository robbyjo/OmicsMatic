/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MoscoverNativeCliTest {
    @TempDir Path dir;

    private int run(String... args) {
        try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
            return MoscoverNativeCli.run(args, quiet, quiet);
        }
    }

    private Path file(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content);
    }

    private Path normalize(String dest, String groups, String coverage) throws IOException {
        Path g = file(dest + ".groups.bed", groups);
        Path bed = dir.resolve(dest + ".regions.bed.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(bed))) {
            gz.write(coverage.getBytes(StandardCharsets.UTF_8));
        }
        Path out = dir.resolve(dest);
        assertEquals(0, run("normalize", "--id", "0007", "--groups", g.toString(),
                "--regions", bed.toString(), "--out", out.toString()));
        return out;
    }

    @Test void pairedGroupsJoinByAllThreeCoordinatesAndPreserveDuplicateWeights() throws IOException {
        String groups = "chr1\t0\t9\t0\t01\nchr1\t0\t9\t0\t1\nchr1\t10\t20\t0\t1\n"
                + "chrY\t0\t3\t1\t1\nchrY\t0\t3\t1\t1\nchrY\t5\t8\t1\t1\nchrY\t9\t12\t1\t2\n";
        String coverage = "chrY\t0\t3\t4\nchr1\t10\t20\t20\nchrY\t5\t8\t10\n"
                + "chr1\t0\t9\t10\nchr1\t0\t9\t6\nchrY\t5\t9\t99\n";
        Path result = normalize("duplicates", groups, coverage);
        assertEquals(List.of("id\tchrY_norm","0007\t0.4"), Files.readAllLines(result.resolve("score.tsv")));
        assertTrue(Files.readAllLines(result.resolve("groups.tsv")).contains("1\t5\t10.0"));
        assertEquals(4, Files.readAllLines(result.resolve("targets.tsv")).size());
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("1 region rows and 1 group rows"));
    }

    @Test void zeroDenominatorsAndMissingControlGroupsRetainSourceMedianSemantics() throws IOException {
        String groups = "chr1\t0\t1\t0\tA\nchrY\t0\t1\t1\tA\nchrY\t2\t3\t1\tB\n";
        String cov = "chr1 0 1 0\nchrY 0 1 3\n";
        var inf = normalize("infinite", groups, cov);
        assertEquals("0007\tInf", Files.readAllLines(inf.resolve("score.tsv")).get(1));
        var missing = normalize("missing", groups, cov + "chrY 2 3 5\n");
        assertEquals("0007\tNA", Files.readAllLines(missing.resolve("score.tsv")).get(1));
        var empty = normalize("empty", groups, "chr1 0 1 0\n");
        assertTrue(Files.readString(empty.resolve("WARNINGS.md")).contains("No matched chrY targets"));
    }

    @Test void numeratorUsesLiteralChromosomeAndDenominatorUsesFlag() throws IOException {
        String gs = "chrY\t0\t2\t0\t1\nY\t0\t2\t1\t1\n";
        var output = normalize("flags", gs, "Y 0 2 19\nchrY 0 2 3\n");
        assertEquals("0007\t1.0", Files.readAllLines(output.resolve("score.tsv")).get(1));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("inconsistent with chromosome"));
    }

    @Test void cohortCallsAndTwoFractionsAreIndependentlyLabeled() throws IOException {
        var input = file("raw", "id\tchrY_norm\na\t0\nb\t0.5\nc\t0.75\nd\t0.75\ne\t1\n");
        var out = dir.resolve("cohort");
        assertEquals(0, run("estimate", "--scores", input.toString(), "--out", out.toString()));
        var rows = Files.readAllLines(out.resolve("estimates.tsv"));
        assertEquals("a\t0.0\t-0.25\t1\t-0.25\t1.0", rows.get(1));
        assertEquals("b\t0.5\t0.25\t0\t0.25\t0.5", rows.get(2));
        assertEquals("c\t0.75\t0.5\t0\t0.0\t0.0", rows.get(3));
        assertEquals("5\t0.75\t0.25\t0.5\t0.25\t-0.125", Files.readAllLines(out.resolve("cohort.tsv")).get(1));
    }

    @Test void thresholdEqualityAndUnusableInputAreHandledExplicitly() throws IOException {
        var input = file("equal.tsv", "id\tchrY_norm\na\t0\nb\t.75\nc\t.75\nd\t1.25\ne\t1.25\n");
        var out = dir.resolve("strict");
        assertEquals(0, run("estimate", "--scores", input.toString(), "--out", out.toString()));
        assertEquals("0", Files.readAllLines(out.resolve("estimates.tsv")).get(1).split("\t")[3]);
        var repeated = file("repeated.tsv", "id\tchrY_norm\na\t1\na\t1\nb\t0\n");
        var repeatOut = dir.resolve("repeated");
        assertEquals(0, run("estimate", "--scores", repeated.toString(), "--out", repeatOut.toString()));
        assertEquals(4, Files.readAllLines(repeatOut.resolve("estimates.tsv")).size());
        assertTrue(Files.readString(repeatOut.resolve("WARNINGS.md")).contains("1 repeated sample ID"));
        var bad = file("missing.tsv", "id\tchrY_norm\na\tNA\n");
        assertEquals(2, run("estimate", "--scores", bad.toString(), "--out", dir.resolve("bad").toString()));
        assertFalse(Files.exists(dir.resolve("bad/estimates.tsv")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("complete scores"));
    }
}
