/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class PlinkMetaCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "CHROMOSOME POSITION MARKERNAME EA NEA BETA SE\n";
    private static final String STUDIES = "study\tfile\nFirst\tone\nSecond\ttwo.gz\n";
    private static final String A = "1 99 a A G .3 .1\n";
    private static final String B = "1 99 a G A -.1 .1\n";

    private void prepare(String first, String second) throws IOException {
        Files.writeString(tmp.resolve("studies.tsv"), STUDIES);
        Files.writeString(tmp.resolve("one"), first);
        try (var stream = new GZIPOutputStream(Files.newOutputStream(tmp.resolve("two.gz")))) {
            stream.write(second.getBytes(StandardCharsets.UTF_8));
        }
    }

    private String run(int expected, String profile, String... options) throws IOException {
        Path dir = tmp.resolve("results");
        var args = new ArrayList<>(List.of("--manifest", tmp.resolve("studies.tsv").toString(),
                "--out", dir.toString(), "--profile", profile, "--chunk-rows", "1"));
        args.addAll(List.of(options));
        var buf = new ByteArrayOutputStream();
        try (var log = new PrintStream(buf, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, PlinkMetaCli.run(args.toArray(String[]::new), log, log), buf.toString());
        }
        String output = buf.toString(StandardCharsets.UTF_8);
        assertTrue(read("analysis-status.json").contains("\"exit_code\":" + expected));
        assertFalse(Files.exists(dir.resolve("work")));
        if (expected != 0) {
            assertTrue(output.contains(expected == 3 ? "SKIP3" : "FAIL2"), output);
            assertFalse(Files.exists(dir.resolve("meta.tsv")));
            assertFalse(Files.exists(dir.resolve("issues.tsv")));
            assertTrue(read("WARNINGS.md").contains(expected == 3 ? "SKIP3" : "FAIL2"));
        }
        return output;
    }

    private String read(String name) throws IOException {
        return Files.readString(tmp.resolve("results").resolve(name));
    }

    @Test void honorsEffectAlleleAndStudyOrderWithGzip() throws IOException {
        prepare(HEADER + A + "2 90 private T A .6 .5\n", HEADER + B);
        run(0, "1.9.2", "--study", "true");
        var records = read("meta.tsv").lines().toList();
        assertEquals(2, records.size());
        String[] x = records.get(1).split("\t");
        assertArrayEquals(new String[]{"1","99","a","A","G","2"}, java.util.Arrays.copyOf(x, 6));
        assertEquals(.2, Double.parseDouble(x[8]), 1e-13);
        assertEquals(.2, Double.parseDouble(x[9]), 1e-13);
        assertEquals("0.3", x[12]);
        assertEquals("0.1", x[13]);
        assertEquals(.1 / Math.sqrt(2), Double.parseDouble(x[14]), 1e-13);
        assertEquals(.1, Double.parseDouble(x[15]), 1e-13);
        assertEquals(2, Double.parseDouble(x[18]), 1e-13);
        assertTrue(read("manifest.yaml").contains(FollowupSupport.hash(tmp.resolve("two.gz"))));
        assertTrue(read("manifest.yaml").contains("allele_swaps: 1"));
        assertTrue(read("manifest.yaml").contains("withheld_singletons: 1"));
    }

    @ParameterizedTest @ValueSource(strings={"1.90b6.21","1.9.0"})
    void historicalIdMatchWarnsAndConsumesInvalidFirstRow(String profile) throws IOException {
        prepare(HEADER + A + "1 40 b C G .4 .5\n",
                HEADER + B.replace("99", "100") + "1 40 b C G NA .2\n1 40 b G C .8 .2\n");
        assertTrue(run(0, profile, "--report-all", "true", "--study", "true").contains("POSITION_CONFLICT"));
        assertTrue(read("issues.tsv").contains("Second\t2\ta\t1\t100\tPOSITION_CONFLICT"));
        assertTrue(read("issues.tsv").contains("Second\t3\tb\t1\t40\tBAD_ES"));
        assertTrue(read("issues.tsv").contains("Second\t4\tb\t1\t40\tDUPLICATE"));
        assertTrue(read("meta.tsv").contains("1\t99\ta\tA\tG\t2\t"));
        assertTrue(read("meta.tsv").contains("\tNA\tNA\t0.4\tNA\t"));
    }

    @Test void mappedKeyAllowsRetryAfterInvalidOrIncompatibleObservation() throws IOException {
        prepare(HEADER + A + "1 40 b C G .4 .5\n",
                HEADER + B.replace("99", "100") + "1 40 b C G NA .2\n1 40 b G T .8 .2\n1 40 b G C .8 .2\n");
        run(0, "1.9.2", "--report-all", "true", "--study", "true");
        var lines = read("meta.tsv").lines().toList();
        assertEquals(4, lines.size());
        assertTrue(lines.get(1).contains("\t0.4\t-0.8\t"));
        assertTrue(lines.get(2).startsWith("1\t99\ta\tA\tG\t1\t"));
        assertTrue(lines.get(3).startsWith("1\t100\ta\tG\tA\t1\t"));
        assertTrue(read("issues.tsv").contains("ALLELE_MISMATCH"));
        assertFalse(read("issues.tsv").contains("DUPLICATE"));
    }

    @ParameterizedTest @ValueSource(strings={"or","logscale"})
    void reportsOddsRatios(String mode) throws IOException {
        boolean or = mode.equals("or");
        String header = "A2 A1 CHR BP SNP SE " + (or ? "OR" : "BETA") + "\n";
        prepare(header + "T C 1 2 x .2 " + (or ? 2 : Math.log(2)) + "\n",
                header + "C T 1 2 x .2 " + (or ? .5 : Math.log(.5)) + "\n");
        run(0, "1.9.2", "--layout", "plink", "--effect", mode, "--study", "true");
        assertTrue(read("meta.tsv").contains("\tOR\tOR(R)\t"));
        var x = read("meta.tsv").lines().toList().get(1).split("\t");
        for (int i : new int[]{8,9,12,13}) assertEquals(2, Double.parseDouble(x[i]), 1e-13);
    }

    @Test void missingFileSkips() throws IOException {
        prepare(HEADER + A, HEADER + B);
        Files.delete(tmp.resolve("two.gz"));
        assertTrue(run(3, "1.9.0").contains("two.gz"));
    }

    @Test void duplicateCohortFails() throws IOException {
        prepare(HEADER + A, HEADER + B);
        Files.writeString(tmp.resolve("studies.tsv"), STUDIES.replace("two.gz", "./one"));
        assertTrue(run(2, "1.9.2").contains("Repeated study"));
    }

    @Test void noUsableOverlapFails() throws IOException {
        prepare(HEADER + A, HEADER + B.replace("99", "100"));
        assertTrue(run(2, "1.9.2").contains("No reportable variants"));
    }

    @Test void zeroSeIn2020CannotPublishUndefinedResult() throws IOException {
        prepare(HEADER + A, HEADER + "1 99 a G A .1 0\n");
        assertTrue(run(2, "1.90b6.21").contains("Zero SE"));
    }

    @Test void invalidHeaderFails() throws IOException {
        prepare(HEADER + A, HEADER.replace("NEA", "EA") + B);
        assertTrue(run(2, "1.9.2").contains("unique columns"));
    }

    @Test void unsupportedProfileFails() throws IOException {
        assertTrue(run(2, "latest").contains("Choose --profile"));
    }
}
