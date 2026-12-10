/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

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

class Bowtie1InspectTest {
    @TempDir Path dir;
    private static final String FIXTURE = "/org/jlinalg/cli/bowtie1-index/";

    void member(String source, String dest) throws IOException {
        try (var resource = getClass().getResourceAsStream(FIXTURE + source)) {
            assertNotNull(resource, source);
            Files.copy(resource, dir.resolve(dest));
        }
    }

    void install(String mode, boolean big) throws IOException {
        String suffix = mode.equals("small") ? ".ebwt" : ".ebwtl";
        for (int i : List.of(1,3,4)) {
            String name = "ref." + i + suffix;
            member((big && i == 3 ? "big" : mode) + "-" + name, name);
        }
    }

    int run(String output, String... args) {
        var options = new ArrayList<>(List.of("--index", dir.resolve("ref").toString(), "--out", dir.resolve(output).toString()));
        options.addAll(List.of(args));
        var bytes = new ByteArrayOutputStream();
        return Bowtie1Inspect.run(options.toArray(String[]::new), new PrintStream(bytes), new PrintStream(bytes));
    }

    @Test void smallFullNamesAcrossShortSummariesAndOmittedReferenceRecords() throws Exception {
        install("small", false);
        assertEquals(0, run("names", "--format", "names"));
        assertEquals("abc def\nnext atgc other\n", Files.readString(dir.resolve("names/names.txt")));
        assertEquals(0, run("summary", "--format", "summary"));
        assertEquals("SA-Sample\t1 in 32\nFTab-Chars\t3\nSequence-1\tabc def\t9\nSequence-2\tnext atgc other\t7\n",
                Files.readString(dir.resolve("summary/summary.tsv")));
        assertEquals(0, run("wrapped", "--format", "fasta", "--across", "3"));
        assertEquals(">abc def\nNAA\nCTN\nNNN\n>next atgc other\nCGT\nTNG\nN\n", Files.readString(dir.resolve("wrapped/reference.fa")));
    }

    @Test void forcedLargeAndMixedEndianRecordsDecodeTheSameReference() throws Exception {
        install("large", false);
        assertEquals(0, run("auto"));
        install("small", true);
        assertEquals(0, run("big"));
        assertEquals(0, run("large", "--large-index"));
        for (String out : List.of("auto","big","large")) {
            assertEquals(">abc def\nNAACTNNNN\n>next atgc other\nCGTTNGN\n", Files.readString(dir.resolve(out+"/reference.fa")));
        }
    }

    @Test void metadataRequiresOnlyPrimaryAndFastaReportsAbsentPackedReference() throws Exception {
        member("small-ref.1.ebwt", "ref.1.ebwt");
        assertEquals(0, run("sum", "--format", "summary"));
        assertEquals(3, run("no-fasta"));
        assertTrue(Files.readString(dir.resolve("no-fasta/WARNINGS.md")).contains(".3.ebwt"));
        assertFalse(Files.exists(dir.resolve("no-fasta/reference.fa")));
    }

    @Test void reportsLegacyColorspaceIndexWithAnExplicitRecoveryRoute() throws Exception {
        install("small", false);
        Path path = dir.resolve("ref.1.ebwt");
        byte[] bytes = Files.readAllBytes(path);
        java.nio.ByteBuffer.wrap(bytes).order(java.nio.ByteOrder.LITTLE_ENDIAN).putInt(24, -3);
        Files.write(path, bytes);
        assertEquals(2, run("colors"));
        assertTrue(Files.readString(dir.resolve("colors/WARNINGS.md")).contains("colorspace"));
        assertFalse(Files.exists(dir.resolve("colors/reference.fa")));
    }

    @Test void truncatedRunTableAndInconsistentPackedSizeDoNotPublishPartialSequences() throws Exception {
        install("small", false);
        var file = dir.resolve("ref.3.ebwt");
        byte[] data = Files.readAllBytes(file);
        Files.write(file, java.util.Arrays.copyOf(data, data.length-1));
        assertEquals(2, run("bad-records"));
        assertFalse(Files.exists(dir.resolve("bad-records/reference.fa")));
        Files.write(file,data);
        Files.write(dir.resolve("ref.4.ebwt"),new byte[]{0});
        assertEquals(2, run("bad-packed"));
        assertTrue(Files.readString(dir.resolve("bad-packed/WARNINGS.md")).contains(".4"));
    }
}
