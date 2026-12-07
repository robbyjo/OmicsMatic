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
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MegaHitCliTest {
    @TempDir Path temp;

    @Test void pinsHistoricalReportedVersionToOnlyItsAuthorizedBundle() throws Exception {
        var old = MegaHitOriginal.release("1.1.4");
        assertEquals("MEGAHIT v1.1.3", old.banner());
        assertEquals(4, old.programs().size());
        assertThrows(IOException.class, () -> MegaHitOriginal.release("1.1.3"));
        assertEquals("MEGAHIT v1.2.9", MegaHitOriginal.release("1.2.9").banner());
    }

    @Test void retainsDefaultsAndOriginalSortedKListRules() throws Exception {
        assertTrue(MegaHitOriginal.originalSettings(Map.of()).isEmpty());
        var args = MegaHitOriginal.originalSettings(Map.of("k-list", "127,99,71,43,27",
                "memory", "0.7", "threads", "10", "min-contig-len", "1000"));
        assertTrue(args.containsAll(List.of("27,43,71,99,127", "-m", "0.7", "-t", "10", "--min-contig-len", "1000")));
        for (String bad : List.of("13,21", "21,53", "22", "257"))
            assertThrows(IOException.class, () -> MegaHitOriginal.originalSettings(Map.of("k-list",bad)));
        assertThrows(IOException.class, () -> MegaHitOriginal.originalSettings(Map.of("memory","0")));
    }

    @Test void combinesIndependentLibrariesAndChecksCompleteCompressedInputs() throws Exception {
        Path first = Files.writeString(temp.resolve("lane 1.fa"), ">one comment\nAC\nGT\n>two\nTTAA\n");
        Path second = temp.resolve("compressed storage");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(second))) {
            gzip.write(Files.readAllBytes(first));
        }
        Path sheet = Files.writeString(temp.resolve("lib.tsv"), "type\tread1\tread2\npaired\tlane 1.fa\tcompressed storage\ninterleaved\tlane 1.fa\t\n");
        var libraries = MegaHitLibraries.read(Map.of("libraries", sheet.toString(), "single", first.toString()));
        assertEquals(3, libraries.libraries.size());
        assertEquals(2, libraries.files.size());
        assertEquals(".gz", libraries.files.get(second).compression());
        assertEquals(2, libraries.files.get(second).reads());
        assertEquals(8, libraries.files.get(second).bases());
        libraries.verifyUnchanged();
        Files.writeString(first, ">different\nAC\n");
        assertThrows(IOException.class, libraries::verifyUnchanged);
    }

    @Test void rejectsUnbalancedOrIncompleteLibrariesBeforeExecution() throws Exception {
        Path one = Files.writeString(temp.resolve("one.fa"), ">a\nACGT\n");
        Path two = Files.writeString(temp.resolve("two.fa"), ">a1\nACGT\n>a2\nGCTA\n");
        Path truncated = Files.writeString(temp.resolve("bad.fq"), "@a\nACGT\n+\n!!!\n");
        assertThrows(IOException.class, () -> MegaHitLibraries.read(Map.of("interleaved", one.toString())));
        assertThrows(IOException.class, () -> MegaHitLibraries.read(Map.of("reads1", one.toString(), "reads2", two.toString())));
        assertThrows(IOException.class, () -> MegaHitLibraries.read(Map.of("single", truncated.toString())));
        assertThrows(IllegalArgumentException.class, () -> MegaHitLibraries.read(Map.of("reads1", one.toString())));
        Path bad = Files.writeString(temp.resolve("wrong.tsv"), "type\tread1\tread2\npaired\tone.fa\t\n");
        assertThrows(IOException.class, () -> MegaHitLibraries.read(Map.of("libraries", bad.toString())));
    }

    private void logs(String stats) throws IOException {
        Files.writeString(temp.resolve("log"), "MEGAHIT v1.2.9\n" + stats + "\nALL DONE. Time elapsed: 0.2 seconds\n");
        Files.writeString(temp.resolve("options.json"), "{}");
    }

    @Test void postflightChecksActualFastaAgainstAllFourSourceNumbers() throws Exception {
        var release = MegaHitOriginal.release("1.2.9");
        logs("2 contigs, total 10 bp, min 4 bp, max 6 bp, avg 5 bp, N50 6 bp");
        Files.writeString(temp.resolve("final.contigs.fa"), ">k21_1 flag=1 multi=1.000 len=6\nACGTAC\n>k21_2 flag=1 multi=1.000 len=4\nGGTA\n");
        var verified = MegaHitOriginal.inspectAssembly(temp, release, 4, new ArrayList<>());
        assertEquals(10L, verified.get("bases"));
        assertThrows(IOException.class, () -> MegaHitOriginal.inspectAssembly(temp, release, 5, new ArrayList<>()));
        logs("2 contigs, total 11 bp, min 4 bp, max 6 bp, avg 5 bp, N50 6 bp");
        assertThrows(IOException.class, () -> MegaHitOriginal.inspectAssembly(temp, release, 4, new ArrayList<>()));
    }

    @Test void distinguishesGenuineZeroFromMissingOutput() throws Exception {
        var release = MegaHitOriginal.release("1.2.9");
        logs("0 contigs, total 0 bp, min 0 bp, max 0 bp, avg 0 bp, N50 0 bp");
        var warnings = new ArrayList<String>();
        assertThrows(IOException.class, () -> MegaHitOriginal.inspectAssembly(temp, release, 200, warnings));
        Files.createFile(temp.resolve("final.contigs.fa"));
        assertEquals(0L, MegaHitOriginal.inspectAssembly(temp, release, 200, warnings).get("contigs"));
        assertTrue(warnings.get(0).contains("zero contigs"));
        Files.writeString(temp.resolve("log"), "MEGAHIT v1.2.9\n");
        assertThrows(IOException.class, () -> MegaHitOriginal.inspectAssembly(temp, release, 200, warnings));
    }

    @Test void transactionPreservesInputsAndDistinguishesUnavailableFromInvalid() throws Exception {
        Path input = Files.writeString(temp.resolve("reads.fa"), ">a\nACGTACGT\n");
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            for (String release : List.of("1.1.4", "1.2.9", "1.1.3")) {
                Path output = temp.resolve("out-" + release);
                String[] args = {"assemble-original", "--single", input.toString(), "--runtime-dir", temp.resolve("absent").toString(),
                        "--release", release, "--out", output.toString()};
                int code = MegaHitCli.run(args, sink, sink);
                assertEquals(release.equals("1.1.3") ? 2 : 3, code);
                assertTrue(Files.isRegularFile(output.resolve("analysis-status.json")));
                assertFalse(Files.exists(output.resolve("final.contigs.fa")));
                assertEquals(2, MegaHitCli.run(args, sink, sink));
            }
        }
        assertEquals(">a\nACGTACGT\n", Files.readString(input));
    }
}
