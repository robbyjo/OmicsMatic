/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class DipcallCliTest {
    @TempDir Path tmp;

    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\n";
    private static final String CALL = "chr22\t100\t.\tC\tT\t.\tPASS\t.\tGT:AD\t1|0:17,22\n";
    private static final String COVERED = "chr22\t0\t100\n";
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> messages = new ArrayList<>();
    private final ByteArrayOutputStream output = new ByteArrayOutputStream();
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();

    private int invoke(String... args) {
        output.reset();
        error.reset();
        try (var out = new PrintStream(output, true, StandardCharsets.UTF_8);
             var err = new PrintStream(error, true, StandardCharsets.UTF_8)) {
            return DipcallCli.run(args, out, err);
        }
    }

    private String[] arguments(boolean repeat) throws IOException {
        Path ref = Files.writeString(tmp.resolve("ref.fa"), ">chr22\nACGT\n");
        Path pat = Files.writeString(tmp.resolve("first.fa"), ">first\nACTT\n");
        Path mat = Files.writeString(tmp.resolve("second.fa"), ">second\nACGT\n");
        return new String[] {"--reference", ref.toString(), "--paternal", pat.toString(),
                "--maternal", (repeat ? pat : mat).toString(), "--kit", tmp.resolve("dipcall.kit").toString(),
                "--out", tmp.resolve("result").toString()};
    }

    private void refusal(boolean repeat, int code, String status, String marker, String advice) throws IOException {
        assertEquals(code, invoke(arguments(repeat)), () -> error.toString(StandardCharsets.UTF_8));
        Path result = tmp.resolve("result");
        String warnings = Files.readString(result.resolve("WARNINGS.md"));
        String json = Files.readString(result.resolve("analysis-status.json"));
        assertTrue(error.toString(StandardCharsets.UTF_8).contains(marker));
        assertTrue(warnings.contains(marker));
        assertTrue(warnings.contains(advice), warnings);
        assertTrue(json.contains("\"status\":\"" + status + "\""), json);
        assertTrue(json.contains("\"exit_code\":" + code), json);
        assertFalse(Files.exists(result.resolve("calls.dip.bed")));
        assertFalse(Files.exists(result.resolve("calls.dip.vcf.gz")));
    }

    @Test void helpExplainsHaplotypeOrderAndPrerequisites() {
        assertEquals(0, invoke("--help"));
        String text = output.toString(StandardCharsets.UTF_8);
        assertTrue(text.contains("--kit"));
        assertTrue(text.contains("--paternal"));
        assertTrue(text.contains("--maternal"));
        assertTrue(text.contains("autosomes"));
        assertTrue(text.contains("SKIP3"));
        assertTrue(text.contains("FAIL2"));
        assertEquals(0, error.size());
    }

    @Test void missingKitSkipsBeforeLaunchingAnything() throws IOException {
        refusal(false, 3, "skipped", "SKIP3", "--kit");
    }

    @Test void incompleteKitFailsEvenWithoutLinux() throws IOException {
        Path kit = Files.createDirectory(tmp.resolve("dipcall.kit"));
        Files.writeString(kit.resolve("run-dipcall"), "not a release");
        refusal(false, 2, "failed", "FAIL2", "kit");
    }

    @Test void repeatedHaplotypeIsRejectedBeforeRuntimeAdmission() throws IOException {
        refusal(true, 2, "failed", "FAIL2", "separate files");
    }

    @Test void existingOutputSurvivesRefusalByteForByte() throws IOException {
        Path result = Files.createDirectory(tmp.resolve("result"));
        byte[] marker = {0, 1, -1, 127};
        Path previous = Files.write(result.resolve("calls.dip.vcf.gz"), marker);
        assertEquals(2, invoke(arguments(false)));
        assertTrue(error.toString(StandardCharsets.UTF_8).contains("FAIL2"));
        assertArrayEquals(marker, Files.readAllBytes(previous));
        try (var files = Files.list(result)) {
            assertEquals(List.of(previous), files.toList());
        }
    }

    @Test void acceptsBothHumanAutosomeNamingStyles() throws IOException {
        for (String prefix : List.of("", "chr")) {
            var text = new StringBuilder();
            for (int i = 1; i <= 22; i++)
                text.append('>').append(prefix).append(i).append(" description\nACGTN\nacgtn\n");
            Path path = Files.writeString(tmp.resolve("human.fa"), text);
            assertDoesNotThrow(() -> DipcallCli.checkFasta(path, "reference"));
        }
    }

    @Test void acceptsAssemblyContigIdentifiersForHaplotypes() throws IOException {
        Path path = Files.writeString(tmp.resolve("assembly.fa"), ">unitig_1\nAN\n>unitig_2\ncg\n");
        assertDoesNotThrow(() -> DipcallCli.checkFasta(path, "paternal"));
        assertDoesNotThrow(() -> DipcallCli.checkFasta(path, "maternal"));
    }

    @Test void refusesSexChromosomesAndOtherNonAutosomalReferences() throws IOException {
        for (String name : List.of("X", "Y", "chrX", "chrY", "chrM", "MT", "0", "chr23", "chr1_alt")) {
            Path path = Files.writeString(tmp.resolve("bad.fa"), ">chr1\nAC\n>" + name + "\nAC\n");
            assertThrows(IllegalArgumentException.class, () -> DipcallCli.checkFasta(path, "reference"), name);
        }
    }

    @Test void rejectsMissingBasesDuplicateNamesAndInvalidFasta() throws IOException {
        for (String bad : List.of("", "ACGT\n", ">\nAC\n", ">a\n", ">a\n>b\nC\n",
                ">a\nAC\n>b\n", ">a first\nAC\n>a second\nT\n", ">a\nAC\n\nTG\n", ">a\nAC-T\n")) {
            Path path = Files.writeString(tmp.resolve("bad.fa"), bad);
            assertThrows(IllegalArgumentException.class, () -> DipcallCli.checkFasta(path, "paternal"), bad);
        }
    }

    private void inspect(String intervals, String contents) throws IOException {
        Path fai = Files.writeString(tmp.resolve("ref.fa.fai"), "chr22\t100\t7\t50\t51\n");
        Path bed = Files.writeString(tmp.resolve("calls.dip.bed"), intervals);
        Path vcf = tmp.resolve("calls.dip.vcf.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(vcf))) {
            gzip.write(contents.getBytes(StandardCharsets.UTF_8));
        }
        DipcallCli.inspect(fai, bed, vcf, manifest, messages);
    }

    @Test void emptyVcfWithCoverageIsAnExplicitNoResult() throws IOException {
        inspect(COVERED, HEADER);
        assertEquals(1L, manifest.get("diploid_intervals"));
        assertEquals(100L, manifest.get("diploid_bases"));
        assertEquals(0L, manifest.get("vcf_records"));
        assertTrue(messages.stream().anyMatch(m -> m.contains("NO_RESULT")));
    }

    @Test void acceptsAdjacentIntervalsAndFinalOneBasedVariant() throws IOException {
        inspect("chr22\t0\t40\nchr22\t40\t100\n", HEADER + CALL);
        assertEquals(2L, manifest.get("diploid_intervals"));
        assertEquals(100L, manifest.get("diploid_bases"));
        assertEquals(1L, manifest.get("vcf_records"));
        assertTrue(messages.stream().noneMatch(m -> m.contains("NO_RESULT")));
    }

    @Test void refusesAbsentCoverageEvenWithVariant() {
        assertThrows(IllegalArgumentException.class, () -> inspect("", HEADER + CALL));
        assertTrue(manifest.isEmpty());
    }

    @Test void rejectsOverlappingIntervals() {
        assertThrows(IllegalArgumentException.class,
                () -> inspect("chr22\t0\t50\nchr22\t49\t90\n", HEADER));
        assertTrue(manifest.isEmpty());
    }

    @Test void rejectsBedOutsideReferenceDictionary() {
        for (String bad : List.of("chr21\t0\t100\n", "chr22\t-1\t90\n", "chr22\t10\t10\n", "chr22\t0\t101\n"))
            assertThrows(IllegalArgumentException.class, () -> inspect(bad, HEADER), bad);
        assertTrue(manifest.isEmpty());
    }

    @Test void rejectsVcfOutsideReferenceDictionary() {
        for (String bad : List.of(CALL.replace("chr22", "chr21"), CALL.replace("100", "101"), CALL.replace("100", "0")))
            assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, HEADER + bad), bad);
        assertTrue(manifest.isEmpty());
    }

    @Test void requiresVcfColumnHeaderEvenForEmptyResult() {
        assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, "##fileformat=VCFv4.2\n"));
        assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, CALL));
        assertTrue(manifest.isEmpty());
    }

    @Test void missingGeneratedFileFailsInsteadOfSkipping() {
        Path absent = tmp.resolve("absent.dip.bed");
        IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
                () -> DipcallCli.inspect(absent,absent,absent,manifest,messages));
        assertTrue(error.getMessage().contains("Missing generated"));
    }

    @Test void rejectsMissingOrExtraVcfSample() {
        for (String name : List.of("", "A\tB"))
            assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, HEADER.replace("CONTROL",name)));
    }

    @Test void rejectsUnphasedOrInvalidGenotypesAndOverhangingRef() {
        for (String gt : List.of("BAD", "0/1", "1|2", "1|", "1|0|1"))
            assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, HEADER + CALL.replace("1|0",gt)));
        assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, HEADER + CALL.replace("\tC\t","\tCC\t")));
        assertTrue(manifest.isEmpty());
    }

    @Test void retainsFlaggedMissingHaplotype() throws IOException {
        inspect(COVERED, HEADER + CALL.replace("1|0",".|1").replace("PASS","GAP1"));
        assertEquals(1L,manifest.get("vcf_records"));
    }

    @Test void rejectsMalformedVcfRowsAfterValidCall() {
        for (String bad : List.of(CALL.replace("GT:AD", "DP:AD"), CALL.replace("\tC\tT", "\tC\t"),
                CALL.replace("1|0:17,22", ""), CALL.stripTrailing() + "\textra\n"))
            assertThrows(IllegalArgumentException.class, () -> inspect(COVERED, HEADER + CALL + bad), bad);
        assertTrue(manifest.isEmpty());
    }
}
