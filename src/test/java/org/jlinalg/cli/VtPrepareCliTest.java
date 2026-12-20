/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class VtPrepareCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream output = new ByteArrayOutputStream();
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();
    private static final String FASTA = ">chr22\nACGTACGT\n";
    private static final String VCF = "##fileformat=VCFv4.2\n##contig=<ID=chr22,length=8>\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            + "chr22\t2\t.\tCG\tTA\t50\tPASS\t.\tGT\t0|1\n";

    private Path result() { return tmp.resolve("result"); }

    // No test should launch a child. Use the test JVM as a portable executable for admission checks.
    private static Path javaBinary() {
        return Path.of(System.getProperty("java.home"), "bin", File.separatorChar == '\\' ? "java.exe" : "java");
    }

    private List<String> arguments(String callSet, Path vt) throws IOException {
        Path ref = Files.writeString(tmp.resolve("reference.fa"), FASTA);
        Path input = Files.writeString(tmp.resolve("human calls.vcf"), VCF);
        String java = javaBinary().toString();
        return new ArrayList<>(List.of("--vt", vt.toString(),
                "--bcftools", java, "--tabix", java, "--reference", ref.toString(),
                "--input", input.toString(), "--call-set", callSet, "--out", result().toString()));
    }

    private void invoke(List<String> args, int code) {
        try (var out = new PrintStream(output, true, StandardCharsets.UTF_8);
             var err = new PrintStream(error, true, StandardCharsets.UTF_8)) {
            int actual = VtPrepareCli.run(args.toArray(String[]::new), out, err);
            String stderr = error.toString(StandardCharsets.UTF_8);
            assertEquals(code, actual, stderr);
            if (code != 0) assertTrue(stderr.contains(code == 3 ? "SKIP3" : "FAIL2"), stderr);
        }
    }

    private void noResults() {
        for (String name : List.of("prepared.vcf.gz", "prepared.vcf.gz.tbi", "prepared.vcf.gz.csi"))
            assertFalse(Files.exists(result().resolve(name)), name);
    }

    private String refusal(List<String> args, int code) throws IOException {
        invoke(args, code);
        String warnings = Files.readString(result().resolve("WARNINGS.md"));
        assertTrue(warnings.contains(code == 3 ? "SKIP3" : "FAIL2"), warnings);
        String status = Files.readString(result().resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"status\":\"" + (code == 3 ? "skipped" : "failed") + "\""), status);
        assertTrue(status.contains("\"exit_code\":" + code), status);
        noResults();
        return warnings;
    }

    @Test void helpShowsCallSetPolicyAndRequiredFiles() {
        invoke(List.of("--help"), 0);
        String text = output.toString(StandardCharsets.UTF_8).toLowerCase(Locale.ROOT);
        for (String term : List.of("vt-prepare", "--call-set", "1kgp", "--input", "--reference",
                "--vt", "--bcftools", "--tabix", "--out")) assertTrue(text.contains(term), term);
        assertEquals(0, error.size());
    }

    @Test void oneKgpIsSkippedByPolicyEvenWithoutInputsOrRuntimes() throws IOException {
        String warnings = refusal(List.of("--call-set", "1kgp", "--out", result().toString()), 3);
        assertTrue(warnings.toLowerCase(Locale.ROOT).contains("1kgp"), warnings);
    }

    @ParameterizedTest
    @CsvSource({"hprc,auto,1", "pangenie,aligned,86400", "locityper,simple,60", "other,auto,120"})
    void acceptedOptionsReachMissingRuntimeCheck(String callSet, String mode, String timeout) throws IOException {
        List<String> args = arguments(callSet, tmp.resolve("absent-vt"));
        args.addAll(List.of("--mode", mode, "--timeout", timeout));
        String warnings = refusal(args, 3);
        assertTrue(warnings.toLowerCase(Locale.ROOT).contains("vt"), warnings);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--unknown x", "--call-set locityper", "--input other.vcf", "--mode",
            "--mode invalid", "--timeout 0", "--timeout 86401", "--timeout 1.5"})
    void invalidOptionsFailBeforeMissingRuntime(String options) throws IOException {
        List<String> args = arguments("hprc", tmp.resolve("absent-vt"));
        args.addAll(List.of(options.split(" ")));
        invoke(args, 2);
        noResults();
    }

    @Test void missingCallSetIsNotInferredFromFilename() throws IOException {
        List<String> args = arguments("hprc", tmp.resolve("absent-vt"));
        int i = args.indexOf("--call-set");
        args.subList(i, i + 2).clear();
        invoke(args, 2);
        noResults();
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "   ", "unknown"})
    void invalidCallSetFailsBeforeMissingRuntime(String callSet) throws IOException {
        invoke(arguments(callSet, tmp.resolve("absent-vt")), 2);
        noResults();
    }

    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void rejectsWrongExecutableBeforeAnyAnalysis(boolean override) throws IOException {
        List<String> args = arguments("locityper", javaBinary());
        if (override) args.addAll(List.of("--vt-sha256", "0".repeat(64)));
        String warnings = refusal(args, 2).toLowerCase(Locale.ROOT);
        assertTrue(warnings.contains("sha256") || warnings.contains("sha-256")
                || warnings.contains("hash") || warnings.contains("checksum") || warnings.contains("digest"), warnings);
        assertEquals(FASTA, Files.readString(tmp.resolve("reference.fa")));
        assertEquals(VCF, Files.readString(tmp.resolve("human calls.vcf")));
        assertFalse(Files.exists(tmp.resolve("reference.fa.fai")));
    }

    @Test void existingResultsSurviveByteForByte() throws IOException {
        Files.createDirectory(result());
        byte[] sentinel = {0, 1, 127, -1};
        Path previous = Files.write(result().resolve("prepared.vcf.gz"), sentinel);
        invoke(arguments("hprc", tmp.resolve("absent-vt")), 2);
        assertArrayEquals(sentinel, Files.readAllBytes(previous));
        try (var files = Files.list(result())) {
            assertEquals(List.of(previous), files.toList());
        }
    }
}
