/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class RtgEvalCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();
    private static final String VCF = "##fileformat=VCFv4.2\n##contig=<ID=chr22,length=8>\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            + "chr22\t2\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n";
    private static final String HEADER = "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
            + "-".repeat(100) + "\n";
    private static final String BEST = "   50.000  2  3  0  1  1.0000  0.6667  0.8000\n";
    private static final String NONE = "     None  2  3  1  1  0.7500  0.6667  0.7059\n";
    private static final String OUTPUT = "threshold\ttp_base\ttp_call\tfp\tfn\tprecision\trecall\tf1";

    private List<String> arguments() throws IOException {
        Path ref = Files.writeString(tmp.resolve("ref.fa"), ">chr22\nACGTACGT\n");
        Path baseline = Files.writeString(tmp.resolve("baseline.vcf"), VCF);
        Path calls = Files.writeString(tmp.resolve("calls.vcf"), VCF.replace("\t50\t", "\t30\t"));
        return new ArrayList<>(List.of("--rtg-jar", tmp.resolve("rtg.jar").toString(),
                "--reference", ref.toString(), "--baseline", baseline.toString(), "--calls", calls.toString(),
                "--out", tmp.resolve("result").toString()));
    }

    private int invoke(List<String> args) {
        try (var out = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8);
             var err = new PrintStream(error, true, StandardCharsets.UTF_8)) {
            return RtgEvalCli.run(args.toArray(String[]::new), out, err);
        }
    }

    private void refusal(List<String> args, int code) throws IOException {
        int actual = invoke(args);
        String stderr = error.toString(StandardCharsets.UTF_8);
        assertEquals(code, actual, stderr);
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        assertTrue(stderr.contains(marker), stderr);
        Path result = tmp.resolve("result");
        String warnings = Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(marker), warnings);
        String status = Files.readString(result.resolve("analysis-status.json"));
        assertTrue(status.replaceAll("\\s+", "").contains("\"exit_code\":" + code), status);
        assertFalse(Files.exists(result.resolve("eval")));
        assertFalse(Files.exists(result.resolve("summary.tsv")));
    }

    @Test void missingRuntimeSkipsWithDefaultOptions() throws IOException {
        refusal(arguments(), 3);
    }

    @Test void badJarFailsInsteadOfSkipping() throws IOException {
        Files.writeString(tmp.resolve("rtg.jar"), "invalid runtime");
        refusal(arguments(), 2);
    }

    @Test void gqWithAllTagsAndRegionsReachesRuntimeCheck() throws IOException {
        Path regions = Files.writeString(tmp.resolve("locus.bed"), "chr22\t0\t8\n");
        List<String> args = arguments();
        args.addAll(List.of("--regions", regions.toString(), "--threads", "64", "--score", "GQ",
                "--locus", "A", "--tool", "pangenie", "--sample", "S"));
        refusal(args, 3);
    }

    @Test void qualWithoutTagsReachesRuntimeCheck() throws IOException {
        List<String> args = arguments();
        args.addAll(List.of("--threads", "1", "--score", "QUAL"));
        refusal(args, 3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--threads 0", "--threads 65", "--threads 1.5", "--score DP",
            "--locus A", "--sample S", "--tool pangenie", "--locus A --tool pangenie",
            "--locus A --sample S", "--tool pangenie --sample S",
            "--locus A --tool pangenie --sample S --score QUAL"})
    void rejectsInvalidOptionsBeforeCheckingForMissingRuntime(String options) throws IOException {
        List<String> args = arguments();
        args.addAll(List.of(options.split(" ")));
        refusal(args, 2);
    }

    @Test void requiresReferenceOrTemplateBeforeCheckingForMissingRuntime() throws IOException {
        List<String> args = arguments();
        int index = args.indexOf("--reference");
        args.subList(index, index + 2).clear();
        refusal(args, 2);
    }

    @Test void rejectsBothReferenceAndTemplateBeforeCheckingForMissingRuntime() throws IOException {
        List<String> args = arguments();
        args.addAll(List.of("--template", Files.createDirectory(tmp.resolve("ref.sdf")).toString()));
        refusal(args, 2);
    }

    @Test void existingOutputRemainsUntouched() throws IOException {
        Path result = Files.createDirectory(tmp.resolve("result"));
        byte[] sentinel = {0, 1, 127, -1};
        Path previous = Files.write(result.resolve("summary.tsv"), sentinel);
        assertEquals(2, invoke(arguments()));
        assertTrue(error.toString(StandardCharsets.UTF_8).contains("FAIL2"));
        assertArrayEquals(sentinel, Files.readAllBytes(previous));
        try (var files = Files.list(result)) {
            assertEquals(List.of(previous), files.toList());
        }
    }

    private long summarize(String summary) throws IOException {
        Path input = Files.writeString(tmp.resolve("summary.txt"), summary);
        return RtgEvalCli.summarize(input, tmp.resolve("summary.tsv"));
    }

    @Test void preserveBothTruePositiveCountsAndCountOnlyUnthresholdedRow() throws IOException {
        assertEquals(7L, summarize(HEADER + BEST + NONE));
        List<String> rows = Files.readAllLines(tmp.resolve("summary.tsv"));
        assertEquals(3, rows.size());
        assertEquals(OUTPUT, rows.get(0));
        String[] best = rows.get(1).split("\t");
        assertEquals(8, best.length);
        assertEquals(50.0, Double.parseDouble(best[0]));
        assertEquals("0", best[3]);
        String[] unfiltered = rows.get(2).split("\t");
        assertEquals(8, unfiltered.length);
        assertEquals(List.of("None", "2", "3", "1", "1"), List.of(unfiltered).subList(0, 5));
        assertEquals(0.7500, Double.parseDouble(unfiltered[5]));
        assertEquals(0.6667, Double.parseDouble(unfiltered[6]));
        assertEquals(0.7059, Double.parseDouble(unfiltered[7]));
    }

    @Test void noBaselineIsReportedWithoutInventingCounts() throws IOException {
        assertEquals(0L,summarize("0 total baseline variants, no summary statistics available\n"));
        assertEquals(List.of(OUTPUT),Files.readAllLines(tmp.resolve("summary.tsv")));
    }

    @Test void rejectsTwoOptimumThresholds() {
        assertThrows(IOException.class,() -> summarize(HEADER + BEST + BEST + NONE));
    }

    @Test void outputMustStayOutsideTemplate() throws IOException {
        Path template = Files.createDirectory(tmp.resolve("reference.sdf"));
        Path dest = template.resolve("child/result");
        assertEquals(2,invoke(List.of("--template",template.toString(),"--out",dest.toString())));
        assertFalse(Files.exists(template.resolve("child")));
    }

    @Test void unthresholdedRowMayStandAlone() throws IOException {
        assertEquals(7L, summarize(HEADER + NONE));
        assertEquals(2, Files.readAllLines(tmp.resolve("summary.tsv")).size());
    }

    @Test void emptyComparisonHasNoClassifiedVariants() throws IOException {
        assertEquals(0L, summarize(HEADER + "None 0 0 0 0 0.0000 0.0000 0.0000\n"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", BEST, NONE + NONE, "None 2 3 1 1 0.75 0.6667\n",
            "None 2 3 1 1 0.75 0.6667 0.7059 extra\n", "None bad 3 1 1 0.75 0.6667 0.7059\n",
            "None -1 3 1 1 0.75 0.6667 0.7059\n", "None 2 -1 1 1 0.75 0.6667 0.7059\n",
            "None 2 3 -1 1 0.75 0.6667 0.7059\n", "None 2 3 1 -1 0.75 0.6667 0.7059\n"})
    void rejectsMissingDuplicateOrMalformedUnthresholdedRow(String rows) {
        assertThrows(IOException.class, () -> summarize(HEADER + rows));
    }

    @Test void rejectsSwappedTruePositiveColumns() {
        String swapped = HEADER.replace("True-pos-baseline  True-pos-call", "True-pos-call  True-pos-baseline");
        assertThrows(IOException.class, () -> summarize(swapped + NONE));
    }
}
