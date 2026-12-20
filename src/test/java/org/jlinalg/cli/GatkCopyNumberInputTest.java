/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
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

/** Native segment calls and preflight validation. These tests require no GATK installation. */
class GatkCopyNumberInputTest {
    @TempDir Path dir;

    private static final String DICT = "@HD\tVN:1.6\tSO:coordinate\n"
            + "@SQ\tSN:chr1\tLN:5000\n@SQ\tSN:chr2\tLN:5000\n";
    private static final String TUMOR = DICT + "@RG\tID:GATKCopyNumber\tSM:T\n";
    private static final String NORMAL = DICT + "@RG\tID:GATKCopyNumber\tSM:N\n";
    private static final String RATIO_COLUMNS = "CONTIG\tSTART\tEND\tLOG2_COPY_RATIO\n";
    private static final String COUNT_COLUMNS = "CONTIG\tPOSITION\tREF_COUNT\tALT_COUNT\tREF_NUCLEOTIDE\tALT_NUCLEOTIDE\n";
    private static final String SEG_COLUMNS = "CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO\n";
    private static final String RATIOS = TUMOR + RATIO_COLUMNS
            + "chr1\t1\t100\t0.01\nchr1\t101\t200\t-0.02\nchr1\t201\t300\t0.05\nchr1\t301\t400\t0.04\n";
    private static final String SITES = "chr1\t50\t16\t14\tA\tG\nchr1\t250\t20\t15\tT\tC\n";
    private static final String SEGMENTS = TUMOR + SEG_COLUMNS
            + "chr1\t1\t100\t5\t-1\nchr1\t101\t200\t2\t0\n"
            + "chr1\t201\t300\t3\t0\nchr1\t301\t400\t3\t1\n";

    private String file(String name, String text) throws Exception {
        return Files.writeString(dir.resolve(name), text).toString();
    }

    private Path run(int expected, String method, String... options) throws Exception {
        var out = dir.resolve("result");
        var args = new ArrayList<>(List.of("--method", method, "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int code = GatkToolsCli.run(args.toArray(String[]::new), log, log);
            assertEquals(expected, code, bytes.toString(StandardCharsets.UTF_8));
        }
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected != 0) {
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(expected == 2 ? "FAIL2" : "SKIP3"), warnings);
            assertFalse(Files.exists(out.resolve("work")));
            try (var files = Files.list(out)) {
                List<String> partial = files.map(p -> p.getFileName().toString())
                        .filter(n -> n.endsWith(".tsv") || n.endsWith(".seg")).toList();
                assertTrue(partial.isEmpty(), partial.toString());
            }
        }
        return out;
    }

    private void model(int expected, String ratios, String tumor, String normal) throws Exception {
        var opts = new ArrayList<>(List.of("--ratios", file("denoised.tsv", ratios)));
        if (tumor != null) opts.addAll(List.of("--tumor-counts", file("tumor.tsv", tumor)));
        if (normal != null) opts.addAll(List.of("--normal-counts", file("normal.tsv", normal)));
        run(expected, "model-segments", opts.toArray(String[]::new));
    }

    private void paired(int expected, String tumor, String normal) throws Exception {
        model(expected, RATIOS, TUMOR + COUNT_COLUMNS + tumor, NORMAL + COUNT_COLUMNS + normal);
    }

    @Test void skipUnavailableRuntimeForCopyRatiosAlone() throws Exception {
        model(3, RATIOS, null, null);
    }

    @Test void skipUnavailableRuntimeForTumorOnly() throws Exception {
        model(3, RATIOS, TUMOR + COUNT_COLUMNS + SITES, null);
    }

    @Test void differentAlternateObservationsAndUnknownAltAreAllowed() throws Exception {
        paired(3, SITES, SITES.replace("A\tG", "A\tT").replace("T\tC", "T\tN"));
    }

    @Test void validPairedInputsWithAbsentJarSkip() throws Exception {
        run(3, "model-segments", "--ratios", file("ratios.tsv", RATIOS),
                "--tumor-counts", file("tumor.tsv", TUMOR + COUNT_COLUMNS + SITES),
                "--normal-counts", file("normal.tsv", NORMAL + COUNT_COLUMNS + SITES),
                "--gatk", dir.resolve("missing.jar").toString());
    }

    @Test void skipMissingRatios() throws Exception {
        run(3, "model-segments", "--ratios", dir.resolve("missing.tsv").toString());
    }

    @Test void skipMissingCounts() throws Exception {
        run(3, "model-segments", "--ratios", file("ratios.tsv", RATIOS),
                "--tumor-counts", dir.resolve("missing.tsv").toString());
    }

    @Test void normalAloneIsNotATumor() throws Exception {
        model(2, RATIOS, null, NORMAL + COUNT_COLUMNS + SITES);
    }

    @Test void requireMatchingTumorIdentities() throws Exception {
        model(2, RATIOS, NORMAL + COUNT_COLUMNS + SITES, null);
    }

    @Test void normalMustBeDistinct() throws Exception {
        model(2, RATIOS, TUMOR + COUNT_COLUMNS + SITES, TUMOR + COUNT_COLUMNS + SITES);
    }

    @Test void normalDictionaryMustAgreeEvenOnUnusedContig() throws Exception {
        model(2, RATIOS, TUMOR + COUNT_COLUMNS + SITES,
                NORMAL.replace("chr2\tLN:5000", "chr2\tLN:5001") + COUNT_COLUMNS + SITES);
    }

    @Test void tumorDictionaryMustAgree() throws Exception {
        model(2, RATIOS, TUMOR.replace("chr1\tLN:5000", "chr1\tLN:6000") + COUNT_COLUMNS + SITES, null);
    }

    @Test void samePositionsNeedSameReference() throws Exception {
        paired(2, SITES, SITES.replace("T\tC", "A\tC"));
    }

    @Test void rejectNormalMissingLastPosition() throws Exception {
        paired(2, SITES, SITES.substring(0, SITES.indexOf('\n') + 1));
    }

    @Test void rejectTumorMissingLastPosition() throws Exception {
        paired(2, SITES.substring(0, SITES.indexOf('\n') + 1), SITES);
    }

    @Test void matchingCountsOfSitesDoNotEnsurePairing() throws Exception {
        paired(2, SITES, SITES.replace("\t250\t", "\t251\t"));
    }

    @ParameterizedTest
    @ValueSource(strings = {
        "chr1\t50\t16\t14\tA\tG\nchr1\t50\t20\t15\tT\tC\n",
        "chr1\t250\t20\t15\tT\tC\nchr1\t50\t16\t14\tA\tG\n",
        "chr1\t50\t-1\t14\tA\tG\n",
        "chr1\t50\t16\t-1\tA\tG\n",
        "chr1\t0\t16\t14\tA\tG\n",
        "chr1\t5001\t16\t14\tA\tG\n"
    })
    void invalidSitesFailEvenWithIdenticalPairing(String sites) throws Exception {
        paired(2, sites, sites);
    }

    @ParameterizedTest
    @ValueSource(strings = {
        "chr1\t0\t100\t0\n",
        "chr1\t100\t99\t0\n",
        "chr1\t1\t5001\t0\n",
        "chr3\t1\t100\t0\n",
        "chr1\t1\t100\t0\nchr1\t100\t200\t0\n",
        "chr1\t101\t200\t0\nchr1\t1\t100\t0\n",
        "chr2\t1\t100\t0\nchr1\t101\t200\t0\n"
    })
    void invalidRatioIntervalsFailBeforeRuntime(String rows) throws Exception {
        model(2, TUMOR + RATIO_COLUMNS + rows, null, null);
    }

    @Test void missingNativeInputSkips() throws Exception {
        run(3, "call-copy-ratio-segments", "--input", dir.resolve("missing.seg").toString());
    }

    @ParameterizedTest
    @ValueSource(strings = {"401\t450\t-1\t0", "401\t450\t1\tNaN", "400\t450\t1\t0", "401\t5001\t1\t0"})
    void invalidLastSegmentPublishesNoPartialCalls(String last) throws Exception {
        run(2, "call-copy-ratio-segments", "--input", file("input.seg", SEGMENTS + "chr1\t" + last + "\n"));
    }

    private static List<String> calls(Path out) throws Exception {
        List<String> lines = Files.readAllLines(out.resolve("calls.seg")).stream()
                .filter(line -> !line.startsWith("@")).toList();
        assertEquals(SEG_COLUMNS.strip() + "\tCALL", lines.get(0));
        return lines.stream().skip(1).map(line -> line.substring(line.lastIndexOf('\t') + 1)).toList();
    }

    @Test void nativeSymbolsAndPublishedFiles() throws Exception {
        Path out = run(0, "call-copy-ratio-segments", "--input", file("input.seg", SEGMENTS));
        assertEquals(List.of("-", "0", "0", "+"), calls(out));
        for (String file : List.of("calls.igv.seg", "statistics.tsv", "regions.tsv"))
            assertTrue(Files.size(out.resolve(file)) > 0, file);
    }

    @Test void explicitLinearBoundsOverrideDefaults() throws Exception {
        Path out = run(0, "call-copy-ratio-segments", "--input", file("input.seg", SEGMENTS),
                "--lower", "0.5", "--upper", "2", "--outlier-z", "2", "--calling-z", "2");
        assertEquals(List.of("0", "0", "0", "0"), calls(out));
    }

    @Test void zeroPointsCanRetainAnUnmeasuredSegment() throws Exception {
        Path out = run(0, "call-copy-ratio-segments", "--input",
                file("input.seg", SEGMENTS + "chr1\t401\t500\t0\tNaN\n"));
        assertEquals(List.of("-", "0", "0", "+", "0"), calls(out));
        assertTrue(Files.readString(out.resolve("calls.seg")).contains("\t0\tNaN\t0"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }
}
