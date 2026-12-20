/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.UUID;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscMungeTest {
    private static final String HEADER = "SNP\tA1\tA2\tZ\tN\n";
    private static final String STUDY = "SNP\tA1\tA2\tP\tBETA\tN\n";
    private static final String PANEL = "SNP\tA1\tA2\n";
    private static final String ONE = STUDY + "rs1\tA\tC\t.05\t.01\t1000\n";

    @TempDir Path temp;

    private Path input(String content) throws Exception {
        return Files.writeString(Files.createTempFile(temp, "study-", ".tsv"), content);
    }

    private Path execute(Path file, int code, String... options) throws Exception {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("munge", "--sumstats", file.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            int actual = LdscToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, actual, messages.toString(StandardCharsets.UTF_8));
        }
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + code), status);
        assertFalse(Files.exists(out.resolve("work")));
        if (code == 0) {
            assertTrue(status.contains("\"status\":\"completed"), status);
        } else {
            String signal = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(status.contains(code == 3 ? "\"skipped\"" : "\"failed\""), status);
            assertTrue(messages.toString(StandardCharsets.UTF_8).contains(signal));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(signal));
            assertFalse(Files.exists(out.resolve("munge.sumstats.gz")));
            assertFalse(Files.exists(out.resolve("complete.sumstats.gz")));
        }
        return out;
    }

    private String read(Path out, String prefix) throws Exception {
        try (var in = new GZIPInputStream(Files.newInputStream(out.resolve(prefix + ".sumstats.gz")))) {
            return new String(in.readAllBytes(), StandardCharsets.UTF_8).replace("\r\n", "\n");
        }
    }

    private void checkBoth(Path out, String rows) throws Exception {
        assertEquals(HEADER + rows, read(out, "munge"));
        assertEquals(HEADER + rows, read(out, "complete"));
    }

    @Test void helpNamesStudyAndPanelOptions() {
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(0, LdscToolsCli.run(new String[]{"munge", "--help"}, stream, stream));
        }
        String help = messages.toString(StandardCharsets.UTF_8);
        for (String option : List.of("munge", "--sumstats", "--merge-alleles", "--signed-sumstats"))
            assertTrue(help.contains(option), help);
    }

    @Test void perVariantNUsesInterpolatedNinetiethPercentileAndPreservesOrder() throws Exception {
        // Sorted sample sizes 595,600,650,1000 give q90=895, so n_min=596.666...
        var file = input(STUDY + "rs3\ta\tc\t.05\t0\t600\nrs2\tT\tC\t.5\t-.01\t650\n"
                + "rs4\tA\tG\t.5\t.9\t595\nrs1\tG\tT\t.001\t.04\t1000\n");
        checkBoth(execute(file, 0), "rs3\tA\tC\t1.960\t600.000\nrs2\tT\tC\t-0.674\t650.000\n"
                + "rs1\tG\tT\t3.291\t1000.000\n");
    }

    @Test void caseControlNUsesMeanCaseFractionAtTiedMaximumTotals() throws Exception {
        // The two largest totals have case fractions .2 and .4. Divide cases by .3.
        var file = input("SNP\tA1\tA2\tP\tBETA\tN_CAS\tN_CON\n"
                + "a\tA\tC\t.01\t.02\t20\t80\nb\tG\tA\t.1\t-.03\t40\t60\n"
                + "c\tT\tG\t.5\t.01\t19\t61\nd\tC\tT\t.5\t.04\t2\t78\n");
        checkBoth(execute(file, 0, "--n-min", "10"), "a\tA\tC\t2.576\t66.667\n"
                + "b\tG\tA\t-1.645\t133.333\nc\tT\tG\t0.674\t63.333\n");
    }

    @Test void constantNAndOddsRatioNullOfOneOnCompressedStudy() throws Exception {
        Path file = temp.resolve("odds.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write(("SNP\tA1\tA2\tP\tOR\na\tA\tC\t.05\t.95\nb\tG\tA\t.1\t1\n"
                    + "c\tC\tT\t.01\t1.05\n").getBytes(StandardCharsets.UTF_8));
        }
        checkBoth(execute(file, 0, "--N", "10000"), "a\tA\tC\t-1.960\t10000.000\n"
                + "b\tG\tA\t1.645\t10000.000\nc\tC\tT\t2.576\t10000.000\n");
    }

    @Test void infoIsInclusiveButFoldedFrequencyIsStrictAndAmbiguousAllelesAreRemoved() throws Exception {
        var file = input(STUDY.stripTrailing() + "\tINFO\tFRQ\n"
                + "keep\tA\tC\t.05\t.02\t500\t.8\t.8\n"
                + "lowinfo\tT\tG\t.05\t.01\t500\t.7999\t.5\n"
                + "low\tG\tA\t.05\t.01\t500\t1\t.125\n"
                + "high\tC\tT\t.05\t.01\t500\t1\t.875\n"
                + "out\tC\tT\t.05\t.01\t500\t1\t1.2\n"
                + "at\tA\tT\t.05\t.01\t500\t1\t.5\n"
                + "cg\tC\tG\t.05\t.01\t500\t1\t.5\n"
                + "same\tA\tA\t.05\t.01\t500\t1\t.5\n"
                + "indel\tA\tAC\t.05\t.01\t500\t1\t.5\n"
                + "missing\tG\tA\t.05\t.\t500\t1\t.5\n"
                + "noinfo\tG\tA\t.05\t.01\t500\tNA\t.5\n");
        checkBoth(execute(file, 0, "--info-min", ".8", "--maf-min", ".125"),
                "keep\tA\tC\t1.960\t500.000\n");
    }

    @Test void twoSidedPConversionRetainsOneAndAnExtremeTail() throws Exception {
        var file = input(STUDY + "zero\tA\tG\t0\t.01\t100\nneg\tA\tC\t-.2\t.02\t100\n"
                + "large\tC\tA\t1.1\t.02\t100\nmissing\tA\tG\tNA\t.01\t100\n"
                + "nullP\tT\tC\t1\t.02\t100\ntail\tG\tA\t1e-100\t-.02\t100\n");
        checkBoth(execute(file, 0), "nullP\tT\tC\t0.000\t100.000\ntail\tG\tA\t-21.306\t100.000\n");
    }

    @Test void firstPassingDuplicateWinsBeforeSampleSizeFiltering() throws Exception {
        var file = input(STUDY + "low\tA\tC\t.01\t-.03\t9\nlow\tA\tC\t.05\t.01\t5000\n"
                + "keep\tA\tT\t.1\t.01\t800\nkeep\tG\tA\t.5\t-.04\t10\n"
                + "keep\tA\tG\t.01\t.01\t400\n");
        checkBoth(execute(file, 0, "--n-min", "10"), "keep\tG\tA\t-0.674\t10.000\n");
    }

    @Test void referenceOrdersRowsAndLeavesHolesWithoutReorientingEffects() throws Exception {
        var file = input(STUDY + "swap\tA\tC\t.05\t-.01\t500\nother\tA\tG\t.05\t.01\t99999\n"
                + "mis\tA\tC\t.05\t.01\t500\nstrand\tA\tC\t.1\t.02\t500\n"
                + "both\tA\tC\t.5\t-.03\t500\n");
        var panel = input(PANEL + "both\tG\tT\nabsent\tA\tG\nswap\tC\tA\nmis\tA\tG\nstrand\tT\tG\n");
        var out = execute(file, 0, "--merge-alleles", panel.toString());
        String both = "both\tA\tC\t-0.674\t500.000\n";
        String swap = "swap\tA\tC\t-1.960\t500.000\n";
        String strand = "strand\tA\tC\t1.645\t500.000\n";
        assertEquals(HEADER + both + "absent\t\t\t\t\n" + swap + "mis\t\t\t\t\n" + strand, read(out, "munge"));
        assertEquals(HEADER + both + swap + strand, read(out, "complete"));
    }

    @Test void competingSignedColumnsRequireExplicitSelection() throws Exception {
        var file = input("SNP\tA1\tA2\tP\tBETA\tOR\tN\tSCORE\nrs1\tA\tC\t.05\t.01\t1.02\t1000\t-.02\n");
        Path failed = execute(file, 2);
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("--signed-sumstats"));
        checkBoth(execute(file, 0, "--signed-sumstats", "SCORE,0"), "rs1\tA\tC\t-1.960\t1000.000\n");
    }

    @Test void medianGuardRunsAfterNFilterAndAcceptsExactTolerance() throws Exception {
        Path failed = execute(input(STUDY + "a\tA\tG\t.5\t.101\t1000\n"), 2);
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).toLowerCase(java.util.Locale.ROOT).contains("median"));
        var file = input(STUDY + "a\tA\tG\t.5\t.1\t1000\nb\tG\tA\t.1\t5\t9\n");
        checkBoth(execute(file, 0, "--n-min", "10"), "a\tA\tG\t0.674\t1000.000\n");
    }

    @Test void noSharedIdsAndNoMatchingAllelesBothWithholdResults() throws Exception {
        var file = input(ONE);
        for (String line : List.of("other\tA\tC\n", "rs1\tA\tG\n"))
            execute(file, 2, "--merge-alleles", input(PANEL + line).toString());
    }

    @Test void malformedAndDuplicatePanelRowsAreRejected() throws Exception {
        var file = input(ONE);
        for (String body : List.of("rs1\tA\tC\nshort\tA\n", "rs1\tA\tC\nrs1\tC\tA\n"))
            execute(file, 2, "--merge-alleles", input(PANEL + body).toString());
    }

    @Test void missingFilesSkipWithDirectionsAndNoPartialProducts() throws Exception {
        Path absent = temp.resolve("absent.tsv");
        execute(absent, 3);
        execute(input(ONE), 3, "--merge-alleles", absent.toString());
    }

    @Test void conflictingAndIncompleteSampleSizesAreRejected() throws Exception {
        execute(input(ONE), 2, "--N", "10000");
        execute(input(ONE.replace("\tN\n", "\tN_CAS\n")), 2);
    }
}
