/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class RtgEvalThresholdsTest {
    @TempDir Path tmp;
    private static final String HEADER = "locus\ttool\tsample\ttype\ttotal_base\ttotal_call\tthreshold\tscore"
            + "\ttp_base\tfp\ttp_call\tfn\tprecision\trecall\tf1";
    private static final String COLUMNS = "#score\ttrue_positives_baseline\tfalse_positives\ttrue_positives_call";
    private static final String METRICS = "\tfalse_negatives\tprecision\tsensitivity\tf_measure";
    private static final String TOTALS = "#total baseline variants: 3\n#total call variants: 4\n";

    private void curve(String name, String data) throws IOException {
        try (var out = new GZIPOutputStream(Files.newOutputStream(tmp.resolve(name + "_roc.tsv.gz")))) {
            out.write(data.getBytes(StandardCharsets.UTF_8));
        }
    }

    private void completed() throws IOException {
        Files.writeString(tmp.resolve("done"), "Finished successfully in 0 s.\n");
        curve("snp", TOTALS + COLUMNS + "\n");
        curve("non_snp", TOTALS + COLUMNS + "\n");
        curve("weighted", TOTALS + COLUMNS + METRICS + "\nNone\t2.00\t1.00\t3.00\t1.00\t0.7500\t0.6667\t0.7059\n");
    }

    private Path write() throws IOException {
        Path result = tmp.resolve("table.tsv");
        RtgEvalThresholds.write(tmp, result, "A-1+", "pangenie", "private_1");
        return result;
    }

    @Test void version384EmptySubsetsAndUnscoredWeightedCurveMatchAuthorTable() throws IOException {
        completed();
        Path result = write();
        List<String> rows = Files.readAllLines(result);
        assertEquals(10, rows.size());
        assertEquals(HEADER, rows.get(0));
        int i = 1;
        for (String type : List.of("snps", "indels", "all")) {
            for (int threshold : new int[]{0, 1, 10}) {
                String tail = type.equals("all") ? "inf\t2\t1\t3\t1\t0.75\t0.6667\t0.7059"
                        : "NA\t0\t0\t0\t3\tNA\tNA\tNA";
                assertEquals("A-1+\tpangenie\tprivate_1\t" + type + "\t3\t4\t" + threshold + "\t" + tail, rows.get(i++));
            }
        }
        Path loci = Files.writeString(tmp.resolve("loci.txt"), "A-1+\n");
        assertEquals(12, PanGenieComparison.summarize(result, loci, tmp.resolve("comparison.tsv")));
    }

    @Test void version384FourColumnCurvePadsMetricsAndUsesActualScores() throws IOException {
        completed();
        curve("snp", TOTALS + "#score field: QUAL\n" + COLUMNS + "\n50.000\t2.00\t0.00\t3.00\n7.000\t2.00\t1.00\t3.00\n");
        List<String> rows = Files.readAllLines(write());
        assertTrue(rows.get(1).endsWith("\t0\t7\t2\t1\t3\tNA\tNA\tNA\tNA"));
        assertTrue(rows.get(2).endsWith("\t1\t7\t2\t1\t3\tNA\tNA\tNA\tNA"));
        assertTrue(rows.get(3).endsWith("\t10\t50\t2\t0\t3\tNA\tNA\tNA\tNA"));
    }

    @Test void version3121PreservesSelectionSpecificTotalsAndRescaledCredit() throws IOException {
        completed();
        curve("snp", "#selection: SNP (baseline rescaled)\n#total baseline variants: 2\n#total call variants: 4\n"
                + COLUMNS + METRICS + "\nNone\t1.00\t1.00\t3.00\t1.00\t0.7500\t0.5000\t0.6000\n");
        curve("non_snp", "#selection: NON_SNP (baseline rescaled)\n#total baseline variants: 1\n#total call variants: 0\n"
                + COLUMNS + METRICS + "\n");
        List<String> rows = Files.readAllLines(write());
        assertTrue(rows.get(3).endsWith("\tsnps\t2\t4\t10\tinf\t1\t1\t3\t1\t0.75\t0.5\t0.6"));
        assertTrue(rows.get(6).endsWith("\tindels\t1\t0\t10\tNA\t0\t0\t0\t1\tNA\tNA\tNA"));
        assertTrue(rows.get(9).endsWith("\tall\t3\t4\t10\tinf\t2\t1\t3\t1\t0.75\t0.6667\t0.7059"));
    }

    @Test void lastQualifyingRowWinsBeforeRoundingEvenOutOfOrder() throws IOException {
        completed();
        curve("weighted", TOTALS + "2 0.5 0 1\n10 1 1 2\n9.99999999999 1.25 1 3 1.75 0.75 0.4166666666667 0.535714285714\n"
                + "0 2 1 3\n-1 3 0 4\n");
        List<String> rows = Files.readAllLines(write());
        assertTrue(rows.get(7).endsWith("\t0\t0\t2\t1\t3\tNA\tNA\tNA\tNA"));
        assertTrue(rows.get(8).endsWith("\t1\t10\t1.25\t1\t3\t1.75\t0.75\t0.4166666667\t0.5357142857"));
        assertTrue(rows.get(9).endsWith("\t10\t10\t1\t1\t2\tNA\tNA\tNA\tNA"));
    }

    @Test void tenSignificantDigitsAndNoMatchingScore() throws IOException {
        completed();
        curve("weighted", TOTALS + "0.0000123456789123 0 0 0 3 0.0001 -0.0 0\n");
        curve("snp", TOTALS + "10000000000 1 2 2\n");
        List<String> rows = Files.readAllLines(write());
        assertTrue(rows.get(1).endsWith("\t0\t1e+10\t1\t2\t2\tNA\tNA\tNA\tNA"));
        assertTrue(rows.get(7).endsWith("\t0\t1.234567891e-05\t0\t0\t0\t3\t0.0001\t-0\t0"));
        assertTrue(rows.get(8).endsWith("\t1\tNA\t0\t0\t0\t3\tNA\tNA\tNA"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", ".", "a.b", "a b", "a\tb", "a/b", "#sample", "a\n", "ñ"})
    void rejectsInvalidTagInAnyPosition(String tag) throws IOException {
        completed();
        Path out = tmp.resolve("out");
        assertThrows(IOException.class, () -> RtgEvalThresholds.write(tmp, out, tag, "nygc", "S"));
        assertThrows(IOException.class, () -> RtgEvalThresholds.write(tmp, out, "A", tag, "S"));
        assertThrows(IOException.class, () -> RtgEvalThresholds.write(tmp, out, "A", "nygc", tag));
        assertFalse(Files.exists(out));
    }

    @ParameterizedTest
    @ValueSource(strings = {"done", "snp_roc.tsv.gz", "non_snp_roc.tsv.gz", "weighted_roc.tsv.gz"})
    void requiresCompleteDirectory(String file) throws IOException {
        completed();
        Files.delete(tmp.resolve(file));
        assertThrows(IOException.class, this::write);
        assertFalse(Files.exists(tmp.resolve("table.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "#total call variants: 4\n", TOTALS + "x 0 1 2", TOTALS + "0 1 2",
            TOTALS + "1 0 0 0 0 0 0 0 0", TOTALS + "1 0 0 bad"})
    void rejectsBrokenCurveBeforePublishing(String data) throws IOException {
        completed();
        curve("weighted", data);
        assertThrows(IOException.class, this::write);
        assertFalse(Files.exists(tmp.resolve("table.tsv")));
    }

    @Test void refusesNonGzipAndProtectsExistingOutput() throws IOException {
        completed();
        Files.writeString(tmp.resolve("weighted_roc.tsv.gz"), TOTALS);
        assertThrows(IOException.class, this::write);
        assertFalse(Files.exists(tmp.resolve("table.tsv")));
        completed();
        Path existing = Files.writeString(tmp.resolve("table.tsv"), "keep");
        assertThrows(IOException.class, this::write);
        assertEquals("keep", Files.readString(existing));
    }
}
