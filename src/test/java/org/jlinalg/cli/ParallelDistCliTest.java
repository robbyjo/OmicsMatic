/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class ParallelDistCliTest {
    private static final String PLANE = "id\tx\ty\nZ\t0\t0\nA\t3\t4\n";
    @TempDir Path dir;
    private int attempt;

    private Path run(int expected, String data, String... options) throws IOException {
        String name = "run" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--out", out.toString()));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = ParallelDistCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            assertFalse(Files.exists(out.resolve("pairs.tsv")));
            assertFalse(Files.exists(out.resolve("matrix.tsv")));
        }
        assertFalse(Files.exists(out.resolve("work")));
        return out;
    }

    private static List<CSVRecord> table(Path out, String filename) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve(filename));
             var parser = CSVFormat.TDF.parse(reader)) {
            return parser.getRecords();
        }
    }

    private static String pair(Path out) throws IOException {
        var rows = table(out, "pairs.tsv");
        assertEquals(2, rows.size());
        return rows.get(1).get(2);
    }

    private void distance(double expected, String data, String... options) throws IOException {
        assertEquals(expected, Double.parseDouble(pair(run(0, data, options))), 1e-12);
    }

    private static void warned(Path out) throws IOException {
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void lowerTriangleFollowsInputOrderAndMatrixMirrorsIt() throws Exception {
        String data = "id\tx\ty\nZ\t0\t0\nA\t3\t4\nB\t3\t0\n";
        Path out = run(0, data, "--format", "both", "--threads", "2");
        var pairs = table(out, "pairs.tsv");
        var matrix = table(out, "matrix.tsv");
        assertEquals(4, pairs.size());
        assertEquals(4, matrix.size());
        assertEquals(List.of("row", "column", "distance"), pairs.get(0).toList());
        assertEquals(List.of("id", "Z", "A", "B"), matrix.get(0).toList());
        int k = 1;
        for (int j = 1; j <= 3; j++) {
            assertEquals(matrix.get(0).get(j), matrix.get(j).get(0));
            assertEquals(0, Double.parseDouble(matrix.get(j).get(j)));
            for (int i = j + 1; i <= 3; i++) {
                var pair = pairs.get(k);
                assertEquals(matrix.get(i).get(0), pair.get(0));
                assertEquals(matrix.get(j).get(0), pair.get(1));
                assertEquals(new double[]{5, 3, 4}[k - 1], Double.parseDouble(pair.get(2)));
                assertEquals(pair.get(2), matrix.get(i).get(j));
                assertEquals(pair.get(2), matrix.get(j).get(i));
                k++;
            }
        }
    }

    @Test void columnSelectionExcludesNonnumericMetadataAndPreservesLabels() throws Exception {
        String data = "group\ty\tsample\tx\tz\ncase\t4\tA 1\t3\t200\ncontrol\t0\tB-2\t0\t-500\n";
        var out = run(0, data, "--id", "sample", "--columns", "x,y");
        assertFalse(Files.exists(out.resolve("matrix.tsv")));
        var record = table(out, "pairs.tsv").get(1);
        assertEquals("B-2", record.get(0));
        assertEquals("A 1", record.get(1));
        assertEquals(5, Double.parseDouble(record.get(2)));
        var wide = run(0, data, "--id", "sample", "--columns", "y,x", "--format", "matrix");
        assertFalse(Files.exists(wide.resolve("pairs.tsv")));
        assertEquals(5, Double.parseDouble(table(wide, "matrix.tsv").get(1).get(2)));
    }

    @Test void parallelOutputMatchesSerialAcrossManyPairs() throws Exception {
        var data = new StringBuilder("id\tx\ty\n");
        int n = 97;
        for (int i = 0; i < n; i++)
            data.append("row").append(i).append('\t').append(3 * i).append('\t').append(-4 * i).append('\n');
        Path serial = run(0, data.toString(), "--threads", "1").resolve("pairs.tsv");
        Path parallel = run(0, data.toString(), "--threads", "2");
        assertEquals(-1, Files.mismatch(serial, parallel.resolve("pairs.tsv")));
        var rows = table(parallel, "pairs.tsv");
        assertEquals(1 + n * (n - 1) / 2, rows.size());
        int k = 1;
        for (int j = 0; j < n; j++) {
            for (int i = j + 1; i < n; i++) {
                var record = rows.get(k++);
                assertEquals("row" + i, record.get(0));
                assertEquals("row" + j, record.get(1));
                assertEquals(5 * (i - j), Double.parseDouble(record.get(2)));
            }
        }
    }

    @Test void brayOnHellingerRowsIsDistinctFromBothSeparateDistances() throws Exception {
        String counts = "id\tx\ty\tz\nA\t9\t16\t0\nB\t1\t0\t0\n";
        // sqrt of row proportions gives (0.6, 0.8, 0) and (1, 0, 0).
        distance(0.5, counts, "--method", "bray", "--transform", "hellinger");
        distance(12.0 / 13, counts, "--method", "bray");
        distance(Math.sqrt(0.8), counts, "--method", "hellinger");
        String scaled = "id\tx\ty\tz\nA\t36\t64\t0\nB\t2\t0\t0\n";
        distance(0.5, scaled, "--method", "bray", "--transform", "hellinger");
    }

    @Test void hellingerWarnsForEmptyRowsAndRejectsNegativeAbundance() throws Exception {
        Path out = run(0, PLANE, "--transform", "hellinger", "--method", "bray");
        warned(out);
        assertEquals(1, Double.parseDouble(pair(out)));
        run(2, "id\tx\ty\nA\t-1\t2\nB\t1\t2\n", "--transform", "hellinger");
    }

    @Test void binaryDistanceUsesTheUnionAndCountsTwoEmptySetsAsZero() throws Exception {
        String abundance = "id\tx\ty\tz\tw\nA\t6\t2\t0\t0\nB\t3\t0\t7\t0\n";
        distance(2.0 / 3, abundance, "--method", "binary");
        distance(2.0 / 3, abundance, "--method", "jaccard", "--transform", "presence");
        distance(Math.sqrt(2), abundance, "--transform", "presence");
        distance(0, "id\tx\ty\nA\t0\t0\nB\t0\t0\n", "--method", "binary");
        distance(0.75, abundance, "--method", "hamming");
    }

    @Test void movingMeansExcludeMissingValuesAndTheLastPossibleStart() throws Exception {
        // Width two gives (0, 1, 1) and (1, 0.5, 0). Including the last window would add 0.25 squared.
        String data = "id\tp1\tp2\tp3\tp4\tp5\nA\t0\tNA\t1\t1\t0\nB\t1\t1\t0\t0\t0\n";
        distance(1.5, data, "--window-size", "2");
        run(2, data);
        run(2, data, "--window-size", "2", "--transform", "hellinger");
        run(2, data, "--window-size", "5");
        run(2, data.replace("0\tNA", "NA\tNA"), "--window-size", "2");
    }

    @Test void ordinaryDistancesAndMinkowskiExponent() throws Exception {
        distance(7, PLANE, "--method", "manhattan");
        distance(4, PLANE, "--method", "maximum");
        distance(5, PLANE, "--method", "minkowski");
        distance(Math.cbrt(91), PLANE, "--method", "minkowski", "--p", "3");
    }

    @Test void canberraUsesPackageAdjustmentWithSeveralJointZeros() throws Exception {
        // Two valid terms and two missing ratios. parallelDist multiplies the sum by (2+1)/2.
        distance(2.25, "id\tx\ty\tz\tw\nA\t1\t0\t0\t4\nB\t3\t0\t0\t0\n", "--method", "canberra");
    }

    @Test void mahalanobisAcceptsNamedCovarianceOrItsInverse() throws Exception {
        Path covariance = Files.writeString(dir.resolve("cov.tsv"), "id\tx\ty\nx\t2\t1\ny\t1\t1\n");
        Path inverse = Files.writeString(dir.resolve("inverse.tsv"), "id\tx\ty\nx\t1\t-1\ny\t-1\t2\n");
        distance(Math.sqrt(17), PLANE, "--method", "mahalanobis", "--cov", covariance.toString());
        distance(Math.sqrt(17), PLANE, "--method", "mahalanobis", "--cov", inverse.toString(),
                "--inverted", "true");
        Path wrong = Files.writeString(dir.resolve("wrong.tsv"), "id\tx\tq\nx\t2\t1\nq\t1\t1\n");
        run(2, PLANE, "--method", "mahalanobis", "--cov", wrong.toString());
    }

    @Test void mahalanobisComputesSampleCovarianceWhenOmitted() throws Exception {
        var rows = table(run(0, "id\tx\ty\nA\t0\t0\nB\t3\t0\nC\t0\t4\n", "--method", "mahalanobis"), "pairs.tsv");
        assertEquals(4, rows.size());
        for (int i = 1; i < 4; i++) assertEquals(2, Double.parseDouble(rows.get(i).get(2)), 1e-12);
    }

    @Test void undefinedDistancesRemainVisibleAndCarryWarnings() throws Exception {
        var empty = run(0, "id\tx\ty\nA\t0\t0\nB\t0\t0\n", "--method", "bray");
        warned(empty);
        assertEquals("NaN", pair(empty));
        var opposed = run(0, "id\tx\ty\nA\t1\t2\nB\t-1\t2\n", "--method", "canberra");
        warned(opposed);
        assertEquals("Inf", pair(opposed));
    }

    @Test void dtwFlagsAreRoutedAndIncompatibleTraceOptionsFail() throws Exception {
        String data = "id\tx\ty\tz\nA\t0\t2\t4\nB\t1\t4\t7\n";
        distance(11.0 / 3, data, "--method", "dtw", "--step-pattern", "symmetric2",
                "--normalize", "n", "--band", "0");
        run(2, data, "--method", "dtw", "--step-pattern", "asymmetricP05", "--normalize", "path.length");
    }

    @Test void malformedRowsAndOptionsDoNotPublishPartialProducts() throws Exception {
        run(2, PLANE.replace("A\t3", "Z\t3"));
        run(2, PLANE.replace("A\t3", "A\tmissing"));
        run(2, PLANE, "--columns", "x,x");
        run(2, PLANE, "--columns", "x,missing");
        run(2, PLANE, "--method", "absent");
        run(2, PLANE, "--threads", "0");
        run(2, PLANE, "--format", "absent");
        run(2, PLANE, "--unknown", "absent");
    }

    @Test void unavailableFileAndInsufficientSamplesGiveActionableSkips() throws Exception {
        for (String data : new String[]{null, "id\tx\ty\nA\t1\t2\n"}) {
            Path out = run(3, data);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"status\":\"skipped\""));
        }
    }
}
