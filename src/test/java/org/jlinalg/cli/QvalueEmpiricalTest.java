/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QvalueEmpiricalTest {
    @TempDir Path dir;

    private int run(String observed, String nullMatrix, boolean pooled) throws IOException {
        Path obs = dir.resolve("observed.tsv");
        Path nul = dir.resolve("null.tsv");
        Files.writeString(obs, observed);
        Files.writeString(nul, nullMatrix);
        return QvalueCli.run(new String[]{"empirical", "--input", obs.toString(), "--null", nul.toString(),
                "--stat-column", "s", "--id-column", "id", "--pool", Boolean.toString(pooled),
                "--out", dir.resolve("results").toString()}, System.out, System.err);
    }

    private List<CSVRecord> rows() throws IOException {
        try (var table = PhmTables.open(dir.resolve("results/empirical.tsv"), "row", "id", "stat", "p")) {
            return table.getRecords();
        }
    }

    @Test void pooledTiesUseStrictUpperTailAndPreserveIdentifiers() throws Exception {
        int rc = run("id\ts\none\t3\n\"two\tA\"\t2\nthree\t2\nfour\t1\n", "a\tb\n3\t2\n2\t0\n", true);
        assertEquals(0, rc);
        var rows = rows();
        assertEquals("two\tA", rows.get(1).get("id"));
        assertEquals(List.of("0.25","0.25","0.25","0.75"), rows.stream().map(r -> r.get("p")).toList());
    }

    @Test void pooledMissingEntriesRetainTheirSourceRankingAndDenominator() throws Exception {
        assertEquals(0, run("id\ts\na\t3\nb\t2\nc\tNA\nd\t1\n", "a\tb\n3\tNA\n2\t0\n", true));
        assertEquals(List.of("0.25","0.25","0.75","0.5"), rows().stream().map(r -> r.get("p")).toList());
        assertTrue(Files.readString(dir.resolve("results/WARNINGS.md")).contains("missing observed"));
    }

    @Test void squareTestSpecificMatrixUsesColumns() throws Exception {
        assertEquals(0, run("id\ts\na\t1\nb\t3\n", "a\tb\n0\t0\n3\t3\n", false));
        assertEquals(List.of("0.5","0.5"), rows().stream().map(r -> r.get("p")).toList());
    }

    @Test void rowwiseMissingComparisonsStayUndefined() throws Exception {
        assertEquals(0, run("id\ts\na\t1\nb\t2\nc\tInf\n", "a\tb\n1\t1\n2\tNA\nInf\t0\n", false));
        assertEquals(List.of("1.0","NA","NA"), rows().stream().map(r -> r.get("p")).toList());
    }

    @Test void mismatchedDimensionsLeaveNoPartialResults() throws Exception {
        assertEquals(2, run("id\ts\na\t1\nb\t2\nc\t3\n", "a\tb\n0\t0\n0\t0\n", false));
        assertFalse(Files.exists(dir.resolve("results/empirical.tsv")));
        assertTrue(Files.readString(dir.resolve("results/WARNINGS.md")).contains("dimensions"));
    }

    @Test void truncatedScalingPreservesMissingAndOriginals() throws Exception {
        double[] p = {0.05,Double.NaN,0.4};
        assertArrayEquals(new double[]{0.125,Double.NaN,1}, QvalueEmpirical.rescaleTruncated(p));
        assertEquals(0.05,p[0]);
        assertTrue(Double.isNaN(QvalueEmpirical.rescaleTruncated(new double[]{0})[0]));
        assertThrows(IOException.class,() -> QvalueEmpirical.rescaleTruncated(new double[]{1.01}));
    }
}
