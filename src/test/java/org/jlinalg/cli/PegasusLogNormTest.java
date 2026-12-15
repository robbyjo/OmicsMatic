/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PegasusLogNormTest {
    @TempDir Path temp;

    private int run(String values, String features, String cells, String... options) throws Exception {
        Files.writeString(temp.resolve("matrix"), "%%MatrixMarket matrix coordinate integer general\n" + values);
        Files.writeString(temp.resolve("features"), features);
        Files.writeString(temp.resolve("barcodes"), cells);
        var args = new ArrayList<>(List.of("--matrix", temp.resolve("matrix").toString(),
                "--features", temp.resolve("features").toString(), "--barcodes", temp.resolve("barcodes").toString(),
                "--out", temp.resolve("result").toString()));
        args.addAll(Arrays.asList(options));
        return PegasusLogNorm.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void rareGenesUseRobustDenominatorsAndStoredZerosSurvive() throws Exception {
        String features = "A\tgene A\tGene Expression\nB\tgene B\tGene Expression\nC\tabsent\tGene Expression\n"
                + "Z\tzero\tGene Expression\nP\tprotein\tAntibody Capture\n";
        assertEquals(0, run("5 3 8\n4 3 0\n1 2 4\n1 1 2\n2 1 7\n1 3 5\n1 1 1\n2 2 3\n5 1 19\n",
                features, "c1\nc2\nc3\n", "--norm-count", "30", "--percent-cells", "80"));
        Path result = temp.resolve("result");
        List<String> lines = Files.readAllLines(result.resolve("matrix.mtx"));
        assertEquals("3 3 6", lines.get(1));
        double[] expected = {Math.log1p(30), Math.log1p(70), Math.log1p(30), Math.log1p(22.5), Math.log1p(30), 0};
        String[] coordinates = {"1 1","2 1","1 2","2 2","1 3","3 3"};
        for (int i = 0; i < expected.length; i++) {
            String row = lines.get(i + 2);
            assertEquals(coordinates[i], row.substring(0, row.lastIndexOf(' ')));
            assertEquals(expected[i], Double.parseDouble(row.substring(row.lastIndexOf(' ') + 1)), 5e-7);
        }
        assertEquals(List.of("barcode\trobust_count_sum\tscale","c1\t3.0\t10.0","c2\t4.0\t7.5","c3\t5.0\t6.0"),
                Files.readAllLines(result.resolve("cell-scales.tsv")));
        assertEquals("A\tgene A\tGene Expression\nB\tgene B\tGene Expression\nZ\tzero\tGene Expression\n",
                Files.readString(result.resolve("features.tsv")).replace("\r\n","\n"));
        assertTrue(Files.readString(result.resolve("gene-qc.tsv")).contains("C\t0\t0.0\tfalse\t0"));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("Explicit zero"));
    }

    @Test void denominatorsUseFloatCountsAndDoublePrecisionAccumulation() throws Exception {
        assertEquals(0, run("2 1 2\n1 1 16777217\n2 1 1\n", "a\nb\n", "c\n"));
        String[] cells = Files.readAllLines(temp.resolve("result/cell-scales.tsv")).get(1).split("\t");
        assertEquals(16777217d, Double.parseDouble(cells[1]));
        assertEquals(100000d / 16777217d, Double.parseDouble(cells[2]));
    }

    @Test void zeroRobustDepthIsAnActionableFailure() throws Exception {
        assertEquals(2, run("2 2 2\n1 1 9\n2 2 3\n","a\nb\n","c1\nc2\n","--percent-cells","100"));
        assertFalse(Files.exists(temp.resolve("result/matrix.mtx")));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("Zero robust-gene count total for barcode c1"));
    }

    @Test void missingBarcodesSkipTheAnalysis() {
        String[] args = {"--matrix",temp.resolve("missing").toString(),"--features","missing-features",
                         "--barcodes","missing-barcodes","--out",temp.resolve("result").toString()};
        assertEquals(3, PegasusLogNorm.run(args, System.out, System.err));
        assertFalse(Files.exists(temp.resolve("result/matrix.mtx")));
    }
}
