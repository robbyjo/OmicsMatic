/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MilopyCliTest {
    @TempDir Path dir;
    private String file(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content).toString();
    }
    private int run(String out, String op, String... options) {
        var args = new ArrayList<>(List.of(op, "--edition", "0.1.1", "--out", dir.resolve(out).toString()));
        args.addAll(List.of(options));
        return MilopyCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void cpythonPoolAndRejectionSamplingWithMultiwordSeeds() {
        assertArrayEquals(new int[]{0,1,4,6,9}, MilopyGraph.sample(10, 5, BigInteger.valueOf(42)));
        assertArrayEquals(new int[]{3,14,81,94}, MilopyGraph.sample(100, 4, BigInteger.valueOf(42)));
        assertArrayEquals(new int[]{12,17,32,48,53,65,71,89},
                MilopyGraph.sample(100, 8, new BigInteger("-4722366482869645213701")));
    }

    @Test void asymmetricGraphRefinesByRowSelectsColumnsAndCountsBySample() throws IOException {
        String cells = file("cells.tsv", "cell\nA\nB\nC\nD\n");
        String xy = file("xy.tsv", "\ufeffcell\tx\nD\t3\nC\t2\nB\t1\nA\t0\n");
        String edges = file("g.mtx", "%%MatrixMarket matrix coordinate real general\n4 4 6\n4 3 1\n1 3 0.5\n2 3 2\n1 2 0.5\n3 4 1\n1 2 0.5\n");
        String dist = file("d.mtx", "%%MatrixMarket matrix coordinate real general\n4 4 3\n2 1 0.8\n3 2 2\n4 1 3\n");
        assertEquals(0, run("graph", "neighborhoods", "--cells", cells, "--embedding", xy,
                "--connectivities", edges, "--distances", dist, "--prop", "1", "--precision", "float32"));
        Path graph = dir.resolve("graph");
        assertEquals(List.of("index_cell\tkth_distance","B\t0.8","C\t2.0","D\t3.0"), Files.readAllLines(graph.resolve("neighborhoods.tsv")));
        assertEquals(List.of("4 3 5","1 1 1","1 2 1","2 2 1","3 3 1","4 2 1"),
                Files.readAllLines(graph.resolve("membership.mtx")).subList(1,7));
        String metadata = file("samples.tsv", "cell\tdonor\nextra\tX\nB\ts1\nC\ts1\nA\ts2\nD\t\n");
        String levels = file("levels.tsv", "sample\ns2\nunused\ns1\n");
        assertEquals(0, run("count", "counts", "--cells", graph.resolve("cells.tsv").toString(),
                "--neighborhoods", graph.resolve("neighborhoods.tsv").toString(), "--metadata", metadata,
                "--sample-col", "donor", "--sample-levels", levels, "--membership", graph.resolve("membership.mtx").toString()));
        assertEquals(List.of("sample","s2","unused","s1"), Files.readAllLines(dir.resolve("count/samples.tsv")));
        assertEquals(List.of("%%MatrixMarket matrix coordinate integer general","3 3 4","1 1 1","2 1 1","2 3 1","3 3 1"), Files.readAllLines(dir.resolve("count/counts.mtx")));
        assertTrue(Files.readString(dir.resolve("count/WARNINGS.md")).contains("empty sample"));
    }

    @Test void matrixMarketSymmetryAndRepeatedEntries() throws IOException {
        Path m = Path.of(file("s.mtx", "%%MatrixMarket matrix coordinate integer symmetric\n% comment\n3 3 5\n2 1 3\n2 1 -1\n3 3 4\n3 2 0\n1 1 1\n"));
        var a = MilopyMatrix.read(m, 3, 3);
        assertArrayEquals(new int[]{0,2,3,4}, a.offsets());
        assertArrayEquals(new int[]{0,1,0,2}, a.indices());
        assertArrayEquals(new double[]{1,2,2,4}, a.values());
        Path bad = Path.of(file("bad.mtx", "%%MatrixMarket matrix coordinate pattern general\n2 2 1\n1 2\n2 1\n"));
        assertThrows(IOException.class, () -> MilopyMatrix.read(bad, 2, 2));
    }

    @Test void spatialFdrRetainsIdsAndDistinguishesMissingAndMalformedInput() throws IOException {
        String pv = file("p.tsv", "n\tp\td\nz\t0.04\t1\nx\t0.01\t1\na\tNA\t1\n");
        assertEquals(0, run("fdr", "spatial-fdr", "--table", pv, "--id-col", "n", "--p-col", "p", "--distance-col", "d"));
        assertEquals(List.of("index_cell\tPValue\tkth_distance\tSpatialFDR","z\t0.04\t1.0\t0.04","x\t0.01\t1.0\t0.02","a\tNaN\t1.0\tNaN"),
                Files.readAllLines(dir.resolve("fdr/spatial-fdr.tsv")));
        assertTrue(Files.readString(dir.resolve("fdr/WARNINGS.md")).contains("undefined"));
        assertEquals(3, run("skip", "spatial-fdr", "--table", dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("Restore"));
        assertEquals(2, run("bad", "spatial-fdr", "--table", pv));
        assertFalse(Files.exists(dir.resolve("bad/spatial-fdr.tsv")));
    }

    @Test void annotationKeepsRawVotesAndAppliesOnlyTheRequestedMixedCutoff() throws IOException {
        String cells = file("c.tsv", "cell\nA\nB\nC\nD\n");
        String meta = file("types.tsv", "id\tcelltype\nD\t\nB\tT2\nA\tT1\nC\tT1\n");
        String levels = file("types-order.tsv", "annotation\nT2\nT1\nUnused\n");
        String centers = file("centers.tsv", "index_cell\nA\nB\n");
        String matrix = file("m.mtx", "%%MatrixMarket matrix coordinate pattern general\n4 2 5\n1 1\n2 1\n1 2\n3 2\n4 2\n");
        for (String cutoff : List.of("0.5", "0.6")) {
            assertEquals(0, run(cutoff, "annotate", "--membership", matrix, "--cells", cells, "--neighborhoods", centers,
                    "--metadata", meta, "--cell-col", "id", "--annotation-col", "celltype", "--annotation-levels", levels, "--min-fraction", cutoff));
            assertEquals(List.of("index_cell\tnhood_annotation\tnhood_annotation_frac\tdisplay_label",
                    "A\tT2\t0.5\t" + (cutoff.equals("0.5") ? "T2" : "Mixed"), "B\tT1\t1.0\tT1"),
                    Files.readAllLines(dir.resolve(cutoff + "/annotations.tsv")));
            assertEquals(List.of("index_cell\tT2\tT1\tUnused","A\t0.5\t0.5\t0.0","B\t0.0\t1.0\t0.0"),
                    Files.readAllLines(dir.resolve(cutoff + "/fractions.tsv")));
        }
    }

    @Test void float32CutoffUsesTheSamePrecisionAsTheSourceColumn() throws IOException {
        String cells = file("c.tsv", "cell\nA\nB\n");
        String meta = file("types.tsv", "cell\tcelltype\nA\tfirst\nB\tsecond\n");
        String centers = file("centers.tsv", "index_cell\nA\n");
        String matrix = file("m.mtx", "%%MatrixMarket matrix coordinate integer general\n2 1 2\n1 1 7\n2 1 3\n");
        assertEquals(0, run("typed", "annotate", "--membership", matrix, "--cells", cells, "--neighborhoods", centers,
                "--metadata", meta, "--annotation-col", "celltype", "--membership-dtype", "float32", "--min-fraction", "0.7"));
        String[] fields = Files.readAllLines(dir.resolve("typed/annotations.tsv")).get(1).split("\t");
        assertEquals("first", fields[1]);
        assertEquals((double) 0.7f, Double.parseDouble(fields[2]));
        assertEquals("first", fields[3]);
    }
}
