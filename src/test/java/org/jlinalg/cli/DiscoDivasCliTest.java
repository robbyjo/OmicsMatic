/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class DiscoDivasCliTest {
    @TempDir Path dir;
    static final double[][] centers={{0,0},{0,4}};
    final ByteArrayOutputStream logs=new ByteArrayOutputStream();
    private static final String HEAD="\tPC1\tPC2\tPC3\tPC4\tPC5\n";
    private Path file(String path,String content) throws IOException {
        return Files.writeString(dir.resolve(path),content);
    }
    private int run(String... more) throws IOException {
        var args=new ArrayList<>(List.of("combine","--medians",dir.resolve("med").toString(),
                "--pcs",dir.resolve("pcs").toString(),"--scores",dir.resolve("prs").toString(),
                "--out",dir.resolve("output").toString()));
        args.addAll(List.of(more));
        var s=new PrintStream(logs);
        return DiscoDivasCli.run(args.toArray(String[]::new),s,s);
    }
    @BeforeEach void input() throws IOException {
        file("med","POP"+HEAD+"A\t0\t0\t0\t0\t0\nB\t0\t4\t0\t0\t0\n");
        file("pcs","IID"+HEAD+"001\t0\t1\t0\t0\t0\n1\t0\t3\t0\t0\t0\n");
        file("prs","IID\tB\tA\n1\t6\t2\n001\t4\t0\n");
    }
    @Test void twoCohorts() throws Exception {
        double[] d=DiscoDivasCli.shrink(centers);
        assertArrayEquals(new double[]{.25,.25},d,1e-13);
        assertArrayEquals(new double[]{.75,.25},
                DiscoDivasCli.coefficients(new double[]{0,1},centers,d,new double[]{1,1}),1e-13);
    }
    @Test void scaleByCohort() throws Exception {
        double[] a=DiscoDivasCli.coefficients(new double[]{0,2},centers,DiscoDivasCli.shrink(centers),new double[]{0,1});
        assertArrayEquals(new double[]{0,1},a,1e-13);
    }
    @Test void preserveNegativeWeights() throws Exception {
        double[] v=DiscoDivasCli.coefficients(new double[]{0,2},centers,new double[]{-.1,.2},new double[]{1,1});
        assertArrayEquals(new double[]{-1,2},v,1e-13);
    }
    @Test void exactMatch() {
        assertThrows(IOException.class,()->DiscoDivasCli.coefficients(centers[0],centers,new double[]{1,1},new double[]{1,1}));
    }
    @Test void identicalCenters() {
        assertThrows(IOException.class,()->DiscoDivasCli.shrink(new double[][]{{2},{2}}));
    }
    @Test void adjustment() throws Exception {
        double[][] y={{1},{2},{5},{10},{17}};
        DiscoDivasCli.adjust(new double[][]{{0},{1},{2},{3},{4}},y);
        double[] expected={2,-1,-2,-1,2};
        for (int i=0;i<5;i++) assertEquals(expected[i]/Math.sqrt(3.5),y[i][0],1e-12);
    }
    @Test void noResidual() {
        assertThrows(IOException.class,()->DiscoDivasCli.adjust(new double[][]{{0},{1},{2}},new double[][]{{1},{3},{5}}));
    }
    @Test void rankDeficient() {
        assertThrows(IOException.class,()->DiscoDivasCli.adjust(new double[][]{{1,2},{2,4},{3,6},{4,8}},new double[][]{{2},{3},{1},{4}}));
    }
    @Test void alignByIdAndName() throws Exception {
        assertEquals(0,run("--mode","raw-formula"),logs.toString());
        var records=Files.readAllLines(dir.resolve("output/scores.tsv"));
        assertEquals("001\t1.0",records.get(1));
        assertEquals("1\t5.0",records.get(2));
        assertTrue(Files.readString(dir.resolve("output/WARNINGS.md")).contains("RAW FORMULA"));
    }
    @Test void overlap() throws Exception {
        file("prs","IID\tA\tB\nz\t1\t2\n001\t0\t4\n");
        assertEquals(0,run("--mode","raw-formula"));
        String table=Files.readString(dir.resolve("output/overlap.tsv"));
        assertTrue(table.contains("1\tpcs_only"));
        assertTrue(table.contains("z\tscores_only"));
    }
    @Test void notEnoughSamples() throws Exception { assertEquals(2,run()); }
    @Test void zeroScale() throws Exception { assertEquals(2,run("--mode","raw-formula","--shrinkage","0,0")); }
    @Test void negativeScale() throws Exception { assertEquals(2,run("--mode","raw-formula","--shrinkage","1,-1")); }
    @Test void noSilentAlignment() throws Exception {
        file("prs","IID\tA\tC\n1\t2\t3\n");
        assertEquals(2,run("--mode","raw-formula"));
    }
    @Test void repeatedIds() throws Exception {
        file("prs","IID\tA\tB\n1\t2\t3\n1\t3\t4\n");
        assertEquals(2,run("--mode","raw-formula"));
    }
    @Test void nonfiniteScores() throws Exception {
        file("prs","IID\tA\tB\n1\tNaN\t3\n");
        assertEquals(2,run("--mode","raw-formula"));
    }
    @Test void missingInput() throws Exception {
        Files.delete(dir.resolve("med"));
        assertEquals(3,run());
    }
}
