/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Readv2KinshipTest {
    @TempDir Path dir;
    Path panel(String fam, int[][] rows, int[] pos) throws IOException {
        Path prefix = dir.resolve("input");
        String[] names = fam.split(" ");
        StringBuilder f = new StringBuilder(), b = new StringBuilder();
        for (String name : names) f.append("F ").append(name).append(" 0 0 0 -9\n");
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c,0x1b,1});
        for (int i = 0; i < rows.length; i++) {
            b.append(i < 2 ? "1" : "2").append(" rs").append(i).append(" 0 ").append(pos[i]).append(" G C\n");
            byte[] packed = new byte[(names.length+3)/4];
            for (int j=0;j<names.length;j++) packed[j/4] |= (byte)(rows[i][j] << (2*(j%4)));
            bed.writeBytes(packed);
        }
        Files.writeString(Path.of(prefix+".fam"),f);
        Files.writeString(Path.of(prefix+".bim"),b);
        Files.write(Path.of(prefix+".bed"),bed.toByteArray());
        return prefix;
    }
    int run(Path prefix, String... extra) {
        var args = new ArrayList<>(List.of("kinship","--bfile",prefix.toString(),"--out",dir.resolve("out").toString()));
        args.addAll(List.of(extra));
        return Readv2Cli.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void genotypeAndWindowSemantics() throws Exception {
        Path prefix=panel("a b",new int[][]{{0,0},{2,2},{0,3},{3,1},{1,3}},new int[]{100,990,992,1001,2000});
        var in=Readv2Panel.open(Path.of(prefix+".bed"),Path.of(prefix+".bim"),Path.of(prefix+".fam"),new ArrayList<>());
        var a=in.samples.get(0); var b=in.samples.get(1);
        assertEquals(new Readv2Panel.Counts(3,3),a.compare(b,0,5));
        var w=in.windows(1000);
        assertArrayEquals(new int[]{3,4,5},w.ends());
        assertEquals(2,w.first(1));
        var blocks=Readv2Statistics.blocks(a,b,w);
        assertArrayEquals(new double[]{.5,1},blocks.p0());
        assertEquals(4,blocks.overlap());
    }
    @Test void upstreamOmitsTheLastJackknifeDeletion() {
        assertEquals(Math.sqrt(1.0/6),Readv2Statistics.jackknife(new double[]{1,2,3,4}),1e-14);
        assertEquals(0,Readv2Statistics.jackknife(new double[]{.25,.5}));
        assertEquals(0,Readv2Statistics.jackknife(new double[]{.5}));
        double[] x = new double[331];
        for (int i=0;i<x.length;i++) x[i]=((i*17)%61)/61.0;
        var delete = new double[x.length-1];
        for (int i=0;i<delete.length;i++) {
            for (int j=0;j<x.length;j++) if (j!=i) delete[i]+=x[j];
            delete[i]/=(x.length-1);
        }
        double grand=Arrays.stream(delete).average().orElseThrow();
        double expected=0;
        for (double v:delete) expected+=(v-grand)*(v-grand);
        assertEquals(Math.sqrt(expected*(x.length-1)/x.length),Readv2Statistics.jackknife(x),1e-14);
    }
    @Test void writesBothSourceTablesAndDiagnostics() throws Exception {
        Path prefix=panel("a b absent",new int[][]{{0,0,1},{2,2,1},{0,3,1},{0,0,1}},new int[]{10,20,110,210});
        assertEquals(0,run(prefix,"--norm-value","0.5","--window-size","100","--2pow"));
        var rows=Files.readAllLines(dir.resolve("out/Read_Results.tsv"));
        assertEquals(2,rows.size());
        var f=rows.get(1).split("\t",-1);
        assertEquals("a,b",f[0]); assertEquals(.375,Double.parseDouble(f[5]));assertEquals("4",f[9]);
        assertEquals(.25,Double.parseDouble(f[11]));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("2 pairs had no shared genotypes"));
        assertTrue(Files.readAllLines(dir.resolve("out/meansP0_AncientDNA_normalized_READv2")).get(1).startsWith("a,b\t"));
        assertTrue(Files.size(dir.resolve("out/READ.pdf"))>1000);
    }
    @Test void oneWindowMeanFailsWithActionAndNoResults() throws Exception {
        Path prefix=panel("a b",new int[][]{{0,0},{0,3}},new int[]{1,2});
        assertEquals(2,run(prefix,"--norm-value","0.5","--window-est"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("two covered windows"));
        assertFalse(Files.exists(dir.resolve("out/Read_Results.tsv")));
    }
}
