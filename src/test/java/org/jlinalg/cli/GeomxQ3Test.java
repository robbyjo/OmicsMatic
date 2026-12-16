/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GeomxQ3Test {
    @TempDir Path tmp;
    private void put(String name,String text) throws IOException {
        Path file=tmp.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out=new GZIPOutputStream(Files.newOutputStream(file))) {out.write(text.getBytes(StandardCharsets.UTF_8));}
        } else Files.writeString(file,text);
    }
    private int run(String name,String... opt) {
        var args=new ArrayList<>(List.of("q3","--counts",tmp.resolve("x.gz").toString(),"--out",tmp.resolve(name).toString()));
        args.addAll(List.of(opt));
        try (var p=new PrintStream(OutputStream.nullOutputStream())) {return GeomxQ3.run(args.toArray(String[]::new),p,p);}
    }
    private List<String[]> rows(String name,String file) throws IOException {
        return Files.readAllLines(tmp.resolve(name).resolve(file+".tsv")).stream().map(line->line.split("\\t",-1)).toList();
    }
    @Test void fractionalTypeSevenWithSingleColumnAndTies() throws Exception {
        put("x.gz","\tB\nD\t2\nC\t2\nB\t4\nA\t6\n");
        assertEquals(0,run("out"));var f=rows("out","factors");assertEquals(4.5,Double.parseDouble(f.get(1)[1]),0);
        assertEquals(1,Double.parseDouble(f.get(1)[3]),1e-15);var y=rows("out","normalized");
        assertEquals("feature",y.get(0)[0]);assertEquals("D",y.get(1)[0]);assertEquals("A",y.get(4)[0]);
        assertEquals(6,Double.parseDouble(y.get(4)[1]),1e-13);
    }
    @Test void wholeVectorShiftOnlyForCenterAndZeroFactor() throws Exception {
        put("x.gz","id\tzero\thigh\nA\t0\t2\nB\t0\t4\nC\t0\t4\nD\t1\t8\n");
        assertEquals(0,run("out","--quantile","0.5"));
        var f=rows("out","factors");assertEquals(1.5,Double.parseDouble(f.get(1)[2]),1e-15);
        assertEquals(0,Double.parseDouble(f.get(1)[3]),0);assertEquals(4/1.5,Double.parseDouble(f.get(2)[3]),1e-14);
        var y=rows("out","normalized");assertEquals("NaN",y.get(1)[1]);assertEquals("Inf",y.get(4)[1]);assertEquals(3,Double.parseDouble(y.get(4)[2]),1e-14);
    }
    @Test void halfIsExclusiveAndAlternateAssayHasOwnMissingness() throws Exception {
        put("x.gz","id\ta\tb\nX\t0.5\t2\nY\t0.5\t2\n");
        put("alt.tsv","id\ta\tb\nX\tNA\t-Inf\nY\tNaN\t4\n");
        assertEquals(0,run("out","--assay",tmp.resolve("alt.tsv").toString(),"--quantile","0"));
        assertEquals(1,Double.parseDouble(rows("out","factors").get(1)[2]),1e-15);
        var y=rows("out","normalized");assertArrayEquals(new String[]{"X","NA","-Inf"},y.get(1));
        assertEquals("NaN",y.get(2)[1]);assertEquals(2,Double.parseDouble(y.get(2)[2]),1e-14);
    }
    @Test void missingRawDuplicateIdsAndInvalidProbabilityFailClearly() throws Exception {
        for (String s:List.of("id\ta\nb\tNA\n","id\ta\nb\tNaN\n","id\ta\ta\nb\t1\t2\n","id\ta\nb\t1\nb\t2\n","id\ta\nb\t1\t2\n")) {
            put("x.gz",s);assertEquals(2,run("fail"+UUID.randomUUID()));
        }
        put("x.gz","id\ta\nb\t1\n");assertEquals(2,run("prob","--quantile","1.01"));
    }
    @Test void alternateAssayAxisMismatchFails() throws Exception {
        put("x.gz","id\ta\tb\nx\t2\t1\ny\t3\t4\n");
        for (String s:List.of("id\tb\ta\nx\t2\t1\ny\t3\t4\n","id\ta\tb\ny\t3\t4\nx\t2\t1\n")) {
            put("alt.tsv",s);assertEquals(2,run("bad"+UUID.randomUUID(),"--assay",tmp.resolve("alt.tsv").toString()));
        }
    }
    @Test void infiniteQuantileAndNegativeGeometricMeanDiagnostics() throws Exception {
        put("x.gz","id\ta\tb\nX\t1\t2\nY\tInf\t4\n");
        assertEquals(0,run("infinite","--quantile","1"));
        var f=rows("infinite","factors");assertEquals("Inf",f.get(1)[1]);assertEquals("Inf",f.get(1)[2]);assertEquals("NaN",f.get(1)[3]);
        put("x.gz","id\ta\tb\nX\t-1\t2\n");assertEquals(0,run("negative"));var y=rows("negative","normalized");
        assertArrayEquals(new String[]{"X","NA","NA"},y.get(1));
    }
}
