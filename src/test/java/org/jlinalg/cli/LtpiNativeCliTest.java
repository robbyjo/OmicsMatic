/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LtpiNativeCliTest {
    @TempDir Path dir;

    private Path file(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text);
    }

    private Path binary() throws IOException {
        file("b.config_summary","CONF\tEG\tG_SE\n01\t-0.2\t0.25\n10\t0.4\tNA\nXX\t0.1\t0.75\n");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(dir.resolve("b.ltpi_scores.gz")))) {
            gz.write("IID LTPI CONF\n002 -0.2 01\n001 0.4 10\n".getBytes(StandardCharsets.UTF_8));
        }
        return dir.resolve("b");
    }

    private int run(String... args) {
        try (var silent = new PrintStream(OutputStream.nullOutputStream())) {
            return LtpiNativeCli.run(args,silent,silent);
        }
    }

    @Test void quantitativeUsesNamedInputsObservedTraitsAndConfigSpreads() throws IOException {
        Path g = file("g.tsv","T\tA\tB\n0.25\t0.2\t-0.1\n0.2\t0.5\t0\n-0.1\t0\t0.4\n");
        Path x = file("x.tsv","IID\tB\tA\n002\t1\t2\n001\tNA\t2\ndrop\tNA\tNA\n");
        assertEquals(0,run("quantitative","--con",x.toString(),"--gencov",g.toString(),
                "--bout",binary().toString(),"--out",dir.resolve("fit").toString()));
        var lines = Files.readAllLines(dir.resolve("fit/ltpi_scores.tsv"));
        assertEquals(3,lines.size());
        assertEquals("IID\tLTPI\tCONF",lines.get(0));
        assertEquals("002",lines.get(1).split("\t")[0]);
        assertEquals("01",lines.get(1).split("\t")[2]);
        assertEquals(-.05,Double.parseDouble(lines.get(1).split("\t")[1]),1e-12);
        assertEquals(.8,Double.parseDouble(lines.get(2).split("\t")[1]),1e-12);
        assertTrue(Files.readString(dir.resolve("fit/WARNINGS.md")).contains("unweighted mean"));
    }

    @Test void modelInternalRanksUseAllRetainedRowsAndAverageTies() {
        var z = LtpiNativeQuantitative.rank(new double[]{-0.0,0.0,2.0,Double.NaN});
        assertEquals(z[0],z[1],0);
        assertEquals(jdistlib.Normal.quantile(1.125/4.25,0,1,true,false),z[1],1e-14);
        assertEquals(jdistlib.Normal.quantile(2.625/4.25,0,1,true,false),z[2],1e-14);
        assertTrue(Double.isNaN(z[3]));
    }

    @Test void selectionUsesFirstValidShrinkageAndStrictThreshold() throws IOException {
        Path g = file("g.tsv","T\tA\tB\n0.5\t0.2\t0.1\n0.2\t0.5\t0\n0.1\t0\t0.5\n");
        String output = dir.resolve("all").toString();
        assertEquals(0,run("select","--gencov",g.toString(),"--pi","T","--out",output));
        assertEquals(List.of("T","A","B"),Files.readAllLines(dir.resolve("all/selected_traits.txt")));
        assertEquals("0.01",Files.readString(dir.resolve("all/shrinkage_value.txt")).trim());
        var rows = Files.readAllLines(dir.resolve("all/r2_summary.tsv"));
        double best = Double.parseDouble(rows.get(1).split("\t")[1]);
        assertEquals(Math.pow(.99*.2/.5,2),best,1e-14);
        assertEquals(0,run("select","--gencov",g.toString(),"--pi","T","--r2",String.valueOf(best),"--out",dir.resolve("empty").toString()));
        assertEquals(List.of("T"),Files.readAllLines(dir.resolve("empty/selected_traits.txt")));
    }

    @Test void preservesSourceSubstringQuirkAndRejectsAmbiguousInput() throws IOException {
        Path g = file("g.tsv","TA\tA\tC\n.5\t.2\t.1\n.2\t.5\t0\n.1\t0\t.5\n");
        assertEquals(2,run("select","--gencov",g.toString(),"--pi","TA","--Q","3","--out",dir.resolve("bad").toString()));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("substring"));
        assertFalse(Files.exists(dir.resolve("bad/selected_traits.txt")));
        assertEquals(0,run("select","--gencov",g.toString(),"--pi","TA","--Q","2","--out",dir.resolve("limited").toString()));
        assertEquals(List.of("TA","C"),Files.readAllLines(dir.resolve("limited/selected_traits.txt")));
    }

    @Test void repeatedEigenvaluesInCorrelatedBlocksAreReported() {
        double[][] equicorrelated = {{.4,.04,.04},{.04,.4,.04},{.04,.04,.4}};
        var warnings = new ArrayList<String>();
        double[][] prepared = LtpiNativeData.prepare(equicorrelated,"genetic",warnings);
        assertArrayEquals(equicorrelated[0],prepared[0],1e-12);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("nonorthogonal") && w.contains("quantitative-original")));
        warnings.clear();
        LtpiNativeData.prepare(new double[][]{{.4,.02,0,0},{.02,.4,0,0},{0,0,.4,.02},{0,0,.02,.4}},
                "genetic",warnings);
        assertTrue(warnings.isEmpty());
    }

    @Test void roundoffInMirrorEntriesPreservesCovarianceAndMaterialAsymmetryFails() throws IOException {
        Path r = file("round.tsv","T\tA\n.5\t0.12345678912345677\n0.1234567891234568\t.4\n");
        var g = LtpiNativeData.covariance(r).matrix();
        assertEquals(g[0][1],g[1][0],0);
        assertEquals(.12345678912345678,g[0][1],5e-17);
        Path bad = file("asym.tsv","T\tA\n.5\t.12\n.13\t.4\n");
        assertThrows(IOException.class, () -> LtpiNativeData.covariance(bad));
    }
}
