/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.GeneticParallel;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyGeneticParallelTest {
    @TempDir Path dir;
    private static final String S = "trait\tA\tB\tC\nA\t1\t0.4\t0.4\nB\t0.4\t1\t0.4\nC\t0.4\t0.4\t1\n";
    private static final String[] ORDER = {"A:A","B:A","C:A","B:B","C:B","C:C"};

    private static String covariance(double variance) {
        var text = new StringBuilder("pair\t" + String.join("\t",ORDER) + "\n");
        for (String row : ORDER) {
            text.append(row);
            for (String column : ORDER) text.append('\t').append(row.equals(column) ? variance : 0);
            text.append('\n');
        }
        return text.toString();
    }

    private Path run(int expected, String s, String v, String... args) throws IOException {
        Path root = Files.createTempDirectory(dir,"trial");
        Path input = Files.writeString(root.resolve("s.tsv"),s), sampling = root.resolve("v.tsv");
        if (v != null) Files.writeString(sampling,v);
        Path out = root.resolve("out");
        var cmd = new ArrayList<>(List.of("genetic-parallel","--input",input.toString(),"--sampling",
                sampling.toString(),"--out",out.toString(),"--method"));
        cmd.addAll(List.of(args));
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        int status = StudyStatsCli.run(cmd.toArray(String[]::new),stream,stream);
        assertEquals(expected,status,log::toString);
        if (status != 0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) { assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv"))); }
        }
        return out;
    }

    @Test void knownSpectrumAndRetention() throws Exception {
        Path out = run(0,S,covariance(0),"pca");
        var rows = Files.readAllLines(out.resolve("eigenvalues.tsv"));
        for (int i = 1; i < 4; i++) {
            String[] fields = rows.get(i).split("\t");
            assertEquals(i == 1 ? 1.8 : .6,Double.parseDouble(fields[1]),1e-12);
            assertEquals(1,Double.parseDouble(fields[2]),1e-12);
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Zero sampling variance"));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("\t1\t1\t1\t0\tfalse"));
        assertFalse(Files.exists(out.resolve("normals.tsv")));
    }

    @Test void noisyDiagonalAndColumnOrder() {
        var v = new double[6][6];
        for (int i = 0; i < 6; i++) v[i][i] = 1;
        var model = new GeneticParallel(3,v);
        double[] a = {0,.25,0,.5,0,2};
        assertArrayEquals(new double[]{1,.25,0,1.5,0,3},model.sample(a,false),1e-14);
        assertArrayEquals(model.sample(a,true),model.sample(a,false),1e-14);
        assertArrayEquals(new double[]{3,1.25+Math.sqrt(.125),1.25-Math.sqrt(.125)},
                model.principalValues(model.sample(a,false)),1e-13);
    }

    @Test void squareRootReconstructsRankDeficientCovariance() {
        double[][] v = new double[6][6];
        v[0][0] = 4; v[1][1] = 1; v[0][1] = v[1][0] = -2;
        var model = new GeneticParallel(3,v);
        double dot = 0;
        for (int i = 0; i < 6; i++) {
            double[] z = new double[6]; z[i] = 1;
            var x = model.sample(z,false);
            dot += (x[0]-1)*x[1];
        }
        assertEquals(-2,dot,1e-12);
        v[0][1] = v[1][0] = -2.0000001;
        assertEquals(1,new GeneticParallel(3,v).clippedEigenvalues());
        v[0][1] = v[1][0] = -3;
        assertThrows(IllegalArgumentException.class,() -> new GeneticParallel(3,v));
    }

    @Test void interpolatedPercentileAndRepeatedCrossing() {
        var c = GeneticParallel.compare(new double[]{4,1,.8},new double[][]{{3,2,.7},{1,1,.5}},.75);
        assertEquals(2.5,c.thresholds().get(0),1e-15);
        assertEquals(1,c.beforeFirstBelow());
        assertEquals(3,c.lastAbove());
        assertTrue(c.recrossed());
    }

    @Test void noCrossingIsReported() throws Exception {
        var out = run(0,S.replace("0.4","0"),covariance(0),"pca","--replicates","5");
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("\tNA\t0\tInf\t3\tfalse"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No observed rank"));
    }

    @Test void deterministicAndAuditable() throws Exception {
        String[] options = {"pca","--replicates","21","--audit","true","--covariance","diagonal","--seed","17"};
        Path a = run(0,S,covariance(.01),options), b = run(0,S,covariance(.01),options);
        for (String file : List.of("simulated.tsv","normals.tsv","summary.tsv","eigenvalues.tsv"))
            assertEquals(-1,Files.mismatch(a.resolve(file),b.resolve(file)));
        assertEquals(22,Files.readAllLines(a.resolve("normals.tsv")).size());
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("Diagonal"));
    }

    @Test void refusesAmbiguousInputs() throws Exception {
        String v = covariance(.01);
        run(2,S,v.replace("C:A","A:C"),"pca");
        run(2,S,v.replace("B:B","B:A"),"pca");
        run(2,S.replaceFirst("0.4","0.5"),v,"pca");
        run(2,S.replaceFirst("0.4","NA"),v,"pca");
        run(2,S.replaceFirst("1","0.9"),v,"pca");
        run(2,S,covariance(-.01),"pca");
        run(2,S,v,"pca","--rscript","ignored");
        run(2,S,v,"pca","--percentile","1");
        run(2,S,v,"pca","--replicates","1");
    }

    @Test void noFallbackOnMissingInputsOrRuntime() throws Exception {
        run(3,S,null,"pca");
        run(3,S,covariance(.01),"fa");
        run(3,S,covariance(.01),"fa","--rscript",dir.resolve("absent").toString());
    }
}
