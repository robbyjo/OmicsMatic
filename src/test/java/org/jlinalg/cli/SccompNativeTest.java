/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SccompNativeTest {
    @TempDir Path dir;
    private String file(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }
    private int run(String op,String name,String... args) {
        var options = new ArrayList<>(List.of(op));
        options.addAll(List.of(args)); options.add("--out"); options.add(dir.resolve(name).toString());
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return SccompCli.run(options.toArray(String[]::new),log,log);
        }
    }
    @Test void samplesPreserveZerosAndCovariates() throws Exception {
        String cells = file("cells","sample\tcell_group\tcondition\tcell\ns1\tA\tc\t1\ns1\tA\tc\t2\ns2\tB\tt\t1\n");
        assertEquals(0,run("prepare","ok","--cells",cells,"--covariates","condition","--cell-column","cell"));
        assertEquals(List.of("sample\tcell_group\tcount\tcondition","s1\tA\t2\tc","s1\tB\t0\tc",
                        "s2\tA\t0\tt","s2\tB\t1\tt"),Files.readAllLines(dir.resolve("ok/counts.tsv")));
        String inconsistent = file("bad","sample\tcell_group\tcondition\ns1\tA\tc\ns1\tB\tt\n");
        assertEquals(2,run("prepare","badout","--cells",inconsistent,"--covariates","condition"));
        assertFalse(Files.exists(dir.resolve("badout/counts.tsv")));
    }
    @Test void directionalTailsMedianAndRankedFdr() throws Exception {
        StringBuilder s=new StringBuilder("cell_group\tparameter\tcomponent\tdraw\tvalue\n");
        double[][] data={{1,1,1,20},{-2,-1,-1,0.1},{-3,-2,2,3}};
        for (int g=0;g<data.length;g++) for (int i=0;i<4;i++)
            s.append((char)('A'+g)).append("\tdisease\tcomposition\t").append(i+1).append('\t').append(data[g][i]).append('\n');
        assertEquals(0,run("posterior-test","post","--draws",file("draws",s.toString())));
        var rows=Files.readAllLines(dir.resolve("post/tests.tsv"));
        String[] a=rows.get(1).split("\t"),b=rows.get(2).split("\t"),c=rows.get(3).split("\t");
        assertEquals(1,Double.parseDouble(a[4]),0);
        assertEquals(0.25,Double.parseDouble(b[9]),0); assertEquals(0.125,Double.parseDouble(b[10]),0);
        assertEquals(0.5,Double.parseDouble(c[9]),0); assertEquals(0.25,Double.parseDouble(c[10]),0);
    }
    @Test void contrastPairsBothChainAndDraw() throws Exception {
        String h="cell_group\tparameter\tchain\tdraw\tbeta\n";
        String draws=file("beta",h+"A\tcontrol\t1\t1\t1\nA\tcase\t2\t1\t7\nA\tcase\t1\t1\t3\nA\tcontrol\t2\t1\t5\n");
        String contrast=file("weights","component\tcontrast\tparameter\tweight\ncomposition\tdifference\tcase\t1\ncomposition\tdifference\tcontrol\t-1\n");
        assertEquals(0,run("posterior-test","contrast","--draws",draws,"--contrasts",contrast));
        assertEquals(List.of("cell_group\tparameter\tcomponent\tchain\tdraw\tvalue","A\tdifference\tcomposition\t1\t1\t2.0",
                "A\tdifference\tcomposition\t2\t1\t2.0"),Files.readAllLines(dir.resolve("contrast/contrast-draws.tsv")));
        assertEquals(2,run("posterior-test","bad","--draws",file("missing",h+"A\tcase\t1\t1\t3\n"),"--contrasts",contrast));
    }
    @Test void blankSourceChainUsesUniqueGlobalDrawWithoutGuessingChain() throws Exception {
        String h="cell_group\tparameter\tchain\tdraw\tbeta\n";
        String rows="A\tcoef\t\t1\t0.3\nA\tcoef\t\t2\t0.5\n";
        assertEquals(0,run("posterior-test","global","--draws",file("valid",h+rows)));
        assertTrue(Files.readString(dir.resolve("global/WARNINGS.md")).contains("globally unique"));
        assertEquals(2,run("posterior-test","dup","--draws",file("dup.tsv",h+rows+rows)));
        assertEquals(2,run("posterior-test","mixed","--draws",file("mixed.tsv",h+rows+"A\tcoef\t1\t3\t0.5\n")));
    }
    @Test void betaBinomialAndMask() throws Exception {
        String in=file("obs","sample\tcell_group\tdraw\tcount\texposure\tmu\tprecision\tincluded\n"+
                "s\tA\t1\t2\t4\t0.5\t2\ttrue\ns\tB\t1\t2\t4\tNA\tNA\tfalse\n");
        assertEquals(0,run("likelihood","lp","--input",in));
        var rows=Files.readAllLines(dir.resolve("lp/log-likelihood.tsv"));
        assertEquals(2,rows.size()); assertEquals(-Math.log(5),Double.parseDouble(rows.get(1).split("\t")[4]),1e-12);
    }
    @Test void betaBoundaryAndInvalidShape() throws Exception {
        String h="sample\tcell_group\tdraw\tproportion\tmu\tprecision\n";
        assertEquals(0,run("likelihood","prop","--input",file("pin",h+"s\tA\t1\t0\t0.5\t2\n"),"--mode","proportions"));
        assertEquals(0,Double.parseDouble(Files.readAllLines(dir.resolve("prop/log-likelihood.tsv")).get(1).split("\t")[4]),1e-12);
        assertEquals(2,run("likelihood","bad","--input",file("invalid",h+"s\tA\t1\t0.5\t1\t2\n"),"--mode","proportions"));
    }
}
